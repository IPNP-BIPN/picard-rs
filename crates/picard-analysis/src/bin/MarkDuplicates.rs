//! `MarkDuplicates` as a runnable binary: the covering array's port side.
//!
//! The library decides which records are duplicates; this is the file around that decision, and
//! the file is where the arguments live.
//!
//! `ASSUME_SORT_ORDER` is the one that shapes everything. It is not a hint: the reference reads it
//! instead of the header, refuses anything that is neither coordinate nor queryname, and, for
//! queryname, rewrites the OUTPUT header to `SO:unknown GO:query` because a queryname-grouped file
//! is not a sorted one. The writer is always presorted, so assuming coordinate over a
//! queryname-sorted file does not re-sort anything -- it reaches htsjdk's own check and fails
//! there, with htsjdk's wording.
//!
//! What is not ported here is stated rather than implied: `TAG_DUPLICATE_SET_MEMBERS` needs the
//! representative-read index of every duplicate set, which is a second sorting collection in the
//! reference and a surface of its own, so the repository declares no value for it and the array
//! does not vary it.

use htsjdk_bam::header::SamHeader;
use htsjdk_bam::record::BamRecord;
use htsjdk_bam::tag::{Tag, TagValue};
use picard_analysis::args::arg;
use picard_analysis::bam_edit::TagEdit;
use picard_analysis::bam_stream::{cores, AsRead, Input, Records};
use picard_analysis::gather_ends::gather;
use picard_analysis::mark_duplicates::flow::{is_known_fragment, FlowArguments};
use picard_analysis::mark_duplicates::{
    barcode_key, base_quality_score, Flags, Gathering, Options, ReadEndsBuilder, Record,
    ScoringStrategy, Span, Spill, TaggingPolicy, Tally,
};
use picard_analysis::metrics_cli::{string_tag, thrown};
use picard_analysis::rewrite::Thrown;
use picard_analysis::stream_output::Output;
use std::sync::Arc;

const DUPLICATE_READ: u16 = 0x400;

/// `UmiUtil.setMolecularIdentifier(rec, "", tag, duplex)`: the contig, the position of the end the
/// pair shares, a `/`, no UMI, and with `DUPLEX_UMI` the strand, `/A` on top and `/B` below.
///
/// The strand needs the mate's unclipped 5' end, which comes from its `MC` tag, so a pair on one
/// contig without one is htsjdk's refusal; and asking an unpaired read about its mate is Java's.
fn molecular_identifier(
    header: &SamHeader,
    record: &BamRecord,
    marked: &Record,
    duplex: bool,
) -> Result<String, String> {
    // `SAMRecord.getContig()` is null for an unmapped read, placed or not, and the builder
    // appends that as the word.
    let contig = if marked.unmapped() {
        "null".to_string()
    } else {
        usize::try_from(record.reference_index)
            .ok()
            .and_then(|i| header.sequences.get(i))
            .map_or("null".to_string(), |s| s.name.clone())
    };
    let mut out = picard_analysis::umi_duplicates::molecular_identifier(
        &contig,
        record.alignment_start,
        record.mate_alignment_start,
        marked.reverse_strand(),
        "",
    );
    if !duplex {
        return Ok(out);
    }
    if let Some(top) = strand(header, record, marked)? {
        out.push_str(if top { "/A" } else { "/B" });
    }
    Ok(out)
}

/// `UmiUtil.getStrand`: whether the pair is on the top strand, `None` when a read of it is
/// unmapped.
///
/// The strand needs the mate's unclipped 5' end, which comes from its `MC` tag, so a pair on one
/// contig without one is htsjdk's refusal; and asking an unpaired read about its mate is Java's.
fn strand(header: &SamHeader, record: &BamRecord, marked: &Record) -> Result<Option<bool>, String> {
    // `getReadUnmappedFlag() || getMateUnmappedFlag()`: the second is only asked of a mapped read,
    // and asking it of an unpaired one throws.
    if marked.unmapped() {
        return Ok(None);
    }
    if !marked.paired() {
        return Err(
            "java.lang.IllegalStateException: Inappropriate call if not paired read".to_string(),
        );
    }
    if marked.mate_unmapped() {
        return Ok(None);
    }
    let top = if record.reference_index != record.mate_reference_index {
        marked.first_of_pair() == (record.reference_index < record.mate_reference_index)
    } else {
        let read_five = if marked.reverse_strand() {
            marked.unclipped_end()
        } else {
            marked.unclipped_start()
        };
        let mate_cigar = match record.tags.find(Tag::new(b"MC")).as_deref() {
            Some(TagValue::Str(text)) => htsjdk_bam::text_parse::parse_cigar(text).ok(),
            _ => None,
        };
        let Some(mate_cigar) = mate_cigar else {
            return Err(format!(
                "htsjdk.samtools.SAMException: Mate CIGAR (Tag MC) not found: {}",
                picard_analysis::view_sam::sam_string(header, record)
            ));
        };
        let mate = Span::of(&mate_cigar);
        let mate_five = if marked.mate_reverse_strand() {
            mate.unclipped_end(record.mate_alignment_start)
        } else {
            mate.unclipped_start(record.mate_alignment_start)
        };
        marked.first_of_pair() == (read_five <= mate_five)
    };
    Ok(Some(top))
}

/// `UmiUtil.getTopStrandNormalizedUmi`: the UMI as the read carries it, refused when it holds
/// anything but `ATCGN-` in either case, and with `DUPLEX_UMI` a bottom-strand read's two halves
/// swapped.
fn top_strand_normalized_umi(
    header: &SamHeader,
    record: &BamRecord,
    marked: &Record,
    umi: Option<&str>,
    duplex: bool,
) -> Result<Option<String>, String> {
    let Some(umi) = umi else {
        return Ok(None);
    };
    if !umi.bytes().all(|b| b"ATCGNatcgn-".contains(&b)) {
        return Err(
            "picard.PicardException: UMI found with illegal characters.  UMIs must match \
                    the regular expression ^[ATCGNatcgn-]*$."
                .to_string(),
        );
    }
    if !duplex {
        return Ok(Some(umi.to_string()));
    }
    // `String.split("-")`, which drops trailing empty strings.
    let mut halves: Vec<&str> = umi.split('-').collect();
    while halves.last() == Some(&"") {
        halves.pop();
    }
    let [top, bottom] = halves[..] else {
        return Err(format!(
            "picard.PicardException: Duplex UMIs must be of the form X-Y where X and Y are equal \
             length UMIs, for example AT-GA.  Found UMI, {umi}"
        ));
    };
    Ok(Some(match strand(header, record, marked)? {
        Some(false) => format!("{bottom}-{top}"),
        _ => umi.to_string(),
    }))
}

/// What the writing pass has of the records before the one at hand.
#[derive(Clone)]
struct SecondPass {
    flags: Flags,
    tally: Tally,
    /// Reused.
    marked: Record,
    edits: Vec<TagEdit>,
    /// Where the last record is.
    previous: Option<(i32, i32)>,
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    picard_analysis::argument_check::check("MarkDuplicates");
    picard_analysis::output::install();
    // `READ_NAME_REGEX`: `null` turns the locations, and with them the optical duplicates, off.
    let read_name_regex = picard_analysis::mark_duplicates::ReadNameRegex::from_arg(
        picard_analysis::args::process()
            .into_iter()
            .find_map(|a| a.strip_prefix("READ_NAME_REGEX=").map(str::to_string))
            .as_deref(),
    )
    .unwrap_or_else(|thrown| {
        eprintln!("Exception in thread \"main\" {thrown}");
        std::process::exit(1);
    });
    let args: Vec<String> = picard_analysis::args::process().into_iter().collect();
    let inputs = picard_analysis::args::inputs(&args)?;
    let output = arg(&args, "OUTPUT=").ok_or("OUTPUT= is required")?;
    let metrics_file = arg(&args, "METRICS_FILE=");
    let flag = |key: &str, default: bool| {
        arg(&args, key)
            .map(|v| picard_analysis::args::is_true(&v))
            .unwrap_or(default)
    };

    let read_one_barcode_tag = arg(&args, "READ_ONE_BARCODE_TAG=");
    let read_two_barcode_tag = arg(&args, "READ_TWO_BARCODE_TAG=");
    let options = Options {
        scoring: match arg(&args, "DUPLICATE_SCORING_STRATEGY=").as_deref() {
            None | Some("SUM_OF_BASE_QUALITIES") => ScoringStrategy::SumOfBaseQualities,
            Some("TOTAL_MAPPED_REFERENCE_LENGTH") => ScoringStrategy::TotalMappedReferenceLength,
            Some("RANDOM") => ScoringStrategy::Random,
            Some(other) => {
                return Err(format!("unknown DUPLICATE_SCORING_STRATEGY: {other}").into())
            }
        },
        remove_duplicates: flag("REMOVE_DUPLICATES=", false),
        remove_sequencing_duplicates: flag("REMOVE_SEQUENCING_DUPLICATES=", false),
        tagging_policy: match arg(&args, "TAGGING_POLICY=").as_deref() {
            None | Some("DontTag") => TaggingPolicy::DontTag,
            Some("OpticalOnly") => TaggingPolicy::OpticalOnly,
            Some("All") => TaggingPolicy::All,
            Some(other) => return Err(format!("unknown TAGGING_POLICY: {other}").into()),
        },
        clear_dt: flag("CLEAR_DT=", true),
        optical_duplicate_pixel_distance: arg(&args, "OPTICAL_DUPLICATE_PIXEL_DISTANCE=")
            .map(|v| v.parse::<i32>())
            .transpose()?
            .unwrap_or(100),
        parse_read_names: !read_name_regex.is_off(),
        read_name_regex,
        max_optical_duplicate_set_size: picard_analysis::args::process()
            .into_iter()
            .find_map(|a| {
                a.strip_prefix("MAX_OPTICAL_DUPLICATE_SET_SIZE=")
                    .and_then(|v| v.parse().ok())
            })
            .unwrap_or(300_000),
        barcode_tag: arg(&args, "BARCODE_TAG="),
        read_barcodes: read_one_barcode_tag.is_some() || read_two_barcode_tag.is_some(),
        assume_mate_cigar: false,
    };
    let duplex = flag("DUPLEX_UMI=", false);
    let number = |key: &str, default: i32| arg(&args, key).map_or(Ok(default), |v| v.parse());
    let flow = if flag("FLOW_MODE=", false) {
        Some(FlowArguments {
            end_quality: arg(&args, "FLOW_DUP_STRATEGY=").as_deref()
                == Some("FLOW_END_QUALITY_STRATEGY"),
            use_end_in_unpaired_reads: flag("FLOW_USE_END_IN_UNPAIRED_READS=", false),
            use_unpaired_clipped_end: flag("FLOW_USE_UNPAIRED_CLIPPED_END=", false),
            unpaired_end_uncertainty: number("FLOW_UNPAIRED_END_UNCERTAINTY=", 0)?,
            unpaired_start_uncertainty: number("FLOW_UNPAIRED_START_UNCERTAINTY=", 0)?,
            skip_first_n_flows: number("FLOW_SKIP_FIRST_N_FLOWS=", 0)?,
            q_is_known_end: flag("FLOW_Q_IS_KNOWN_END=", false),
            effective_quality_threshold: number("FLOW_EFFECTIVE_QUALITY_THRESHOLD=", 15)?,
        })
    } else {
        None
    };

    if let Some(stringency) = arg(&args, "VALIDATION_STRINGENCY=") {
        if !matches!(stringency.as_str(), "STRICT" | "LENIENT" | "SILENT") {
            return Err(format!("unknown VALIDATION_STRINGENCY: {stringency}").into());
        }
    }

    // `openInputs` sets the header's own sort order to ASSUME_SORT_ORDER, so by the time the check
    // below reads "the header", the header is already saying what it was told to say -- which is
    // why the refusal prints the assumed order twice.
    // `ASSUME_SORTED=true` is `ASSUME_SORT_ORDER=coordinate` by the time `openInputs` reads it.
    let assumed = arg(&args, "ASSUME_SORT_ORDER=").or_else(|| {
        arg(&args, "ASSUME_SORTED=")
            .is_some_and(|v| picard_analysis::args::is_true(&v))
            .then(|| "coordinate".to_string())
    });
    // Read twice, as Picard reads it: once for the marking, which keeps only what it needs of each
    // record, and once for the writing. One input is streamed, and its first read checks the whole
    // file, so a damaged one is refused here as reading it whole refused it. Several are merged in
    // memory by `openInputs`, once per pass.
    // shortcut: several inputs are still read whole and merged in memory; stream the merge once a
    // multi-input run on large files matters.
    let open =
        |streamed: Option<bool>| -> Result<(SamHeader, Records, bool), Box<dyn std::error::Error>> {
            if let [input] = inputs.as_slice() {
                let opened = match streamed {
                    // The marking looks at no other tag, unless it is told of a barcode's.
                    None if !options.uses_barcodes() && flow.is_none() => {
                        Input::open(input)?.keeping_tags(&[b"PG"])
                    }
                    None => Input::open(input)?,
                    Some(streamed) => Input::reopen(input, streamed)?,
                };
                let streams = opened.streams();
                let (mut header, records) = opened.into_parts();
                if let Some(order) = assumed.as_deref() {
                    header.set_sort_order(order);
                }
                return Ok((header, records, streams));
            }
            let read = |input: &String| picard_analysis::metrics_cli::read_input(input);
            let (header, records) = picard_analysis::merge_sam_files::open_inputs(
                inputs.iter().map(read).collect(),
                assumed.as_deref(),
            )
            .unwrap_or_else(|thrown| picard_analysis::metrics_cli::thrown(&thrown));
            // `buildSortedReadEndLists` reads every record before the order is checked.
            let records =
                records.unwrap_or_else(|thrown| picard_analysis::metrics_cli::thrown(&thrown));
            Ok((header, Records::Decoded(records.into_iter(), None), false))
        };
    let (header, records, streamed) = open(None)?;
    let header_order = header
        .attributes
        .get("SO")
        .unwrap_or("unsorted")
        .to_string();
    if !matches!(header_order.as_str(), "coordinate" | "queryname") {
        eprintln!(
            "Exception in thread \"main\" picard.PicardException: This program requires input that \
             are either coordinate or query sorted (according to the header, or at least \
             ASSUME_SORT_ORDER and the content.) Found ASSUME_SORT_ORDER={} and header \
             sortorder={header_order}",
            assumed.as_deref().unwrap_or("null")
        );
        std::process::exit(1);
    }
    if let Some(flow) = &flow {
        flow.check().unwrap_or_else(|e| thrown(&e));
    }

    // The read group's library, which is what a duplicate set is cut by, and the group's index in
    // the header, which is what `closeEnough` compares. One shared string per read group, so the
    // records of a library hold a pointer each rather than a copy.
    let unknown_library: Arc<str> = Arc::from("Unknown Library");
    let libraries: Vec<Arc<str>> = header
        .read_groups
        .iter()
        .map(|group| match group.attributes.get("LB") {
            Some(library) => Arc::from(library),
            None => unknown_library.clone(),
        })
        .collect();

    // `getChainedPgIds`'s program ids are gathered on the same walk: one new `@PG` for every
    // program id the first pass saw on a record (no `PG` at all counting as one).
    let mut seen: Vec<Option<String>> = Vec::new();
    // `buildSortedReadEndLists` keys every primary mapped read whose mate is mapped on
    // `rec.getReadGroup().getReadGroupId()`, which is null with no RG tag or one the header does
    // not declare. The pass stops at the first unplaced unmapped read when coordinate-sorted.
    // What either pass reads of a record, built again on the second rather than kept, over the
    // record before it. The bases, the qualities and the cigar are the first pass's to read.
    let summarize = |read: &AsRead, scored: bool, marked: &mut Record| {
        let record = &*read.record;
        let tag_value = |tag: &Option<String>| {
            tag.as_ref().and_then(|tag| {
                match record
                    .tags
                    .get(Tag::new(tag.as_bytes().try_into().unwrap_or(b"RX")))
                {
                    Some(TagValue::Str(value)) => Some(value.clone()),
                    _ => None,
                }
            })
        };
        marked.name.clear();
        marked.name.push_str(&record.read_name);
        let group = read.group_place(&header.read_groups);
        let library = group.map_or(&unknown_library, |group| &libraries[group]);
        if !Arc::ptr_eq(&marked.library, library) {
            marked.library = library.clone();
        }
        marked.read_group = group.map_or(-1, |group| group as i32);
        marked.flags = record.flags;
        marked.reference_index = record.reference_index;
        marked.alignment_start = record.alignment_start;
        marked.mate_reference_index = record.mate_reference_index;
        marked.mate_alignment_start = record.mate_alignment_start;
        marked.barcode = tag_value(&options.barcode_tag);
        if scored {
            marked.base_quality_score = base_quality_score(&record.base_qualities);
        } else if !options.clear_dt {
            marked.existing_dt = string_tag(record, b"DT");
        }
        if scored || options.uses_barcodes() {
            marked.span = Span::of(&record.cigar);
        }
        // `buildReadEnds` keys a mapped primary read on its top-strand normalized UMI and, with a
        // read barcode tag, on read one's barcode or read two's.
        if options.uses_barcodes() && !marked.unmapped() && !marked.secondary_or_supplementary() {
            let umi = top_strand_normalized_umi(
                &header,
                record,
                marked,
                marked.barcode.as_deref(),
                duplex,
            )
            .unwrap_or_else(|thrown| picard_analysis::metrics_cli::thrown(&thrown));
            marked.barcode = if options.read_barcodes {
                let (one, two) = if !marked.paired() || marked.first_of_pair() {
                    (tag_value(&read_one_barcode_tag), None)
                } else {
                    (None, tag_value(&read_two_barcode_tag))
                };
                Some(barcode_key(umi.as_deref(), one.as_deref(), two.as_deref()))
            } else {
                umi
            };
        }
    };
    // `buildSortedReadEndLists`' `maxInMemory`: the ratio of the heap, in read ends. The heap is
    // the one a JVM would get here; an end is the 64 bytes the pass keeps of it. Past `ENOUGH` of
    // them, more in RAM is no faster than the runs on disk, and what is decided is the same.
    const ENOUGH: usize = 1 << 18;
    let ratio = arg(&args, "SORTING_COLLECTION_SIZE_RATIO=")
        .map(|v| v.parse::<f64>())
        .transpose()?
        .unwrap_or(0.25);
    let max_memory = picard_analysis::command_line::container_max_memory().unwrap_or(i64::MAX);
    let max_in_ram = (((max_memory as f64 * ratio) / 64.0) as usize).min(ENOUGH);
    // shortcut: the first TMP_DIR only, as SortSam's collection takes it.
    let tmp_dir = arg(&args, "TMP_DIR=")
        .map(std::path::PathBuf::from)
        .unwrap_or_else(std::env::temp_dir);
    let tag_duplicate_set_members = flag("TAG_DUPLICATE_SET_MEMBERS=", false);
    let gathering = || {
        let mut ends = Gathering::new(&options).on(cores()).spilling(Spill {
            max_in_ram,
            tmp_dir: tmp_dir.clone(),
        });
        if let Some(flow) = &flow {
            ends = ends.flowing(flow);
        }
        match tag_duplicate_set_members {
            true => ends,
            false => ends.without_set_members(),
        }
    };
    let ends = gathering();
    // Under queryname the index of a read is that of another, and a molecular identifier can be one
    // that ends the run, at the first such read, as a read that `FLOW_MODE` refuses does.
    let gathered = if header_order == "queryname" || options.uses_barcodes() || flow.is_some() {
        Err(records)
    } else {
        gather(records, &ends, true, |read, marked| {
            summarize(read, true, marked)
        })
    };
    let mut decisions = match gathered {
        Ok(programs) => {
            seen = programs;
            ends.decide()?
        }
        Err(records) => {
            let mut ends = ReadEndsBuilder::new(gathering(), header_order == "queryname");
            let mut marked = Record::default();
            let mut records = records.lend();
            while let Some(read) = records.next_encoded() {
                let record = &*read.record;
                record.tags.with_str(Tag::new(b"PG"), |id| {
                    if !seen.iter().any(|seen| seen.as_deref() == id) {
                        seen.push(id.map(str::to_string));
                    }
                });
                // The first unplaced unmapped read ends the pass, after its `PG` id is collected: no
                // record after it adds an id or a read end.
                if record.flags & 0x4 != 0
                    && record.reference_index == -1
                    && header_order == "coordinate"
                {
                    break;
                }
                summarize(&read, true, &mut marked);
                if record.flags & (0x1 | 0x4 | 0x8 | 0x100 | 0x800) == 0x1
                    && marked.read_group == -1
                {
                    eprintln!(
                        "Exception in thread \"main\" java.lang.NullPointerException: Cannot invoke \
                         \"htsjdk.samtools.SAMReadGroupRecord.getReadGroupId()\" because the return value of \
                         \"htsjdk.samtools.SAMRecord.getReadGroup()\" is null"
                    );
                    std::process::exit(1);
                }
                match &flow {
                    Some(flow) if !marked.unmapped() && !marked.secondary_or_supplementary() => {
                        if marked.paired() && !marked.mate_unmapped() {
                            thrown(&format!(
                                "java.lang.IllegalArgumentException: FLOW_MODE does not support \
                                 paired reads. offending read: {}",
                                picard_analysis::view_sam::sam_string(&header, record)
                            ));
                        }
                        let read = flow.ends(&header, record);
                        ends.push_flow(&marked, read.unwrap_or_else(|e| thrown(&e)))?;
                    }
                    _ => ends.push(&marked)?,
                }
            }
            ends.decide()?
        }
    };

    // `createOutHeader`: assuming queryname says the file is queryname GROUPED, which is not a
    // sort order, so the output says so.
    let mut out_header = header.clone();
    if assumed.as_deref() == Some("queryname") {
        out_header.set_sort_order("unknown");
        out_header.set_group_order("query");
    }
    // `COMMENT.forEach(outputHeader::addComment)`.
    for comment in args
        .iter()
        .filter_map(|a| a.strip_prefix("COMMENT=").or_else(|| a.strip_prefix("CO=")))
    {
        out_header.comments.push(format!("@CO\t{comment}"));
    }
    let molecular_identifier_tag = arg(&args, "MOLECULAR_IDENTIFIER_TAG=")
        .filter(|tag| tag != "null" && options.barcode_tag.is_some());
    let add_pg_tag = flag("ADD_PG_TAG_TO_READS=", true);
    // `getChainedPgIds`: the ids seen above, in the `HashSet`'s order, each chained to the id it
    // replaces; none when `PROGRAM_RECORD_ID` is `null`.
    let group = picard_analysis::command_line::ProgramGroup::of("MarkDuplicates");
    let chained = picard_analysis::command_line::chained_pg_ids(
        &mut out_header,
        &picard_analysis::command_line::hash_set_order(seen),
        &group,
        "MarkDuplicates",
    );

    // htsjdk's own check in `SAMFileWriterImpl.addAlignment`, which is where a file assumed to be
    // coordinate-sorted and not is caught. The writer is presorted, so nothing re-sorts and the
    // record that goes backwards is the one that throws.
    let coordinate_out = out_header.attributes.get("SO") == Some("coordinate");

    // Picard's writer is opened before the second pass, and a failure in it leaves no file.
    let mut writer = Output::create(&output, &out_header, false)?;
    let optical_pairs = std::mem::take(&mut decisions.optical_pairs);
    let all_sets = std::mem::take(&mut decisions.all_sets);
    let optical_sets = std::mem::take(&mut decisions.optical_sets);
    let non_optical_sets = std::mem::take(&mut decisions.non_optical_sets);
    let libraries: Vec<String> = libraries
        .iter()
        .map(|library| library.to_string())
        .collect();
    let new = SecondPass {
        flags: Flags::new(decisions, header_order == "queryname"),
        tally: match flow {
            Some(_) => Tally::flow(&libraries),
            None => Tally::default(),
        },
        marked: Record::default(),
        edits: Vec::new(),
        previous: None,
    };
    let (_, records, _) = open(Some(streamed))?;
    // What the pass reads of a record, but for a barcode's tags: `DT` where it is left as it is.
    let records = match options.uses_barcodes() || flow.is_some() {
        true => records,
        false => records.keeping_tags(&[b"PG", b"DT"]),
    };
    // Under queryname the records before one count too, and one that cannot be given a molecular
    // identifier, or whose reasons to be clipped cannot be read, ends the run.
    let in_any_order =
        header_order != "queryname" && molecular_identifier_tag.is_none() && flow.is_none();
    let records = records.without_sequences();
    let poured = writer.pour(records, in_any_order, new, |pass, read, writer| {
        let SecondPass {
            flags,
            tally,
            marked,
            edits,
            previous,
        } = pass;
        summarize(read, false, marked);
        let record = &mut *read.record;
        flags.go_to(read.number);
        let (duplicate, optical, duplicate_set) = flags.next(
            &marked.name,
            marked.secondary_or_supplementary() || marked.unmapped(),
        );
        let (duplicate_type, kept) = tally.add(marked, &options, duplicate, optical);
        if flow.is_some() {
            let known = is_known_fragment(record).unwrap_or_else(|e| thrown(&e));
            tally.add_flow(marked, known, duplicate);
        }
        // `UmiUtil.setMolecularIdentifier`, reached for every record before the ones that are
        // removed are skipped, so a record that cannot be given one stops the run wherever it is.
        let molecular_identifier = match &molecular_identifier_tag {
            Some(_) => match molecular_identifier(&header, record, marked, duplex) {
                Ok(value) => Some(value),
                Err(thrown) => picard_analysis::metrics_cli::thrown(&thrown),
            },
            None => None,
        };
        if !kept {
            return Ok(());
        }
        if coordinate_out {
            // `SAMSortOrderChecker.isSorted` under `coordinate`, whose key is the contig NAME and
            // the start, and whose message prints that key for both records.
            let here = (record.reference_index, record.alignment_start);
            if let Some(before) = *previous {
                // `SAMRecordCoordinateComparator.fileOrderCompare`, in which an UNMAPPED record
                // (reference index -1) sorts LAST rather than first: comparing the pair as plain
                // tuples finds a violation one record early, and the message names the record it
                // found rather than the record htsjdk finds.
                let file_order = |left: (i32, i32), right: (i32, i32)| -> i32 {
                    if left.0 == -1 {
                        return if right.0 == -1 { 0 } else { 1 };
                    }
                    if right.0 == -1 {
                        return -1;
                    }
                    if left.0 != right.0 {
                        return left.0 - right.0;
                    }
                    left.1 - right.1
                };
                if file_order(before, here) > 0 {
                    let key = |reference_index: i32, start: i32| -> String {
                        let name = usize::try_from(reference_index)
                            .ok()
                            .and_then(|i| out_header.sequences.get(i))
                            .map(|s| s.name.as_str())
                            .unwrap_or("*");
                        format!("{name}:{start}")
                    };
                    // Both keys are the OFFENDING record, and that is htsjdk's, not a slip here:
                    // `isSorted` sets `prev = rec` before returning false, so the message's
                    // `getPreviousRecord()` returns the record that has just been rejected.
                    let thrown = format!(
                        "java.lang.IllegalArgumentException: Alignments added out of order in \
                         SAMFileWriterImpl.addAlignment for file://{output}. Sort order is \
                         coordinate. Offending records are at [{}] and [{}]",
                        key(here.0, here.1),
                        key(here.0, here.1)
                    );
                    return Err(Thrown(thrown).into());
                }
            }
            *previous = Some(here);
        }

        let flags = record.flags;
        record.flags &= !DUPLICATE_READ;
        if duplicate {
            record.flags |= DUPLICATE_READ;
        }
        edits.clear();
        edits.push((Tag::new(b"DT"), duplicate_type.map(TagValue::Str)));
        if tag_duplicate_set_members && flags & (0x4 | 0x100 | 0x800) == 0 {
            if let Some((representative, size)) = duplicate_set {
                let representative = TagValue::Int(representative as i64);
                edits.push((Tag::new(b"DI"), Some(representative)));
                edits.push((Tag::new(b"DS"), Some(TagValue::Int(size as i64))));
            }
        }
        if let (Some(tag), Some(value)) = (&molecular_identifier_tag, molecular_identifier) {
            if let Ok(key) = <[u8; 2]>::try_from(tag.as_bytes()) {
                edits.push((Tag::new(&key), Some(TagValue::Str(value))));
            }
        }
        // `rec.setAttribute(PG, chainedPgIds.get(rec.getStringAttribute(PG)))`.
        if let (true, Some(chained)) = (add_pg_tag, &chained) {
            let pg = Tag::new(b"PG");
            let id = |old: Option<&str>| {
                picard_analysis::command_line::chained_id(chained, old).map(str::to_string)
            };
            let id = match edits.last() {
                // `MOLECULAR_IDENTIFIER_TAG=PG`.
                Some((tag, Some(TagValue::Str(set)))) if *tag == pg => id(Some(set)),
                _ => record.tags.with_str(pg, id),
            };
            edits.push((pg, id.map(TagValue::Str)));
        }
        writer.put_edited(read, edits)
    });
    let mut parts = Thrown::uncaught(poured)?.into_iter().map(|pass| pass.tally);
    let mut tally = parts.next().expect("one part at least");
    parts.for_each(|part| tally.merge(part));
    writer.finish_create_index()?;

    // The metrics file is written because the tool requires the argument, and its content is not
    // what this array compares: the OUTPUT is.
    if let Some(path) = metrics_file {
        let text = picard_analysis::mark_duplicates::duplication_metrics_text(
            &picard_analysis::command_line::default_headers("MarkDuplicates"),
            &tally.finish(Some(&optical_pairs)),
            &libraries,
            &all_sets,
            &optical_sets,
            &non_optical_sets,
        );
        std::fs::write(path, text)?;
    }
    Ok(())
}
