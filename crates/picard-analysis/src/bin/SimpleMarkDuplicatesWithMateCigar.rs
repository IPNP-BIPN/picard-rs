//! `SimpleMarkDuplicatesWithMateCigar` as a runnable binary: the covering array's port side.
//!
//! A `MarkDuplicates` subclass driven by htsjdk's duplicate-set iterator, which is what refuses a
//! record with no mate cigar: the refusal is htsjdk's `SAMException` and carries htsjdk's wording,
//! whatever `SKIP_PAIRS_WITH_NO_MATE_CIGAR` says. It also scores each end alone, as
//! `MarkDuplicates` does and unlike `MarkDuplicatesWithMateCigar`, because it inherits
//! `MarkDuplicates`'s scoring call.

use std::sync::Arc;

use htsjdk_bam::header::SamHeader;
use htsjdk_bam::record::BamRecord;
use htsjdk_bam::tag::{Tag, TagValue};
use picard_analysis::args::arg;
use picard_analysis::bam_stream::{Input, Records};
use picard_analysis::duplicate_set::{mark_places, PlaceSpool};
use picard_analysis::mark_duplicates::{
    base_quality_score, Options, Record, ScoringStrategy, Span, TaggingPolicy, Tally,
};
use picard_analysis::mate_cigar_duplicates::{mate_cigar_or_refusal, Refusal};
use picard_analysis::stream_output::Output;

const DUPLICATE_READ: u16 = 0x400;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    picard_analysis::argument_check::check("SimpleMarkDuplicatesWithMateCigar");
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
        // This tool's own `doWork` reads none of the three: it never removes a read for being an
        // optical duplicate, never writes a `DT`, and leaves one the input carried where it was.
        remove_sequencing_duplicates: false,
        tagging_policy: match arg(&args, "TAGGING_POLICY=").as_deref() {
            None | Some("DontTag" | "OpticalOnly" | "All") => TaggingPolicy::DontTag,
            Some(other) => return Err(format!("unknown TAGGING_POLICY: {other}").into()),
        },
        clear_dt: false,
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
        read_barcodes: false,
        assume_mate_cigar: false,
    };

    if let Some(stringency) = arg(&args, "VALIDATION_STRINGENCY=") {
        if !matches!(stringency.as_str(), "STRICT" | "LENIENT" | "SILENT") {
            return Err(format!("unknown VALIDATION_STRINGENCY: {stringency}").into());
        }
    }

    // ASSUME_SORT_ORDER is written into the header by `openInputs`, so it decides this check as
    // surely as the file does: a coordinate-sorted file assumed to be anything else is refused,
    // and the message says nothing about the assumption.
    // `ASSUME_SORTED=true` stands for `ASSUME_SORT_ORDER=coordinate`.
    let assumed = arg(&args, "ASSUME_SORT_ORDER=").or_else(|| {
        arg(&args, "ASSUME_SORTED=")
            .is_some_and(|v| picard_analysis::args::is_true(&v))
            .then(|| "coordinate".to_string())
    });
    // Read twice, as MarkDuplicates reads it: once for the marking, which keeps only what it
    // needs of each record, and once for the writing. One input is streamed, and its first read
    // checks the whole file, so a damaged one is refused here as reading it whole refused it.
    // Several are merged in memory by `openInputs`, once per pass.
    let open =
        |streamed: Option<bool>| -> Result<(SamHeader, Records, bool), Box<dyn std::error::Error>> {
            if let [input] = inputs.as_slice() {
                let opened = match streamed {
                    None if options.barcode_tag.is_none() => {
                        Input::open(input)?.keeping_tags(&[b"MC", b"RG"])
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
            // Only an order this tool refuses before reading a record makes reading one throw.
            let records = records.unwrap_or_default();
            Ok((header, Records::Decoded(records.into_iter(), None), false))
        };
    let (header, records, streamed) = open(None)?;
    let header_order = header
        .attributes
        .get("SO")
        .unwrap_or("unsorted")
        .to_string();

    // The read group's library, which is what a duplicate set is cut by, and the group's index in
    // the header, which is what `closeEnough` compares. One shared string per read group, so the
    // records of a library hold a pointer each rather than a copy.
    let unknown_library: Arc<str> = Arc::from("Unknown Library");
    let group_ids: Vec<Arc<str>> = header
        .read_groups
        .iter()
        .map(|group| Arc::from(group.id.as_str()))
        .collect();
    let libraries: Vec<Arc<str>> = header
        .read_groups
        .iter()
        .map(|group| match group.attributes.get("LB") {
            Some(library) => Arc::from(library),
            None => unknown_library.clone(),
        })
        .collect();
    let library_of = |record: &BamRecord| -> (Arc<str>, i32) {
        let group = record.tags.find(Tag::new(b"RG"));
        let id = match group.as_deref() {
            Some(TagValue::Str(s)) => Some(s.as_str()),
            _ => None,
        };
        match id.and_then(|id| picard_analysis::metrics_cli::group_place(&header.read_groups, id)) {
            Some(position) => (libraries[position].clone(), position as i32),
            None => (unknown_library.clone(), -1),
        }
    };

    let to_record = |record: &BamRecord| -> Record {
        let (library, read_group) = library_of(record);
        Record {
            name: record.read_name.clone(),
            flags: record.flags,
            reference_index: record.reference_index,
            alignment_start: record.alignment_start,
            span: Span::of(&record.cigar),
            read_length: record.read_bases.len() as u32,
            base_quality_score: base_quality_score(&record.base_qualities),
            mate_reference_index: record.mate_reference_index,
            library,
            read_group,
            barcode: options.barcode_tag.as_ref().and_then(|tag| {
                match record
                    .tags
                    .get(Tag::new(tag.as_bytes().try_into().unwrap_or(b"RX")))
                {
                    Some(TagValue::Str(value)) => Some(value.clone()),
                    _ => None,
                }
            }),
            existing_dt: None,
            read_group_id: picard_analysis::mark_duplicates::read_group_id(record, &group_ids),
            mate_span: match record.tags.find(Tag::new(b"MC")).as_deref() {
                Some(TagValue::Str(text)) => htsjdk_bam::text_parse::parse_cigar(text)
                    .ok()
                    .as_ref()
                    .map(Span::of),
                _ => None,
            },
            mate_alignment_start: record.mate_alignment_start,
        }
    };

    let contigs: Vec<String> = header.sequences.iter().map(|s| s.name.clone()).collect();
    let refuse = |refusal: Refusal| -> ! {
        // The record it names is read again, by its index.
        let refusal = refusal.naming_line(|i| {
            let record = open(Some(streamed))
                .ok()
                .and_then(|(_, mut records, _)| records.nth(i))
                .expect("the record read the first time");
            picard_analysis::view_sam::sam_string(&header, &record)
        });
        // `makeWriter` opened the output before the first record was read, and the throw
        // leaves it as it is, empty.
        let _ = std::fs::File::create(&output);
        eprintln!(
            "Exception in thread \"main\" {}: {}",
            refusal.exception(),
            refusal.message()
        );
        std::process::exit(1);
    };
    if header_order != "coordinate" {
        refuse(Refusal::NotCoordinateSorted);
    }
    // The marking is [`simple_mark_with_mate_cigar`]'s, a place at a time.
    let all_libraries = libraries.iter().chain([&unknown_library]).cloned();
    let mut spool = PlaceSpool::new(all_libraries.collect(), &args)?;
    let mut refusal = None;
    let mut count = 0;
    let mut records = records.lend();
    while let Some(record) = records.next_record() {
        let marked = to_record(record);
        // Of the refusals, the second record's comes before the first's, and that before the rest.
        if let Err(refused) = mate_cigar_or_refusal(count, &marked, &contigs) {
            if refusal.is_none() || count == 1 {
                refusal = Some(refused);
            }
        }
        spool.add(count, &marked, &[])?;
        count += 1;
    }
    drop(records);
    if let Some(refusal) = refusal {
        refuse(refusal);
    }
    // A bit per record.
    let mut duplicates = vec![0u64; count.div_ceil(64)];
    let options = Options {
        assume_mate_cigar: true,
        ..options.clone()
    };
    let marking = mark_places(spool, &options, |index| {
        duplicates[index / 64] |= 1 << (index % 64);
    })?;

    let mut out_header = header.clone();
    // `COMMENT.forEach(outputHeader::addComment)`.
    for comment in args
        .iter()
        .filter_map(|a| a.strip_prefix("COMMENT=").or_else(|| a.strip_prefix("CO=")))
    {
        out_header.comments.push(format!("@CO\t{comment}"));
    }

    let program_group =
        picard_analysis::command_line::ProgramGroup::of("SimpleMarkDuplicatesWithMateCigar");
    // Opened before the first record, as `makeWriter` is, so a throw leaves it empty.
    let mut out = Output::create(&output, &out_header, true)?;
    let mut tally = Tally::simple();
    // `record.setAttribute(PG, chainedPgIds.get(...))` whenever PROGRAM_RECORD_ID is set, and
    // `ADD_PG_TAG_TO_READS` is not read. Nothing here fills `pgIdsSeen` (that is
    // `MarkDuplicates.buildSortedReadEndLists`, which this one-pass tool never calls), so the chain
    // is empty, no `@PG` is added, and the lookup is `null` for every record: its `PG` is removed.
    let no_program = (program_group.record_id.is_some()).then_some((Tag::new(b"PG"), None));
    let records = open(Some(streamed))?.1.keeping_tags(&[b"RG"]);
    let mut records = records.lend_encoded(out.takes_encoded());
    let mut index = 0;
    while let Some(mut read) = records.next_encoded() {
        let written = &mut *read.record;
        let duplicate = duplicates[index / 64] >> (index % 64) & 1 != 0;
        index += 1;
        let counted = Record {
            flags: written.flags,
            library: library_of(written).0,
            ..Record::default()
        };
        // A `DT` the input carried stays as it is.
        let (_, kept) = tally.add(&counted, &options, duplicate, false);
        if !kept {
            continue;
        }
        written.flags &= !DUPLICATE_READ;
        if duplicate {
            written.flags |= DUPLICATE_READ;
        }
        out.write_edited(&mut read, no_program.as_slice())?;
    }
    out.finish_create_index()?;

    // `finalizeAndWriteMetrics`, shared with `MarkDuplicates`.
    if let Some(path) = metrics_file {
        let text = picard_analysis::mark_duplicates::duplication_metrics_text(
            &picard_analysis::command_line::default_headers("SimpleMarkDuplicatesWithMateCigar"),
            &tally.finish(Some(&marking.optical_pairs)),
            &header
                .read_groups
                .iter()
                .map(|group| {
                    group
                        .attributes
                        .get("LB")
                        .unwrap_or("Unknown Library")
                        .to_string()
                })
                .collect::<Vec<_>>(),
            &marking.all_sets,
            &marking.optical_sets,
            &marking.non_optical_sets,
        );
        std::fs::write(path, text)?;
    }
    Ok(())
}
