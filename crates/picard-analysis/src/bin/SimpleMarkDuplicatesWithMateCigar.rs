//! `SimpleMarkDuplicatesWithMateCigar` as a runnable binary: the covering array's port side.
//!
//! A `MarkDuplicates` subclass driven by htsjdk's duplicate-set iterator, which is what refuses a
//! record with no mate cigar: the refusal is htsjdk's `SAMException` and carries htsjdk's wording,
//! whatever `SKIP_PAIRS_WITH_NO_MATE_CIGAR` says. It also scores each end alone, as
//! `MarkDuplicates` does and unlike `MarkDuplicatesWithMateCigar`, because it inherits
//! `MarkDuplicates`'s scoring call.

use std::collections::HashMap;
use std::sync::atomic::{AtomicU64, Ordering};

use htsjdk_bam::header::SamHeader;
use htsjdk_bam::tag::Tag;
use picard_analysis::args::arg;
use picard_analysis::bam_edit::TagEdit;
use picard_analysis::bam_pieces::{Lending, Reading};
use picard_analysis::bam_stream::{AsRead, Input, Kept, Records};
use picard_analysis::duplicate_set::{
    mark_place, mark_places, set_coordinate, Groups, PlaceSpool, SetMarking,
};
use picard_analysis::mark_duplicates::{Options, Record, ScoringStrategy, TaggingPolicy, Tally};
use picard_analysis::mate_cigar_duplicates::{mate_cigar_or_refusal, Refusal};
use picard_analysis::rewrite::Pen;
use picard_analysis::sort_sam::runs::{Sorted, SortingCollection};
use picard_analysis::sort_sam::{sorting_args, SortOrder, Sorting};
use picard_analysis::stream_output::Output;
use picard_analysis::umi_aware::{Answer, Writing};
use picard_analysis::window::{self, At, Judge, Open, Placed};

const DUPLICATE_READ: u16 = 0x400;

/// Reads `read` over `marked`, for the marking.
fn read_marked(groups: &Groups, barcode_tag: Option<Tag>, read: &AsRead, marked: &mut Record) {
    groups.read(read, marked);
    marked.barcode = barcode_tag.and_then(|tag| {
        let barcode = |value: Option<&str>| value.map(str::to_string);
        read.record.tags.with_str(tag, barcode)
    });
}

/// The marking, the writing and the counting of a plain file as it is read once: every duplicate set
/// is at one place, and those of a place come out whole once no later record can be there.
struct OnePass<'a> {
    groups: &'a Groups<'a>,
    barcode_tag: Option<Tag>,
    contigs: &'a [String],
    options: &'a Options,
    /// What is changed of every record.
    edits: &'a [TagEdit],
    writing: &'a Writing,
    sorting: &'a SortingCollection,
    reach: i32,
}

struct OnePart<'a> {
    groups: Groups<'a>,
    placed: Placed<Record>,
    marking: SetMarking,
    tally: Tally,
    writing: Writing,
    read: Kept,
    /// The unplaced reads, which are all at one position.
    unplaced: SortingCollection,
}

impl<'a> Judge for OnePass<'a> {
    type Part = OnePart<'a>;
    type Open = Open<Record>;
    /// Whether it is a duplicate.
    type Verdict = bool;

    fn begin(&self) -> OnePart<'a> {
        OnePart {
            groups: self.groups.clone(),
            placed: Placed::new(self.reach),
            marking: SetMarking::default(),
            tally: Tally::simple(),
            writing: self.writing.clone(),
            read: Kept::default(),
            unplaced: self.sorting.share(),
        }
    }

    fn read(&self, part: &mut OnePart<'a>, number: u64, records: &mut Reading) -> Option<()> {
        part.placed.begin(number);
        while let Some(read) = records.next_encoded() {
            let start = (read.record.reference_index, read.record.alignment_start);
            // The unplaced ones are written as if none had a position.
            (start.0 >= 0 || start.1 == 0).then_some(())?;
            let marked = part.placed.next(start)?;
            read_marked(&part.groups, self.barcode_tag, &read, marked);
            mate_cigar_or_refusal(read.number as usize, marked, self.contigs).ok()?;
            let coordinate = set_coordinate(marked)?;
            part.placed.place(coordinate)?;
        }
        part.placed.sort();
        Some(())
    }

    fn turn(&self, part: &mut OnePart<'a>, open: &mut Open<Record>, last: bool) -> Option<()> {
        part.placed.turn(open, last)
    }

    fn judge(&self, part: &mut OnePart<'a>, verdicts: &mut Vec<(At, bool)>) -> Option<()> {
        let OnePart {
            placed,
            marking,
            tally,
            ..
        } = part;
        placed.each(|ats, records| {
            // The first record of a set is never marked, and a set of one is not tracked.
            let alone = records.len() == 1;
            if !alone {
                mark_place(records, self.options, &HashMap::new(), marking);
            }
            for (i, (at, record)) in ats.iter().zip(records).enumerate() {
                let duplicate = !alone && marking.duplicate[i];
                tally.add(record, self.options, duplicate, false);
                verdicts.push((*at, duplicate));
            }
            Some(())
        })
    }

    fn put(
        &self,
        part: &mut OnePart<'a>,
        records: &mut Reading,
        duplicates: Vec<bool>,
        out: &mut Pen,
    ) -> Option<()> {
        for duplicate in duplicates {
            let mut read = records.next_encoded()?;
            if read.record.reference_index >= 0 {
                // shortcut: records the writer's comparator calls equal keep the file's order, not
                // their sets', order them by set if two such records are ever seen to differ.
                let answer = Answer {
                    duplicate,
                    molecular_identifier: None,
                    umi_removed: false,
                    written: Default::default(),
                };
                read.keep(&mut part.read);
                part.writing.put(&mut part.read, answer, out).ok()?;
            } else if put_marked(&mut read, duplicate, self.options) {
                let sorting = part.unplaced.numbered(read.number);
                let added = sorting.add_edited(read.bytes()?, read.record, self.edits);
                added.ok()?.then_some(())?;
            }
        }
        // All the records at a position are in one piece.
        part.writing.flush(out).ok()
    }
}

/// Marks the record, and says whether it is written.
fn put_marked(read: &mut AsRead, duplicate: bool, options: &Options) -> bool {
    read.record.flags &= !DUPLICATE_READ;
    if duplicate {
        read.record.flags |= DUPLICATE_READ;
    }
    !(duplicate && options.remove_duplicates)
}

/// What a thread makes of its records before any is marked.
struct FirstPass<'a> {
    groups: Groups<'a>,
    marked: Record,
    spool: PlaceSpool,
    count: usize,
    /// The refusal that comes first, and its turn.
    refusal: Option<(u64, Refusal)>,
}

impl FirstPass<'_> {
    fn refuse(&mut self, number: u64, refusal: Refusal) {
        // The second record's comes before the first's, and that before the rest.
        let turn = match number {
            0 | 1 => 1 - number,
            other => other,
        };
        if self.refusal.as_ref().is_none_or(|(first, _)| turn < *first) {
            self.refusal = Some((turn, refusal));
        }
    }
}

/// The writing pass, with the record it counts read over the one before.
#[derive(Clone)]
struct SecondPass<'a>(Tally, Groups<'a>, Record);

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
    // A plain file is read once. Another is read twice more, as MarkDuplicates reads it: once for the
    // marking, which keeps only what it needs of each record, and once for the writing. One input is
    // streamed, and its first read checks the whole file, so a damaged one is refused then as reading
    // it whole refused it. Several are merged in memory by `openInputs`, once per pass.
    let open =
        |streamed: Option<bool>| -> Result<(SamHeader, Records, bool), Box<dyn std::error::Error>> {
            if let [input] = inputs.as_slice() {
                let opened = match streamed {
                    None if options.barcode_tag.is_none() => {
                        Input::open_to_fold(input)?.keeping_tags(&[b"MC"])
                    }
                    None => Input::open_to_fold(input)?,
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
    // `record.setAttribute(PG, chainedPgIds.get(...))` whenever PROGRAM_RECORD_ID is set, and
    // `ADD_PG_TAG_TO_READS` is not read. Nothing here fills `pgIdsSeen` (that is
    // `MarkDuplicates.buildSortedReadEndLists`, which this one-pass tool never calls), so the chain
    // is empty, no `@PG` is added, and the lookup is `null` for every record: its `PG` is removed.
    let no_program = (program_group.record_id.is_some()).then_some((Tag::new(b"PG"), None));
    // The marking is [`simple_mark_with_mate_cigar`]'s, a place at a time.
    let options = Options {
        assume_mate_cigar: true,
        ..options.clone()
    };
    let groups = Groups::of(&header);
    let barcode_tag = options.barcode_tag.as_ref();
    let barcode_tag = barcode_tag.map(|tag| Tag::new(tag.as_bytes().try_into().unwrap_or(b"RX")));
    // The writer is not presorted: it breaks a tie in position on the flags the marking just set.
    let writing = Writing {
        sorted: true,
        remove_duplicates: options.remove_duplicates,
        umi_tag: Tag::new(b"RX"),
        molecular_identifier_tag: None,
        no_program: no_program.is_some(),
        tied: Vec::new(),
        spare: Vec::new(),
    };
    let (most, dir) = sorting_args(&args)?;
    let sorting = SortingCollection::new(SortOrder::Coordinate, most, dir);
    let written = window::write_sorted(records.by_place(), &mut out, |reach| OnePass {
        groups: &groups,
        barcode_tag,
        contigs: &contigs,
        options: &options,
        edits: no_program.as_slice(),
        writing: &writing,
        sorting: &sorting,
        reach,
    })?;
    let records = match written {
        Ok(parts) => {
            let (mut marking, mut tally) = (SetMarking::default(), Tally::simple());
            let mut unplaced = Vec::new();
            for part in parts {
                marking.track(part.marking);
                tally.merge(part.tally);
                unplaced.push(part.unplaced);
            }
            out.write_sorted(Sorted::of(SortOrder::Coordinate, unplaced)?)?;
            out.finish_create_index()?;
            return Ok(write_metrics(metrics_file, &header, tally, &marking)?);
        }
        Err(records) => records,
    };

    let spool = PlaceSpool::new(groups.libraries(), header.sequences.len(), &args)?;
    let new = || FirstPass {
        groups: groups.clone(),
        marked: Record::default(),
        spool: spool.share(),
        count: 0,
        refusal: None,
    };
    let take = |pass: &mut FirstPass, read: &AsRead| -> std::io::Result<()> {
        read_marked(&pass.groups, barcode_tag, read, &mut pass.marked);
        pass.count += 1;
        if let Err(refused) = mate_cigar_or_refusal(read.number as usize, &pass.marked, &contigs) {
            pass.refuse(read.number, refused);
        }
        pass.spool.add(read.number, &pass.marked, &[])
    };
    let passes = records.fold(false, new, |pass, read| take(pass, read).is_ok());
    let passes = match passes {
        Ok(passes) => passes,
        Err(records) => {
            let (mut pass, mut records) = (new(), records.lend());
            while let Some(read) = records.next_encoded() {
                take(&mut pass, &read)?;
            }
            vec![pass]
        }
    };
    let count: usize = passes.iter().map(|pass| pass.count).sum();
    let (mut shares, mut refusal) = (Vec::new(), None);
    for pass in passes {
        shares.push(pass.spool);
        refusal = [refusal, pass.refusal]
            .into_iter()
            .flatten()
            .min_by_key(|(turn, _)| *turn);
    }
    if let Some((_, refusal)) = refusal {
        refuse(refusal);
    }
    // A bit per record.
    let duplicates: Vec<AtomicU64> = (0..count.div_ceil(64)).map(|_| AtomicU64::new(0)).collect();
    let places = spool.together(shares)?;
    let marking = mark_places(&places, &options, |index| {
        duplicates[index as usize / 64].fetch_or(1 << (index % 64), Ordering::Relaxed);
    })?;
    drop(places);

    let records = open(Some(streamed))?.1.keeping_tags(&[]);
    let new = SecondPass(Tally::simple(), groups, Record::default());
    let sorting = Sorting::new(
        SortOrder::Coordinate,
        &output,
        &out_header,
        sorting_args(&args)?,
    );
    let (sorted, poured) = sorting.pour(records.without_sequences(), new, |pass, read, out| {
        let SecondPass(tally, groups, counted) = pass;
        counted.library.clone_from(groups.library_of(read).1);
        counted.flags = read.record.flags;
        let at = read.number as usize;
        let duplicate = duplicates[at / 64].load(Ordering::Relaxed) >> (at % 64) & 1 != 0;
        // A `DT` the input carried stays as it is.
        tally.add(counted, &options, duplicate, false);
        match put_marked(read, duplicate, &options) {
            true => out.put_edited(read, no_program.as_slice()),
            false => Ok(()),
        }
    })?;
    let mut tallies = poured.into_iter().map(|SecondPass(tally, ..)| tally);
    let mut tally = tallies.next().expect("one part at least");
    tallies.for_each(|part| tally.merge(part));
    sorted.write_to(&mut out)?;
    out.finish_create_index()?;
    Ok(write_metrics(metrics_file, &header, tally, &marking)?)
}

/// `finalizeAndWriteMetrics`, shared with `MarkDuplicates`.
fn write_metrics(
    path: Option<String>,
    header: &SamHeader,
    tally: Tally,
    marking: &SetMarking,
) -> std::io::Result<()> {
    let Some(path) = path else {
        return Ok(());
    };
    let libraries: Vec<String> = (header.read_groups.iter())
        .map(|group| group.attributes.get("LB").unwrap_or("Unknown Library"))
        .map(str::to_string)
        .collect();
    let text = picard_analysis::mark_duplicates::duplication_metrics_text(
        &picard_analysis::command_line::default_headers("SimpleMarkDuplicatesWithMateCigar"),
        &tally.finish(Some(&marking.optical_pairs)),
        &libraries,
        &marking.all_sets,
        &marking.optical_sets,
        &marking.non_optical_sets,
    );
    std::fs::write(path, text)
}
