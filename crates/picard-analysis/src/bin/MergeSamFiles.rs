//! `MergeSamFiles` as a runnable binary: the covering array's port side.
//!
//! Ports `picard.sam.MergeSamFiles.doWork` at tag 3.4.0. The merge itself, header records
//! included, is `picard_analysis::merge_sam_files`; what this adds is the three decisions `doWork`
//! makes around it, each of which the array varies.
//!
//! **Whether anything is sorted.** `doWork` computes `matchedSortOrders` over the inputs, and then:
//!
//! ```java
//! if (matchedSortOrders || SORT_ORDER == unsorted || ASSUME_SORTED || INTERVALS != null) {
//!     headerMergerSortOrder = SORT_ORDER; presorted = true;
//! } else {
//!     headerMergerSortOrder = unsorted;  presorted = false;
//! }
//! ```
//!
//! A presorted writer keeps the merge order. So `ASSUME_SORTED=true` does not mean "the inputs are
//! sorted", it means *nothing sorts them*: a coordinate-sorted input written under
//! `SORT_ORDER=queryname` comes out in coordinate order with a queryname header, and a port that
//! sorted anyway would be wrong on exactly those rows.
//!
//! **What the header says.** The merged header is built by `SamFileHeaderMerger`, which sets the
//! group order to `none`, and `doWork` then overwrites `SO` with `SORT_ORDER` after the merge. The
//! `SO` is therefore what was asked for, whatever the records are actually in.
//!
//! **Whether the run happens at all.** `customCommandLineValidation` refuses
//! `CREATE_INDEX` with any `SORT_ORDER` but `coordinate`, before `doWork` runs, and Barclay prints
//! that as an argument error rather than as an exception.
//!
//! **`INTERVALS`, which is not optional in practice.** The covering array holds it at the corpus's
//! interval list, so every row takes the interval path, and that path has two rules of its own.
//! `doWork` refuses an input it cannot query (`Merging with interval but file is not indexed`),
//! which is every fixture but the indexed BAM, and `SamRecordIntervalIteratorFactory` then reads
//! through `queryOverlapping`, so the output is the mapped records overlapping a uniqued interval,
//! in coordinate order, with the unmapped ones gone. `presorted` is true whenever `INTERVALS` is
//! set, so nothing re-sorts them.
//!
//! `USE_THREADING` only turns on the writer's async I/O, which changes nothing about the bytes;
//! the port accepts it so a row naming it measures the tool.

use htsjdk_bam::header::SamHeader;
use htsjdk_bam::record::BamRecord;
use htsjdk_bam::text_parse::ValidationStringency;
use picard_analysis::args::{arg, every, flag};
use picard_analysis::bam_edit::TagEdit;
use picard_analysis::bam_stream::{Input, Lent};
use picard_analysis::merge_sam_files::{
    merge_headers, merge_parsed, MergeInput, PriorityMerge, Remap,
};
use picard_analysis::sort_sam::{mate_cigar_check, reference_span};
use picard_analysis::sort_sam::{
    mate_cigar_refusal_in_order, MateCigarCheck, RequestedOrder, SortOrder,
};
use picard_analysis::stream_output::Output;

/// Opens one input, BAM or SAM, read as `read_one` read it whole: whether it streams, so that it
/// can be read again, and its header.
fn open_one(
    path: &str,
    stringency: ValidationStringency,
) -> Result<(bool, SamHeader, picard_analysis::bam_stream::Records), String> {
    let input =
        picard_analysis::bam_stream::Input::open_with(path, stringency).map_err(|e| e.message())?;
    let streams = input.streams();
    let (header, records) = input.into_parts();
    Ok((streams, header, records))
}

/// An input being merged as it is read: its records, those outside `INTERVALS` passed over, in the
/// merged header's terms.
struct Merging<'a> {
    header: &'a SamHeader,
    records: Lent,
    intervals: Option<&'a [Interval]>,
    remap: &'a Remap,
    /// What the merge changes of the tags of the record it is at.
    edits: Vec<TagEdit>,
}

impl MergeInput for Merging<'_> {
    fn advance(&mut self) -> bool {
        while self.records.advance() {
            let within = self
                .intervals
                .is_none_or(|intervals| overlaps(self.header, self.records.head(), intervals));
            if within {
                let record = self.records.current().record;
                self.remap.apply_lent(record, &mut self.edits);
                return true;
            }
        }
        false
    }

    fn head(&self) -> &BamRecord {
        self.records.head()
    }
}

/// `queryOverlapping`: whether a record is one of the mapped records that overlap a uniqued
/// interval. An unmapped record has no interval to overlap and is dropped.
fn overlaps(header: &SamHeader, record: &BamRecord, intervals: &[Interval]) -> bool {
    // "Unmapped reads are discarded" means *unplaced* ones. A read flagged unmapped but given its
    // mate's position is still at a coordinate, so the index returns it, and with no cigar it
    // spans the single base it starts on. Five of this corpus's records are exactly that, and
    // dropping them was a five-record difference.
    if record.reference_index < 0 || record.alignment_start < 1 {
        return false;
    }
    let Some(contig) = header.sequences.get(record.reference_index as usize) else {
        return false;
    };
    let start = record.alignment_start;
    let end = start + reference_span(&record.cigar).max(1) - 1;
    intervals.iter().any(|interval| {
        interval.contig == contig.name && start <= interval.end && end >= interval.start
    })
}

/// One interval of a Picard interval list: 1-based, inclusive.
struct Interval {
    contig: String,
    start: i32,
    end: i32,
}

/// `IntervalList.fromFile(INTERVALS).uniqued()`: the intervals, coordinate-ordered per contig with
/// overlapping and abutting ones merged. Header lines are skipped; a data line is
/// `contig<TAB>start<TAB>end<TAB>strand<TAB>name`.
fn read_intervals(path: &str) -> Result<Vec<Interval>, String> {
    let text = std::fs::read_to_string(path).map_err(|e| e.to_string())?;
    let mut intervals: Vec<Interval> = Vec::new();
    for line in text.lines() {
        if line.starts_with('@') || line.is_empty() {
            continue;
        }
        let fields: Vec<&str> = line.split('\t').collect();
        if fields.len() < 3 {
            continue;
        }
        intervals.push(Interval {
            contig: fields[0].to_string(),
            start: fields[1]
                .parse()
                .map_err(|_| format!("interval start: {line}"))?,
            end: fields[2]
                .parse()
                .map_err(|_| format!("interval end: {line}"))?,
        });
    }
    intervals.sort_by(|a, b| {
        (a.contig.as_str(), a.start, a.end).cmp(&(b.contig.as_str(), b.start, b.end))
    });
    let mut uniqued: Vec<Interval> = Vec::new();
    for interval in intervals {
        match uniqued.last_mut() {
            Some(last) if last.contig == interval.contig && interval.start <= last.end + 1 => {
                last.end = last.end.max(interval.end);
            }
            _ => uniqued.push(interval),
        }
    }
    Ok(uniqued)
}

/// Whether htsjdk would say this input `hasIndex()`: a BAM with a `.bai` beside it.
fn has_index(path: &str) -> bool {
    let stem = path.strip_suffix(".bam");
    match stem {
        Some(stem) => {
            std::path::Path::new(&format!("{stem}.bai")).exists()
                || std::path::Path::new(&format!("{path}.bai")).exists()
        }
        None => false,
    }
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    picard_analysis::argument_check::check("MergeSamFiles");
    picard_analysis::output::install();
    let args: Vec<String> = picard_analysis::args::process().into_iter().collect();
    let mut inputs = every(&args, "INPUT=");
    inputs.extend(every(&args, "I="));
    if inputs.is_empty() {
        return Err("INPUT= is required".into());
    }
    let output = arg(&args, "OUTPUT=").ok_or("OUTPUT= is required")?;
    let sort_order = arg(&args, "SORT_ORDER=").unwrap_or_else(|| "coordinate".to_string());
    let assume_sorted = flag(&args, "ASSUME_SORTED=", false);
    let merge_dictionaries = flag(&args, "MERGE_SEQUENCE_DICTIONARIES=", false);
    // Accepted and ignored: it selects the writer's async I/O path, not its bytes.
    let _use_threading = flag(&args, "USE_THREADING=", false);
    let create_index = flag(&args, "CREATE_INDEX=", false);
    let stringency = match arg(&args, "VALIDATION_STRINGENCY=").as_deref() {
        None | Some("STRICT") => ValidationStringency::Strict,
        Some("LENIENT") => ValidationStringency::Lenient,
        Some("SILENT") => ValidationStringency::Silent,
        Some(other) => return Err(format!("unknown VALIDATION_STRINGENCY: {other}").into()),
    };

    // `customCommandLineValidation`, which runs before `doWork` and is reported by Barclay as an
    // argument error rather than as an uncaught exception.
    if create_index && sort_order != "coordinate" {
        eprintln!("Can't CREATE_INDEX unless SORT_ORDER is coordinate");
        std::process::exit(1);
    }

    let intervals = match arg(&args, "INTERVALS=") {
        Some(path) => Some(read_intervals(&path)?),
        None => None,
    };

    // `doWork` opens each input and, with INTERVALS set, refuses the ones it cannot query. The
    // check is per input and in input order, so the message names the first such file.
    if intervals.is_some() {
        for path in &inputs {
            if !has_index(path) {
                eprintln!(
                    "Exception in thread \"main\" picard.PicardException: \
                     Merging with interval but file is not indexed: {path}"
                );
                std::process::exit(1);
            }
        }
    }

    // Every input is read through before its records are merged; only its header is kept until
    // its turn comes, so that no more than one input is open at a time.
    let mut opened: Vec<(bool, SamHeader)> = Vec::with_capacity(inputs.len());
    for path in &inputs {
        let (streams, header, _) = open_one(path, stringency)?;
        opened.push((streams, header));
    }
    // An input again, its records in file order, those outside INTERVALS dropped.
    let records_of = |index: usize| -> Result<Box<dyn Iterator<Item = BamRecord> + '_>, String> {
        let (streams, header) = &opened[index];
        let again = picard_analysis::bam_stream::Input::reopen(&inputs[index], *streams);
        let records = again.map_err(|e| e.message())?.into_parts().1;
        Ok(match &intervals {
            Some(intervals) => {
                Box::new(records.filter(move |record| overlaps(header, record, intervals)))
            }
            None => Box::new(records),
        })
    };

    // `matchedSortOrders`: every input already claims the order that was asked for.
    let matched = opened
        .iter()
        .all(|(_, header)| header.attributes.get("SO").unwrap_or("unsorted") == sort_order);
    let presorted = matched || sort_order == "unsorted" || assume_sorted || intervals.is_some();

    // A presorted writer keeps the merge order; only the other branch sorts, and then it sorts by
    // the order the writer was given.
    // The duplicate order refuses before anything is written, and it refuses whether or not the
    // writer was presorted: `SamFileHeaderMerger` is given SORT_ORDER on the presorted branch, so
    // it is `MergingSamRecordIterator`'s own comparator that asks for the mate cigar, and the
    // writer's `SortingCollection` that asks for it on the other branch. Either way the message is
    // the same and no output exists.
    let comments: Vec<String> = args
        .iter()
        .filter_map(|a| a.strip_prefix("COMMENT=").or_else(|| a.strip_prefix("CO=")))
        .map(|comment| format!("@CO\t{comment}"))
        .collect();
    // A presorted writer keeps the merge order: `MergingSamRecordIterator` interleaves the inputs
    // by the order's comparator, and for `unsorted` by object identity, which no run reproduces,
    // so those are written each input in turn.
    if presorted && sort_order != "duplicate" {
        let headers: Vec<SamHeader> = opened.iter().map(|(_, h)| h.clone()).collect();
        let (mut header, remaps) = merge_headers(&headers, &sort_order, merge_dictionaries)
            .map_err(|e| format!("{e:?}"))?;
        // `header.addComment(comment)` for every COMMENT, after the inputs' own comments.
        header.comments.extend(comments);
        let mut out = Output::create(&output, &header, false)?;
        let compare: Option<fn(&BamRecord, &BamRecord) -> std::cmp::Ordering> =
            match sort_order.as_str() {
                "coordinate" => Some(htsjdk_bam::coordinate::compare),
                "queryname" => Some(htsjdk_bam::query_name::compare),
                _ => None,
            };
        // An input again. The queryname order reads `HI`.
        let to_bam = out.takes_encoded();
        let merging = |(index, remap): (usize, _)| -> Result<Merging, String> {
            let (streams, header) = &opened[index];
            let again = Input::reopen(&inputs[index], *streams).map_err(|e| e.message())?;
            let records = again.keeping_tags(&[b"RG", b"PG", b"HI"]).into_parts().1;
            Ok(Merging {
                header,
                records: records.without_sequences().lend_encoded(to_bam),
                intervals: intervals.as_deref(),
                remap,
                edits: Vec::new(),
            })
        };
        let merging = remaps.iter().enumerate().map(merging);
        match compare {
            Some(compare) => {
                // shortcut: records are compared after their reference indices are remapped to the
                // merged dictionary, where htsjdk's merged-dictionary comparator also places an
                // unmapped read by its mate's contig; compare through the mapping if that matters.
                let streams = merging.collect::<Result<Vec<_>, _>>()?;
                let mut merge = PriorityMerge::new(streams, compare);
                while let Some(input) = merge.next_input() {
                    out.write_edited(&mut input.records.current(), &input.edits)?;
                }
            }
            None => {
                for input in merging {
                    let mut input = input?;
                    while input.advance() {
                        out.write_edited(&mut input.records.current(), &input.edits)?;
                    }
                }
            }
        }
        let coordinate = header.attributes.get("SO") == Some("coordinate");
        out.finish(create_index, create_index && coordinate)?;
        return Ok(());
    }
    let parsed: Vec<(SamHeader, Vec<BamRecord>)> = (0..inputs.len())
        .map(|index| Ok((opened[index].1.clone(), records_of(index)?.collect())))
        .collect::<Result<_, String>>()?;

    if sort_order == "duplicate" {
        let checks: Vec<MateCigarCheck> = parsed
            .iter()
            .flat_map(|(header, records)| {
                records
                    .iter()
                    .map(move |record| mate_cigar_check(record, header))
            })
            .collect();
        // File order, not the SortingCollection's: the merging iterator asks each stream's
        // records in turn, so the first record that needs a mate cigar is the one named. One
        // stream is never compared by the merge: a presorted writer's order check compares each
        // record with the one before (the first named), the SortingCollection of the other
        // branch the second with the first, as SortSam's does.
        let streams = parsed
            .iter()
            .filter(|(_, records)| !records.is_empty())
            .count();
        let order: Vec<usize> = if streams == 1 && !presorted {
            picard_analysis::sort_sam::touch_order(checks.len())
        } else {
            (0..checks.len()).collect()
        };
        if let Some(message) = mate_cigar_refusal_in_order(&checks, &order) {
            eprintln!("Exception in thread \"main\" htsjdk.samtools.SAMException: {message}");
            std::process::exit(1);
        }
        eprintln!("sorting by duplicate order is a separate surface");
        std::process::exit(1);
    }

    let sort_with = if presorted {
        None
    } else {
        match RequestedOrder::parse(&sort_order) {
            Some(RequestedOrder::Coordinate) => Some(SortOrder::Coordinate),
            Some(RequestedOrder::Queryname) => Some(SortOrder::Queryname),
            // The duplicate order never reaches here: it is refused above, before the writer.
            Some(RequestedOrder::Duplicate) => unreachable!("duplicate is refused before the sort"),
            None => {
                // `unknown`: `getComparatorInstance()` is null and `SortingCollection` falls back
                // to natural ordering, which casts a record to `Comparable`.
                eprintln!(
                    "Exception in thread \"main\" java.lang.ClassCastException: class \
                     htsjdk.samtools.BAMRecord cannot be cast to class java.lang.Comparable \
                     (htsjdk.samtools.BAMRecord is in unnamed module of loader 'app'; \
                     java.lang.Comparable is in module java.base of loader 'bootstrap')"
                );
                std::process::exit(1);
            }
        }
    };

    let (mut header, records) = merge_parsed(parsed, &sort_order, merge_dictionaries, sort_with)
        .map_err(|e| format!("{e:?}"))?;
    // `header.addComment(comment)` for every COMMENT, after the inputs' own comments.
    header.comments.extend(comments);
    let mut out = Output::create(&output, &header, false)?;
    for record in &records {
        out.write(record)?;
    }
    let coordinate = header.attributes.get("SO") == Some("coordinate");
    out.finish(create_index, create_index && coordinate)?;
    Ok(())
}
