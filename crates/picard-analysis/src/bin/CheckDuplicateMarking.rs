//! `CheckDuplicateMarking` as a runnable binary: the covering array's port side.
//!
//! Ports `picard.sam.markduplicates.CheckDuplicateMarking.doWork` at tag 3.4.0. The walk and what
//! each `MODE` skips live in `picard_analysis::check_duplicate_marking`.
//!
//! The tool checks that records sharing a query name agree about their duplicate flag, and NOT
//! that the marking is right. Its answer is in three places at once: the names of the offending
//! records go to `OUTPUT`, one per line, and the exit code is the SIGN of how many there were --
//! one, never the count -- while the count itself is only logged.
//!
//! A file that is not query-name sorted is sorted here rather than refused, which makes the
//! comparator part of the answer: the order it sorts into decides which record of a name the
//! others are compared against.

use std::io::Write;

use htsjdk_bam::query_name;
use htsjdk_bam::record::BamRecord;
use htsjdk_bam::tag::{Tag, TagValue};
use picard_analysis::args::arg;
use picard_analysis::bam_stream::AsRead;
use picard_analysis::check_duplicate_marking::{is_skipped, Mode, Names, Record, Walk};

const READ_PAIRED_FLAG: u16 = 0x1;
const PROPER_PAIR_FLAG: u16 = 0x2;
const READ_UNMAPPED_FLAG: u16 = 0x4;
const DUPLICATE_FLAG: u16 = 0x400;
const SECONDARY_FLAG: u16 = 0x100;
const SUPPLEMENTARY_FLAG: u16 = 0x800;
fn hi() -> Tag {
    Tag::new(b"HI")
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    picard_analysis::argument_check::check("CheckDuplicateMarking");
    picard_analysis::output::install();
    let args: Vec<String> = picard_analysis::args::process().into_iter().collect();
    let input = arg(&args, "INPUT=").ok_or("INPUT= is required")?;
    // "Output file into which bad querynames will be placed (if not null)": with no OUTPUT the
    // names go to a null stream and only the exit code survives.
    let output = arg(&args, "OUTPUT=");
    let mode = match arg(&args, "MODE=").as_deref() {
        None | Some("ALL") => Mode::All,
        Some("PRIMARY_ONLY") => Mode::PrimaryOnly,
        Some("PRIMARY_MAPPED_ONLY") => Mode::PrimaryMappedOnly,
        Some("PRIMARY_PROPER_PAIR_ONLY") => Mode::PrimaryProperPairOnly,
        Some(other) => {
            eprintln!("Argument MODE has bad value: '{other}' is not a valid value");
            std::process::exit(1);
        }
    };

    if let Some(stringency) = arg(&args, "VALIDATION_STRINGENCY=") {
        if !matches!(stringency.as_str(), "STRICT" | "LENIENT" | "SILENT") {
            return Err(format!("unknown VALIDATION_STRINGENCY: {stringency}").into());
        }
    }

    let (header, records) = picard_analysis::bam_stream::Input::open(&input)?
        .keeping_tags(&[b"HI"])
        .into_parts();
    // `getSortedRecordsFromReader`: a query-name sorted file is walked as it lies.
    let sorted = header.attributes.get("SO") == Some("queryname");
    let wanted = |record: &BamRecord| {
        let flags = record.flags;
        let walked = Record {
            name: String::new(),
            duplicate: flags & DUPLICATE_FLAG != 0,
            secondary_or_supplementary: flags & (SECONDARY_FLAG | SUPPLEMENTARY_FLAG) != 0,
            unmapped: flags & READ_UNMAPPED_FLAG != 0,
            // `getProperPairFlag()` throws on a read that is not paired, so an unpaired record
            // reaching `PRIMARY_PROPER_PAIR_ONLY` is an exception rather than a skip. Every
            // record of this corpus is paired; the flag is read as false for an unpaired one
            // here, which is the value the mode would skip on anyway.
            proper_pair: flags & READ_PAIRED_FLAG != 0 && flags & PROPER_PAIR_FLAG != 0,
        };
        !is_skipped(&walked, mode)
    };
    let tmp_dir = picard_analysis::sort_sam::sorting_args(&args)?.1;
    let keep = |names: &Names, read: &AsRead| {
        let record = &*read.record;
        if !wanted(record) {
            return Ok(());
        }
        // What the comparator breaks its last tie on.
        let hit_index = match record.tags.find(hi()).as_deref() {
            Some(TagValue::Int(value)) => Some(*value),
            _ => None,
        };
        names.add(read.number, &record.read_name, record.flags, hit_index)
    };
    let mut walk = Walk::default();
    let mut names = Names::new(tmp_dir.clone());
    let records = records.without_sequences();
    if sorted {
        let mut records = records.lend();
        while let Some(record) = records.next_record() {
            if wanted(record) {
                walk.see(&record.read_name, record.flags & DUPLICATE_FLAG != 0);
            }
        }
    } else if let Err(records) = records.fold(false, || (), |_, read| keep(&names, read).is_ok()) {
        names = Names::new(tmp_dir);
        let mut records = records.lend();
        while let Some(read) = records.next_encoded() {
            keep(&names, &read)?;
        }
    }

    // Anything else goes through a `SortingCollection` with `SAMRecordQueryNameComparator` -- the
    // full comparator with its tie-breaks, not the file-order one, so records of one name come out
    // in an order the flags decide. Both sorts are stable, so records the comparator calls equal
    // keep the order the file had.
    let stub = |(name, flags, hit_index): (String, u16, Option<i64>)| {
        let mut record = BamRecord {
            read_name: name,
            flags,
            ..Default::default()
        };
        if let Some(value) = hit_index {
            record.tags.insert(hi(), TagValue::Int(value));
        }
        record
    };
    let mut disagreeing: Vec<BamRecord> = names.disagreeing()?.into_iter().map(stub).collect();
    disagreeing.sort_by(query_name::compare);
    for record in &disagreeing {
        walk.see(&record.read_name, record.flags & DUPLICATE_FLAG != 0);
    }
    let verdict = walk.verdict;

    if let Some(output) = output {
        let mut file = std::io::BufWriter::new(std::fs::File::create(&output)?);
        for name in &verdict.bad_names {
            // `PrintWriter.println`, whose line separator on the reference's Linux is a newline.
            writeln!(file, "{name}")?;
        }
        file.flush()?;
    }

    if !verdict.bad_names.is_empty() {
        picard_analysis::vcf_io::log_error(
            "CheckDuplicateMarking",
            &format!(
                "Found {} records that do not agree on their duplicate flag.",
                verdict.bad_names.len()
            ),
        );
    }
    // `return numBadRecords > 0 ? 1 : 0`, which is the count's sign and never the count.
    std::process::exit(verdict.exit_code());
}
