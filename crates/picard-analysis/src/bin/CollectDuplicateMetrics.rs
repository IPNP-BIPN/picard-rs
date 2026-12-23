//! `CollectDuplicateMetrics` as a runnable binary: the covering array's port side.
//!
//! It counts what `MarkDuplicates` would have counted without deciding anything: the duplicate
//! flags are read off the file rather than computed, so a file nobody has marked reports no
//! duplicates at all. That makes the tool a pure tally, and its only real argument is the driver's
//! -- the `SinglePassSamProgram` sort check, and the reference walker that refuses to rewind.
//!
//! One row per library named by the HEADER, whether a read ever used it or not, plus a row for any
//! library only the reads name.

use picard_analysis::args::arg;
use picard_analysis::collect_duplicate_metrics::{metrics_text, Rows, UNKNOWN_LIBRARY};
use picard_analysis::single_pass_driver::tally;
use picard_analysis::single_pass_rejections::check_header;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    picard_analysis::argument_check::check("CollectDuplicateMetrics");
    picard_analysis::output::install();
    let args: Vec<String> = picard_analysis::args::process().into_iter().collect();
    let input = arg(&args, "INPUT=").ok_or("INPUT= is required")?;
    let metrics_file = arg(&args, "METRICS_FILE=").ok_or("METRICS_FILE= is required")?;
    let assume_sorted = arg(&args, "ASSUME_SORTED=")
        .map(|v| picard_analysis::args::is_true(&v))
        .unwrap_or(true);

    if let Some(stringency) = arg(&args, "VALIDATION_STRINGENCY=") {
        if !matches!(stringency.as_str(), "STRICT" | "LENIENT" | "SILENT") {
            return Err(format!("unknown VALIDATION_STRINGENCY: {stringency}").into());
        }
    }

    let (header, records) = picard_analysis::bam_stream::Input::open_to_fold(&input)?
        .keeping_tags(&[])
        .into_parts();
    picard_analysis::metrics_cli::check_reference_dictionary(
        &input,
        &header,
        arg(&args, "REFERENCE_SEQUENCE=").as_deref(),
    );

    // `makeItSo` stops once `STOP_AFTER` records have been handed over, and asks the reference
    // walker for each one first, so the first `STOP_AFTER` records are the whole run.
    let stop_after: i64 = arg(&args, "STOP_AFTER=")
        .map(|v| v.parse())
        .transpose()?
        .unwrap_or(0);
    check_header(&input, &header, assume_sorted);

    // The driver builds a reference walker whenever REFERENCE_SEQUENCE is given, and asks it for
    // every mapped record's contig -- so assuming a queryname file is sorted moves the refusal
    // here rather than removing it.
    let with_reference = arg(&args, "REFERENCE_SEQUENCE=").is_some() || arg(&args, "R=").is_some();

    // `LibraryIdGenerator`: the libraries the header names, in header order.
    let header_libraries: Vec<String> = header
        .read_groups
        .iter()
        .map(|group| {
            group
                .attributes
                .get("LB")
                .unwrap_or(UNKNOWN_LIBRARY)
                .to_string()
        })
        .collect();

    let new = Rows::new(&header_libraries);
    let records = records.without_sequences();
    let rows = tally(&header, records, with_reference, stop_after, new).finish();
    std::fs::write(&metrics_file, metrics_text(&rows))?;
    Ok(())
}
