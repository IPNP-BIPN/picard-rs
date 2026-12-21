//! `CollectBaseDistributionByCycle` as a runnable binary: the covering array's port side.
//!
//! The mirror image of `MeanQualityByCycle`: metric rows and no histogram at all. One row per
//! cycle per read end, holding the percentage of each base at that cycle, and `PCT_N` meaning
//! "not one of the four bases" rather than literally `N`.
//!
//! What the arguments decide is which reads are counted: `PF_READS_ONLY` drops vendor-failed
//! reads and `ALIGNED_READS_ONLY` drops unmapped ones, and the array's fixtures make both
//! observable.
//!
//! `CHART_OUTPUT` is drawn by R from the metrics file, as Picard draws it, and is skipped with a
//! warning where there is no R (`r_charts`). The array compares the metrics file, which is what
//! both sides compute.

use htsjdk_bam::header::SamHeader;
use htsjdk_bam::record::BamRecord;
use htsjdk_metrics::file::MetricsFile;
use picard_analysis::args::arg;
use picard_analysis::bam_stream::Records;
use picard_analysis::cycle::CollectBaseDistributionByCycle;
use picard_analysis::single_pass_rejections::{
    check_sort_order, walk_reference, Rejection, SortOrder,
};

/// The driver's own work, before and around the records: the sort-order refusal, and the
/// reference walker that refuses to rewind.
///
/// `SinglePassSamProgram.makeItSo` builds a `ReferenceSequenceFileWalker` whenever
/// `REFERENCE_SEQUENCE` is given -- whether or not the program reads a base from it -- and asks it
/// for every mapped record's contig. On a queryname-sorted input that walker is asked to go
/// backwards, which is why `ASSUME_SORTED=true` does not turn a refusal into a run: it moves the
/// refusal from Picard to htsjdk.
fn drive(
    input: &str,
    header: &SamHeader,
    records: Records,
    assume_sorted: bool,
    with_reference: bool,
    stop_after: i64,
    mut accept: impl FnMut(&BamRecord),
) -> Result<(), Rejection> {
    let found = match header.attributes.get("SO") {
        Some("coordinate") => SortOrder::Coordinate,
        Some("queryname") => SortOrder::Queryname,
        Some("duplicate") => SortOrder::Duplicate,
        Some("unsorted") => SortOrder::Unsorted,
        _ => SortOrder::Unknown,
    };
    check_sort_order(input, found, assume_sorted)?;

    let mut current: Option<i32> = None;
    let mut count = 0i64;
    let mut records = records.lend();
    while let Some(record) = records.next_record() {
        if with_reference && record.reference_index != -1 {
            current = Some(walk_reference(current, record.reference_index)?);
        }
        accept(record);
        // Counted after the record is handed over, as `makeItSo` counts it.
        count += 1;
        if stop_after > 0 && count >= stop_after {
            break;
        }
    }
    Ok(())
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    picard_analysis::argument_check::check("CollectBaseDistributionByCycle");
    picard_analysis::output::install();
    let args: Vec<String> = picard_analysis::args::process().into_iter().collect();
    let input = arg(&args, "INPUT=").ok_or("INPUT= is required")?;
    let output = arg(&args, "OUTPUT=").ok_or("OUTPUT= is required")?;
    // Optional since Picard 3.5.0, which refuses it only where there is no R.
    picard_analysis::metrics_cli::refuse_chart_without_r(
        "CollectBaseDistributionByCycle",
        arg(&args, "CHART_OUTPUT=").is_some() || arg(&args, "CHART=").is_some(),
    );
    let flag = |key: &str| {
        arg(&args, key)
            .map(|v| picard_analysis::args::is_true(&v))
            .unwrap_or(false)
    };

    if let Some(stringency) = arg(&args, "VALIDATION_STRINGENCY=") {
        if !matches!(stringency.as_str(), "STRICT" | "LENIENT" | "SILENT") {
            return Err(format!("unknown VALIDATION_STRINGENCY: {stringency}").into());
        }
    }

    let (header, records) = picard_analysis::bam_stream::Input::open(&input)?
        .keeping_tags(&[b"OQ"])
        .into_parts();
    picard_analysis::metrics_cli::check_reference_dictionary(
        &input,
        &header,
        arg(&args, "REFERENCE_SEQUENCE=").as_deref(),
    );

    let mut collector = CollectBaseDistributionByCycle::default();
    collector.pf_reads_only = flag("PF_READS_ONLY=");
    collector.aligned_reads_only = flag("ALIGNED_READS_ONLY=");
    let stop_after: i64 = arg(&args, "STOP_AFTER=")
        .map(|v| v.parse())
        .transpose()?
        .unwrap_or(0);
    let with_reference = arg(&args, "REFERENCE_SEQUENCE=").is_some() || arg(&args, "R=").is_some();
    // The reference throws rather than exiting, so its handler prints the class before the
    // message: a row that refuses is a row this has to refuse the same way, text included.
    if let Err(rejection) = drive(
        &input,
        &header,
        records,
        // SinglePassSamProgram defaults ASSUME_SORTED to true.
        arg(&args, "ASSUME_SORTED=").is_none_or(|v| picard_analysis::args::is_true(&v)),
        with_reference,
        stop_after,
        |record| collector.accept(record),
    ) {
        eprintln!("Exception in thread \"main\" {}", rejection.thrown());
        std::process::exit(1);
    }

    let mut file = MetricsFile::new();
    for header in picard_analysis::command_line::default_headers("CollectBaseDistributionByCycle") {
        file.add_header(&header);
    }
    let metrics = collector.finish();
    for metric in &metrics {
        file.add_metric(metric);
    }
    std::fs::write(&output, file.write())?;
    if metrics.is_empty() {
        picard_analysis::r_charts::nothing_to_plot("CollectBaseDistributionByCycle");
    } else if let Some(chart) = arg(&args, "CHART_OUTPUT=").or_else(|| arg(&args, "CHART=")) {
        picard_analysis::r_charts::chart(
            "CollectBaseDistributionByCycle",
            picard_analysis::r_charts::Script::BaseDistributionByCycle,
            &output,
            &chart,
            &input,
            &picard_analysis::r_charts::plot_subtitle(&header),
        );
    }
    Ok(())
}
