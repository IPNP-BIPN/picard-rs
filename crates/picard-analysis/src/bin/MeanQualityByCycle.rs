//! `MeanQualityByCycle` as a runnable binary: the covering array's port side.
//!
//! The tool writes no metric rows at all. Its whole body is one histogram, and a second one when
//! the input carries `OQ`, so what the arguments decide is which reads reach the histogram:
//! `PF_READS_ONLY` drops vendor-failed reads, `ALIGNED_READS_ONLY` drops unmapped ones, and the
//! array's fixtures make those two choices observable (its rows produce two distinct outputs).
//!
//! `CHART_OUTPUT` is drawn by R from the metrics file, as Picard draws it, and is skipped with a
//! warning where there is no R (`r_charts`). The array compares the metrics file, which is what
//! both sides compute.

use htsjdk_metrics::file::MetricsFile;
use picard_analysis::args::arg;
use picard_analysis::cycle::MeanQualityByCycle;
use picard_analysis::single_pass_driver::tally;
use picard_analysis::single_pass_rejections::check_header;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    picard_analysis::argument_check::check("MeanQualityByCycle");
    picard_analysis::output::install();
    let args: Vec<String> = picard_analysis::args::process().into_iter().collect();
    let input = arg(&args, "INPUT=").ok_or("INPUT= is required")?;
    let output = arg(&args, "OUTPUT=").ok_or("OUTPUT= is required")?;
    // Optional since Picard 3.5.0, which refuses it only where there is no R.
    picard_analysis::metrics_cli::refuse_chart_without_r(
        "MeanQualityByCycle",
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

    let (header, records) = picard_analysis::bam_stream::Input::open_to_fold(&input)?
        .keeping_tags(&[b"OQ"])
        .into_parts();
    picard_analysis::metrics_cli::check_reference_dictionary(
        &input,
        &header,
        arg(&args, "REFERENCE_SEQUENCE=").as_deref(),
    );

    let mut collector = MeanQualityByCycle::default();
    collector.pf_reads_only = flag("PF_READS_ONLY=");
    collector.aligned_reads_only = flag("ALIGNED_READS_ONLY=");
    let stop_after: i64 = arg(&args, "STOP_AFTER=")
        .map(|v| v.parse())
        .transpose()?
        .unwrap_or(0);
    let with_reference = arg(&args, "REFERENCE_SEQUENCE=").is_some() || arg(&args, "R=").is_some();
    // SinglePassSamProgram defaults ASSUME_SORTED to true.
    let assume_sorted =
        arg(&args, "ASSUME_SORTED=").is_none_or(|v| picard_analysis::args::is_true(&v));
    check_header(&input, &header, assume_sorted);
    let mut collector = tally(&header, records, with_reference, stop_after, collector);

    let mut file = MetricsFile::new();
    for header in picard_analysis::command_line::default_headers("MeanQualityByCycle") {
        file.add_header(&header);
    }
    file.histograms = collector.finish();
    std::fs::write(&output, file.write())?;
    if let Some(chart) = arg(&args, "CHART_OUTPUT=").or_else(|| arg(&args, "CHART=")) {
        if file
            .histograms
            .iter()
            .any(|histogram| !histogram.is_empty())
        {
            picard_analysis::r_charts::chart(
                "MeanQualityByCycle",
                picard_analysis::r_charts::Script::MeanQualityByCycle,
                &output,
                &chart,
                &input,
                &picard_analysis::r_charts::plot_subtitle(&header),
            );
        } else {
            picard_analysis::r_charts::nothing_to_plot("MeanQualityByCycle");
        }
    }
    Ok(())
}
