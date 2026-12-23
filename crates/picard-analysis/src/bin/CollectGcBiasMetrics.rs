//! `CollectGcBiasMetrics` as a runnable binary: the covering array's port side.
//!
//! Ports `picard.analysis.CollectGcBiasMetrics` and `GcBiasMetricsCollector` at tag 3.4.0 around
//! the window arithmetic in `picard_analysis::gc`:
//!
//! * `SinglePassSamProgram.makeItSo`: the sort check, the reference walker, `STOP_AFTER`, and no
//!   stop at the unmapped reads (`usesNoRefReads` is true here), which still count as clusters;
//! * `MultiLevelCollector`: the levels in the fixed order all reads, sample, library, read group,
//!   whatever order they were asked in, `METRIC_ACCUMULATION_LEVEL` appending to its default, and
//!   each level's units in header order, keyed by sample, library and platform unit;
//! * one `GcObject` per unit, and a second one without duplicates under `ALSO_IGNORE_DUPLICATES`;
//!   a unit no aligned read reached writes nothing. Every record is counted: the collector has no
//!   filter, so secondary, supplementary and duplicate records all start a read;
//! * the per-contig GC array the collectors share, recomputed whenever the contig changes.
//!
//! The chart is drawn by R, as Picard draws it, and skipped with a warning where there is no R
//! (`r_charts`). The reference ignores R's exit status, so a chart that fails (an empty summary)
//! does not fail the run, and the port's run does not either.

use htsjdk_bam::header::SamHeader;
use picard_analysis::bam_stream::AsRead;
use picard_analysis::fasta_records::{Reference, Spots};
use picard_analysis::gc_bias_collector::{GcBiasCollector, Level, Options};
use picard_analysis::metrics_cli::{check_coordinate_sorted, fail, open_input_to_fold, Args};
use picard_analysis::single_pass_driver::{tally, Tally};

const TOOL: &str = "CollectGcBiasMetrics";

/// What is collected of some of the records, and the reference they are compared with.
#[derive(Clone)]
struct Part<'r> {
    collector: GcBiasCollector,
    contigs: Spots<'r>,
    margin: usize,
}

impl Tally for Part<'_> {
    fn accept(&mut self, header: &SamHeader, read: &AsRead) -> Result<(), String> {
        let bases = self.contigs.under(read.record, self.margin);
        self.collector.accept(header, read.record, bases)
    }

    fn merge(&mut self, other: Self) {
        self.collector.merge(other.collector);
    }

    fn in_any_order(&self, read: &AsRead) -> bool {
        GcBiasCollector::in_any_order(read.record)
    }
}

fn main() {
    picard_analysis::argument_check::check("CollectGcBiasMetrics");
    picard_analysis::output::install();
    let args = Args::from_env(&[
        ("I", "INPUT"),
        ("O", "OUTPUT"),
        ("R", "REFERENCE_SEQUENCE"),
        ("CHART", "CHART_OUTPUT"),
        ("S", "SUMMARY_OUTPUT"),
        ("WINDOW_SIZE", "SCAN_WINDOW_SIZE"),
        ("MGF", "MINIMUM_GENOME_FRACTION"),
        ("BS", "IS_BISULFITE_SEQUENCED"),
        ("LEVEL", "METRIC_ACCUMULATION_LEVEL"),
        ("AS", "ASSUME_SORTED"),
    ]);
    let input = args.required("INPUT");
    let output = args.required("OUTPUT");
    let reference = args.required("REFERENCE_SEQUENCE");
    // Optional since Picard 3.5.0, which refuses it only where there is no R.
    picard_analysis::metrics_cli::refuse_chart_without_r(
        "CollectGcBiasMetrics",
        args.get("CHART_OUTPUT").is_some(),
    );
    let summary_output = args.required("SUMMARY_OUTPUT");
    let window = args.int("SCAN_WINDOW_SIZE", 100) as i32;
    let _ = args.double("MINIMUM_GENOME_FRACTION", 0.00001);
    let bisulfite = args.bool("IS_BISULFITE_SEQUENCED", false);
    let ignore_duplicates = args.bool("ALSO_IGNORE_DUPLICATES", false);
    let assume_sorted = args.bool("ASSUME_SORTED", true);
    let stop_after = args.int("STOP_AFTER", 0);

    // A collection argument appends to its default; `null` empties it first.
    let asked = args.collection("METRIC_ACCUMULATION_LEVEL", &["ALL_READS"]);
    let mut levels = Vec::new();
    for value in &asked {
        let level = Level::parse(value).unwrap_or_else(|| {
            fail(&format!(
                "Argument 'METRIC_ACCUMULATION_LEVEL' cannot be set to '{value}'"
            ))
        });
        if !levels.contains(&level) {
            levels.push(level);
        }
    }

    // A run that is not split by read group has no use for a read's own.
    let split = levels.iter().any(|level| *level != Level::AllReads);
    let (header, records) = open_input_to_fold(&input)
        .keeping_tags(if split { &[b"RG"] } else { &[] })
        .into_parts();
    picard_analysis::metrics_cli::check_reference_dictionary(&input, &header, Some(&reference));
    let contigs = Reference::open(&reference).unwrap_or_else(|e| fail(&format!("{e:?}")));
    check_coordinate_sorted(&input, &header, assume_sorted);

    // setup.
    let collector = GcBiasCollector::new(
        &Options {
            levels,
            window,
            bisulfite,
            ignore_duplicates,
        },
        &header,
        Some(&contigs),
    );

    let new = Part {
        collector,
        contigs: contigs.spots(),
        // As far off a read as its window starts, and that window's length.
        margin: window.max(0) as usize + 1,
    };
    let collector = tally(&header, records, true, stop_after, new).collector;

    let (details_file, summary_file) =
        collector.files(&picard_analysis::command_line::default_headers(TOOL));
    for (path, file) in [(&output, &details_file), (&summary_output, &summary_file)] {
        if let Err(e) = std::fs::write(path, file.write()) {
            fail(&format!("{e}"));
        }
    }
    if let Some(chart) = args.get("CHART_OUTPUT") {
        use picard_analysis::r_charts as r;
        // Picard ignores the script's return code.
        let _ = r::run(
            TOOL,
            r::Script::GcBias,
            &[
                r::absolute(&output),
                r::absolute(&summary_output),
                r::chart_path(chart),
                window.to_string(),
            ],
        );
    }
}
