//! `CollectAlignmentSummaryMetrics` as a runnable binary: the throughput benchmark, and the
//! covering array's port side.
//!
//! It began as three arguments, which is what the benchmark needed, and its covering array read
//! zero as a result: the array varies eight, and a collector that is never told about bisulfite
//! counting, a pair orientation or an accumulation level answers a different question from the
//! one the row asked.
//!
//! So the arguments the array varies are wired to the collector that already implements them, and
//! the accumulation levels are built here: one collector per unit of each level, keyed off the
//! header's read groups. `--METRIC_ACCUMULATION_LEVEL` is a COLLECTION whose default is
//! `ALL_READS`, and Picard's parser appends to a collection rather than replacing it, so asking
//! for `LIBRARY` asks for all reads AND libraries -- which is why the reference's answer to such a
//! row carries both the unattributed rows and the per-library ones.
//!
//! What it shares with the real thing is the work: the same reader, the same collector, the same
//! `MetricsFile` writer. A benchmark that measured a different code path would be worthless.

use picard_analysis::alignment_summary::{LevelCollectors, Options};
use picard_analysis::args::{arg, every};
use picard_analysis::fasta_records::{Reference, Stretch};
use picard_analysis::insert_size::PairOrientation;

/// Coarse phase timing, printed to stderr when `PICARD_RS_TIMING=1`.
///
/// It exists because a single wall-clock number cannot say whether the port is slow at the work
/// or slow at getting to the work, and those have opposite remedies.
fn phase(label: &str, start: std::time::Instant) -> std::time::Instant {
    if std::env::var("PICARD_RS_TIMING").as_deref() == Ok("1") {
        eprintln!("{label}\t{:.3}", start.elapsed().as_secs_f64());
    }
    std::time::Instant::now()
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    picard_analysis::argument_check::check("CollectAlignmentSummaryMetrics");
    picard_analysis::output::install();
    let mut t = std::time::Instant::now();
    let args: Vec<String> = picard_analysis::args::process().into_iter().collect();
    let input = arg(&args, "INPUT=").ok_or("INPUT= is required")?;
    let output = arg(&args, "OUTPUT=").ok_or("OUTPUT= is required")?;
    let reference = arg(&args, "REFERENCE_SEQUENCE=");
    let chart = arg(&args, "HISTOGRAM_FILE=").or_else(|| arg(&args, "H="));
    // Picard 3.5.0 refuses a chart where there is no R.
    picard_analysis::metrics_cli::refuse_chart_without_r(
        "CollectAlignmentSummaryMetrics",
        chart.is_some(),
    );

    let mut options = Options::default();
    if let Some(value) = arg(&args, "IS_BISULFITE_SEQUENCED=") {
        options.is_bisulfite_sequenced = picard_analysis::args::is_true(&value);
    }
    if let Some(value) = arg(&args, "COLLECT_ALIGNMENT_INFORMATION=") {
        options.collect_alignment_information = picard_analysis::args::is_true(&value);
    }
    if let Some(value) = arg(&args, "MAX_INSERT_SIZE=") {
        options.max_insert_size = value.parse()?;
    }
    // Appended to the default like every collection argument here; `null` empties it first.
    for value in every(&args, "ADAPTER_SEQUENCE=") {
        if value == "null" {
            options.adapter_sequence.clear();
        } else {
            options.adapter_sequence.push(value);
        }
    }
    let stop_after: i64 = arg(&args, "STOP_AFTER=")
        .map(|v| v.parse())
        .transpose()?
        .unwrap_or(0);
    // A collection argument is APPENDED to rather than replaced, so asking for TANDEM asks for FR
    // and TANDEM, and a pair the default already expected stays expected. That is why naming an
    // orientation does not move the chimera rate the way a reader would expect it to.
    for name in every(&args, "EXPECTED_PAIR_ORIENTATIONS=") {
        let orientation = match name.as_str() {
            "FR" => PairOrientation::Fr,
            "RF" => PairOrientation::Rf,
            "TANDEM" => PairOrientation::Tandem,
            other => return Err(format!("unknown EXPECTED_PAIR_ORIENTATIONS: {other}").into()),
        };
        if !options.expected_orientations.contains(&orientation) {
            options.expected_orientations.push(orientation);
        }
    }
    // The levels are APPENDED to the default rather than replacing it, the way Picard's parser
    // treats a collection argument, so a row asking for LIBRARY asks for all reads as well.
    let levels = every(&args, "METRIC_ACCUMULATION_LEVEL=");
    for level in &levels {
        if !matches!(
            level.as_str(),
            "ALL_READS" | "SAMPLE" | "LIBRARY" | "READ_GROUP"
        ) {
            return Err(format!("unknown METRIC_ACCUMULATION_LEVEL: {level}").into());
        }
    }
    // Read so that a row naming them is not refused for naming them. The array's fixtures are
    // valid and already coordinate-sorted, so neither level changes this tool's answer, and one
    // that did would show as a row this binary got wrong rather than as one it agreed with.
    if let Some(stringency) = arg(&args, "VALIDATION_STRINGENCY=") {
        if !matches!(stringency.as_str(), "STRICT" | "LENIENT" | "SILENT") {
            return Err(format!("unknown VALIDATION_STRINGENCY: {stringency}").into());
        }
    }

    // Picard streams, and so does this: the input is checked whole first, so that a damaged
    // file is refused as reading it whole refused it, and its records are then decoded as the
    // collectors take them.
    // A run that is not split by read group has no use for a read's own.
    let split = levels.iter().any(|level| level != "ALL_READS");
    let (header, records) = picard_analysis::bam_stream::Input::open(&input)?
        .keeping_tags(if split {
            &[b"RG", b"XN", b"MC", b"MQ", b"SA"]
        } else {
            &[b"XN", b"MC", b"MQ", b"SA"]
        })
        .into_parts();
    picard_analysis::metrics_cli::check_reference_dictionary(&input, &header, reference.as_deref());
    t = phase("check_input", t);

    let contigs = match &reference {
        Some(path) => Some(Reference::open(path).map_err(|e| format!("{e:?}"))?),
        None => None,
    };
    let mut whole = contigs.as_ref().map(Reference::walk);
    let mut spots = contigs.as_ref().map(Reference::spots);
    t = phase("read_reference", t);

    let mut collectors = LevelCollectors::new(&options, &levels, &header);

    // `makeItSo` stops once `STOP_AFTER` records have been handed over; zero or less reads all.
    let limit = match usize::try_from(stop_after) {
        Ok(n) if n > 0 => n,
        _ => usize::MAX,
    };
    let mut records = records.lend();
    for _ in 0..limit {
        let Some(rec) = records.next_record() else {
            break;
        };
        // The record's own contig. The benchmark corpus has one and the covering array's fixture
        // has two, and handing every record the first contig's bases makes every mismatch on the
        // second one imaginary.
        // The bisulfite test looks where the read's own indices are in the contig, at its start.
        let bases = if options.is_bisulfite_sequenced {
            whole
                .as_mut()
                .and_then(|contigs| contigs.bases(rec.reference_index))
                .map(Stretch::from)
        } else {
            spots.as_mut().and_then(|contigs| contigs.under(rec, 0))
        };
        collectors.accept(rec, bases);
    }
    let file = collectors.metrics_file(&picard_analysis::command_line::default_headers(
        "CollectAlignmentSummaryMetrics",
    ))?;
    t = phase("decode_and_collect", t);

    std::fs::write(&output, file.write())?;
    phase("write_metrics", t);
    if let Some(chart) = chart {
        if file.histograms.iter().all(|histogram| histogram.is_empty()) {
            eprintln!("WARN\tCollectAlignmentSummaryMetrics\tNo Read length histograms to plot.");
        } else {
            use picard_analysis::r_charts as r;
            r::draw(
                "CollectAlignmentSummaryMetrics",
                r::Script::ReadLengthDistribution,
                &[
                    r::absolute(&output),
                    r::chart_path(&chart),
                    r::input_name(&input),
                ],
            );
        }
    }
    Ok(())
}
