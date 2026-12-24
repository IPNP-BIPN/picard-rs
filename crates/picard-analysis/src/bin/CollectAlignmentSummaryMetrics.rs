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

use htsjdk_bam::header::SamHeader;
use picard_analysis::alignment_summary::{LevelCollectors, Options};
use picard_analysis::args::{arg, every};
use picard_analysis::bam_stream::AsRead;
use picard_analysis::fasta_records::{Reference, Spots, Stretch, Walk};
use picard_analysis::insert_size::PairOrientation;
use picard_analysis::single_pass_driver::{tally, Tally};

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

/// What is collected of some of the records, and the reference they are compared with.
#[derive(Clone)]
struct Part<'r> {
    collectors: LevelCollectors,
    /// Whole contigs, for the bisulfite test alone: it looks where the read's own indices are in the
    /// contig, at its start.
    whole: Option<Walk<'r>>,
    spots: Option<Spots<'r>>,
}

impl Tally for Part<'_> {
    fn accept(&mut self, _: &SamHeader, read: &AsRead) -> Result<(), String> {
        let record = &*read.record;
        // The record's own contig. The benchmark corpus has one and the covering array's fixture
        // has two, and handing every record the first contig's bases makes every mismatch on the
        // second one imaginary.
        let bases = match &mut self.whole {
            Some(whole) => whole.bases(record.reference_index).map(Stretch::from),
            None => (self.spots.as_mut()).and_then(|contigs| contigs.under(record, 0)),
        };
        self.collectors.accept(record, bases);
        Ok(())
    }

    fn merge(&mut self, other: Self) {
        self.collectors.merge(other.collectors);
    }

    /// Not where each part would hold a contig.
    fn in_any_order(&self, _: &AsRead) -> bool {
        self.whole.is_none()
    }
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
    // treats a collection argument, so a row asking for LIBRARY asks for all reads as well. `null`
    // takes the default away.
    let mut levels = every(&args, "METRIC_ACCUMULATION_LEVEL=");
    levels.insert(0, "ALL_READS".to_string());
    if let Some(at) = levels.iter().rposition(|level| level == "null") {
        levels.drain(..=at);
    }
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
    let (header, records) = picard_analysis::bam_stream::Input::open_to_fold(&input)?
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
    t = phase("read_reference", t);

    let new = Part {
        collectors: LevelCollectors::new(&options, &levels, &header),
        whole: (contigs.as_ref())
            .filter(|_| options.is_bisulfite_sequenced)
            .map(Reference::walk),
        spots: contigs.as_ref().map(Reference::spots),
    };
    let part = tally(&header, records, false, stop_after, new);
    let file = part
        .collectors
        .metrics_file(&picard_analysis::command_line::default_headers(
            "CollectAlignmentSummaryMetrics",
        ))
        .unwrap_or_else(|e| picard_analysis::metrics_cli::thrown(e));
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
