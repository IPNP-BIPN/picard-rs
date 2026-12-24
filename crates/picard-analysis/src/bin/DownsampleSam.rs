//! `DownsampleSam` as a runnable binary: the covering array's port side.
//!
//! Ports `picard.sam.DownsampleSam.doWork` at tag 3.4.0 for the default `ConstantMemory` strategy,
//! which is what `picard_analysis::downsample_sam` implements.
//!
//! The two arguments that decide the output are `PROBABILITY` and `RANDOM_SEED`, and the second is
//! not decoration: the keep decision is a `Murmur3` hash of the READ NAME seeded with it, so two
//! seeds give two different subsets of the same size distribution, and both mates of a template
//! share a decision because they share a name.
//!
//! `STRATEGY` picks how the keep decisions are made (see `picard_analysis::downsample_sam::keep_flags`):
//! `HighAccuracy` and `Chained` read in chunks of `ceil(1 / ACCURACY)` templates and shuffle each
//! chunk with `java.util.Random(RANDOM_SEED)`. `METRICS_FILE` is the quality yield of what was kept.
//!
//! `doWork` adds its own `@PG` (`getPGRecord`) with the seed it used as `rs`, after moving the seed
//! off any an earlier run recorded in the header (`downsample_sam::reseed`).

use htsjdk_metrics::file::MetricsFile;
use picard_analysis::args::arg;
use picard_analysis::downsample_sam::{keep_flags, Strategy, DEFAULT_SEED};
use picard_analysis::quality_yield::{Options, QualityYieldMetricsCollector};
use picard_analysis::single_pass_driver::Tally;
use picard_analysis::stream_output::Output;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    picard_analysis::argument_check::check("DownsampleSam");
    picard_analysis::output::install();
    let args: Vec<String> = picard_analysis::args::process().into_iter().collect();
    let input = arg(&args, "INPUT=").ok_or("INPUT= is required")?;
    let output = arg(&args, "OUTPUT=").ok_or("OUTPUT= is required")?;
    let strategy = match arg(&args, "STRATEGY=").as_deref() {
        None | Some("ConstantMemory") => Strategy::ConstantMemory,
        Some("HighAccuracy") => Strategy::HighAccuracy,
        Some("Chained") => Strategy::Chained,
        Some(other) => return Err(format!("unknown STRATEGY: {other}").into()),
    };
    let probability: f64 = arg(&args, "PROBABILITY=")
        .map(|v| v.parse())
        .transpose()?
        .unwrap_or(1.0);
    // `customCommandLineValidation`, which lets a NaN through.
    if !(0.0..=1.0).contains(&probability) && !probability.is_nan() {
        let message = format!(
            "Downsampling requires 0<=PROBABILITY<=1. Found invalid value: {}",
            jmath::to_string::double_to_string(probability)
        );
        picard_analysis::metrics_cli::refuse_validation("DownsampleSam", &[message]);
    }
    let accuracy: f64 = arg(&args, "ACCURACY=")
        .map(|v| v.parse())
        .transpose()?
        .unwrap_or(0.0001);
    let seed: i32 = match args.iter().find_map(|a| a.strip_prefix("RANDOM_SEED=")) {
        None => DEFAULT_SEED,
        // `new Random().nextInt()` for a null seed: another subset at every run, by design.
        Some("null") => {
            let seed = std::hash::BuildHasher::hash_one(&std::hash::RandomState::new(), 0) as i32;
            picard_analysis::vcf_io::log(
                "WARNING",
                "DownsampleSam",
                &format!(
                    "Drawing a random seed because RANDOM_SEED was not set. Set RANDOM_SEED to \
                     {seed} to reproduce these results in the future."
                ),
            );
            seed
        }
        Some(seed) => seed.parse()?,
    };
    let metrics_file = arg(&args, "METRICS_FILE=");

    // `SamReaderFactory` at LENIENT for a SAM; a BAM's records are validated as they are read.
    let opened = picard_analysis::bam_stream::Input::open_with(
        &input,
        htsjdk_bam::text_parse::ValidationStringency::Lenient,
    )?;
    let streamed = opened.streams();
    let (header, records) = opened.into_parts();

    // The seed is moved off any an earlier run recorded, and this run's `@PG` records the one used.
    let seed = picard_analysis::downsample_sam::reseed(&header, strategy, seed);
    let mut header = header;
    let mut pg = picard_analysis::command_line::pg_record(&header, "DownsampleSam");
    pg.attributes.set(
        picard_analysis::downsample_sam::RANDOM_SEED_TAG,
        &seed.to_string(),
    );
    header.programs.push(pg);

    // ConstantMemory decides each read from its name alone, so it reads the input once. The other
    // two need every name first, so they read it twice: once for the names, then for the records.
    let (keep, records) = if strategy == Strategy::ConstantMemory {
        (None, records)
    } else {
        let (mut records, mut names) = (
            records.keeping_tags(&[]).without_sequences().lend(),
            Vec::new(),
        );
        while let Some(record) = records.next_record() {
            names.push(record.read_name.clone());
        }
        let keep = match keep_flags(&names, strategy, probability, accuracy, seed) {
            Ok(keep) => keep,
            Err(thrown) => {
                eprintln!("Exception in thread \"main\" {thrown}");
                std::process::exit(1);
            }
        };
        let records = picard_analysis::bam_stream::Input::reopen(&input, streamed)?
            .into_parts()
            .1;
        (Some(keep), records)
    };
    let keeps = picard_analysis::downsample_sam::keeps(probability, seed);
    // `SAMFileWriterFactory.makeWriter` again: `.sam` is SAM, and anything else a BAM (or a CRAM).
    let mut out = Output::create(&output, &header, false)?;
    // `QualityYieldMetricsCollector(true, false, false)` over what was written.
    let mut collector = metrics_file
        .as_ref()
        .map(|_| QualityYieldMetricsCollector::new(Options::default()));
    let records = match collector {
        // The metrics are of the bases, and of the qualities they first had.
        Some(_) => records.keeping_tags(&[b"OQ"]),
        None => records.keeping_tags(&[]).without_sequences(),
    };
    let parts = out.pour(records, true, collector.clone(), |collector, read, out| {
        let kept = match &keep {
            Some(keep) => keep[read.number as usize],
            None => keeps(&read.record.read_name),
        };
        if kept {
            out.put_as_read(read)?;
            if let Some(collector) = collector {
                collector.accept(read.record);
            }
        }
        Ok(())
    })?;
    if let Some(collector) = &mut collector {
        parts
            .into_iter()
            .flatten()
            .for_each(|part| collector.merge(part));
    }
    // `cram_output::write`: a CRAM takes `CREATE_INDEX` from the command line, a BAM no index.
    out.finish_create_index()?;

    if let (Some(path), Some(mut collector)) = (metrics_file, collector) {
        collector.finish();
        let mut file = MetricsFile::new();
        for header in picard_analysis::command_line::default_headers("DownsampleSam") {
            file.add_header(&header);
        }
        file.add_metric(collector.metrics());
        std::fs::write(path, file.write())?;
    }
    Ok(())
}
