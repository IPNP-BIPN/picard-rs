//! `FastqToSam` as a runnable binary: the covering array's port side.
//!
//! The whole tool is `picard_analysis::fastq_to_sam::fastq_to_bam_full`: one FASTQ or a pair, the
//! read group built from every field the command line gives, the comments, the quality range
//! `MIN_Q..MAX_Q` checked read by read, and the sort order. Before any of that, two refusals:
//!
//! * `QUALITY_FORMAT`, when given, is a CLAIM about the file, and `QualityEncodingDetector`
//!   checks it against the first 10000 records; left out, the detector picks the format, as it
//!   does for a regular file only (a pipe must name one);
//! * `USE_SEQUENTIAL_FASTQS` reads the FASTQ's NAME before its content: the file must end in
//!   `_001` and one of five extensions so that the next files in the series can be found. The
//!   corpus's `reads_1.fastq` does not, and the refusal quotes the whole list it expected.

use picard_analysis::add_or_replace_read_groups::iso8601;
use picard_analysis::args::arg;
use picard_analysis::fastq_pieces::{Piece, Shared};
use picard_analysis::fastq_to_sam::{
    determine_quality_format, fastq_records, full_header, read_fastq, FastqSource, FullOptions,
    ReadAhead, MAX_RECORDS_TO_ITERATE,
};
use picard_analysis::metrics_cli::refuse_validation;
use picard_analysis::rewrite::Put;
use picard_analysis::sort_sam::{sorting_args, SortOrder, Sorting};
use picard_analysis::stream_output::{check_file_is_readable, Output};

/// `getSequentialFileList`, less the file itself: the readable ones numbered on from it.
fn next_in_sequence(fastq: &str) -> Result<Vec<String>, String> {
    let (stem, extension) = [".fastq", ".fastq.gz", ".fq", ".fq.gz", ".bfq"]
        .into_iter()
        .find_map(|e| Some((fastq.strip_suffix(e)?.strip_suffix("_001")?, e)))
        .ok_or_else(|| {
            format!(
                "picard.PicardException: Could not parse the FASTQ extension (expected '_001' + \
                 '[FASTQ, FASTQ_GZ, FQ, FQ_GZ, BFQ]'): {fastq}"
            )
        })?;
    Ok((2..)
        .map(|number| format!("{stem}_{number:03}{extension}"))
        .take_while(|path| check_file_is_readable(path).is_ok())
        .collect())
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    picard_analysis::argument_check::check("FastqToSam");
    picard_analysis::output::install();
    let args: Vec<String> = picard_analysis::args::process().into_iter().collect();
    let fastq = arg(&args, "FASTQ=").ok_or("FASTQ= is required")?;
    let output = arg(&args, "OUTPUT=").ok_or("OUTPUT= is required")?;
    let sample = arg(&args, "SAMPLE_NAME=").ok_or("SAMPLE_NAME= is required")?;
    let flag = |key: &str, default: bool| {
        arg(&args, key)
            .map(|v| picard_analysis::args::is_true(&v))
            .unwrap_or(default)
    };

    if let Some(stringency) = arg(&args, "VALIDATION_STRINGENCY=") {
        if !matches!(stringency.as_str(), "STRICT" | "LENIENT" | "SILENT") {
            return Err(format!("unknown VALIDATION_STRINGENCY: {stringency}").into());
        }
    }

    let int = |key: &str, default: i32| -> Result<i32, Box<dyn std::error::Error>> {
        Ok(arg(&args, key)
            .map(|v| v.parse())
            .transpose()?
            .unwrap_or(default))
    };
    let min_q = int("MIN_Q=", 0)?;
    let max_q = int("MAX_Q=", 93)?;
    // `customCommandLineValidation`, one message and the first that applies.
    if min_q < 0 {
        refuse_validation("FastqToSam", &["MIN_Q must be >= 0".to_string()]);
    }
    if max_q > 93 {
        refuse_validation("FastqToSam", &["MAX_Q must be <= 93".to_string()]);
    }
    let second = arg(&args, "FASTQ2=");
    let format = arg(&args, "QUALITY_FORMAT=");
    if let Some(format) = &format {
        if !matches!(format.as_str(), "Standard" | "Illumina" | "Solexa") {
            return Err(format!("unknown QUALITY_FORMAT: {format}").into());
        }
    }
    // `PicardHtsPath.isOther`: neither a regular file nor a directory, such as a pipe.
    let other =
        |path: &str| std::fs::metadata(path).is_ok_and(|m| !m.file_type().is_file() && !m.is_dir());
    let regular = !other(&fastq) && !second.as_deref().is_some_and(other);
    if format.is_none() && !regular {
        let message =
            "QUALITY_FORMAT must be specified when either of FASTQ or FASTQ2 is not a regular file";
        refuse_validation("FastqToSam", &[message.to_string()]);
    }
    let skip_blank_lines = flag("ALLOW_AND_IGNORE_EMPTY_LINES=", false);
    // A regular file is read again for each pass, a run of records at a time, and only the head
    // the quality format is read from is held; a pipe, or a FASTQ whose blank lines are skipped
    // (so that a record is not four lines), is held whole, as both always were.
    let streamed = regular && !skip_blank_lines;
    let source = |path: &str| -> std::io::Result<FastqSource> {
        Ok(if streamed {
            FastqSource::File(path.to_string())
        } else {
            FastqSource::Text(read_fastq(path)?)
        })
    };
    let first_source = source(&fastq)?;
    let second_source = second.as_deref().map(source).transpose()?;
    // The records the quality format is read from, and the one read ahead of the last.
    let text = first_source.head(MAX_RECORDS_TO_ITERATE + 1)?;
    let second_text = second_source
        .as_ref()
        .map(|source| source.head(MAX_RECORDS_TO_ITERATE + 1))
        .transpose()?;
    let refuse = |thrown: String| -> ! {
        eprintln!("Exception in thread \"main\" {thrown}");
        std::process::exit(1);
    };
    let reader1 = ReadAhead::open(&text, skip_blank_lines).unwrap_or_else(|t| refuse(t));
    let format = if !reader1.has_next() {
        if !flag("ALLOW_EMPTY_FASTQ=", false) {
            refuse(
                "picard.PicardException: Input fastq is empty. Set ALLOW_EMPTY_FASTQ if you \
                 still want to write out a file with no reads."
                    .to_string(),
            );
        }
        format
    } else if regular {
        let mut readers = vec![reader1];
        if let Some(text2) = &second_text {
            readers.push(ReadAhead::open(text2, skip_blank_lines).unwrap_or_else(|t| refuse(t)));
        }
        Some(
            determine_quality_format(readers, format.as_deref())
                .unwrap_or_else(|t| refuse(t))
                .to_string(),
        )
    } else {
        format
    };
    // An empty input never reads a quality, so the format it is converted with does not matter.
    let format = format.unwrap_or_else(|| "Standard".to_string());

    // The names are checked AFTER the quality format, which is why a row that gets both wrong is
    // refused for the quality and not for the name.
    let mut sources = vec![(first_source, second_source)];
    if flag("USE_SEQUENTIAL_FASTQS=", false) {
        let next = |path: &str| next_in_sequence(path).unwrap_or_else(|t| refuse(t));
        let firsts = next(&fastq);
        let seconds = second.as_deref().map(next);
        if let Some(seconds) = seconds.as_ref().filter(|s| s.len() != firsts.len()) {
            refuse(format!(
                "picard.PicardException: Found {} files for FASTQ and {} files for FASTQ2.",
                firsts.len() + 1,
                seconds.len() + 1
            ));
        }
        for (at, first) in firsts.iter().enumerate() {
            let second = seconds.as_ref().map(|seconds| source(&seconds[at]));
            sources.push((source(first)?, second.transpose()?));
        }
    }

    let sort_order = arg(&args, "SORT_ORDER=").unwrap_or_else(|| "queryname".to_string());
    if !matches!(sort_order.as_str(), "queryname" | "coordinate" | "unsorted") {
        return Err(format!("unknown SORT_ORDER: {sort_order}").into());
    }
    let run_date = match arg(&args, "RUN_DATE=") {
        Some(value) => Some(iso8601(&value).ok_or(format!("unreadable RUN_DATE: {value}"))?),
        None => None,
    };
    let options = FullOptions {
        read_group_name: arg(&args, "READ_GROUP_NAME=").unwrap_or_else(|| "A".to_string()),
        sample_name: sample,
        sort_order,
        library_name: arg(&args, "LIBRARY_NAME="),
        platform: arg(&args, "PLATFORM="),
        platform_unit: arg(&args, "PLATFORM_UNIT="),
        sequencing_center: arg(&args, "SEQUENCING_CENTER="),
        predicted_insert_size: arg(&args, "PREDICTED_INSERT_SIZE=")
            .map(|v| v.parse())
            .transpose()?,
        description: arg(&args, "DESCRIPTION="),
        run_date,
        platform_model: arg(&args, "PLATFORM_MODEL="),
        program_group: arg(&args, "PROGRAM_GROUP="),
        comments: args
            .iter()
            .filter_map(|a| a.strip_prefix("COMMENT=").or_else(|| a.strip_prefix("CO=")))
            .map(str::to_string)
            .collect(),
        min_q,
        max_q,
        quality_format: format,
        allow_and_ignore_empty_lines: skip_blank_lines,
    };
    // A queryname output is sorted through a SortingCollection, and any other is written in the
    // FASTQ's order; either way a refused record leaves no output. The files are read on every core
    // if there is nothing in them to refuse.
    let header = full_header(&options);
    // Every file is opened before the first record is made.
    let records = sources
        .iter()
        .map(|(first, second)| fastq_records(first, second.as_ref(), &options))
        .collect::<Result<Vec<_>, _>>()
        .unwrap_or_else(|thrown| refuse(thrown))
        .into_iter()
        .flatten();
    let shared = match &sources[..] {
        [(first, second)] => Shared::open(first, second.as_ref(), &options),
        _ => None,
    };
    if options.sort_order == "queryname" {
        let mut sorting =
            Sorting::new(SortOrder::Queryname, &output, &header, sorting_args(&args)?);
        let sorted = shared.and_then(|files| {
            let put = |piece: &mut Piece, _: u64, out: &mut dyn Put| files.put(piece, out);
            sorting.fill(|piece| files.take(piece), put)
        });
        let sorted = match sorted {
            Some(sorted) => sorted?,
            None => {
                for record in records {
                    sorting.add(record.unwrap_or_else(|thrown| refuse(thrown)))?;
                }
                sorting.into_sorted()?
            }
        };
        let mut out = Output::create(&output, &header, false)?;
        sorted.write_to(&mut out)?;
        return out.finish_create_index();
    }
    let mut out = Output::create(&output, &header, false)?;
    if let Some(files) = shared {
        let put = |piece: &mut Piece, _: u64, out: &mut dyn Put| files.put(piece, out);
        if out.fill(|piece| files.take(piece), put)? {
            return out.finish_create_index();
        }
    }
    for record in records {
        match record {
            Ok(record) => out.write(&record)?,
            Err(thrown) => {
                drop(out);
                refuse(thrown);
            }
        }
    }
    out.finish_create_index()?;
    Ok(())
}
