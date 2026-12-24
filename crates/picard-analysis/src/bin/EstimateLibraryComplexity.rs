//! `EstimateLibraryComplexity` as a runnable binary: the covering array's port side.
//!
//! Ports `picard.sam.markduplicates.EstimateLibraryComplexity.doWork` at tag 3.4.0. The quality
//! check, the grouping, the match rule and the metrics live in
//! `picard_analysis::estimate_library_complexity`.
//!
//! The tool never looks at where a read aligned. It takes both ends of a template in READ order,
//! sorts every template by the first `MIN_IDENTICAL_BASES` of both ends, and inside each run of
//! equal prefixes counts how many templates are the same sequence give or take `MAX_DIFF_RATE`.
//! The size of each such set is a bin of a histogram, one histogram per library, and the metrics
//! are read off those bins.
//!
//! Three things decide the numbers and none of them is the alignment.
//!
//! A template is dropped before the sort if either end fails the quality check, which is an
//! INTEGER mean over the read and a no-call anywhere in the seed.
//!
//! `MIN_GROUP_COUNT` drops a bin from the METRICS and not from the histogram, so a file whose
//! duplicates are all in bins of one reports zeros beside a histogram that says otherwise.
//!
//! The optical duplicates are found per SET, with the template that claimed the others as the
//! keeper, and a set of four takes the finder's graph path rather than its pairwise one.

use htsjdk_bam::tag::Tag;
use htsjdk_metrics::file::{Histogram as OutHistogram, MetricsFile};
use picard_analysis::args::{arg, every};
use picard_analysis::collect_duplicate_metrics::DuplicationMetrics;
use picard_analysis::estimate_library_complexity::{
    metrics, LibraryHistograms, OpticalLimits, Options, Templates, DEFAULT_MAX_DIFF_RATE,
    DEFAULT_MAX_GROUP_RATIO, DEFAULT_MIN_GROUP_COUNT, DEFAULT_MIN_IDENTICAL_BASES,
    DEFAULT_MIN_MEAN_QUALITY,
};
use picard_analysis::java_hash_map::JavaHashMap;
use picard_analysis::mark_duplicates::DEFAULT_OPTICAL_DUPLICATE_DISTANCE;

/// The `@RG` lines of one header, as `(id, library)` in the order they were written.
fn read_groups(header: &htsjdk_bam::header::SamHeader) -> Vec<(String, Option<String>)> {
    header
        .read_groups
        .iter()
        .map(|group| {
            (
                group.id.clone(),
                group.attributes.get("LB").map(str::to_string),
            )
        })
        .collect()
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    picard_analysis::argument_check::check("EstimateLibraryComplexity");
    picard_analysis::output::install();
    let args: Vec<String> = picard_analysis::args::process().into_iter().collect();
    let inputs = {
        let mut inputs = every(&args, "INPUT=");
        inputs.extend(every(&args, "I="));
        inputs
    };
    if inputs.is_empty() {
        return Err("INPUT= is required".into());
    }
    let output = arg(&args, "OUTPUT=").ok_or("OUTPUT= is required")?;
    let number = |key: &str, default: i64| -> i64 {
        arg(&args, key)
            .and_then(|value| value.parse().ok())
            .unwrap_or(default)
    };
    let seed = number("MIN_IDENTICAL_BASES=", DEFAULT_MIN_IDENTICAL_BASES as i64);
    let max_read_length = number("MAX_READ_LENGTH=", 0);
    // `customCommandLineValidation`.
    let mut messages = Vec::new();
    if 0 < max_read_length && max_read_length < seed {
        messages.push("MAX_READ_LENGTH must be greater than MIN_IDENTICAL_BASES".to_string());
    }
    if seed <= 0 {
        messages.push("MIN_IDENTICAL_BASES must be greater than 0".to_string());
    }
    if !messages.is_empty() {
        picard_analysis::metrics_cli::refuse_validation("EstimateLibraryComplexity", &messages);
    }
    // `READ_NAME_REGEX`, which a name has to match whole for its tile and position to be read.
    let read_name_regex = picard_analysis::mark_duplicates::ReadNameRegex::from_arg(
        picard_analysis::args::process()
            .into_iter()
            .find_map(|a| a.strip_prefix("READ_NAME_REGEX=").map(str::to_string))
            .as_deref(),
    )
    .unwrap_or_else(|thrown| {
        eprintln!("Exception in thread \"main\" {thrown}");
        std::process::exit(1);
    });
    let min_group_count = number("MIN_GROUP_COUNT=", DEFAULT_MIN_GROUP_COUNT);
    let options = Options {
        seed: seed as usize,
        min_mean_quality: number("MIN_MEAN_QUALITY=", i64::from(DEFAULT_MIN_MEAN_QUALITY)) as i32,
        max_diff_rate: arg(&args, "MAX_DIFF_RATE=")
            .and_then(|value| value.parse().ok())
            .unwrap_or(DEFAULT_MAX_DIFF_RATE),
        max_read_length: max_read_length.max(0) as usize,
        max_group_ratio: number("MAX_GROUP_RATIO=", DEFAULT_MAX_GROUP_RATIO),
        optical: OpticalLimits {
            distance: number(
                "OPTICAL_DUPLICATE_PIXEL_DISTANCE=",
                i64::from(DEFAULT_OPTICAL_DUPLICATE_DISTANCE),
            ) as i32,
            max_set_size: number("MAX_OPTICAL_DUPLICATE_SET_SIZE=", 300_000),
        },
        read_name_regex,
        barcode_tags: [
            arg(&args, "BARCODE_TAG="),
            arg(&args, "READ_ONE_BARCODE_TAG="),
            arg(&args, "READ_TWO_BARCODE_TAG="),
        ],
    };

    if let Some(stringency) = arg(&args, "VALIDATION_STRINGENCY=") {
        if !matches!(stringency.as_str(), "STRICT" | "LENIENT" | "SILENT") {
            return Err(format!("unknown VALIDATION_STRINGENCY: {stringency}").into());
        }
    }

    // The read groups accumulate ACROSS the input files, and a template's read group is an index
    // into that growing list, so the same group in two files is two entries unless the headers
    // agree.
    let mut all_read_groups: Vec<(String, Option<String>)> = Vec::new();
    let max_in_ram = match arg(&args, "MAX_RECORDS_IN_RAM=") {
        Some(value) => value
            .parse()
            .map_err(|_| format!("MAX_RECORDS_IN_RAM is not an integer: {value}"))?,
        None => picard_analysis::estimate_library_complexity::DEFAULT_MAX_PAIRS_IN_RAM,
    };
    // shortcut: the first TMP_DIR only, where htsjdk picks the one with the most free space.
    let tmp_dir = arg(&args, "TMP_DIR=")
        .map(std::path::PathBuf::from)
        .unwrap_or_else(std::env::temp_dir);
    let mut templates = Templates::new(&options, max_in_ram, tmp_dir);

    for input in &inputs {
        let mut opened = picard_analysis::bam_stream::Input::open_to_fold(input)?;
        if !options.use_barcodes() {
            opened = opened.keeping_tags(&[]);
        }
        let (header, records) = opened.into_parts();
        all_read_groups.extend(read_groups(&header));
        let place_of = |id: &str| all_read_groups.iter().position(|(group, _)| group == id);
        // Where each of this file's groups is among those of all.
        let places: Vec<Option<usize>> = (header.read_groups.iter())
            .map(|group| place_of(&group.id))
            .collect();
        templates.read(records, |read| {
            // A group its own header lacks may be another file's.
            let place = match read.group_place(&header.read_groups) {
                Some(group) => places[group],
                None => {
                    let place = |id: Option<&str>| id.and_then(place_of);
                    read.record.tags.with_str(Tag::new(b"RG"), place)
                }
            };
            place.map_or(-1, |place| place as i32)
        })?;
    }

    // A read group's library is a number into `names`, the first being that of no group.
    let mut names = vec!["Unknown"];
    let library_of_group: Vec<usize> = all_read_groups
        .iter()
        .map(|(_, library)| {
            let name = library.as_deref().unwrap_or("Unknown");
            names.iter().position(|n| *n == name).unwrap_or_else(|| {
                names.push(name);
                names.len() - 1
            })
        })
        .collect();
    let found = templates.search(&names, &library_of_group)?;
    let mut histograms: JavaHashMap<&LibraryHistograms> = JavaHashMap::new();
    for library in found.met {
        histograms.put(names[library], &found.libraries[library]);
    }

    let mut file = MetricsFile::new();
    for header in picard_analysis::command_line::default_headers("EstimateLibraryComplexity") {
        file.add_header(&header);
    }
    // `for (final String library : duplicationHistosByLibrary.keySet())`: the rows and the
    // histogram columns come out in the map's own order, not in the order the libraries were met.
    let mut rows: Vec<DuplicationMetrics> = Vec::new();
    let mut out_histograms: Vec<OutHistogram> = Vec::new();
    for (library, entry) in histograms.iter() {
        let bins: Vec<(i64, i64, i64)> = entry
            .duplication
            .iter()
            .map(|(size, count)| (*size, *count, entry.optical.get(size).copied().unwrap_or(0)))
            .collect();
        let computed = metrics(&bins, min_group_count);
        rows.push(DuplicationMetrics {
            library: library.to_string(),
            read_pairs_examined: computed.read_pairs_examined,
            read_pair_duplicates: computed.read_pair_duplicates,
            read_pair_optical_duplicates: computed.read_pair_optical_duplicates,
            ..DuplicationMetrics::default()
        });
        out_histograms.push(OutHistogram {
            bin_label: "duplication_group_count".to_string(),
            value_label: library.to_string(),
            key_class: "java.lang.Integer".to_string(),
            bins: entry
                .duplication
                .iter()
                .map(|(size, count)| (size.to_string(), *count as f64))
                .collect(),
        });
    }
    for row in &rows {
        file.add_metric(row);
    }
    file.histograms = out_histograms;
    std::fs::write(&output, file.write())?;
    Ok(())
}
