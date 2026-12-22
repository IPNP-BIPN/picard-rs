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

use htsjdk_bam::record::BamRecord;
use htsjdk_bam::tag::{Tag, TagValue};
use htsjdk_metrics::file::{Histogram as OutHistogram, MetricsFile};
use picard_analysis::args::{arg, every};
use picard_analysis::collect_duplicate_metrics::DuplicationMetrics;
use picard_analysis::estimate_library_complexity::{
    metrics, passes_quality_check, same_group, search_duplicates, LibraryHistograms, PairSorter,
    PairedRead, DEFAULT_MAX_DIFF_RATE, DEFAULT_MAX_GROUP_RATIO, DEFAULT_MIN_GROUP_COUNT,
    DEFAULT_MIN_IDENTICAL_BASES, DEFAULT_MIN_MEAN_QUALITY,
};
use picard_analysis::java_hash_map::{string_hash_code, JavaHashMap};
use picard_analysis::mark_duplicates::{Location, DEFAULT_OPTICAL_DUPLICATE_DISTANCE};

const READ_PAIRED_FLAG: u16 = 0x1;
const READ_STRAND_FLAG: u16 = 0x10;
const FIRST_OF_PAIR_FLAG: u16 = 0x40;
const SECOND_OF_PAIR_FLAG: u16 = 0x80;
const SECONDARY_FLAG: u16 = 0x100;
const SUPPLEMENTARY_FLAG: u16 = 0x800;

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

fn tag_string(record: &BamRecord, name: &str) -> Option<String> {
    let bytes = name.as_bytes();
    if bytes.len() != 2 {
        return None;
    }
    match record.tags.find(Tag::new(&[bytes[0], bytes[1]])).as_deref() {
        Some(TagValue::Str(value)) => Some(value.clone()),
        _ => None,
    }
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    picard_analysis::argument_check::check("EstimateLibraryComplexity");
    picard_analysis::output::install();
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
    let seed = number("MIN_IDENTICAL_BASES=", DEFAULT_MIN_IDENTICAL_BASES as i64).max(0) as usize;
    let min_quality = number("MIN_MEAN_QUALITY=", i64::from(DEFAULT_MIN_MEAN_QUALITY)) as i32;
    let min_group_count = number("MIN_GROUP_COUNT=", DEFAULT_MIN_GROUP_COUNT);
    let max_group_ratio = number("MAX_GROUP_RATIO=", DEFAULT_MAX_GROUP_RATIO);
    let max_read_length = number("MAX_READ_LENGTH=", 0).max(0) as usize;
    let optical_distance = number(
        "OPTICAL_DUPLICATE_PIXEL_DISTANCE=",
        i64::from(DEFAULT_OPTICAL_DUPLICATE_DISTANCE),
    ) as i32;
    let max_optical_set_size: i64 = number("MAX_OPTICAL_DUPLICATE_SET_SIZE=", 300_000);
    let max_diff_rate = arg(&args, "MAX_DIFF_RATE=")
        .and_then(|value| value.parse().ok())
        .unwrap_or(DEFAULT_MAX_DIFF_RATE);
    let barcode_tag = arg(&args, "BARCODE_TAG=");
    let read_one_barcode_tag = arg(&args, "READ_ONE_BARCODE_TAG=");
    let read_two_barcode_tag = arg(&args, "READ_TWO_BARCODE_TAG=");
    let use_barcodes =
        barcode_tag.is_some() || read_one_barcode_tag.is_some() || read_two_barcode_tag.is_some();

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
    // `CommandLineProgram.instanceMain` makes every TMP_DIR that does not exist, unchecked.
    for dir in every(&args, "TMP_DIR=") {
        let _ = std::fs::create_dir_all(dir);
    }
    // shortcut: the first TMP_DIR only, where htsjdk picks the one with the most free space.
    let tmp_dir = arg(&args, "TMP_DIR=")
        .map(std::path::PathBuf::from)
        .unwrap_or_else(std::env::temp_dir);
    let mut pairs = PairSorter::new(seed, max_in_ram, tmp_dir);
    let mut records_read: i64 = 0;

    for input in &inputs {
        let mut opened = picard_analysis::bam_stream::Input::open(input)?;
        if !use_barcodes {
            opened = opened.keeping_tags(&[]);
        }
        let (header, records) = opened.into_parts();
        all_read_groups.extend(read_groups(&header));
        let place_of = |id: &str| all_read_groups.iter().position(|(group, _)| group == id);
        // Where each of this file's groups is among those of all.
        let places: Vec<Option<usize>> = (header.read_groups.iter())
            .map(|group| place_of(&group.id))
            .collect();

        // `pendingByName`, which pairs the two ends however far apart they lie.
        struct Pending {
            read1: Option<Vec<u8>>,
            read2: Option<Vec<u8>>,
            quality_ok: bool,
            read_group: i32,
            location: Location,
            barcodes: (i32, i32, i32),
        }
        let mut pending: foldhash::HashMap<String, Pending> = foldhash::HashMap::default();

        let mut records = records.lend();
        while let Some(read) = records.next_encoded() {
            let record = &*read.record;
            if record.flags & READ_PAIRED_FLAG == 0 {
                continue;
            }
            if record.flags & (FIRST_OF_PAIR_FLAG | SECOND_OF_PAIR_FLAG) == 0 {
                continue;
            }
            if record.flags & (SECONDARY_FLAG | SUPPLEMENTARY_FLAG) != 0 {
                continue;
            }
            records_read += 1;

            // `pendingByName.remove`: the second end takes the template out of the table whether
            // or not the pair is kept, so a name met again starts a new one.
            let found = pending.remove(&record.read_name);
            let fresh = found.is_none();
            let mut entry = found.unwrap_or_else(|| {
                let parsed = picard_analysis::mark_duplicates::location_with(
                    &record.read_name,
                    &read_name_regex,
                );
                // `addLocationInformation` returning false leaves the read group at -1, and the
                // library then falls back to "Unknown" however the record was tagged.
                let read_group = if parsed.known {
                    // A group its own header lacks may be another file's.
                    let place = match read.group_place(&header.read_groups) {
                        Some(group) => places[group],
                        None => tag_string(record, "RG").and_then(|id| place_of(&id)),
                    };
                    place.map_or(-1, |place| place as i32)
                } else {
                    -1
                };
                Pending {
                    read1: None,
                    read2: None,
                    quality_ok: true,
                    read_group,
                    location: parsed,
                    barcodes: (0, 0, 0),
                }
            });

            entry.quality_ok = entry.quality_ok
                && passes_quality_check(
                    &record.read_bases,
                    &record.base_qualities,
                    seed,
                    min_quality,
                    max_read_length,
                );

            let mut bases = record.read_bases.clone();
            if record.flags & READ_STRAND_FLAG != 0 {
                picard_analysis::base_class::reverse_complement(&mut bases);
            }
            let hash_of = |tag: &Option<String>| -> i32 {
                tag.as_ref()
                    .and_then(|tag| tag_string(record, tag))
                    .map_or(0, |value| string_hash_code(&value))
            };
            if record.flags & FIRST_OF_PAIR_FLAG != 0 {
                entry.read1 = Some(bases);
                if use_barcodes {
                    entry.barcodes.0 = hash_of(&barcode_tag);
                    entry.barcodes.1 = hash_of(&read_one_barcode_tag);
                }
            } else {
                entry.read2 = Some(bases);
                if use_barcodes {
                    entry.barcodes.2 = hash_of(&read_two_barcode_tag);
                }
            }

            if fresh {
                pending.insert(record.read_name.clone(), entry);
            } else if entry.read1.is_some() && entry.read2.is_some() && entry.quality_ok {
                pairs.add(PairedRead::new(
                    &entry.read1.take().expect("read one"),
                    &entry.read2.take().expect("read two"),
                    entry.read_group,
                    entry.location,
                    entry.barcodes,
                ))?;
            }
        }
    }

    // `SortingCollection` with `PairedReadComparator`. Both sorts are stable, so templates whose
    // seeds are equal keep the order the file gave them.
    let mut sorted = pairs.into_sorted()?.peekable();

    // `meanGroupSize`, whose divisor is four to the power of twice the seed: a long seed makes the
    // expected group one and every real group suspicious.
    let mean_group_size = std::cmp::max(
        1,
        (records_read / 2) / 4i64.saturating_pow((seed as u32).saturating_mul(2)).max(1),
    );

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
    let library_of = |pair: &PairedRead| {
        usize::try_from(pair.read_group()).map_or(0, |group| library_of_group[group])
    };
    let mut histograms: JavaHashMap<usize> = JavaHashMap::new();
    let mut by_number = vec![LibraryHistograms::default(); names.len()];
    // The groups are runs of the sorted stream, each held alone, as `doWork`'s `group` list.
    let mut group: Vec<PairedRead> = Vec::new();
    while let Some(first) = sorted.next() {
        group.clear();
        group.push(first?);
        while let Some(Ok(next)) = sorted.peek() {
            if !same_group(group[0].reads(), next.reads(), seed) {
                break;
            }
            group.push(sorted.next().expect("peeked")?);
        }
        if group.len() as i64 > mean_group_size * max_group_ratio {
            // The reference warns and drops the group whole.
            continue;
        }
        // `splitByLibrary`, whose map is a `HashMap`: the libraries of one group are searched in
        // that map's order, which is the order their names hash into.
        let mut by_library: Vec<(usize, Vec<&PairedRead>)> = Vec::new();
        for pair in &group {
            let library = library_of(pair);
            match by_library.iter_mut().find(|(number, _)| *number == library) {
                Some((_, members)) => members.push(pair),
                None => by_library.push((library, vec![pair])),
            }
        }
        if by_library.len() > 1 {
            let mut order: JavaHashMap<usize> = JavaHashMap::new();
            for (at, (library, _)) in by_library.iter().enumerate() {
                order.put(names[*library], at);
            }
            let mut members: Vec<_> = by_library.into_iter().map(Some).collect();
            by_library = order
                .iter()
                .filter_map(|(_, &at)| members[at].take())
                .collect();
        }
        for (library, sequences) in by_library {
            if !histograms.contains_key(names[library]) {
                histograms.put(names[library], library);
            }
            search_duplicates(
                &sequences,
                seed,
                max_diff_rate,
                max_read_length,
                picard_analysis::estimate_library_complexity::OpticalLimits {
                    distance: optical_distance,
                    max_set_size: max_optical_set_size,
                },
                use_barcodes,
                &mut by_number[library],
            );
        }
    }

    let mut file = MetricsFile::new();
    for header in picard_analysis::command_line::default_headers("EstimateLibraryComplexity") {
        file.add_header(&header);
    }
    // `for (final String library : duplicationHistosByLibrary.keySet())`: the rows and the
    // histogram columns come out in the map's own order, not in the order the libraries were met.
    let mut rows: Vec<DuplicationMetrics> = Vec::new();
    let mut out_histograms: Vec<OutHistogram> = Vec::new();
    for (library, &number) in histograms.iter() {
        let entry = &by_number[number];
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
