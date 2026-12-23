//! `CollectIlluminaLaneMetrics` as a runnable binary: the covering array's port side.
//!
//! Ports `picard.illumina.CollectIlluminaLaneMetrics` and its `IlluminaLaneMetricsCollector` at tag
//! 3.5.0, with `TileMetricsUtil` and `LanePhasingMetricsCollector`.
//!
//! Version-two tile metrics hold a tile's density, clusters and phasing, one record each. Version
//! three (NovaSeq) holds the clusters; the density is the file's, and a tile's phasing is the slope
//! of a line fitted to the weights its cycles' `EmpiricalPhasingMetricsOut.bin` give it.
//!
//! A lane's density is its clusters over its area, the area being each tile's clusters over its
//! density; a lane's phasing is the median over its tiles, times a hundred at version two, which
//! stores a fraction. The tiles reach both sums in the order of a `HashMap` keyed by `"lane:tile"`.

use std::collections::HashMap;
use std::path::{Path, PathBuf};

use htsjdk_metrics::file::{MetricBean, MetricsFile, Value};
use picard_analysis::fingerprint::{java_hash_order, reference_path};
use picard_analysis::illumina_files::{
    parse_phasing_metrics, parse_read_structure, parse_tile_metrics, SegmentKind, TileMetric,
    TileMetrics,
};
use picard_analysis::java_hash_map::string_hash_code;
use picard_analysis::java_hash_table::{order_of_computes, order_of_puts};
use picard_analysis::metrics_cli::{thrown, Args};
use picard_analysis::vcf_io::log_error;

struct Row {
    class: &'static str,
    columns: &'static [&'static str],
    values: Vec<Value>,
}

impl MetricBean for Row {
    fn class_name(&self) -> &str {
        self.class
    }
    fn columns(&self) -> &[&'static str] {
        self.columns
    }
    fn values(&self) -> Vec<Value> {
        self.values.clone()
    }
}

/// A template read, FIRST or SECOND, with its phasing and prephasing.
type Phasing = (&'static str, f32, f32);

/// One tile: its density, its cluster count, and its phasing per template read.
struct Tile {
    lane: i32,
    density: f32,
    clusters: f32,
    phasing: Vec<Phasing>,
}

impl Tile {
    /// The constructor refuses a third template read, whose values join the second's.
    fn new(lane: u16, density: f32, clusters: f32, phasing: Vec<Phasing>) -> Tile {
        if phasing.len() > 2 {
            // The reference prints the two values as objects, by an address of its own run.
            thrown(&format!(
                "java.lang.IllegalArgumentException: Expected a single element in \
                 [picard.illumina.parser.TilePhasingValue], but found {}.",
                phasing.len() - 1
            ));
        }
        Tile {
            lane: i32::from(lane),
            density,
            clusters,
            phasing,
        }
    }
}

/// `TileMetricsUtil.findTileMetricsFiles`, the run's own file and then its cycles' from the last,
/// each read: `determineTileMetricsVersion` refuses two versions.
fn tile_metrics_files(run: &Path, cycles: usize) -> Vec<(String, TileMetrics)> {
    let directory = run.join("InterOp");
    let cycles = (1..=cycles).rev().map(|cycle| format!("C{cycle}.1"));
    let mut files: Vec<(String, TileMetrics)> = Vec::new();
    for folder in std::iter::once(String::new()).chain(cycles) {
        let path = directory.join(folder).join("TileMetricsOut.bin");
        let Ok(bytes) = std::fs::read(&path) else {
            continue;
        };
        let path = reference_path(&path.display().to_string());
        let read = parse_tile_metrics(&path, &bytes).unwrap_or_else(|e| thrown(&e));
        let expected = files.first().map_or(read.version, |(_, file)| file.version);
        if read.version != expected {
            log_error(
                "IlluminaLaneMetricsCollector",
                &format!(
                    "File {path} version {} does not match expected version {expected}.",
                    read.version
                ),
            );
            thrown(&format!(
                "picard.PicardException: Not all tile metrics files match expected version: \
                 {expected}"
            ));
        }
        files.push((path, read));
    }
    if files.is_empty() {
        thrown(&format!(
            "java.lang.IllegalStateException: No InterOp file found in {} or any of its cycle directories.\"",
            reference_path(&directory.display().to_string())
        ));
    }
    files
}

/// `determineLastValueForLaneTileMetricsCode`, a map from lane, tile and code to the last record,
/// then `partitionTileMetricsByLocation`, one from `"lane:tile"`: the records of each tile, the
/// tiles in that map's order.
fn by_location(records: &[TileMetric]) -> Vec<Vec<TileMetric>> {
    // Found by key: a scan per record was quadratic in a flow cell's tiles (80,000 records took
    // seconds).
    let mut last: Vec<TileMetric> = Vec::new();
    let mut last_at: foldhash::HashMap<(u16, i32, u16), usize> = Default::default();
    for record in records {
        let at = *last_at
            .entry((record.lane, record.tile, record.code))
            .or_insert(last.len());
        match last.get_mut(at) {
            Some(slot) => *slot = *record,
            None => last.push(*record),
        }
    }
    let hash = |r: &TileMetric| {
        [r.tile, i32::from(r.code)]
            .into_iter()
            .fold(i32::from(r.lane), |hash, part| {
                hash.wrapping_mul(31).wrapping_add(part)
            })
    };
    let last = order_of_puts(last.into_iter().map(|record| (hash(&record), record)), 16);
    let mut tiles: Vec<Vec<TileMetric>> = Vec::new();
    let mut tile_at: foldhash::HashMap<(u16, i32), usize> = Default::default();
    for record in last {
        let at = *tile_at
            .entry((record.lane, record.tile))
            .or_insert(tiles.len());
        match tiles.get_mut(at) {
            Some(tile) => tile.push(record),
            None => tiles.push(vec![record]),
        }
    }
    order_of_computes(tiles.into_iter().map(|tile| {
        let key = format!("{}:{}", tile[0].lane, tile[0].tile);
        (string_hash_code(&key), tile)
    }))
}

/// `TileMetricsUtil.parseTileMetrics`.
fn tiles_of_version_two(
    records: &[TileMetric],
    reads: &[(usize, bool)],
    strict: bool,
    lenient: bool,
) -> Vec<Tile> {
    let mut tiles: Vec<Tile> = Vec::new();
    for tile_records in by_location(records) {
        let (lane, tile) = (tile_records[0].lane, tile_records[0].tile);
        let codes: Vec<(u16, f32)> = tile_records.iter().map(|r| (r.code, r.value)).collect();
        let get = |c: u16| codes.iter().find(|(code, _)| *code == c).map(|(_, v)| *v);
        // `IlluminaMetricsCode`: 100 is DENSITY_ID and 102 is CLUSTER_ID.
        let (Some(density), Some(clusters)) = (get(100), get(102)) else {
            let mut observed: Vec<u16> = codes.iter().map(|(c, _)| *c).collect();
            observed = java_hash_order(observed.into_iter().map(|c| (i32::from(c), c)).collect());
            thrown(&format!(
                "picard.PicardException: Expected to find cluster and density record codes (102 and 100) in records read for tile location {lane}:{tile} (lane:tile), but found only [{}].",
                observed.iter().map(|c| c.to_string()).collect::<Vec<_>>().join(", ")
            ));
        };
        let mut phasing = Vec::new();
        let mut first = true;
        for (index, (_, is_template)) in reads.iter().enumerate() {
            if !is_template {
                continue;
            }
            let read = if first { "FIRST" } else { "SECOND" };
            let p = 200 + index as u16 * 2;
            let q = 201 + index as u16 * 2;
            let (a, b) = match (get(p), get(q)) {
                (Some(a), Some(b)) => (a, b),
                (pa, pb) => {
                    let message = format!(
                        "Don't have both phasing and prephasing values for {read} read cycle {}.  Phasing code was {p} and prephasing code was {q}.",
                        index + 1
                    );
                    if pa.is_none() && pb.is_none() && !strict {
                        if lenient {
                            picard_analysis::vcf_io::log("WARNING", "TileMetricsUtil", &message);
                        }
                        (0.0, 0.0)
                    } else {
                        thrown(&format!("picard.PicardException: {message}"));
                    }
                }
            };
            phasing.push((read, a, b));
            first = false;
        }
        tiles.push(Tile::new(lane, density, clusters, phasing));
    }
    tiles
}

/// `TileMetricsUtil.parseClusterRecordsFromTileMetrics`: the tiles of the first file that counts
/// clusters. Of a tile's records the last is kept, so one that ends in a read's counts nothing.
fn tiles_of_version_three(
    files: &[(String, TileMetrics)],
    phasing: &HashMap<u16, HashMap<i32, Vec<Phasing>>>,
) -> Vec<Tile> {
    let null = |call: &str| -> ! {
        thrown(&format!(
            "java.lang.NullPointerException: Cannot invoke {call} is null"
        ))
    };
    for (_, metrics) in files {
        let tiles: Vec<Tile> = by_location(&metrics.records)
            .into_iter()
            .map(|records| records[0])
            .filter(|record| record.kind == b't')
            .map(|record| {
                let Some(lane) = phasing.get(&record.lane) else {
                    null(
                        "\"java.util.Map.get(Object)\" because the return value of \
                         \"java.util.Map.get(Object)\"",
                    )
                };
                let Some(values) = lane.get(&record.tile) else {
                    null("\"java.util.Collection.size()\" because \"tilePhasingValues\"")
                };
                Tile::new(record.lane, metrics.density, record.value, values.clone())
            })
            .collect();
        if !tiles.is_empty() {
            return tiles;
        }
    }
    let paths: Vec<&str> = files.iter().map(|(path, _)| path.as_str()).collect();
    thrown(&format!(
        "java.lang.RuntimeException: None of the following input files contained cluster records: {}",
        paths.join(", ")
    ))
}

/// `TileMetricsUtil.getTilePhasingValues` over the cycles' `EmpiricalPhasingMetricsOut.bin`: each
/// tile's weights in a read's cycles, by the cycle's place in it, and the slope of the line through
/// them.
fn fitted_phasing(run: &Path, reads: &[(usize, bool)]) -> HashMap<u16, HashMap<i32, Vec<Phasing>>> {
    let folders = picard_analysis::illumina_dir::cycle_dirs(&run.join("InterOp"));
    let mut fitted: HashMap<u16, HashMap<i32, Vec<Phasing>>> = HashMap::new();
    let mut before = 0;
    let mut name = "FIRST";
    for &(cycles, is_template) in reads {
        if is_template {
            let mut places: Vec<f32> = Vec::new();
            let mut weights: HashMap<(u16, i32), [Vec<f32>; 2]> = HashMap::new();
            for cycle in 1..=cycles {
                let folder: Option<&PathBuf> = folders.get(&((before + cycle) as i32));
                let Some(path) = folder.map(|f| f.join("EmpiricalPhasingMetricsOut.bin")) else {
                    continue;
                };
                let Ok(bytes) = std::fs::read(&path) else {
                    continue;
                };
                places.push(cycle as f32);
                let records = parse_phasing_metrics(&path.display().to_string(), &bytes)
                    .unwrap_or_else(|e| thrown(&e));
                for record in records {
                    let of_tile = weights.entry((record.lane, record.tile)).or_default();
                    of_tile[0].push(record.phasing);
                    of_tile[1].push(record.prephasing);
                }
            }
            for ((lane, tile), weights) in weights {
                let [phasing, prephasing] = weights.map(|weights| slope(&places, &weights));
                let of_tile = fitted.entry(lane).or_default().entry(tile).or_default();
                of_tile.push((name, phasing, prephasing));
            }
            name = "SECOND";
        }
        before += cycles;
    }
    fitted
}

/// `TileMetricsUtil.computeLinearFit`'s slope, in `float`s summed in its order.
fn slope(xs: &[f32], ys: &[f32]) -> f32 {
    if xs.len() <= 1 || xs.len() != ys.len() {
        thrown("picard.PicardException: Can not compute linear fit.");
    }
    let [mut x_sum, mut y_sum, mut xx_sum, mut xy_sum] = [0.0f32; 4];
    for (x, y) in xs.iter().zip(ys) {
        x_sum += x;
        y_sum += y;
        xy_sum += x * y;
        xx_sum += x * x;
    }
    let count = xs.len() as f32;
    let denominator = count * xx_sum - x_sum * x_sum;
    // `denominator > Math.ulp(denominator)`: whole numbers, so any above zero.
    if denominator > 0.0 {
        (count * xy_sum - x_sum * y_sum) / denominator
    } else {
        0.0
    }
}

/// `MathUtil.median`.
fn median(values: &[f32]) -> f64 {
    let mut data: Vec<f64> = values.iter().map(|v| f64::from(*v)).collect();
    data.sort_by(|a, b| a.total_cmp(b));
    let middle = data.len() / 2;
    if data.len() % 2 == 1 {
        data[middle]
    } else {
        (data[middle - 1] + data[middle]) / 2.0
    }
}

/// The descriptors of `RunInfo.xml`: each `<Read>`'s cycle count, and whether it is an index.
fn run_info(path: &Path) -> Vec<(usize, bool)> {
    let text = std::fs::read_to_string(path).unwrap_or_else(|_| {
        thrown(&format!(
            "htsjdk.samtools.SAMException: Cannot read non-existent file: file://{}",
            reference_path(&path.display().to_string())
        ))
    });
    let attribute = |tag: &str, name: &str| -> String {
        let key = format!("{name}=\"");
        tag.find(&key)
            .map(|i| &tag[i + key.len()..])
            .and_then(|r| r.split('"').next())
            .unwrap_or("")
            .to_string()
    };
    let mut reads = Vec::new();
    for (i, tag) in text.split("<Read ").skip(1).enumerate() {
        let number: usize = attribute(tag, "Number").parse().unwrap_or(0);
        if number != i + 1 {
            thrown(&format!(
                "picard.PicardException: Read number in RunInfo.xml was out of order: {} != {number}",
                i + 1
            ));
        }
        let cycles = attribute(tag, "NumCycles").parse().unwrap_or(0);
        let indexed = attribute(tag, "IsIndexedRead").eq_ignore_ascii_case("Y");
        reads.push((cycles, indexed));
    }
    reads
}

fn main() {
    picard_analysis::argument_check::check("CollectIlluminaLaneMetrics");
    picard_analysis::output::install();
    let args = Args::from_env(&[
        ("O", "OUTPUT_PREFIX"),
        ("RS", "READ_STRUCTURE"),
        ("EXT", "FILE_EXTENSION"),
    ]);
    let run = PathBuf::from(args.required("RUN_DIRECTORY"));
    let output_dir = PathBuf::from(args.required("OUTPUT_DIRECTORY"));
    let prefix = args.required("OUTPUT_PREFIX");
    let extension = args.get("FILE_EXTENSION").unwrap_or("").to_string();
    let strict = !matches!(
        args.get("VALIDATION_STRINGENCY"),
        Some("LENIENT") | Some("SILENT")
    );
    let lenient = args.get("VALIDATION_STRINGENCY") == Some("LENIENT");
    // The descriptors: how many cycles, and whether they are a template, in order.
    let reads: Vec<(usize, bool)> = match args.get("READ_STRUCTURE") {
        Some(rs) => parse_read_structure(rs)
            .unwrap_or_else(|| thrown("picard.PicardException: Read structure could not be parsed"))
            .iter()
            .map(|s| (s.cycles, s.kind == SegmentKind::Template))
            .collect(),
        None => run_info(&run.join("RunInfo.xml"))
            .iter()
            .map(|&(cycles, indexed)| (cycles, !indexed))
            .collect(),
    };

    let files = tile_metrics_files(&run, reads.iter().map(|(cycles, _)| cycles).sum());
    let version = files[0].1.version;
    let mut tiles = if version == 3 {
        tiles_of_version_three(&files, &fitted_phasing(&run, &reads))
    } else {
        tiles_of_version_two(&files[0].1.records, &reads, strict, lenient)
    };
    tiles.retain(|t| t.lane > 0);
    let mut lanes: Vec<i32> = tiles.iter().map(|t| t.lane).collect();
    lanes.dedup();
    let lanes: Vec<i32> = java_hash_order({
        let mut seen: Vec<i32> = Vec::new();
        for l in lanes {
            if !seen.contains(&l) {
                seen.push(l);
            }
        }
        seen.into_iter().map(|l| (l, l)).collect()
    });

    let header = |file: &mut MetricsFile| {
        for header in picard_analysis::command_line::default_headers("CollectIlluminaLaneMetrics") {
            file.add_header(&header);
        }
    };
    let mut lane_file = MetricsFile::new();
    header(&mut lane_file);
    // `usePercentage`.
    let scale = if version == 2 { 100.0 } else { 1.0 };
    let mut phasing_file = MetricsFile::new();
    header(&mut phasing_file);
    for &lane in &lanes {
        let of_lane: Vec<&Tile> = tiles.iter().filter(|t| t.lane == lane).collect();
        let (mut area, mut clusters) = (0.0f64, 0.0f64);
        for t in &of_lane {
            if t.density > 0.0 {
                area += f64::from(t.clusters / t.density);
            }
            clusters += f64::from(t.clusters);
        }
        lane_file.add_metric(&Row {
            class: "picard.illumina.IlluminaLaneMetrics",
            columns: &["CLUSTER_DENSITY", "LANE"],
            values: vec![
                Value::Double(if area > 0.0 { clusters / area } else { 0.0 }),
                Value::Long(i64::from(lane)),
            ],
        });
        for read in ["FIRST", "SECOND"] {
            let values: Vec<(f32, f32)> = of_lane
                .iter()
                .flat_map(|t| {
                    t.phasing
                        .iter()
                        .filter(|(r, _, _)| *r == read)
                        .map(|(_, a, b)| (*a, *b))
                })
                .collect();
            if values.is_empty() {
                continue;
            }
            let a: Vec<f32> = values.iter().map(|v| v.0).collect();
            let b: Vec<f32> = values.iter().map(|v| v.1).collect();
            phasing_file.add_metric(&Row {
                class: "picard.illumina.IlluminaPhasingMetrics",
                columns: &["LANE", "TYPE_NAME", "PHASING_APPLIED", "PREPHASING_APPLIED"],
                values: vec![
                    Value::Long(i64::from(lane)),
                    Value::Str(read.to_string()),
                    Value::Double(f64::from(median(&a) as f32 * scale)),
                    Value::Double(f64::from(median(&b) as f32 * scale)),
                ],
            });
        }
    }
    for (name, file) in [
        (
            format!("{prefix}.illumina_lane_metrics{extension}"),
            &lane_file,
        ),
        (
            format!("{prefix}.illumina_phasing_metrics{extension}"),
            &phasing_file,
        ),
    ] {
        // `MetricsFile.write(File)` wraps the failure with the file it could not open.
        let path = output_dir.join(name);
        if std::fs::write(&path, file.write()).is_err() {
            thrown(&format!(
                "htsjdk.samtools.SAMException: Could not write metrics to file: {}",
                picard_analysis::metrics_cli::absolute(&path.display().to_string())
            ));
        }
    }
}
