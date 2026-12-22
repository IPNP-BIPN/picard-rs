//! `CheckIlluminaDirectory` as a runnable binary: the covering array's port side.
//!
//! Ports `picard.illumina.CheckIlluminaDirectory.doWork` and `verifyLane` at tag 3.5.0, over
//! `picard_analysis::illumina_dir`. The tool's answer is its log, its exit code and the failure
//! count it leaves in `./errors.count`: each data type is matched to the first format whose files
//! are there, each format checks its files for the tiles `TileMetricsOut.bin` lists and the cycles
//! the read structure keeps, and every failure is one log line. A NovaSeq's lane has its `.cbcl`
//! files checked against the sizes they give instead.
//!
//! `LINK_LOCS` links the run's `s.locs` into a lane directory, which a corpus mounted read-only
//! refuses; `FAKE_FILES` writes the files found missing.

use std::path::{Path, PathBuf};

use picard_analysis::basecalls_converter::tile_order;
use picard_analysis::illumina_dir::{
    cbcl_files, expected_tiles, log_info, long_lane, multi_tile_cycles, tiled_files, CbclFiles,
    Layout, MultiTile, PerTile, PerTilePerCycle,
};
use picard_analysis::illumina_files::{parse_read_structure, SegmentKind};
use picard_analysis::illumina_reader::{cbcl_headers, locs};
use picard_analysis::metrics_cli::{thrown, Args};
use picard_analysis::stream_output::assert_directory_is_readable;
use picard_analysis::vcf_io::{log, log_error};

const CLASS: &str = "CheckIlluminaDirectory";

/// `IlluminaDataType`, in enum order, which is the order a `TreeSet` of them walks.
const DATA_TYPES: [&str; 5] = ["Position", "BaseCalls", "QualityScores", "PF", "Barcodes"];

/// A lane of `.cbcl` files: each cycle's, against the sizes their headers give.
fn check_cbcls(
    layout: &Layout,
    lane: i32,
    cycles: &[i32],
    files: &CbclFiles,
) -> Result<(), String> {
    let filters = tiled_files(&layout.basecalls.join(long_lane(lane)), lane, ".filter");
    let mut tiles: Vec<i32> = filters.into_keys().collect();
    tiles.sort_by(tile_order);
    locs(&layout.intensities.join("s.locs"))?;
    let mut headers = Vec::new();
    for (at, tile) in tiles.iter().enumerate() {
        log_info("CbclReader", &format!("Processing tile {tile}"));
        if at == 0 {
            headers = cbcl_headers(files, cycles)?;
        }
        // `getHeaderSize`: of the last header read, which every file's length is taken less.
        let last = headers.last().and_then(|surfaces| surfaces.last());
        let header_size = last.map_or(0, |(_, header)| header.size as i64);
        for (cycle, surfaces) in cycles.iter().zip(&headers) {
            let tiles = || surfaces.iter().flat_map(|(_, header)| &header.tiles);
            // Two bytes are the start of a gzip header, and all an empty block has.
            let empty: Vec<String> = (tiles().filter(|tile| tile.deflated <= 2))
                .map(|tile| tile.tile.to_string())
                .collect();
            if !empty.is_empty() {
                let warning = format!("The following tiles have no data for cycle {cycle}");
                log("WARNING", CLASS, &warning);
                log("WARNING", CLASS, &empty.join(", "));
            }
            let expected: i64 = tiles().map(|tile| i64::from(tile.deflated)).sum();
            let length = |path: &Path| path.metadata().map_or(0, |m| m.len() as i64);
            let found: i64 = (surfaces.iter())
                .map(|(path, _)| length(path) - header_size)
                .sum();
            if found != expected {
                let files: Vec<String> = (surfaces.iter())
                    .map(|(path, _)| path.display().to_string())
                    .collect();
                return Err(format!(
                    "picard.PicardException: File [{}] is not the expected size of {expected} instead it is {found}",
                    files.join(", ")
                ));
            }
        }
    }
    Ok(())
}

/// `Files.write(Paths.get("./errors.count"), ...)`, a failure to write it being logged.
fn write_error_count(total: usize) {
    if let Err(e) = std::fs::write("errors.count", total.to_string()) {
        log_error(CLASS, "Unable to write number of errors to file");
        let reason = e.to_string();
        let reason = reason.split(" (os error").next().unwrap_or_default();
        match e.kind() {
            std::io::ErrorKind::PermissionDenied => {
                eprintln!("java.nio.file.AccessDeniedException: ./errors.count")
            }
            _ => eprintln!("java.nio.file.FileSystemException: ./errors.count: {reason}"),
        }
    }
}

fn main() {
    picard_analysis::argument_check::check("CheckIlluminaDirectory");
    picard_analysis::output::install();
    let args = Args::from_env(&[
        ("B", "BASECALLS_DIR"),
        ("RS", "READ_STRUCTURE"),
        ("L", "LANES"),
        ("T", "TILE_NUMBERS"),
        ("DT", "DATA_TYPES"),
    ]);
    let basecalls = PathBuf::from(args.required("BASECALLS_DIR"));
    let lanes: Vec<i32> = args
        .collection("LANES", &[])
        .iter()
        .filter_map(|v| v.parse().ok())
        .collect();
    // `customCommandLineValidation`: the directory, then one message for every lane, at the first
    // below 1.
    assert_directory_is_readable(&args.required("BASECALLS_DIR"));
    if lanes.iter().any(|&lane| lane < 1) {
        let passed: Vec<String> = lanes.iter().map(i32::to_string).collect();
        picard_analysis::metrics_cli::refuse_validation(
            "CheckIlluminaDirectory",
            &[format!(
                "LANES must be greater than or equal to 1.  LANES passed in {}",
                passed.join(", ")
            )],
        );
    }
    let structure = parse_read_structure(&args.required("READ_STRUCTURE"))
        .unwrap_or_else(|| thrown("picard.PicardException: Read structure could not be parsed"));
    let fake_files = args.bool("FAKE_FILES", false);
    let tile_numbers: Vec<i32> = args
        .collection("TILE_NUMBERS", &[])
        .iter()
        .filter_map(|v| v.parse().ok())
        .collect();
    let mut types: Vec<String> = args.collection("DATA_TYPES", &[]);
    if types.is_empty() {
        types = ["BaseCalls", "QualityScores", "Position", "PF"]
            .iter()
            .map(|s| s.to_string())
            .collect();
    }
    let types: Vec<&str> = DATA_TYPES
        .iter()
        .copied()
        .filter(|t| types.iter().any(|w| w == t))
        .collect();

    // `OutputMapping.getOutputCycles`: every cycle not in a skip.
    let mut cycles: Vec<i32> = Vec::new();
    let mut cycle = 1;
    for segment in &structure {
        for _ in 0..segment.cycles {
            if segment.kind != SegmentKind::Skip {
                cycles.push(cycle);
            }
            cycle += 1;
        }
    }
    let join = |v: &[i32], sep: &str| {
        v.iter()
            .map(|c| c.to_string())
            .collect::<Vec<_>>()
            .join(sep)
    };
    let absolute = |p: &std::path::Path| {
        picard_analysis::fingerprint::reference_path(&p.display().to_string())
    };
    log_info(
        CLASS,
        &format!(
            "Checking lanes({} in basecalls directory ({})\n",
            join(&lanes, ","),
            absolute(&basecalls)
        ),
    );
    log_info(CLASS, &format!("Expected cycles: {}", join(&cycles, ", ")));
    let layout = Layout::new(&basecalls);
    let mut failing: Vec<i32> = Vec::new();
    let mut total = 0usize;
    for &lane in &lanes {
        let lane_dir = basecalls.join(long_lane(lane));
        assert_directory_is_readable(&lane_dir.display().to_string());
        let cbcls = cbcl_files(&lane_dir, lane);
        if !cbcls.is_empty() {
            check_cbcls(&layout, lane, &cycles, &cbcls).unwrap_or_else(|e| thrown(&e));
            continue;
        }
        let mut tiles = expected_tiles(&layout, lane).unwrap_or_else(|e| thrown(&e));
        if !tile_numbers.is_empty() {
            tiles.retain(|t| tile_numbers.contains(t));
        }
        // `createLocFileSymlinks`: the run's one `s.locs` linked into a lane directory beside the
        // basecalls, which a corpus mounted read-only refuses at the directory.
        if args.bool("LINK_LOCS", false) {
            let intensities = basecalls
                .parent()
                .map(std::path::Path::to_path_buf)
                .unwrap_or_default();
            let base_file = intensities.join("s.locs");
            let new_base = intensities.join(long_lane(lane));
            if !base_file.exists() {
                thrown(&format!(
                    "picard.PicardException: Locations file {} does not exist.",
                    absolute(&base_file)
                ));
            }
            if !new_base.exists() && std::fs::create_dir_all(&new_base).is_err() {
                thrown(&format!(
                    "picard.PicardException: Could not create lane directory: {}.",
                    absolute(&new_base)
                ));
            }
            for tile in expected_tiles(&layout, lane).unwrap_or_else(|e| thrown(&e)) {
                let link = new_base.join(format!("s_{lane}_{tile}.locs"));
                let _ = std::fs::remove_file(&link);
                if std::os::unix::fs::symlink(&base_file, &link).is_err() {
                    thrown(&format!(
                        "picard.PicardException: Could not create symlink: {}",
                        absolute(&link)
                    ));
                }
            }
        }
        log_info(CLASS, &format!("Checking lane {lane}"));
        log_info(CLASS, &format!("Expected tiles: {}", join(&tiles, ", ")));
        if tiles.is_empty() {
            thrown("picard.PicardException: 0 input tiles were specified!  Check to make sure this lane is in the InterOp file!");
        }
        if cycles.is_empty() {
            thrown("picard.PicardException: 0 output cycles were specified!");
        }
        let intensity_lane = layout.intensities.join(long_lane(lane));
        let multi_tile = |extension: &str, base: &Path| {
            MultiTile::new(extension, base, &lane_dir, lane).unwrap_or_else(|e| thrown(&e))
        };
        let lane_filter = multi_tile(".filter", &lane_dir);
        let lane_locs = multi_tile(".locs", &intensity_lane);
        let lane_cycles = multi_tile_cycles(&lane_dir);
        let bcl = PerTilePerCycle::bcl(&lane_dir, lane).unwrap_or_else(|e| thrown(&e));
        let mut locs = PerTile::or_per_run(".locs", &intensity_lane, lane);
        let mut clocs = PerTile::new(".clocs", &intensity_lane, lane);
        let mut pos = PerTile::new("_pos.txt", &layout.intensities, lane);
        let mut filter = PerTile::new(".filter", &lane_dir, lane);
        let mut barcode = PerTile::new("_barcode.txt", &basecalls, lane);
        let format_of = |t: &str| -> Option<&'static str> {
            let formats: &[(bool, &str)] = match t {
                "BaseCalls" | "QualityScores" => &[
                    (
                        lane_filter.tiles.is_some() && !lane_cycles.is_empty(),
                        "MultiTileBcl",
                    ),
                    (bcl.files_available(), "Bcl"),
                ],
                "PF" => &[
                    (lane_filter.files_available(lane), "MultiTileFilter"),
                    (filter.files_available(), "Filter"),
                ],
                "Position" => &[
                    (lane_locs.files_available(lane), "MultiTileLocs"),
                    (locs.files_available(), "Locs"),
                    (clocs.files_available(), "Clocs"),
                    (pos.files_available(), "Pos"),
                ],
                _ => &[(barcode.files_available(), "Barcode")],
            };
            formats
                .iter()
                .find(|(available, _)| *available)
                .map(|f| f.1)
        };
        let chosen: Vec<(&str, Option<&str>)> = types.iter().map(|t| (*t, format_of(t))).collect();
        let mut failures = 0usize;
        let unmatched: Vec<&str> = chosen
            .iter()
            .filter(|(_, f)| f.is_none())
            .map(|(t, _)| *t)
            .collect();
        if !unmatched.is_empty() {
            for kind in unmatched.iter().filter(|_| fake_files) {
                log_info(CLASS, &format!("Faking files for {kind}"));
                // `findPreferredFormat`: the first format of its type.
                match *kind {
                    "Position" => lane_locs.fake(&tiles, lane),
                    "PF" => lane_filter.fake(&tiles, lane),
                    "Barcodes" => barcode.fake(&tiles, lane),
                    // `MultiTileBclFileUtil.fakeFiles` writes nothing for a lane without an index.
                    // shortcut: nor is anything written here for one with an index and no cycle
                    // file; fake `<cycle>.bcl.bgzf` and its `.bci` if a run asks for it.
                    _ => {}
                }
            }
            log_info(
                CLASS,
                &format!(
                    "Could not find a format with available files for the following data types: {}",
                    unmatched.join(", ")
                ),
            );
            failures += unmatched.len();
        }
        // `SupportedIlluminaFormat`'s order.
        for format in [
            "Bcl",
            "Locs",
            "Clocs",
            "Pos",
            "Filter",
            "Barcode",
            "MultiTileFilter",
            "MultiTileLocs",
            "MultiTileBcl",
        ] {
            if !chosen.iter().any(|(_, f)| *f == Some(format)) {
                continue;
            }
            let found = match format {
                "Bcl" => bcl.verify(&tiles, &cycles),
                "Locs" => locs.verify(&tiles),
                "Clocs" => clocs.verify(&tiles),
                "Pos" => pos.verify(&tiles),
                "Filter" => filter.verify(&tiles),
                "Barcode" => barcode.verify(&tiles),
                "MultiTileFilter" => lane_filter.verify(&tiles),
                "MultiTileLocs" => lane_locs.verify(&tiles),
                _ => {
                    let missing = cycles.iter().filter(|cycle| !lane_cycles.contains(cycle));
                    let mut failures = lane_filter.verify(&tiles);
                    failures.extend(missing.map(|cycle| {
                        format!("{cycle}.bcl.bgzf not found in {}", lane_dir.display())
                    }));
                    failures
                }
            };
            if fake_files && !found.is_empty() {
                match format {
                    "Bcl" => bcl.fake(&tiles, &cycles, lane),
                    "Locs" => locs.fake(&tiles, lane),
                    "Clocs" => clocs.fake(&tiles, lane),
                    "Pos" => pos.fake(&tiles, lane),
                    "Filter" => filter.fake(&tiles, lane),
                    "Barcode" => barcode.fake(&tiles, lane),
                    "MultiTileFilter" => lane_filter.fake(&tiles, lane),
                    "MultiTileLocs" => lane_locs.fake(&tiles, lane),
                    _ => {}
                }
            }
            failures += found.len();
            for f in &found {
                log_info(CLASS, f);
            }
        }
        if failures > 0 {
            log_info(
                CLASS,
                &format!("Lane {lane} FAILED  Total Errors: {failures}"),
            );
            failing.push(lane);
            total += failures;
        } else {
            log_info(CLASS, &format!("Lane {lane} SUCCEEDED "));
        }
    }
    if total == 0 {
        log_info(
            CLASS,
            "SUCCEEDED!  All required files are present and non-empty.",
        );
    } else {
        write_error_count(total);
        log_info(
            CLASS,
            &format!(
                "FAILED! There were {total} in the following lanes: {}",
                join(&failing, ", ")
            ),
        );
        std::process::exit(1);
    }
}
