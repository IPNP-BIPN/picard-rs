//! Conformance for `CollectIlluminaLaneMetrics` against Picard, through the port's own binary.
//!
//! Every run of `tools/illumina-conformance/IlluminaLaneMetricsDump.java` is replayed with the same
//! tile metrics file, written record by record, and the same arguments; the rows the dump prints
//! are rebuilt from the metrics files the binary wrote (comments dropped, as the dump drops them)
//! or from its error. The rebuilt text must equal the golden line for line.

mod common;

use std::path::Path;

use common::{run, table, written, Dump};

/// One record of a tile metrics file: a lane, a tile, a metric code and a value.
type Metric = (u16, u16, u16, f32);

/// A tile metrics file of exactly the records given, version two with ten-byte records.
fn write_tile_metrics(file: &Path, metrics: &[Metric]) {
    let mut bytes = vec![2u8, 10];
    for (lane, tile, code, value) in metrics {
        bytes.extend_from_slice(&lane.to_le_bytes());
        bytes.extend_from_slice(&tile.to_le_bytes());
        bytes.extend_from_slice(&code.to_le_bytes());
        bytes.extend_from_slice(&value.to_le_bytes());
    }
    std::fs::create_dir_all(file.parent().unwrap()).unwrap();
    std::fs::write(file, bytes).unwrap();
}

/// The dump's `tile`: the four counts, and a phasing pair per template read at descriptor indices
/// `{0}` for one template read and `{0, 2}` for two.
fn tile(lane: u16, tile: u16, clusters: f32, passing: f32, templates: usize) -> Vec<Metric> {
    let mut metrics = vec![
        (lane, tile, 100, clusters),
        (lane, tile, 101, passing),
        (lane, tile, 102, clusters * 10.0),
        (lane, tile, 103, passing * 10.0),
    ];
    let descriptors: &[u16] = if templates == 1 { &[0] } else { &[0, 2] };
    for &index in descriptors {
        metrics.push((lane, tile, 200 + index * 2, 0.1 * (index + 1) as f32));
        metrics.push((lane, tile, 201 + index * 2, 0.2 * (index + 1) as f32));
    }
    metrics
}

/// `IlluminaLaneMetricsDump.run`.
fn lane(dump: &mut Dump, case: &str, metrics: &[Metric], extra: &[&str]) {
    let dir = dump.dir();
    let run_dir = dir.join("run");
    write_tile_metrics(&run_dir.join("InterOp/TileMetricsOut.bin"), metrics);
    std::fs::create_dir_all(run_dir.join("Data/Intensities/BaseCalls")).unwrap();
    let out = dir.join("out");
    std::fs::create_dir_all(&out).unwrap();
    let mut argv = vec![
        format!("RUN_DIRECTORY={}", run_dir.display()),
        format!("OUTPUT_DIRECTORY={}", out.display()),
    ];
    argv.extend(extra.iter().map(|argument| argument.to_string()));
    if !extra.iter().any(|argument| argument.starts_with("O=")) {
        argv.push("O=metrics".to_string());
    }
    if !extra
        .iter()
        .any(|argument| argument.starts_with("READ_STRUCTURE="))
    {
        argv.push("READ_STRUCTURE=4T".to_string());
    }
    let ran = run(env!("CARGO_BIN_EXE_CollectIlluminaLaneMetrics"), &argv);
    if dump.failed(case, &dir, &ran, false) {
        return;
    }
    let files = written(&out);
    dump.emit("files", case, &files.join(" "));
    for file in files {
        dump.emit(
            "metrics",
            &format!("{case}.{file}"),
            &table(&out.join(&file)),
        );
    }
}

#[test]
fn lane_metrics_match_the_golden() {
    let mut dump = Dump::new("illumina_lane_metrics");
    lane(&mut dump, "one-tile", &tile(1, 1101, 1000.0, 800.0, 1), &[]);
    let mut two_tiles = tile(1, 1101, 1000.0, 800.0, 1);
    two_tiles.extend(tile(1, 1102, 500.0, 400.0, 1));
    lane(&mut dump, "two-tiles", &two_tiles, &[]);
    let mut two_lanes = two_tiles.clone();
    two_lanes.extend(tile(2, 1101, 200.0, 100.0, 1));
    lane(&mut dump, "two-lanes", &two_lanes, &[]);

    lane(
        &mut dump,
        "counts-without-densities",
        &[(1, 1101, 100, 1000.0), (1, 1101, 101, 800.0)],
        &[],
    );
    lane(
        &mut dump,
        "densities-without-counts",
        &[(1, 1101, 102, 10000.0), (1, 1101, 103, 8000.0)],
        &[],
    );
    lane(
        &mut dump,
        "a-code-nobody-reads",
        &[(1, 1101, 100, 1000.0), (1, 1101, 200, 42.0)],
        &[],
    );

    lane(
        &mut dump,
        "a-named-prefix",
        &tile(1, 1101, 1000.0, 800.0, 1),
        &["O=run17"],
    );
    lane(
        &mut dump,
        "no-read-structure",
        &tile(1, 1101, 1000.0, 800.0, 1),
        &["READ_STRUCTURE=null"],
    );
    lane(
        &mut dump,
        "two-template-reads",
        &tile(1, 1101, 1000.0, 800.0, 2),
        &["READ_STRUCTURE=4T8B4T"],
    );
    lane(
        &mut dump,
        "two-template-reads-with-one-phasing-pair",
        &tile(1, 1101, 1000.0, 800.0, 1),
        &["READ_STRUCTURE=4T8B4T"],
    );
    lane(
        &mut dump,
        "half-a-phasing-pair",
        &[
            (1, 1101, 100, 1000.0),
            (1, 1101, 101, 800.0),
            (1, 1101, 102, 10000.0),
            (1, 1101, 103, 8000.0),
            (1, 1101, 200, 0.1),
        ],
        &[],
    );
    dump.check("illumina_lane_metrics");
}

/// A run directory whose `InterOp` holds the files given, and what a run on it says and writes.
fn nova_seq(name: &str, files: &[(&str, Vec<u8>)]) -> (common::Ran, Vec<String>) {
    let dir = std::env::temp_dir().join(format!("lane-metrics-{name}-{}", std::process::id()));
    for (file, bytes) in files {
        let file = dir.join("run/InterOp").join(file);
        std::fs::create_dir_all(file.parent().unwrap()).unwrap();
        std::fs::write(file, bytes).unwrap();
    }
    std::fs::create_dir_all(dir.join("out")).unwrap();
    let mut ran = run(
        env!("CARGO_BIN_EXE_CollectIlluminaLaneMetrics"),
        &[
            format!("RUN_DIRECTORY={}/run", dir.display()),
            format!("OUTPUT_DIRECTORY={}/out", dir.display()),
            "OUTPUT_PREFIX=o".to_string(),
            "READ_STRUCTURE=3T2B3T".to_string(),
        ],
    );
    ran.said = ran.said.replace(&dir.display().to_string(), "{}");
    let rows = written(&dir.join("out"))
        .iter()
        .flat_map(|file| {
            let table = std::fs::read_to_string(dir.join("out").join(file)).unwrap();
            let rows = table
                .lines()
                .filter(|line| !line.starts_with('#') && !line.is_empty());
            rows.skip(1).map(str::to_string).collect::<Vec<_>>()
        })
        .collect();
    std::fs::remove_dir_all(&dir).unwrap();
    (ran, rows)
}

/// A version-three tile metrics file of density 2: a lane, a tile, a type and a value a record.
fn version_three(records: &[(u16, i32, u8, f32)]) -> Vec<u8> {
    let mut bytes = vec![3u8, 15];
    bytes.extend_from_slice(&2.0f32.to_le_bytes());
    for (lane, tile, kind, value) in records {
        bytes.extend_from_slice(&lane.to_le_bytes());
        bytes.extend_from_slice(&tile.to_le_bytes());
        bytes.push(*kind);
        bytes.extend_from_slice(&value.to_le_bytes());
        bytes.extend_from_slice(&[0; 4]);
    }
    bytes
}

/// `EmpiricalPhasingMetricsOut.bin` for the two tiles of lane 1.
fn weights(tiles: [(f32, f32); 2]) -> Vec<u8> {
    let mut bytes = vec![2u8, 16];
    for (tile, (phasing, prephasing)) in [1101i32, 1102].iter().zip(tiles) {
        bytes.extend_from_slice(&1u16.to_le_bytes());
        bytes.extend_from_slice(&tile.to_le_bytes());
        bytes.extend_from_slice(&1u16.to_le_bytes());
        bytes.extend_from_slice(&phasing.to_le_bytes());
        bytes.extend_from_slice(&prephasing.to_le_bytes());
    }
    bytes
}

/// A NovaSeq run: `parseClusterRecordsFromTileMetrics` (TileMetricsUtil.java:110) takes the first
/// file that counts clusters, from the last cycle down, and of a tile's records the last; a read's
/// phasing is the slope of `computeLinearFit` over the cycles that have a file, not a percentage.
#[test]
fn a_run_of_version_three_fits_its_phasing() {
    const T: u8 = b't';
    const R: u8 = b'r';
    let phasing = "EmpiricalPhasingMetricsOut.bin";
    let files = [
        (
            "C8.1/TileMetricsOut.bin",
            version_three(&[(1, 1101, R, 9.0)]),
        ),
        (
            "C3.1/TileMetricsOut.bin",
            version_three(&[
                (0, 0, 0, 0.0),
                (1, 1101, R, 9.0),
                (1, 1101, T, 1000.0),
                (1, 1102, T, 3000.0),
                (2, 1101, T, 5000.0),
                (2, 1101, R, 9.0),
            ]),
        ),
        (
            &format!("C1.1/{phasing}"),
            weights([(1.0, 0.5), (2.0, 0.0)]),
        ),
        (
            &format!("C2.1/{phasing}"),
            weights([(2.0, 0.5), (4.0, 1.0)]),
        ),
        (
            &format!("C3.1/{phasing}"),
            weights([(3.0, 0.5), (6.0, 2.0)]),
        ),
        (
            &format!("C6.1/{phasing}"),
            weights([(1.0, 4.0), (1.0, 8.0)]),
        ),
        (
            &format!("C8.1/{phasing}"),
            weights([(2.0, 3.0), (4.0, 5.0)]),
        ),
    ];
    let (ran, rows) = nova_seq("three", &files);
    assert_eq!(ran.code, 0, "{}", ran.said);
    assert_eq!(rows, ["2\t1", "1\tFIRST\t1.5\t0.5", "1\tSECOND\t1\t-1"]);
}

/// `determineTileMetricsVersion` (CollectIlluminaLaneMetrics.java:177) names the first file whose
/// version is not the first file's, as `testMismatchedMetricsVersions` has it.
#[test]
fn files_of_two_versions_are_refused() {
    let files = [
        ("C8.1/TileMetricsOut.bin", vec![2u8, 10]),
        ("C2.1/TileMetricsOut.bin", version_three(&[])),
    ];
    let (ran, rows) = nova_seq("mixed", &files);
    assert_eq!((ran.code, rows.len()), (1, 0));
    let mut said = ran
        .said
        .lines()
        .skip_while(|line| !line.starts_with("ERROR\t"));
    let said = [said.next().unwrap(), said.next().unwrap()];
    assert!(
        said[0].ends_with(
            "\tIlluminaLaneMetricsCollector\tFile {}/run/InterOp/C2.1/TileMetricsOut.bin \
                 version 3 does not match expected version 2."
        ),
        "{}",
        said[0]
    );
    assert_eq!(
        said[1],
        "Exception in thread \"main\" picard.PicardException: Not all tile metrics files match \
         expected version: 2"
    );
}
