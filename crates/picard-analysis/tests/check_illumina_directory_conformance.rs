//! Conformance for `CheckIlluminaDirectory` against Picard 3.4.0.
//!
//! Golden from `tools/illumina-conformance/CheckIlluminaDirectoryDump.java`, twelve runs over a
//! four-cycle directory written byte by byte.
//!
//! # What this suite is for
//!
//!  * **the read structure deciding how many cycle files are wanted**;
//!  * **the data types deciding which kinds are, the positions not being in the default set**;
//!  * **the status being the COUNT of what is missing**;
//!  * **and a tile the lane does not declare being a refusal rather than a count.**

use std::io::Read;

use picard_analysis::check_illumina_directory::{
    default_data_types, failures, needed, DataType, Needed,
};
use picard_analysis::illumina_files::parse_read_structure;

fn corpus() -> String {
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/data/check_illumina_directory.txt.gz");
    let file = std::fs::File::open(path).expect("the golden");
    let mut text = String::new();
    flate2::read::GzDecoder::new(file)
        .read_to_string(&mut text)
        .expect("the golden decompresses");
    text
}

fn field(text: &str, kind: &str, case: &str) -> Option<String> {
    let prefix = format!("{kind}\t{case}\t");
    text.lines()
        .find(|line| line.starts_with(&prefix))
        .map(|line| {
            line[prefix.len()..]
                .replace("\\t", "\t")
                .replace("\\n", "\n")
        })
}

/// The fixture's directory: four cycles, a filter and the lane's `s.locs`, minus what a case took.
fn present(removed: &[Needed]) -> impl Fn(&Needed) -> bool + '_ {
    move |file: &Needed| {
        let there = match file {
            Needed::BaseCall { cycle } => *cycle <= 4,
            Needed::Filter | Needed::Positions => true,
        };
        there && !removed.contains(file)
    }
}

/// A complete directory is zero, and a missing file is one.
#[test]
fn the_status_is_the_count_of_what_is_missing() {
    let text = corpus();
    let four = parse_read_structure("4T").expect("a structure");
    let wanted = needed(&four, &default_data_types());
    assert_eq!(failures(&present(&[]), &wanted), 0);
    assert_eq!(
        field(&text, "code", "a-complete-directory").as_deref(),
        Some("0")
    );

    let without_a_cycle = present(&[Needed::BaseCall { cycle: 4 }]);
    assert_eq!(failures(&without_a_cycle, &wanted), 1);
    assert_eq!(
        field(&text, "code", "a-missing-cycle").as_deref(),
        Some("1")
    );

    // The same directory asked for fewer cycles wants that file no longer.
    let three = parse_read_structure("3T").expect("a structure");
    let shorter = needed(&three, &default_data_types());
    assert_eq!(failures(&without_a_cycle, &shorter), 0);
    assert_eq!(
        field(&text, "code", "a-missing-cycle-not-asked-for").as_deref(),
        Some("0")
    );

    // And more cycles than the directory has are missing files of their own.
    let six = parse_read_structure("6T").expect("a structure");
    assert_eq!(
        failures(&present(&[]), &needed(&six, &default_data_types())),
        2
    );
    assert_eq!(
        field(&text, "code", "more-cycles-than-there-are").as_deref(),
        Some("1")
    );

    // The filter is always asked for.
    assert_eq!(failures(&present(&[Needed::Filter]), &wanted), 1);
    assert_eq!(
        field(&text, "code", "a-missing-filter").as_deref(),
        Some("1")
    );
}

/// The positions are not in the default set, so their absence is a failure only once asked for.
#[test]
fn the_positions_have_to_be_asked_for() {
    let text = corpus();
    let four = parse_read_structure("4T").expect("a structure");
    assert!(!default_data_types().contains(&DataType::Position));

    let without_locs = present(&[Needed::Positions]);
    assert_eq!(
        failures(&without_locs, &needed(&four, &default_data_types())),
        0
    );
    assert_eq!(
        field(&text, "code", "a-missing-s-locs").as_deref(),
        Some("1")
    );

    let asked = needed(&four, &[DataType::Position]);
    assert_eq!(failures(&without_locs, &asked), 1);
    assert_eq!(
        field(&text, "code", "a-missing-s-locs-with-positions-asked-for").as_deref(),
        Some("1")
    );
    // With the positions there and asked for, nothing is missing.
    assert_eq!(failures(&present(&[]), &asked), 0);
    assert_eq!(
        field(
            &text,
            "code",
            "a-complete-directory-with-positions-asked-for"
        )
        .as_deref(),
        Some("0")
    );
    // The per-tile `.locs` is not what is asked for: removing it changes nothing.
    assert_eq!(field(&text, "code", "a-missing-locs").as_deref(), Some("0"));
    assert_eq!(
        field(&text, "code", "a-missing-locs-with-basecalls-only").as_deref(),
        Some("0")
    );
}

/// The basecalls and their qualities are one file, so asking for both asks for one.
#[test]
fn the_basecalls_and_the_qualities_are_one_file() {
    let four = parse_read_structure("4T").expect("a structure");
    let both = needed(&four, &[DataType::BaseCalls, DataType::QualityScores]);
    let one = needed(&four, &[DataType::BaseCalls]);
    assert_eq!(both, one);
    assert_eq!(both.len(), 4);
    // And the filter is a file of its own beside them.
    let with_filter = needed(&four, &default_data_types());
    assert_eq!(with_filter.len(), 5);
    assert!(with_filter.contains(&Needed::Filter));
}

/// A tile the lane does not declare is a refusal rather than a count.
#[test]
fn a_tile_that_is_not_there_is_a_refusal() {
    let text = corpus();
    assert_eq!(
        field(&text, "code", "a-tile-that-is-there").as_deref(),
        Some("0")
    );
    let refusal = field(&text, "error", "a-tile-that-is-not").expect("the golden's refusal");
    assert!(
        refusal.contains("0 input tiles were specified"),
        "{refusal}"
    );
    // The port counts files and does not enumerate tiles: which tiles a lane HAS is the tile
    // metrics file's answer, which `illumina_lane_metrics` reads.
}

/// A run of the tool in `cwd`: its exit code and its log, without the clock.
fn check(cwd: &std::path::Path, args: &[&str]) -> (Option<i32>, Vec<String>) {
    let ran = std::process::Command::new(env!("CARGO_BIN_EXE_CheckIlluminaDirectory"))
        .current_dir(cwd)
        .args(args)
        .output()
        .expect("the tool runs");
    let log = String::from_utf8(ran.stderr).expect("a text log");
    let lines = log
        .lines()
        .map(|line| match line.split('\t').collect::<Vec<_>>()[..] {
            [level, _, class, ..] => {
                format!("{level} {class} {}", line.splitn(4, '\t').last().unwrap())
            }
            _ => line.to_string(),
        });
    (ran.status.code(), lines.collect())
}

/// `FAKE_FILES` writes what is missing: for a type with no file at all, its first format
/// (`CheckIlluminaDirectory.java:311-319`), which for the positions and the filter is the lane's one
/// file beside a tile index, and for a `.bcl` as many clusters as the tile has in another cycle. The
/// next check passes, and the failures are counted in `./errors.count` (line 240).
#[test]
fn fake_files_make_the_next_check_pass() {
    let root = std::env::temp_dir().join(format!("picard-rs-fake-{}", std::process::id()));
    let basecalls = root.join("Data/Intensities/BaseCalls");
    std::fs::create_dir_all(basecalls.join("L001/C1.1")).unwrap();
    std::fs::create_dir_all(root.join("InterOp")).unwrap();
    std::fs::write(basecalls.join("L001/C1.1/s_1_1101.bcl"), [2, 0, 0, 0, 5, 6]).unwrap();
    let mut metrics = vec![2, 10];
    for tile in [1101u16, 1102] {
        metrics.extend(1u16.to_le_bytes());
        metrics.extend(tile.to_le_bytes());
        metrics.extend([0; 6]);
    }
    std::fs::write(root.join("InterOp/TileMetricsOut.bin"), metrics).unwrap();

    let args = "BASECALLS_DIR=Data/Intensities/BaseCalls LANES=1 READ_STRUCTURE=2T FAKE_FILES=true";
    let args: Vec<&str> = args.split(' ').collect();
    let (code, log) = check(&root, &args);
    assert_eq!(code, Some(1));
    let at = log
        .iter()
        .position(|l| l.contains("Expected tiles"))
        .unwrap();
    let said: Vec<&str> = (log[at + 1..].iter())
        .map(|line| line.strip_prefix("INFO CheckIlluminaDirectory ").unwrap())
        .collect();
    let lane = std::fs::canonicalize(&root).unwrap();
    let lane = lane.join("Data/Intensities/BaseCalls/L001");
    let no_cycle = format!(
        "Missing file for cycle 2 in directory {} for file type .bcl",
        lane.display()
    );
    assert_eq!(
        said,
        [
            "Faking files for Position",
            "Faking files for PF",
            "Could not find a format with available files for the following data types: Position, PF",
            "File type .bcl is missing a file for cycle 1 and tile 1102",
            &no_cycle,
            "Lane 1 FAILED  Total Errors: 4",
            "FAILED! There were 4 in the following lanes: 1",
        ]
    );
    let read = |name: &str| std::fs::read(root.join(name)).unwrap();
    assert_eq!(read("errors.count"), b"4");
    let index = [1101, 1, 1102, 1].map(i32::to_le_bytes).concat();
    assert_eq!(read("Data/Intensities/BaseCalls/L001/s_1.bci"), index);
    let filter = [0, 0, 0, 0, 3, 0, 0, 0, 1, 0, 0, 0, 0];
    assert_eq!(read("Data/Intensities/BaseCalls/L001/s_1.filter"), filter);
    let mut places = [1u32, 1.0f32.to_bits(), 1].map(u32::to_le_bytes).concat();
    places.extend([5.0f32, 5.0, 5.5, 5.5].iter().flat_map(|f| f.to_le_bytes()));
    assert_eq!(read("Data/Intensities/L001/s_1.locs"), places);
    let calls = |name: &str| read(&format!("Data/Intensities/BaseCalls/L001/{name}"));
    assert_eq!(calls("C1.1/s_1_1102.bcl"), [1, 0, 0, 0, 0]);
    assert_eq!(calls("C2.1/s_1_1101.bcl"), [2, 0, 0, 0, 0, 0]);

    let (code, log) = check(&root, &args);
    assert_eq!(code, Some(0), "{log:?}");
    std::fs::remove_dir_all(&root).unwrap();
}

/// `customCommandLineValidation` looks at the directory before the tool logs a line
/// (`CheckIlluminaDirectory.java:348`).
#[test]
fn a_directory_that_is_not_there_is_refused_before_anything_is_logged() {
    let args = [
        "BASECALLS_DIR=/nowhere/at/all",
        "LANES=1",
        "READ_STRUCTURE=2T",
    ];
    let (code, log) = check(&std::env::temp_dir(), &args);
    assert_eq!(code, Some(1));
    // Only the notice of the old syntax goes before it.
    let log = &log[log.iter().rposition(String::is_empty).unwrap() + 1..];
    let refusal = "Exception in thread \"main\" htsjdk.samtools.SAMException: \
                   Directory does not exist: /nowhere/at/all";
    assert_eq!(log, [refusal]);
}
