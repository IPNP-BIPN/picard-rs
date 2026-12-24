//! Conformance for the Illumina binary formats and `ExtractIlluminaBarcodes` against Picard 3.4.0.
//!
//! Goldens from `tools/illumina-conformance/`: the directory check and the barcodes, both over a
//! basecalls directory written byte by byte by the same fixture writer. The barcodes are
//! `ExtractIlluminaBarcodesDump` replayed through the port's `ExtractIlluminaBarcodes` binary.
//!
//! # What this suite is for
//!
//!  * **the read structure cutting the same cycles into different segments**;
//!  * **the barcode match being two tests, so equidistant barcodes match neither**;
//!  * **a quality floor turning a base into a no-call rather than a mismatch**;
//!  * **and the metrics counting PF apart from the rest.**

use std::io::Read;

mod common;

use common::{run, table, write_run, written, Dump};
use picard_analysis::illumina_files::{
    parse_read_structure, segment_cycles, total_cycles, SegmentKind,
};

fn corpus(name: &str) -> String {
    let path =
        std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join(format!("tests/data/{name}.txt.gz"));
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

/// The read structure cuts the cycles, and the golden's cases are its arithmetic.
#[test]
fn the_read_structure_cuts_the_cycles() {
    let four = parse_read_structure("4T").expect("a structure");
    assert_eq!(total_cycles(&four), 4);
    assert_eq!(segment_cycles(&four), vec![vec![1, 2, 3, 4]]);

    let two_and_two = parse_read_structure("2T2T").expect("a structure");
    assert_eq!(segment_cycles(&two_and_two), vec![vec![1, 2], vec![3, 4]]);

    let barcoded = parse_read_structure("2T2B").expect("a structure");
    assert_eq!(barcoded[1].kind, SegmentKind::Barcode);
    let skipped = parse_read_structure("2T2S").expect("a structure");
    assert_eq!(skipped[1].kind, SegmentKind::Skip);

    // A longer structure asks for more cycles than the fixture has, which is what the directory
    // check refuses: `more-cycles-than-there-are` is a failure and `3T` over the same files is not.
    let text = corpus("check_illumina_directory");
    assert_eq!(
        field(&text, "code", "a-complete-directory").as_deref(),
        Some("0")
    );
    assert_eq!(
        field(&text, "code", "more-cycles-than-there-are").as_deref(),
        Some("1")
    );
    assert_eq!(
        total_cycles(&parse_read_structure("6T").expect("a structure")),
        6
    );
    assert_eq!(
        field(&text, "code", "a-missing-cycle-not-asked-for").as_deref(),
        Some("0")
    );
    assert_eq!(
        total_cycles(&parse_read_structure("3T").expect("a structure")),
        3
    );
    // And a letter the reference does not know is not a structure at all.
    assert!(parse_read_structure("4X").is_none());
    assert!(parse_read_structure("T").is_none());
}

/// `ExtractIlluminaBarcodesDump.run`: the barcodes as `sequence name library` rows.
fn barcodes(dump: &mut Dump, case: &str, rows: &[[&str; 3]], extra: &[&str]) {
    let dir = dump.dir();
    let basecalls = write_run(&dir.join("run"), 4);
    let metrics = dir.join("metrics.txt");
    let out = dir.join("out");
    std::fs::create_dir_all(&out).unwrap();
    let mut argv = vec![
        format!("BASECALLS_DIR={}", basecalls.display()),
        "LANE=1".to_string(),
        format!("METRICS_FILE={}", metrics.display()),
        format!("OUTPUT_DIR={}", out.display()),
    ];
    argv.extend(extra.iter().map(|argument| argument.to_string()));
    if !extra
        .iter()
        .any(|argument| argument.starts_with("READ_STRUCTURE="))
    {
        argv.push("READ_STRUCTURE=2T2B".to_string());
    }
    if !rows.is_empty() {
        let file = dir.join("barcodes.tsv");
        let mut text = String::from("barcode_sequence_1\tbarcode_name\tlibrary_name\n");
        for row in rows {
            text.push_str(&format!("{}\n", row.join("\t")));
        }
        std::fs::write(&file, text).unwrap();
        argv.push(format!("BARCODE_FILE={}", file.display()));
    }
    let ran = run(env!("CARGO_BIN_EXE_ExtractIlluminaBarcodes"), &argv);
    if dump.failed(case, &dir, &ran, false) {
        return;
    }
    dump.emit("metrics", case, &table(&metrics));
    let files = written(&out);
    dump.emit("files", case, &files.join(" "));
    for file in files {
        let bytes = std::fs::read(out.join(&file)).unwrap();
        let mut text = String::new();
        if bytes.starts_with(&[0x1f, 0x8b]) {
            flate2::read::GzDecoder::new(&bytes[..])
                .read_to_string(&mut text)
                .unwrap();
        } else {
            text = String::from_utf8(bytes).unwrap();
        }
        dump.emit("barcodes", &format!("{case}.{file}"), &text);
    }
}

/// `ExtractIlluminaBarcodesTest.testNonWritableOutputFile`: what Picard logs and returns, here for
/// a tile whose file is a directory (ExtractIlluminaBarcodes.java:388 and :216).
#[test]
fn a_tile_that_cannot_be_written_ends_the_run_without_metrics() {
    let dir = std::env::temp_dir().join(format!("picard-rs-eib-{}", std::process::id()));
    let basecalls = write_run(&dir.join("run"), 4);
    let metrics = dir.join("metrics.txt");
    std::fs::create_dir(basecalls.join("s_1_1101_barcode.txt")).unwrap();
    let ran = run(
        env!("CARGO_BIN_EXE_ExtractIlluminaBarcodes"),
        &[
            format!("BASECALLS_DIR={}", basecalls.display()),
            "LANE=1".to_string(),
            "READ_STRUCTURE=2T2B".to_string(),
            "BARCODE=AG".to_string(),
            format!("METRICS_FILE={}", metrics.display()),
        ],
    );
    assert_eq!(ran.code, 4, "{}", ran.said);
    for line in [
        "\tExtractIlluminaBarcodes\tError processing tile 1101\nhtsjdk.samtools.SAMException: \
         Error opening file for writing: file:///",
        "\tExtractIlluminaBarcodes\tAbandoning metrics calculation because one or more \
         PerTileBarcodeExtractors failed.\n",
    ] {
        assert!(ran.said.contains(line), "{}", ran.said);
    }
    assert!(!metrics.exists());
    std::fs::remove_dir_all(&dir).ok();
}

/// Every barcode case of the golden, run through the binary.
#[test]
fn the_barcodes_are_the_goldens() {
    let mut dump = Dump::new("extract_illumina_barcodes");
    // The fixture's four clusters carry `AG`, `AG`, `CT` and `CT` in cycles three and four.
    let two = [["AG", "first", "libraryA"], ["CT", "second", "libraryB"]];
    let equidistant = [["AA", "first", "libraryA"], ["GG", "second", "libraryB"]];
    let near = [["AT", "near", "libraryA"]];
    barcodes(&mut dump, "two-barcodes", &two, &[]);
    barcodes(&mut dump, "one-barcode", &[two[0]], &[]);
    barcodes(
        &mut dump,
        "a-barcode-nobody-has",
        &[["TT", "absent", "libraryC"]],
        &[],
    );
    barcodes(&mut dump, "one-mismatch-allowed", &near, &[]);
    barcodes(
        &mut dump,
        "no-mismatch-allowed",
        &near,
        &["MAX_MISMATCHES=0"],
    );
    barcodes(&mut dump, "two-equidistant-barcodes", &equidistant, &[]);
    barcodes(
        &mut dump,
        "two-equidistant-barcodes-with-no-delta",
        &equidistant,
        &["MIN_MISMATCH_DELTA=0"],
    );
    barcodes(
        &mut dump,
        "a-quality-floor-below-the-bases",
        &two,
        &["MINIMUM_BASE_QUALITY=10"],
    );
    barcodes(
        &mut dump,
        "a-quality-floor-above-the-bases",
        &two,
        &["MINIMUM_BASE_QUALITY=40"],
    );
    barcodes(
        &mut dump,
        "a-barcode-of-the-wrong-length",
        &[["AGT", "long", "libraryA"]],
        &[],
    );
    barcodes(
        &mut dump,
        "barcodes-without-a-file",
        &[],
        &["BARCODE=AG", "BARCODE=CT"],
    );
    dump.check("extract_illumina_barcodes");
}
