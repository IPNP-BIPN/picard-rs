//! `CollectMultipleMetrics` under every `METRIC_ACCUMULATION_LEVEL`, against Picard 3.5.0.
//!
//! `makeInstance` hands the levels to AlignmentSummary, InsertSize, GcBias and RnaSeq, and to
//! no other program, so each of those writes a row per sample, library and read group. The
//! fixture is a SAM with two samples, three libraries and four read groups. The golden is
//! Picard's output for the default programs plus GcBias, QualityYield and SequencingArtifact,
//! with the `#` lines removed.

use std::io::Read;

fn unescape(text: &str) -> String {
    let mut out = String::with_capacity(text.len());
    let mut chars = text.chars();
    while let Some(c) = chars.next() {
        if c != '\\' {
            out.push(c);
            continue;
        }
        match chars.next() {
            Some('n') => out.push('\n'),
            Some('t') => out.push('\t'),
            Some(other) => out.push(other),
            None => {}
        }
    }
    out
}

/// Each `kind` row of the golden, as (name, text).
fn rows(kind: &str) -> Vec<(String, String)> {
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/data/collect_multiple_metrics_levels.txt.gz");
    let mut text = String::new();
    flate2::read::GzDecoder::new(std::fs::File::open(path).expect("the golden"))
        .read_to_string(&mut text)
        .expect("the golden decompresses");
    text.lines()
        .filter_map(|line| {
            let mut fields = line.splitn(3, '\t');
            (fields.next()? == kind)
                .then(|| Some((fields.next()?.to_string(), unescape(fields.next()?))))?
        })
        .collect()
}

#[test]
fn every_level_reaches_every_program_picard_hands_it_to() {
    writes_the_golden(
        "asked",
        &[
            "METRIC_ACCUMULATION_LEVEL=ALL_READS",
            "METRIC_ACCUMULATION_LEVEL=SAMPLE",
            "METRIC_ACCUMULATION_LEVEL=LIBRARY",
            "METRIC_ACCUMULATION_LEVEL=READ_GROUP",
        ],
    );
}

/// `makeInstance` hands every program the one set, so a level that an extra argument adds for the
/// third program reaches the first (CollectMultipleMetrics.java:740 and 751), as the replay of
/// `CollectMultipleMetricsTest.testAlignmentSummaryViaMultipleMetrics` shows.
#[test]
fn a_level_given_to_one_program_reaches_the_others() {
    writes_the_golden(
        "extra",
        &[
            "EXTRA_ARGUMENT=CollectInsertSizeMetrics::METRIC_ACCUMULATION_LEVEL=SAMPLE",
            "EXTRA_ARGUMENT=CollectInsertSizeMetrics::METRIC_ACCUMULATION_LEVEL=LIBRARY",
            "EXTRA_ARGUMENT=CollectInsertSizeMetrics::METRIC_ACCUMULATION_LEVEL=READ_GROUP",
        ],
    );
}

fn writes_the_golden(name: &str, levels: &[&str]) {
    let dir = std::env::temp_dir().join(format!("cmm-levels-{name}-{}", std::process::id()));
    std::fs::create_dir_all(&dir).expect("a scratch directory");
    for (name, text) in rows("input") {
        std::fs::write(dir.join(name), text).expect("the fixture");
    }
    let status = std::process::Command::new(env!("CARGO_BIN_EXE_CollectMultipleMetrics"))
        .current_dir(&dir)
        .args([
            "I=in.sam",
            "O=m",
            "R=ref.fasta",
            "PROGRAM=CollectGcBiasMetrics",
            "PROGRAM=CollectQualityYieldMetrics",
            "PROGRAM=CollectSequencingArtifactMetrics",
        ])
        .args(levels)
        .output()
        .expect("the tool runs");
    assert!(status.status.success(), "{status:?}");
    let expected = rows("metrics");
    assert_eq!(expected.len(), 13);
    for (extension, want) in expected {
        let got = std::fs::read_to_string(dir.join(format!("m{extension}")))
            .unwrap_or_else(|e| panic!("m{extension}: {e}"));
        let got: String = got
            .split_inclusive('\n')
            .filter(|line| !line.starts_with('#'))
            .collect();
        assert_eq!(got, want, "m{extension}");
    }
    // InsertSize's read-group rows are the bug this guards; the golden holds them too.
    let insert_size = std::fs::read_to_string(dir.join("m.insert_size_metrics")).expect("written");
    assert!(insert_size
        .lines()
        .any(|line| line.ends_with("\tS2\tL3\trg4.unit")));
    std::fs::remove_dir_all(&dir).ok();
}
