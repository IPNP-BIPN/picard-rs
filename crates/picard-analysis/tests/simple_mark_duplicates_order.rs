//! `SimpleMarkDuplicatesWithMateCigar`: the order its writer, which is not presorted, puts records in.

use std::process::Command;

/// `SAMRecordCoordinateComparator` breaks a tie on the name, then on the flags
/// (SAMRecordCoordinateComparator.java:60), and the writer sorts what the marking has flagged
/// (SimpleMarkDuplicatesWithMateCigar.java:111): the end marked a duplicate falls behind its mate.
/// The reads are those of Picard's `testMappedPairAndMappedFragmentAndMatePairSecondUnmapped`, cut
/// short, and the order is the one Picard 3.5.0 writes them in.
#[test]
fn a_marked_read_is_written_after_its_unmapped_mate() {
    let dir = std::env::temp_dir().join(format!("simple-md-order-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let file = |name: &str| dir.join(name).display().to_string();
    std::fs::write(
        file("in.sam"),
        "@HD\tVN:1.6\tSO:coordinate\n\
         @SQ\tSN:chr2\tLN:200000000\n\
         @RG\tID:1\tSM:FREE_SAMPLE\tPL:ILLUMINA\n\
         READ0\t73\tchr2\t10040\t255\t76M\t=\t10040\t0\t*\t*\tRG:Z:1\n\
         READ0\t133\tchr2\t10040\t0\t*\t=\t10040\t0\t*\t*\tMC:Z:76M\tRG:Z:1\tMQ:i:255\n\
         READ1\t163\tchr2\t10040\t255\t65M11S\t=\t10189\t184\t*\t*\tMC:Z:41S35M\tRG:Z:1\tMQ:i:255\n\
         READ2\t0\tchr2\t10040\t255\t76M\t*\t0\t0\t*\t*\tRG:Z:1\n\
         READ1\t83\tchr2\t10189\t255\t41S35M\t=\t10040\t-184\t*\t*\tMC:Z:65M11S\tRG:Z:1\tMQ:i:255\n",
    )
    .unwrap();
    let ran = Command::new(env!("CARGO_BIN_EXE_SimpleMarkDuplicatesWithMateCigar"))
        .arg(format!("INPUT={}", file("in.sam")))
        .arg(format!("OUTPUT={}", file("out.sam")))
        .arg(format!("METRICS_FILE={}", file("metrics.txt")))
        .arg("DUPLICATE_SCORING_STRATEGY=TOTAL_MAPPED_REFERENCE_LENGTH")
        .output()
        .unwrap();
    assert!(ran.status.success(), "{ran:?}");
    let written = std::fs::read_to_string(file("out.sam")).unwrap();
    std::fs::remove_dir_all(&dir).unwrap();
    let records: Vec<Vec<&str>> = written
        .lines()
        .filter(|line| !line.starts_with('@'))
        .map(|line| line.split('\t').take(2).collect())
        .collect();
    assert_eq!(
        records,
        [
            ["READ0", "133"],
            ["READ0", "1097"],
            ["READ1", "163"],
            ["READ2", "1024"],
            ["READ1", "83"],
        ]
    );
}
