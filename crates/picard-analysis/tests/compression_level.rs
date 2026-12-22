//! `samjdk.compression_level` is what `COMPRESSION_LEVEL` is until the command line sets it, as it is
//! for Picard, which GATK runs with the property at 2.

use std::path::Path;
use std::process::Command;

fn run(binary: &str, args: &str, property: Option<&str>, dir: &Path) {
    let mut command = Command::new(binary);
    command.env_remove("samjdk.compression_level");
    if let Some(level) = property {
        command.env("samjdk.compression_level", level);
    }
    let out = command.args(args.split(' ')).current_dir(dir).output();
    let out = out.expect("it runs");
    let said = String::from_utf8_lossy(&out.stderr);
    assert!(out.status.success(), "{args} {property:?}: {said}");
}

#[test]
fn the_property_is_the_default_of_the_argument() {
    let dir = std::env::temp_dir().join(format!("compression-level-{}", std::process::id()));
    std::fs::create_dir_all(&dir).expect("a directory");
    let mut sam = String::from("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100000\n");
    sam += "@RG\tID:a\tSM:s\tLB:l\n";
    for read in 0..2000 {
        let bases: String = (0..100)
            .map(|at| char::from(b"ACGT"[(read * 7 + at * at) % 4]))
            .collect();
        let (place, qualities) = (1 + read * 10, "FGH".repeat(33) + "#");
        sam += &format!(
            "r{read}\t0\tchr1\t{place}\t60\t100M\t*\t0\t0\t{bases}\t{qualities}\tRG:Z:a\n"
        );
    }
    std::fs::write(dir.join("in.sam"), sam).expect("written");

    let sort = |args: &str, property| {
        let args = format!("I=in.sam O=o.bam SO=queryname{args}");
        run(env!("CARGO_BIN_EXE_SortSam"), &args, property, &dir);
        std::fs::read(dir.join("o.bam")).expect("a BAM")
    };
    let (two, five) = (
        sort(" COMPRESSION_LEVEL=2", None),
        sort(" COMPRESSION_LEVEL=5", None),
    );
    assert!(two != five);
    assert!(sort("", None) == five);
    assert!(sort("", Some("2")) == two);
    assert!(sort(" COMPRESSION_LEVEL=5", Some("2")) == five);
    assert!(sort("", Some("ten")) == five);

    let mark = env!("CARGO_BIN_EXE_MarkDuplicates");
    run(mark, "I=in.sam O=o.bam M=m.txt", Some("2"), &dir);
    let metrics = std::fs::read_to_string(dir.join("m.txt")).expect("the metrics");
    let line = metrics.lines().nth(1).expect("the command line");
    assert!(line.contains(" COMPRESSION_LEVEL=2 "), "{line}");
    let _ = std::fs::remove_dir_all(&dir);
}
