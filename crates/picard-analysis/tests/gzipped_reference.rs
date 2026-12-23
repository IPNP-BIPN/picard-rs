//! A gzipped reference, which htsjdk inflates by its name (IOUtil.openFileForReading,
//! ReferenceSequenceFileFactory.java:154-172).

mod common;

use std::io::Write;

const REFERENCE: &str = ">chr1 first\nACGTNNNNNN\nACGTACGTAC\n>chr2\nNNACGT\n";
const SAM: &str = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:20\n@SQ\tSN:chr2\tLN:6\n\
    r\t0\tchr1\t11\t60\t4M\t*\t0\t0\tACGA\tIIII\n";

#[test]
fn a_gzipped_reference_gives_what_its_text_does() {
    let dir = std::env::temp_dir().join(format!("picard-rs-gzipped-{}", std::process::id()));
    let run = |kind: &str, bytes: &[u8]| {
        let dir = dir.join(kind);
        std::fs::create_dir_all(&dir).unwrap();
        let file = |name: &str| dir.join(name).display().to_string();
        let reference = file(&format!("ref.{kind}"));
        std::fs::write(&reference, bytes).unwrap();
        std::fs::write(file("in.sam"), SAM).unwrap();
        let dictionary = "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:20\n@SQ\tSN:chr2\tLN:6\n";
        std::fs::write(file("ref.dict"), dictionary).unwrap();
        let run = |binary: &str, output: &str, words: &[&str]| {
            let mut argv = vec![format!("OUTPUT={}", file(output))];
            argv.extend(words.iter().map(|word| word.to_string()));
            let ran = common::run(binary, &argv);
            assert_eq!(ran.code, 0, "{kind} {output}: {}", ran.said);
            let written = std::fs::read_to_string(file(output)).unwrap();
            assert!(!written.is_empty());
            written.replace(&reference, "<ref>")
        };
        let input = format!("INPUT={reference}");
        let sam = format!("INPUT={}", file("in.sam"));
        [
            run(env!("CARGO_BIN_EXE_NormalizeFasta"), "n.fasta", &[&input]),
            run(env!("CARGO_BIN_EXE_NonNFastaSize"), "size.txt", &[&input]),
            run(
                env!("CARGO_BIN_EXE_ScatterIntervalsByNs"),
                "ns.interval_list",
                &[&format!("REFERENCE={reference}")],
            ),
            run(
                env!("CARGO_BIN_EXE_SetNmMdAndUqTags"),
                "tags.sam",
                &[&sam, &format!("REFERENCE_SEQUENCE={reference}")],
            ),
            run(
                env!("CARGO_BIN_EXE_ReorderSam"),
                "reordered.sam",
                &[&sam, &format!("SEQUENCE_DICTIONARY={reference}")],
            ),
        ]
    };
    let mut gzipped = picard_analysis::output::bgzf_writer(Vec::new());
    gzipped.write_all(REFERENCE.as_bytes()).unwrap();
    let gzipped = run("fasta.gz", &gzipped.into_inner().unwrap());
    let plain = run("fasta", REFERENCE.as_bytes());
    assert_eq!(plain[1], "18\n");
    assert_eq!(gzipped, plain);
    std::fs::remove_dir_all(&dir).unwrap();
}
