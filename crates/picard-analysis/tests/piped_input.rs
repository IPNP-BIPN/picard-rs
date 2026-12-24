//! An input that is not a file: a pipe gives its bytes once, and Picard's tools read it so.

use std::io::Write;
use std::path::Path;
use std::process::{Command, Stdio};

const SAM: &str = "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:1000\n\
    r2\t0\tchr1\t200\t60\t4M\t*\t0\t0\tACGT\tIIII\n\
    r1\t0\tchr1\t100\t60\t4M\t*\t0\t0\tACGT\tIIII\n";

/// Sorts what `input` names, `piped` being given on standard input.
fn sort(dir: &Path, input: &str, piped: &[u8], output: &str) -> Vec<u8> {
    let copies = dir.join("tmp");
    let output = dir.join(output);
    let mut ran = Command::new(env!("CARGO_BIN_EXE_SortSam"))
        .arg(format!("INPUT={input}"))
        .arg(format!("OUTPUT={}", output.display()))
        .arg("SORT_ORDER=coordinate")
        .arg(format!("TMP_DIR={}", copies.display()))
        .stdin(Stdio::piped())
        .spawn()
        .unwrap();
    ran.stdin.take().unwrap().write_all(piped).unwrap();
    assert!(ran.wait().unwrap().success());
    assert_eq!(std::fs::read_dir(&copies).unwrap().count(), 0);
    std::fs::read(output).unwrap()
}

#[test]
fn a_pipe_is_read_as_the_file_it_holds() {
    let dir = std::env::temp_dir().join(format!("picard-rs-piped-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let sam = dir.join("in.sam");
    std::fs::write(&sam, SAM).unwrap();
    let sam = sam.display().to_string();
    let bam = sort(&dir, &sam, b"", "sorted.bam");
    for output in ["1.sam", "2.bam"] {
        let expected = sort(&dir, &sam, b"", output);
        for piped in [SAM.as_bytes(), &bam] {
            assert!(
                sort(&dir, "/dev/stdin", piped, output) == expected,
                "{output}"
            );
        }
    }
    std::fs::remove_dir_all(&dir).unwrap();
}
