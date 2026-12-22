//! `RevertOriginalBaseQualitiesAndAddMateCigar`: the files beside its output.

use std::process::Command;

/// The tool's constructor sets `CREATE_INDEX` and `CREATE_MD5_FILE`
/// (RevertOriginalBaseQualitiesAndAddMateCigar.java:64), so both files are written unless the
/// command line says no, and the digest is thirty-two digits without a newline
/// (Md5CalculatingOutputStream.java:113).
#[test]
fn the_index_and_the_digest_are_written_unless_refused() {
    let dir = std::env::temp_dir().join(format!("revert-side-files-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let file = |name: &str| dir.join(name).display().to_string();
    std::fs::write(
        file("in.sam"),
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n\
         r1\t99\tchr1\t100\t60\t4M\t=\t200\t104\tACGT\tIIII\tOQ:Z:5555\n\
         r1\t147\tchr1\t200\t60\t4M\t=\t100\t-104\tACGT\tIIII\tOQ:Z:5555\n",
    )
    .unwrap();
    let run = |output: &str, arguments: &[&str]| {
        let ran = Command::new(env!(
            "CARGO_BIN_EXE_RevertOriginalBaseQualitiesAndAddMateCigar"
        ))
        .arg(format!("INPUT={}", file("in.sam")))
        .arg(format!("OUTPUT={}", file(output)))
        .args(arguments)
        .output()
        .unwrap();
        assert!(ran.status.success(), "{ran:?}");
        let digest = std::fs::read_to_string(file(&format!("{output}.md5"))).ok();
        let index = std::path::Path::new(&file(&output.replace(".bam", ".bai"))).exists();
        (digest, index)
    };
    let digest = |name: &str| -> String {
        use md5::Digest;
        let bytes = std::fs::read(file(name)).unwrap();
        md5::Md5::digest(bytes)
            .iter()
            .map(|b| format!("{b:02x}"))
            .collect()
    };
    assert_eq!(run("both.bam", &[]), (Some(digest("both.bam")), true));
    assert_eq!(run("text.sam", &[]).0, Some(digest("text.sam")));
    assert_eq!(
        run(
            "alone.bam",
            &["CREATE_INDEX=false", "CREATE_MD5_FILE=false"]
        ),
        (None, false)
    );
    std::fs::remove_dir_all(&dir).unwrap();
}
