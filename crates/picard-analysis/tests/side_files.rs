//! `CREATE_INDEX` and `CREATE_MD5_FILE`: the files beside an output.

mod common;

use std::path::Path;

const SAM: &str = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n\
    r1\t99\tchr1\t100\t60\t4M\t=\t200\t104\tACGT\tIIII\tOQ:Z:5555\n\
    r1\t147\tchr1\t200\t60\t4M\t=\t100\t-104\tACGT\tIIII\tOQ:Z:5555\n";

/// Runs `binary` from `input` to `output` in `dir`, and says whether each of the two is there. The
/// digest is thirty-two digits of the output's bytes, without a newline
/// (Md5CalculatingOutputStream.java:113).
fn beside(binary: &str, dir: &Path, input: &str, output: &str, more: &[&str]) -> (bool, bool) {
    use md5::Digest;
    let file = |name: &str| dir.join(name).display().to_string();
    let mut argv = vec![
        format!("INPUT={}", file(input)),
        format!("OUTPUT={}", file(output)),
    ];
    argv.extend(more.iter().map(|a| a.to_string()));
    let ran = common::run(binary, &argv);
    assert_eq!(ran.code, 0, "{}", ran.said);
    let digest = std::fs::read_to_string(file(&format!("{output}.md5"))).ok();
    if let Some(digest) = &digest {
        let bytes = md5::Md5::digest(std::fs::read(file(output)).unwrap());
        let expected: String = bytes.iter().map(|b| format!("{b:02x}")).collect();
        assert_eq!(*digest, expected);
    }
    let index = file(&output.replace(".bam", ".bai"));
    (
        digest.is_some(),
        index != file(output) && Path::new(&index).exists(),
    )
}

fn directory(name: &str) -> std::path::PathBuf {
    let dir = std::env::temp_dir().join(format!("side-files-{name}-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    std::fs::write(dir.join("in.sam"), SAM).unwrap();
    dir
}

/// The tool's constructor sets both (RevertOriginalBaseQualitiesAndAddMateCigar.java:64), so they
/// are written unless the command line says no.
#[test]
fn reverting_the_original_qualities_writes_both_unless_refused() {
    let dir = directory("revert");
    let run = |output: &str, more: &[&str]| {
        let tool = env!("CARGO_BIN_EXE_RevertOriginalBaseQualitiesAndAddMateCigar");
        beside(tool, &dir, "in.sam", output, more)
    };
    assert_eq!(run("both.bam", &[]), (true, true));
    assert!(run("text.sam", &[]).0);
    let refused = ["CREATE_INDEX=false", "CREATE_MD5_FILE=false"];
    assert_eq!(run("alone.bam", &refused), (false, false));
    std::fs::remove_dir_all(&dir).unwrap();
}

/// The tools that do not write through `Output`, which wrote the output alone: the two that copy a
/// BAM's blocks (AddCommentsToBam.java:69, GatherBamFiles.java:106) and SortSam, whose writer
/// takes the digest from the command line (CommandLineProgram.java:237).
#[test]
fn a_copied_or_sorted_bam_has_both_when_asked() {
    let dir = directory("copied");
    let asked = ["CREATE_INDEX=true", "CREATE_MD5_FILE=true"];
    let sort = env!("CARGO_BIN_EXE_SortSam");
    let coordinate = ["SORT_ORDER=coordinate", asked[0], asked[1]];
    let sorted = beside(sort, &dir, "in.sam", "in.bam", &coordinate);
    assert_eq!(sorted, (true, true));
    assert!(
        beside(
            sort,
            &dir,
            "in.sam",
            "text.sam",
            &["SORT_ORDER=queryname", asked[1]]
        )
        .0
    );
    let gather = env!("CARGO_BIN_EXE_GatherBamFiles");
    assert_eq!(
        beside(gather, &dir, "in.bam", "copied.bam", &asked),
        (true, true)
    );
    assert_eq!(
        beside(gather, &dir, "in.sam", "written.bam", &asked),
        (true, true)
    );
    assert_eq!(
        beside(gather, &dir, "in.bam", "alone.bam", &[]),
        (false, false)
    );
    let comment = env!("CARGO_BIN_EXE_AddCommentsToBam");
    let commented = ["COMMENT=x", asked[0], asked[1]];
    assert_eq!(
        beside(comment, &dir, "in.bam", "commented.bam", &commented),
        (true, true)
    );
    std::fs::remove_dir_all(&dir).unwrap();
}
