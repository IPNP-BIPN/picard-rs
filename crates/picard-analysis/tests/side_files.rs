//! `CREATE_INDEX` and `CREATE_MD5_FILE`: the files beside an output.

mod common;

use std::path::Path;

const SAM: &str = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n\
    r1\t99\tchr1\t100\t60\t4M\t=\t200\t104\tACGT\tIIII\tOQ:Z:5555\n\
    r1\t147\tchr1\t200\t60\t4M\t=\t100\t-104\tACGT\tIIII\tOQ:Z:5555\n";

/// Runs `binary` from `input` to `output` in `dir`, and lists what it left beside the output. A
/// digest is thirty-two digits of the output's bytes, without a newline
/// (Md5CalculatingOutputStream.java:113).
fn beside(binary: &str, dir: &Path, input: &str, output: &str, more: &[&str]) -> Vec<String> {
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
    let stem = output.split('.').next().unwrap();
    let names = std::fs::read_dir(dir).unwrap();
    let mut names: Vec<String> = names
        .map(|entry| entry.unwrap().file_name().into_string().unwrap())
        .filter(|name| name.starts_with(&format!("{stem}.")) && name != output)
        .collect();
    names.sort();
    names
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
    assert_eq!(run("both.bam", &[]), ["both.bai", "both.bam.md5"]);
    assert_eq!(run("text.sam", &[]), ["text.sam.md5"]);
    let refused = ["CREATE_INDEX=false", "CREATE_MD5_FILE=false"];
    assert!(run("alone.bam", &refused).is_empty());
    std::fs::remove_dir_all(&dir).unwrap();
}

/// The tools that do not write through `Output`, which wrote the output alone: those that copy a
/// BAM's blocks, whose index is named otherwise when it is reheadered (BamFileIoUtils.java:173,
/// 219), and SortSam, whose writer takes the digest from the command line
/// (CommandLineProgram.java:237).
#[test]
fn a_copied_or_sorted_bam_has_both_when_asked() {
    let dir = directory("copied");
    let asked = ["CREATE_INDEX=true", "CREATE_MD5_FILE=true"];
    let run = |binary: &str, input: &str, output: &str, more: &[&str]| {
        beside(binary, &dir, input, output, &[more, &asked].concat())
    };
    let sort = env!("CARGO_BIN_EXE_SortSam");
    let sorted = run(sort, "in.sam", "in.bam", &["SORT_ORDER=coordinate"]);
    assert_eq!(sorted, ["in.bai", "in.bam.md5", "in.sam"]);
    let text = run(sort, "in.sam", "text.sam", &["SORT_ORDER=queryname"]);
    assert_eq!(text, ["text.sam.md5"]);

    let gather = env!("CARGO_BIN_EXE_GatherBamFiles");
    let copied = run(gather, "in.bam", "copied.bam", &[]);
    assert_eq!(copied, ["copied.bai", "copied.bam.md5"]);
    let written = run(gather, "in.sam", "written.bam", &[]);
    assert_eq!(written, ["written.bai", "written.bam.md5"]);
    assert!(beside(gather, &dir, "in.bam", "alone.bam", &[]).is_empty());

    let comment = env!("CARGO_BIN_EXE_AddCommentsToBam");
    let commented = run(comment, "in.bam", "commented.bam", &["COMMENT=x"]);
    assert_eq!(commented, ["commented.bam.bai", "commented.bam.md5"]);
    let replace = env!("CARGO_BIN_EXE_ReplaceSamHeader");
    let header = format!("HEADER={}", dir.join("in.sam").display());
    let replaced = run(replace, "in.bam", "replaced.bam", &[&header]);
    assert_eq!(replaced, ["replaced.bam.bai", "replaced.bam.md5"]);
    std::fs::remove_dir_all(&dir).unwrap();
}
