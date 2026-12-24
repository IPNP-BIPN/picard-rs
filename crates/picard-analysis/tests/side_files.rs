//! `CREATE_INDEX` and `CREATE_MD5_FILE`: the files beside an output.

mod common;

use std::io::Read;
use std::path::Path;

const SAM: &str = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n\
    r1\t99\tchr1\t100\t60\t4M\t=\t200\t104\tACGT\tIIII\tOQ:Z:5555\n\
    r1\t147\tchr1\t200\t60\t4M\t=\t100\t-104\tACGT\tIIII\tOQ:Z:5555\n";

/// Runs `binary` from `input` to `output` in `dir`, and lists what it left beside the output. A
/// digest is thirty-two digits of the output's bytes, without a newline
/// (Md5CalculatingOutputStream.java:113).
fn beside(binary: &str, dir: &Path, input: &str, output: &str, more: &[&str]) -> Vec<String> {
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
        assert_eq!(*digest, md5(&std::fs::read(file(output)).unwrap()));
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

fn md5(bytes: &[u8]) -> String {
    let digest = <md5::Md5 as md5::Digest>::digest(bytes);
    digest.iter().map(|b| format!("{b:02x}")).collect()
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

/// Checks that `path` has its digest, which for a gzipped FASTQ is its text's (IOUtil.java:872), and
/// gives the text.
fn digested(path: &Path) -> String {
    let bytes = std::fs::read(path).unwrap();
    let mut text = String::new();
    match path.extension().is_some_and(|e| e == "gz") {
        true => flate2::read::MultiGzDecoder::new(&bytes[..]).read_to_string(&mut text),
        false => (&bytes[..]).read_to_string(&mut text),
    }
    .unwrap();
    let digest = std::fs::read_to_string(format!("{}.md5", path.display())).unwrap();
    assert_eq!(digest, md5(text.as_bytes()), "{}", path.display());
    text
}

/// The two tools that write FASTQ files (SamToFastq.java:200, IlluminaBasecallsToFastq.java:298).
#[test]
fn a_fastq_has_the_digest_of_its_text_when_asked() {
    let dir = directory("fastq");
    let file = |name: &str| dir.join(name).display().to_string();
    let argv = [
        format!("INPUT={}", file("in.sam")),
        format!("FASTQ={}", file("1.fq")),
        format!("SECOND_END_FASTQ={}", file("2.fq.gz")),
    ];
    let to_fastq = env!("CARGO_BIN_EXE_SamToFastq");
    let ran = common::run(to_fastq, &argv);
    assert_eq!(ran.code, 0, "{}", ran.said);
    assert!(!dir.join("1.fq.md5").exists());
    let asked = "CREATE_MD5_FILE=true".to_string();
    let ran = common::run(
        to_fastq,
        &[&argv[..], std::slice::from_ref(&asked)].concat(),
    );
    assert_eq!(ran.code, 0, "{}", ran.said);
    assert_eq!(digested(&dir.join("1.fq")), "@r1/1\nACGT\n+\nIIII\n");
    assert_eq!(digested(&dir.join("2.fq.gz")), "@r1/2\nACGT\n+\nIIII\n");

    let argv = [
        format!("BASECALLS_DIR={}", common::write_run(&dir, 4).display()),
        format!("OUTPUT_PREFIX={}", file("reads")),
        "LANE=1".to_string(),
        "RUN_BARCODE=run".to_string(),
        "READ_STRUCTURE=4T".to_string(),
        "READ_NAME_FORMAT=ILLUMINA".to_string(),
        "COMPRESS_OUTPUTS=true".to_string(),
        asked,
    ];
    let ran = common::run(env!("CARGO_BIN_EXE_IlluminaBasecallsToFastq"), &argv);
    assert_eq!(ran.code, 0, "{}", ran.said);
    assert!(digested(&dir.join("reads.1.fastq.gz")).starts_with("@run:1:"));
    std::fs::remove_dir_all(&dir).unwrap();
}

/// `doWork` closes its writers before it looks for reads without their mate (SamToFastq.java:221-235),
/// so the files are whole when it throws.
#[test]
fn a_missing_mate_leaves_whole_fastq_files() {
    let dir = directory("mate");
    let first = SAM.split_once("r1\t147").unwrap().0;
    std::fs::write(
        dir.join("one.sam"),
        format!("{first}r2\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\n"),
    )
    .unwrap();
    let said = |stringency: &str| {
        let argv = [
            format!("INPUT={}", dir.join("one.sam").display()),
            format!("FASTQ={}", dir.join("1.fq").display()),
            "CREATE_MD5_FILE=true".to_string(),
            format!("VALIDATION_STRINGENCY={stringency}"),
        ];
        let ran = common::run(env!("CARGO_BIN_EXE_SamToFastq"), &argv);
        assert_eq!(digested(&dir.join("1.fq")), "@r2\nACGT\n+\nIIII\n");
        (ran.code, ran.said.lines().last().unwrap().to_string())
    };
    let error = "SAM validation error: ERROR::MATE_NOT_FOUND:Found 1 unpaired mates";
    let thrown =
        format!("Exception in thread \"main\" htsjdk.samtools.SAMFormatException: {error}");
    assert_eq!(said("STRICT"), (1, thrown));
    assert_eq!(said("LENIENT"), (0, format!("Ignoring {error}")));
    std::fs::remove_dir_all(&dir).unwrap();
}

/// The dictionary is begun before the reference is opened, and closed when that throws
/// (CreateSequenceDictionary.java:236-255).
#[test]
fn a_missing_reference_leaves_an_empty_dictionary() {
    let dir = directory("dictionary");
    let argv = [
        format!("REFERENCE={}", dir.join("none.fasta").display()),
        format!("OUTPUT={}", dir.join("none.dict").display()),
        "CREATE_MD5_FILE=true".to_string(),
    ];
    let ran = common::run(env!("CARGO_BIN_EXE_CreateSequenceDictionary"), &argv);
    assert_eq!(ran.code, 1);
    let opening = "htsjdk.samtools.SAMException: Error opening file: ";
    assert!(ran.said.contains(opening), "{}", ran.said);
    assert_eq!(digested(&dir.join("none.dict")), "");
    std::fs::remove_dir_all(&dir).unwrap();
}
