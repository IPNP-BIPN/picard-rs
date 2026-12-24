//! `FastqToSam` with `USE_SEQUENTIAL_FASTQS`: the files read after the one it is given.

use std::process::Command;

struct Run {
    dir: std::path::PathBuf,
}

impl Run {
    fn new(name: &str, files: &[&str]) -> Run {
        let dir = std::env::temp_dir().join(format!("fastq-{name}-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        for file in files {
            let read = file.split('_').next_back().unwrap().split('.').next();
            let text = format!("@FAKE0{}\nACGT\n+\nIIII\n", read.unwrap());
            std::fs::write(dir.join(file), text).unwrap();
        }
        Run { dir }
    }

    /// The exit code, the last line said and the records' names and flags.
    fn of(self, arguments: &[(&str, &str)]) -> (i32, String, Vec<String>) {
        let output = self.dir.join("out.sam");
        let ran = Command::new(env!("CARGO_BIN_EXE_FastqToSam"))
            .args(arguments.iter().map(|(name, value)| {
                format!("{name}={}", value.replace("{}", self.dir.to_str().unwrap()))
            }))
            .arg("SAMPLE_NAME=s1")
            .arg("USE_SEQUENTIAL_FASTQS=true")
            .arg(format!("OUTPUT={}", output.display()))
            .output()
            .unwrap();
        let written = std::fs::read_to_string(output).unwrap_or_default();
        let said = String::from_utf8(ran.stderr).unwrap();
        let said = said.lines().last().unwrap_or("");
        let said = said.replace(self.dir.to_str().unwrap(), "{}");
        std::fs::remove_dir_all(&self.dir).unwrap();
        let records = written.lines().filter(|line| !line.starts_with('@'));
        let records = records.map(|line| line.split('\t').take(2).collect::<Vec<_>>().join(" "));
        (ran.status.code().unwrap(), said, records.collect())
    }
}

/// `FastqToSamTest.testSequentialFiles`: `getSequentialFileList` (FastqToSam.java) goes on from
/// `_001` while a file is there, and each pair of files is converted in turn.
#[test]
fn the_files_numbered_after_it_are_read_too() {
    let single = [
        "single_R1_001.fastq",
        "single_R1_002.fastq",
        "single_R1_004.fastq",
    ];
    assert_eq!(
        Run::new("single", &single)
            .of(&[("FASTQ", "{}/single_R1_001.fastq")])
            .2,
        ["FAKE0001 4", "FAKE0002 4"]
    );
    let paired = ["p_R1_001.fq", "p_R1_002.fq", "p_R2_001.fq", "p_R2_002.fq"];
    let arguments = [("FASTQ", "{}/p_R1_001.fq"), ("FASTQ2", "{}/p_R2_001.fq")];
    assert_eq!(
        Run::new("paired", &paired).of(&arguments).2,
        ["FAKE0001 77", "FAKE0001 141", "FAKE0002 77", "FAKE0002 141"]
    );
}

/// The two refusals of `FastqToSam.java`, the first for a name in capitals as for any other.
#[test]
fn a_name_without_a_number_or_an_uneven_pair_is_refused() {
    let (code, said, _) = Run::new("name", &["r_001.FASTQ"]).of(&[("FASTQ", "{}/r_001.FASTQ")]);
    assert_eq!(code, 1);
    assert_eq!(
        said,
        "Exception in thread \"main\" picard.PicardException: Could not parse the FASTQ extension \
         (expected '_001' + '[FASTQ, FASTQ_GZ, FQ, FQ_GZ, BFQ]'): {}/r_001.FASTQ"
    );
    let uneven = ["p_R1_001.fq", "p_R1_002.fq", "p_R2_001.fq"];
    let arguments = [("FASTQ", "{}/p_R1_001.fq"), ("FASTQ2", "{}/p_R2_001.fq")];
    let (code, said, _) = Run::new("uneven", &uneven).of(&arguments);
    assert_eq!(code, 1);
    assert_eq!(
        said,
        "Exception in thread \"main\" picard.PicardException: Found 2 files for FASTQ and 1 files \
         for FASTQ2."
    );
}
