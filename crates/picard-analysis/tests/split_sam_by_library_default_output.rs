//! `OUTPUT` is `new File(".").getAbsoluteFile()` when it is not given, SplitSamByLibrary.java:110:
//! Picard's `SplitSamByLibraryTest.basicPositiveTest` finds its files in the working directory.

mod common;

#[test]
fn the_libraries_are_written_where_the_tool_runs() {
    let dir = std::env::temp_dir().join(format!("by-library-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let input = "@HD\tVN:1.6\tSO:queryname\n@SQ\tSN:chr1\tLN:1000\n\
                 @RG\tID:0\tSM:s\tLB:a\n@RG\tID:1\tSM:s\n\
                 r\t0\tchr1\t1\t60\t4M\t*\t0\t0\tACGT\tIIII\tRG:Z:0\n\
                 s\t0\tchr1\t2\t60\t4M\t*\t0\t0\tACGT\tIIII\tRG:Z:1\n";
    std::fs::write(dir.join("in.txt"), input).unwrap();
    let ran = std::process::Command::new(env!("CARGO_BIN_EXE_SplitSamByLibrary"))
        .args(["INPUT=in.txt", "QUIET=true"])
        .current_dir(&dir)
        .output()
        .unwrap();
    assert!(
        ran.status.success(),
        "{}",
        String::from_utf8_lossy(&ran.stderr)
    );
    assert_eq!(common::written(&dir), ["a.sam", "in.txt", "unknown.sam"]);
    std::fs::remove_dir_all(&dir).unwrap();
}
