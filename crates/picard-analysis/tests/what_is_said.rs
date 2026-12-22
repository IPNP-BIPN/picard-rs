//! What a tool says of a read, and how often, is what Picard says of it, whichever way the port has
//! read it: some of its bytes only, on several threads, or a second time.

use std::path::{Path, PathBuf};
use std::process::Command;

const BASES: &str = "ACGTTGCAAC";

fn run(dir: &Path, tool: &str, args: &str) -> (bool, String) {
    let out = Command::new(tool)
        .args(args.split(' '))
        .current_dir(dir)
        .output()
        .expect("it runs");
    let said = String::from_utf8_lossy(&out.stderr).into_owned();
    (out.status.success(), said)
}

/// A directory of the test's own, with `ref.fa`.
fn scratch(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("{name}-{}", std::process::id()));
    std::fs::create_dir_all(&dir).expect("a directory");
    let write = |name: &str, text: &str| std::fs::write(dir.join(name), text).expect("written");
    write("ref.fa", &format!(">chr1\n{}\n", BASES.repeat(20)));
    write("ref.fa.fai", "chr1\t200\t6\t200\t201\n");
    write("ref.dict", "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:200\n");
    dir
}

/// The line of a read.
fn read(name: &str, flags: u16, place: &str, tags: &str) -> String {
    let qualities = "I".repeat(BASES.len());
    format!("{name}\t{flags}\t{place}\t{BASES}\t{qualities}\t{tags}")
}

/// `name.sam`, of these lines.
fn sam(dir: &Path, name: &str, order: &str, lines: &[&str]) {
    let text = format!(
        "@HD\tVN:1.6\tSO:{order}\n@SQ\tSN:chr1\tLN:200\n@RG\tID:a\tSM:s\n{}\n",
        lines.join("\n")
    );
    std::fs::write(dir.join(format!("{name}.sam")), text).expect("written");
}

/// `name.bam`, of these lines.
fn bam(dir: &Path, name: &str, order: &str, lines: &[&str]) {
    sam(dir, name, order, lines);
    let args = format!("I={name}.sam O={name}.bam VALIDATION_STRINGENCY=SILENT");
    let (done, said) = run(dir, env!("CARGO_BIN_EXE_SamFormatConverter"), &args);
    assert!(done, "{said}");
}

/// A refusal that shows a read shows it as `SAMRecord.toString()` does: with every tag it has, and as
/// the tool has changed it by then.
#[test]
fn a_refusal_shows_the_read_as_it_is_by_then() {
    let dir = scratch("refusals");
    let interval = "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:200\nchr1\t100\t120\t+\tx\n";
    std::fs::write(dir.join("far.interval_list"), interval).expect("written");

    // For each of its groups.
    let first = |group: &str| read("r1", 99, "chr1\t11\t60\t10M\t=\t41\t40", group);
    let second = |group: &str| read("r1", 147, "chr1\t41\t60\t10M\t=\t11\t-40", group);
    let (old, new) = ("RG:Z:a\tXX:Z:kept", "RG:Z:1\tXX:Z:kept");
    bam(&dir, "pair", "unsorted", &[&first(old), &second(old)]);
    let hit = read("r1", 65, "chr1\t11\t30\t10M\t=\t31\t0", "AS:i:40\tXS:i:12");
    bam(&dir, "aligned", "queryname", &[&hit]);
    let unmapped = read("r1", 4, "*\t0\t0\t*\t*\t0\t0", "RG:Z:a");
    bam(&dir, "unmapped", "queryname", &[&unmapped]);

    let refused = [
        // It is sorted with its new group.
        (
            env!("CARGO_BIN_EXE_AddOrReplaceReadGroups"),
            "I=pair.bam O=out.bam LB=l PL=p PU=u SM=s SO=duplicate",
            format!("Mate CIGAR (Tag MC) not found: {}\n", second(new)),
        ),
        (
            env!("CARGO_BIN_EXE_SortSam"),
            "I=pair.bam O=out.bam SO=duplicate",
            format!("Mate CIGAR (Tag MC) not found: {}\n", second(old)),
        ),
        (
            env!("CARGO_BIN_EXE_FilterSamReads"),
            "I=pair.bam O=out.bam FILTER=includePairedIntervals INTERVAL_LIST=far.interval_list \
             SO=coordinate",
            format!("Mate CIGAR (Tag MC) not found:{}\n", first(old)),
        ),
        (
            env!("CARGO_BIN_EXE_MergeBamAlignment"),
            "UNMAPPED=unmapped.bam ALIGNED=aligned.bam O=out.bam R=ref.fa",
            format!("getFragment called for paired read: {hit}\n"),
        ),
    ];
    for (tool, args, message) in refused {
        let (done, said) = run(&dir, tool, args);
        assert!(!done && said.contains(&message), "{tool}: {said}");
    }
    std::fs::remove_dir_all(&dir).expect("removed");
}

/// At `LENIENT` every fault is printed where the reader comes to it, whoever has decoded the read.
#[test]
fn a_fault_is_said_once_and_in_its_place() {
    let dir = scratch("faults");
    let off_the_end = |name: &str| read(name, 0, "chr1\t196\t30\t10M\t*\t0\t0", "RG:Z:a");
    let proper = read("r1", 2, "chr1\t196\t30\t4M6S\t*\t0\t0", "RG:Z:a");
    let reads = [&off_the_end("r0"), &proper, &off_the_end("r2")];
    bam(&dir, "in", "coordinate", &reads.map(String::as_str));
    let cigar = "CIGAR_MAPS_OFF_REFERENCE:Read name";
    let end = "Read CIGAR M operator maps off end of reference";
    let faults = [
        format!("{cigar} r0, {end}"),
        "INVALID_FLAG_PROPER_PAIR:Record 2, Read name r1, Proper pair flag should not be set for \
         unpaired read."
            .to_string(),
        format!("{cigar} r2, {end}"),
    ];
    let faults = faults.map(|fault| format!("Ignoring SAM validation error: ERROR::{fault}"));
    for (tool, args) in [
        (env!("CARGO_BIN_EXE_CleanSam"), "O=out.bam"),
        (env!("CARGO_BIN_EXE_SortSam"), "O=out.bam SO=queryname"),
        (
            env!("CARGO_BIN_EXE_CollectQualityYieldMetrics"),
            "O=out.txt",
        ),
        (env!("CARGO_BIN_EXE_SamToFastq"), "FASTQ=out.fastq"),
    ] {
        let args = format!("I=in.bam {args} VALIDATION_STRINGENCY=LENIENT");
        let (done, said) = run(&dir, tool, &args);
        let warned = |line: &&str| line.starts_with("Ignoring SAM validation error: ");
        let warnings: Vec<_> = said.lines().filter(warned).collect();
        assert!(done && warnings == faults, "{tool}: {said}");
    }
    std::fs::remove_dir_all(&dir).expect("removed");
}

/// What `MergeBamAlignment` is given: `merged.bam` has a read to say something of, and `refused.bam`
/// one that is refused as well.
fn to_merge(dir: &Path) {
    let unmapped = ["r0", "r1"].map(|name| read(name, 4, "*\t0\t0\t*\t*\t0\t0", "RG:Z:a"));
    bam(dir, "unmapped", "queryname", &[&unmapped[0], &unmapped[1]]);
    let off_the_end = read("r0", 0, "chr1\t196\t30\t10M\t*\t0\t0", "AS:i:40");
    let paired = read("r1", 65, "chr1\t11\t30\t10M\t=\t31\t0", "AS:i:40");
    bam(dir, "merged", "queryname", &[&off_the_end]);
    bam(dir, "refused", "queryname", &[&off_the_end, &paired]);
}

const MERGE: &str = "UNMAPPED=unmapped.bam R=ref.fa VALIDATION_STRINGENCY=LENIENT";

/// `MergeBamAlignment` leaves a merge with something to say to a pass in turn: nobody is to see the
/// one before.
#[test]
fn a_merge_begun_again_says_everything_once() {
    let dir = scratch("begun-again");
    to_merge(&dir);
    for order in ["coordinate", "unsorted"] {
        for aligned in ["merged", "refused"] {
            let args = format!("{MERGE} ALIGNED={aligned}.bam O=out.bam SO={order}");
            let (done, said) = run(&dir, env!("CARGO_BIN_EXE_MergeBamAlignment"), &args);
            assert_eq!(done, aligned == "merged", "{said}");
            let warned = "Ignoring SAM validation error: ";
            let mut warnings: Vec<_> = said.lines().filter(|l| l.starts_with(warned)).collect();
            let all = warnings.len();
            warnings.sort_unstable();
            warnings.dedup();
            assert!(all > 0 && warnings.len() == all, "{args}: {said}");
        }
    }
    std::fs::remove_dir_all(&dir).expect("removed");
}

/// A pipe has the merge in it too, though it cannot be begun again.
#[test]
fn a_merge_may_go_to_a_pipe() {
    let dir = scratch("merged-to-a-pipe");
    to_merge(&dir);
    let pipe = dir.join("pipe.bam");
    let made = Command::new("mkfifo").arg(&pipe).status();
    assert!(made.expect("it runs").success());
    let reader = std::thread::spawn(move || std::fs::read(pipe).expect("read"));
    for output in ["out.bam", "pipe.bam"] {
        let args = format!("{MERGE} ALIGNED=merged.bam SO=unsorted O={output}");
        let (done, said) = run(&dir, env!("CARGO_BIN_EXE_MergeBamAlignment"), &args);
        assert!(done, "{said}");
    }
    let written = std::fs::read(dir.join("out.bam")).expect("read");
    assert_eq!(reader.join().expect("read"), written);
    std::fs::remove_dir_all(&dir).expect("removed");
}

/// A run that fails takes away the file it was writing, or cuts it: not a pipe, which another program
/// reads.
#[test]
fn a_run_that_fails_leaves_a_pipe_where_it_is() {
    let dir = scratch("failed");
    let at = |start: u32| {
        let place = format!("chr1\t{start}\t30\t10M\t*\t0\t0");
        read(&format!("r{start}"), 0, &place, "RG:Z:a")
    };
    bam(&dir, "invalid", "coordinate", &[&at(11), &at(196)]);
    sam(&dir, "disordered", "coordinate", &[&at(31), &at(11)]);
    for (tool, input, message) in [
        (
            env!("CARGO_BIN_EXE_MergeSamFiles"),
            "invalid.bam",
            "Read CIGAR M operator maps off end of reference",
        ),
        (
            env!("CARGO_BIN_EXE_CleanSam"),
            "disordered.sam",
            "Alignments added out of order",
        ),
    ] {
        for output in ["pipe.sam", "pipe.bam"] {
            let pipe = dir.join(output);
            if !pipe.exists() {
                let made = Command::new("mkfifo").arg(&pipe).status();
                assert!(made.expect("it runs").success());
            }
            // Held open here, so that no run waits for a reader.
            let mut both = std::fs::File::options();
            let _held = both.read(true).write(true).open(&pipe).expect("opened");
            let (done, said) = run(&dir, tool, &format!("I={input} O={output}"));
            assert!(!done && said.contains(message), "{tool}: {said}");
            assert!(pipe.exists() && !pipe.is_file(), "{tool} on {output}");
        }
    }
    std::fs::remove_dir_all(&dir).expect("removed");
}
