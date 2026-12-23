//! A tool that reads a BAM writes the same records to a `.sam` as to a `.bam`.
//!
//! The conformance corpora go from SAM to SAM or from BAM to BAM. Records go from one to the other from
//! their bytes, and what a tool does not read of them is not decoded, so this is the way round that
//! would lose their bases.

use std::path::{Path, PathBuf};
use std::process::Command;

fn run(binary: &str, args: &[String]) {
    let out = Command::new(binary).args(args).output().expect("it runs");
    let said = String::from_utf8_lossy(&out.stderr);
    assert!(out.status.success(), "{binary} {args:?}: {said}");
}

fn records(sam: &Path) -> Vec<String> {
    let text = std::fs::read_to_string(sam).expect("a SAM");
    let lines = text.lines().filter(|line| !line.starts_with('@'));
    lines.map(String::from).collect()
}

/// Pairs on one contig, some clipped, some unmapped, with the tags the tools below ask for.
fn sam() -> String {
    let mut text = String::from(
        "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:100000\n\
         @RG\tID:a\tSM:s\tLB:l\tPL:ILLUMINA\n@RG\tID:b\tSM:s\tLB:l\tPL:ILLUMINA\n",
    );
    let mut state = 11u32;
    let mut any = |n: u32| {
        state = state.wrapping_mul(1_103_515_245).wrapping_add(12345);
        (state >> 16) % n
    };
    for pair in 0..300 {
        let mapped = any(12) != 0;
        let start = 1 + any(400) * 50;
        let mate = start + 20 + any(100);
        let clip = if any(3) == 0 { 5 } else { 0 };
        for second in [false, true] {
            let clip = if second { 0 } else { clip };
            let length = 30 + any(2);
            let own_clip = match clip {
                0 => format!("{length}M"),
                _ => format!("{clip}S{}M", length - clip),
            };
            let bases: String = (0..length)
                .map(|_| char::from(b"ACGTN"[any(41) as usize / 10]))
                .collect();
            let qualities: String = (0..length)
                .map(|_| char::from(b'#' + any(40) as u8))
                .collect();
            let (flags, place) = match (mapped, second) {
                (true, false) => (0x63, format!("chr1\t{start}\t60\t{own_clip}\t=\t{mate}")),
                (true, true) => (0x93, format!("chr1\t{mate}\t60\t{own_clip}\t=\t{start}")),
                (false, false) => (0x4D, "*\t0\t0\t*\t*\t0".to_string()),
                (false, true) => (0x8D, "*\t0\t0\t*\t*\t0".to_string()),
            };
            let size = match (mapped, second) {
                (false, _) => 0,
                (true, false) => i64::from(mate - start + 30),
                (true, true) => -i64::from(mate - start + 30),
            };
            let group = if pair % 3 == 0 { "a" } else { "b" };
            let umi = ["ACGT", "ACGA", "TTTT"][pair % 3];
            text += &format!(
                "A:1:F:1:{}:{}:{pair}\t{flags}\t{place}\t{size}\t{bases}\t{qualities}\t\
                 RG:Z:{group}\tNM:i:{}\tOQ:Z:{qualities}\tRX:Z:{umi}\n",
                1101 + pair % 4,
                1000 + 10 * pair,
                any(3),
            );
        }
    }
    text
}

#[test]
fn a_bam_is_written_to_a_sam_as_to_a_bam() {
    let dir = std::env::temp_dir().join(format!("sam-text-of-a-bam-{}", std::process::id()));
    std::fs::create_dir_all(&dir).expect("a directory");
    let path = |name: &str| dir.join(name);
    let convert = |from: &Path, to: &Path| {
        let args = [
            format!("I={}", from.display()),
            format!("O={}", to.display()),
        ];
        run(env!("CARGO_BIN_EXE_SamFormatConverter"), &args);
    };
    std::fs::write(path("in.sam"), sam()).expect("written");
    convert(&path("in.sam"), &path("unsorted.bam"));
    convert(&path("unsorted.bam"), &path("back.sam"));
    let given = records(&path("in.sam"));
    assert_eq!(given.len(), 600);
    assert_eq!(records(&path("back.sam")), given);

    let sort = |from: &str, order: &str, to: &str| {
        let args = [
            format!("I={}", path(from).display()),
            format!("O={}", path(to).display()),
            format!("SO={order}"),
        ];
        run(env!("CARGO_BIN_EXE_SortSam"), &args);
    };
    sort("unsorted.bam", "queryname", "bare.bam");
    // `MC`, which some of them ask for.
    let fix = env!("CARGO_BIN_EXE_FixMateInformation");
    let args = |from: &str, to: &PathBuf| {
        vec![
            format!("I={}", path(from).display()),
            format!("O={}", to.display()),
        ]
    };
    run(fix, &args("bare.bam", &path("name.bam")));
    sort("name.bam", "coordinate", "place.bam");
    std::fs::write(
        path("filter.js"),
        "record.getReadString().substring(0, 1) == 'A' && record.getReadLength() == 30;\n",
    )
    .expect("written");
    let (metrics, script) = (path("metrics"), path("filter.js"));
    let metrics = format!("M={}", metrics.display());
    let script = format!("JAVASCRIPT_FILE={}", script.display());
    let umi_metrics = format!("UMI_METRICS={}", path("umis").display());

    macro_rules! tool {
        ($name:literal, $from:literal $(, $arg:expr)*) => {
            (env!(concat!("CARGO_BIN_EXE_", $name)), $from, vec![$(&$arg[..]),*])
        };
    }
    let tools: Vec<(&str, &str, Vec<&str>)> = vec![
        tool!("AddOATag", "place.bam"),
        tool!(
            "AddOrReplaceReadGroups",
            "place.bam",
            "LB=l",
            "PL=x",
            "PU=u",
            "SM=s"
        ),
        tool!(
            "AddOrReplaceReadGroups",
            "place.bam",
            "LB=l",
            "PL=x",
            "PU=u",
            "SM=s",
            "SO=queryname"
        ),
        tool!("CleanSam", "place.bam"),
        tool!("DownsampleSam", "place.bam", "P=0.5"),
        tool!("FilterSamReads", "name.bam", "FILTER=includeAligned"),
        tool!(
            "FilterSamReads",
            "place.bam",
            "FILTER=includeTagValues",
            "TAG=RG",
            "TAG_VALUE=a"
        ),
        tool!(
            "FilterSamReads",
            "place.bam",
            "FILTER=includeJavascript",
            script
        ),
        tool!(
            "FilterSamReads",
            "place.bam",
            "FILTER=includeJavascript",
            script,
            "SO=queryname"
        ),
        tool!("FixMateInformation", "name.bam"),
        tool!("FixMateInformation", "place.bam", "SO=coordinate"),
        tool!("MarkDuplicates", "place.bam", metrics),
        tool!("MarkDuplicatesWithMateCigar", "place.bam", metrics),
        tool!("MarkIlluminaAdapters", "name.bam", metrics),
        tool!("MergeSamFiles", "place.bam"),
        tool!("PositionBasedDownsampleSam", "place.bam", "FRACTION=0.5"),
        tool!("RevertOriginalBaseQualitiesAndAddMateCigar", "place.bam"),
        tool!("RevertSam", "place.bam"),
        tool!("SimpleMarkDuplicatesWithMateCigar", "place.bam", metrics),
        tool!("SortSam", "name.bam", "SO=coordinate"),
        tool!("SortSam", "place.bam", "SO=queryname"),
        tool!(
            "UmiAwareMarkDuplicatesWithMateCigar",
            "place.bam",
            metrics,
            umi_metrics
        ),
    ];
    for (binary, from, more) in &tools {
        let [bam, sam, bam_as_sam] = ["o.bam", "o.sam", "o.bam.sam"].map(path);
        for to in [&bam, &sam] {
            let mut args = args(from, to);
            args.extend(more.iter().map(|arg| arg.to_string()));
            run(binary, &args);
        }
        convert(&bam, &bam_as_sam);
        let (from_sam, from_bam) = (records(&sam), records(&bam_as_sam));
        assert!(!from_sam.is_empty(), "{binary} {more:?} writes something");
        assert!(from_sam == from_bam, "{binary} {more:?}");
        if more.contains(&"FILTER=includeJavascript") {
            let bases = |line: &str| line.split('\t').nth(9).unwrap_or_default().to_string();
            let wanted = |line: &&String| bases(line).starts_with('A') && bases(line).len() == 30;
            let count = given.iter().filter(wanted).count();
            assert_eq!((from_sam.len(), count > 20), (count, true), "{more:?}");
        }
        for made in [bam, sam, bam_as_sam] {
            std::fs::remove_file(made).expect("written above");
        }
    }
    let _ = std::fs::remove_dir_all(&dir);
}
