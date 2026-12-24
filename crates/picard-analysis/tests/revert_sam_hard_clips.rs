//! `RESTORE_HARDCLIPS` where the tags that hold the hard clips are not text
//! (RevertSam.java:437-466).

mod common;

const HEADER: &str = "@HD\tVN:1.6\tSO:queryname\n@SQ\tSN:chr1\tLN:1000\n@RG\tID:g\tSM:s\tPU:u\n";

/// `getStringAttribute` throws at such a tag, which is warned of a hundred times at most; the read
/// is reverted all the same, its tags kept.
#[test]
fn hard_clips_that_are_not_text_are_warned_of() {
    let dir = std::env::temp_dir().join(format!("picard-rs-hard-clips-{}", std::process::id()));
    std::fs::create_dir_all(dir.join("groups")).unwrap();
    let file = |name: &str| dir.join(name).display().to_string();
    let read = |i: usize, tags: &str| {
        format!(
            "r{i:04}\t0\tchr1\t{}\t60\t4M\t*\t0\t0\tACGT\tIIII\tRG:Z:g{tags}\n",
            i + 1
        )
    };
    let mut sam = HEADER.to_string();
    sam += &read(0, "\tXB:Z:GG\tXQ:Z:##");
    sam += &read(1, "\tXB:i:1");
    (2..104).for_each(|i| sam += &read(i, "\tXB:Z:GG\tXQ:i:1"));
    std::fs::write(file("in.sam"), &sam).unwrap();
    let run = |binary: &str, argv: &[String]| {
        let ran = common::run(binary, argv);
        assert_eq!(ran.code, 0, "{}", ran.said);
        ran.said
    };
    let argv = [file("in.sam"), file("in.bam")];
    let argv = [format!("INPUT={}", argv[0]), format!("OUTPUT={}", argv[1])];
    run(env!("CARGO_BIN_EXE_SamFormatConverter"), &argv);

    let mut expected: Vec<String> = (2..102)
        .map(|i| format!("Problem with tag XB or XQ, in read r{i:04}"))
        .collect();
    expected.push("No more such warnings will be issued, even if problem persists.".to_string());
    for (output, by_group, order) in [
        ("out.sam", false, "queryname"),
        ("out.sam", false, "coordinate"),
        ("groups", true, "queryname"),
    ] {
        let argv = [
            format!("INPUT={}", file("in.bam")),
            format!("OUTPUT={}", file(output)),
            format!("OUTPUT_BY_READGROUP={by_group}"),
            "OUTPUT_BY_READGROUP_FILE_FORMAT=sam".to_string(),
            format!("SORT_ORDER={order}"),
            "RESTORE_HARDCLIPS=true".to_string(),
        ];
        let said = run(env!("CARGO_BIN_EXE_RevertSam"), &argv);
        let warned: Vec<&str> = (said.lines())
            .filter(|line| line.starts_with("WARNING\t"))
            .map(|line| line.split_once("\tRevertSam\t").unwrap().1)
            .collect();
        assert_eq!(warned, expected, "{output} {order}");
        let written = file(if by_group { "groups/g.sam" } else { output });
        let written = std::fs::read_to_string(written).unwrap();
        let reads: Vec<&str> = written
            .lines()
            .filter(|line| line.starts_with('r'))
            .collect();
        assert_eq!(reads.len(), 104);
        assert_eq!(
            reads[0],
            "r0000\t4\t*\t0\t0\t*\t*\t0\t0\tACGTGG\tIIII##\tRG:Z:g"
        );
        let kept = "r0002\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\tXB:Z:GG\tRG:Z:g\tXQ:i:1";
        let fields = |line: &str| {
            line.split('\t')
                .map(str::to_string)
                .collect::<std::collections::BTreeSet<_>>()
        };
        assert_eq!(fields(reads[2]), fields(kept));
    }
    std::fs::remove_dir_all(&dir).unwrap();
}
