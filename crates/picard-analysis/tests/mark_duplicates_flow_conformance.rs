//! `MarkDuplicates FLOW_MODE=true` on the reads of Picard's own `MarkDuplicatesForFlowHelperTest`
//! (`forFlowDataProvider`, l. 79), with the answers Picard 3.5.0 gives for them: the reads marked
//! and the first seven columns of the `FlowBasedDuplicationMetrics` row.

use std::process::{Command, Output};

/// The reads the tester draws. Their bases count only where a case skips flows or goes by quality,
/// and there each has its own.
const ONE: &str = "GAGACTCGGATCCCCGCTTTTACCGTCTAAGCACTCAAGCTGGAGATTACCATACTTAGGCTCATGTAGCCACCCG";
const TWO: &str = "CGCTCGTAAATTCTCGACATTCCGCAGTGGCAGCCCTATCGCCAGATCAATCGTCGCTGTGGAACTAGACCCGC";
const TWO_LONG: &str =
    "AACCCGTAAATTCTCGACATTCCGCAGTGGCAGCCCTATCGCCAGATCAATCGTCGCTGTGGAACTAGACCCGCCC";

/// An alignment on the forward strand of the flow-based read group: its start, cigar, bases, the
/// qualities that are not `S` and its tags.
type Read<'a> = (u32, &'a str, &'a str, &'a [(usize, char)], &'a str);

fn run(name: &str, flag: u16, reads: &[Read], options: &[&str]) -> (Output, String, String) {
    let mut sam = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:200000000\n\
                   @RG\tID:1\tSM:FREE_SAMPLE\tPL:ILLUMINA\tFO:TGCA\n"
        .to_string();
    for (n, (start, cigar, bases, changed, tags)) in reads.iter().enumerate() {
        let mut quality = vec!['S'; bases.len()];
        for &(at, value) in *changed {
            quality[at] = value;
        }
        let quality: String = quality.into_iter().collect();
        sam += &format!(
            "READ{n}\t{flag}\tchr1\t{start}\t255\t{cigar}\t*\t0\t0\t{bases}\t{quality}\tRG:Z:1{tags}\n"
        );
    }
    let dir = std::env::temp_dir().join(format!("picard-rs-flow-{name}-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let file = |name: &str| dir.join(name).display().to_string();
    std::fs::write(file("in.sam"), sam).unwrap();
    let ran = Command::new(env!("CARGO_BIN_EXE_MarkDuplicates"))
        .arg(format!("INPUT={}", file("in.sam")))
        .arg(format!("OUTPUT={}", file("out.sam")))
        .arg(format!("METRICS_FILE={}", file("metrics.txt")))
        .args(["TAGGING_POLICY=OpticalOnly", "FLOW_MODE=true"])
        .args(options)
        .output()
        .unwrap();
    let read = |name: &str| std::fs::read_to_string(file(name)).unwrap_or_default();
    let written = (ran, read("out.sam"), read("metrics.txt"));
    let _ = std::fs::remove_dir_all(&dir);
    written
}

#[test]
fn the_sets_and_the_metrics_are_picards() {
    // `testForFlowMDCall[8]`, `[9]` and `[10]` tell the two scores apart by one quality.
    let homopolymer =
        "AAACCTCGGATCCCCGCTTTTACCGTCTAAGCACTCAAGCTGGAGATTACCATACTTAGGCTCATGTAGCCACCCG";
    let with_end = "FLOW_USE_END_IN_UNPAIRED_READS=true";
    let clipped = "FLOW_USE_UNPAIRED_CLIPPED_END=true";
    let by_quality = "DUPLICATE_SCORING_STRATEGY=SUM_OF_BASE_QUALITIES";
    let same_start: &[Read] = &[(12, "76M", ONE, &[], ""), (12, "74M", TWO, &[], "")];
    let one_clipped = format!("{ONE}C");
    let start_clipped: &[Read] = &[
        (12, "1S76M", &one_clipped, &[], ""),
        (12, "74M", TWO, &[], ""),
    ];
    let both_clipped = format!("{ONE}CG");
    let ends_clipped: &[Read] = &[
        (11, "78M", &both_clipped, &[], ""),
        (12, "1S76M1S", &both_clipped, &[], ""),
    ];
    let three_starts: &[Read] = &[
        (12, "74M", &ONE[..74], &[], ""),
        (22, "64M", &TWO[..64], &[], ""),
        (32, "54M", &TWO[..54], &[], ""),
    ];
    let long = ONE.repeat(2);
    let three_ends: &[Read] = &[
        (12, "74M", &long[..74], &[], ""),
        (12, "84M", &long[..84], &[], ""),
        (12, "94M", &long[..94], &[], ""),
    ];
    let flows = |two| -> [Read<'static>; 2] {
        [
            (
                12,
                "76M",
                "ACGTTTCGGATCCCCGCTTTTACCGTCTAAGCACTCAAGCTGGAGATTACCATACTTAGGCTCATGTAGCCTTGCA",
                &[],
                "",
            ),
            (12, "76M", two, &[], ""),
        ]
    };
    let same_flows =
        flows("ACGGTGTAAATTCTCGACATTCCGCAGTGGCAGCCCTATCGCCAGATCAATCGTCGCTGTGGAACTAGACCTGGCA");
    let other_flows =
        flows("CCGGTGTAAATTCTCGACATTCCGCAGTGGCAGCCCTATCGCCAGATCAATCGTCGCTGTGGAACTAGACCTGGCA");
    let qualities = |one, two| -> [Read; 2] {
        [
            (12, "76M", homopolymer, one, ""),
            (12, "76M", TWO_LONG, two, ""),
        ]
    };
    type Case<'a> = (&'a str, &'a [Read<'a>], &'a [&'a str], &'a [usize], &'a str);
    let cases: &[Case] = &[
        ("0", same_start, &[], &[1], "0\t1\t0\t0.5\t0"),
        ("1", same_start, &[with_end], &[], "0\t0\t0\t0\t0"),
        ("2", start_clipped, &[], &[], "0\t0\t0\t0\t0"),
        ("3", start_clipped, &[clipped], &[1], "0\t1\t0\t0.5\t0"),
        ("4", ends_clipped, &[with_end], &[1], "1\t0\t1\t0\t1"),
        (
            "5",
            ends_clipped,
            &[clipped, with_end],
            &[],
            "1\t0\t0\t0\t0",
        ),
        ("6", &same_flows, &[with_end], &[1], "0\t1\t0\t0.5\t0"),
        (
            "7",
            &other_flows,
            &[with_end, "FLOW_SKIP_FIRST_N_FLOWS=3"],
            &[],
            "0\t0\t0\t0\t0",
        ),
        (
            "8",
            &qualities(&[(0, ':'), (2, ':')], &[]),
            &[by_quality],
            &[0],
            "0\t1\t0\t0.5\t0",
        ),
        (
            "9",
            &qualities(&[(1, ':')], &[]),
            &[by_quality],
            &[1],
            "0\t1\t0\t0.5\t0",
        ),
        (
            "10",
            &qualities(&[(1, ':')], &[(30, '+')]),
            &[by_quality, "FLOW_DUP_STRATEGY=FLOW_END_QUALITY_STRATEGY"],
            &[0],
            "0\t1\t0\t0.5\t0",
        ),
        (
            "11",
            three_ends,
            &[with_end, "FLOW_UNPAIRED_END_UNCERTAINTY=10"],
            &[0, 1],
            "0\t2\t0\t0.666667\t0",
        ),
        (
            "12",
            three_starts,
            &[with_end, "FLOW_UNPAIRED_START_UNCERTAINTY=10"],
            &[1, 2],
            "0\t2\t0\t0.666667\t0",
        ),
        (
            "15",
            &[
                (12, "76M", ONE, &[], "\tBC:Z:A"),
                (12, "74M", TWO, &[], "\tBC:Z:A"),
            ],
            &["BARCODE_TAG=BC"],
            &[1],
            "0\t1\t0\t0.5\t0",
        ),
        (
            "16",
            &[
                (12, "76M", ONE, &[], "\tBC:Z:A"),
                (12, "74M", TWO, &[], "\tBC:Z:T"),
            ],
            &["BARCODE_TAG=BC"],
            &[],
            "0\t0\t0\t0\t0",
        ),
    ];
    for (name, reads, options, duplicates, metrics) in cases {
        let (ran, sam, file) = run(name, 0, reads, options);
        let said = String::from_utf8_lossy(&ran.stderr);
        assert!(ran.status.success(), "[{name}] {said}");
        let marked: Vec<usize> = sam
            .lines()
            .filter_map(|line| line.strip_prefix("READ")?.split_once("\t1024\t"))
            .map(|(read, _)| read.parse().unwrap())
            .collect();
        assert_eq!(&marked, duplicates, "[{name}]");
        let row = format!("{metrics}\tUnknown Library\t{}\t", reads.len());
        assert!(file.contains(&format!("\n{row}")), "[{name}] {file}");
        assert!(
            file.contains(
                "## METRICS CLASS\tpicard.sam.FlowBasedDuplicationMetrics\n\
                 UNPAIRED_WITH_TLEN\tUNPAIRED_DUPS_WITHOUT_TLEN\tUNPAIRED_DUPS_WITH_TLEN\t\
                 UNPAIRED_DUP_RATE_WITHOUT_TLEN\tUNPAIRED_DUP_RATE_WITH_TLEN\tLIBRARY\t"
            ),
            "[{name}] {file}"
        );
    }
}

/// `MarkDuplicatesForFlowHelper.java:69` and `:172`.
#[test]
fn what_the_flow_mode_refuses() {
    let read: &[Read] = &[(12, "4M", "ACGT", &[], "")];
    for (name, flag, options, said) in [
        (
            "uncertainty",
            0,
            &["FLOW_UNPAIRED_END_UNCERTAINTY=5"][..],
            "java.lang.IllegalArgumentException: Invalid parameter combination. \
             UNPAIRED_END_UNCERTAINTY can not be specified when USE_END_IN_UNPAIRED_READS not \
             specified\n",
        ),
        (
            "paired",
            0x1 | 0x40,
            &[][..],
            "java.lang.IllegalArgumentException: FLOW_MODE does not support paired reads. offending \
             read: READ0\t65\tchr1\t12\t255\t4M\t*\t0\t0\tACGT\tSSSS\tRG:Z:1\n",
        ),
    ] {
        let (ran, _, _) = run(name, flag, read, options);
        let stderr = String::from_utf8_lossy(&ran.stderr);
        assert_eq!(ran.status.code(), Some(1), "[{name}] {stderr}");
        assert!(
            stderr.contains(&format!("Exception in thread \"main\" {said}")),
            "[{name}] {stderr}"
        );
    }
}
