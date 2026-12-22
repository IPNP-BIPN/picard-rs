//! What Picard 3.5.0 says before it stops, as its own tests make it stop.
//!
//! Each case is the smallest command line that brings a tool to a refusal one of Picard's tests
//! reaches, with the exit status and the words the replay of that test recorded from Picard's jar
//! (`tools/coverage/picard_tests.py`). The Java line named is the one that decides.

mod common;

use std::path::Path;

/// `{}` stands for the case's directory, in the arguments and in the words.
struct Case {
    tool: &'static str,
    args: &'static [&'static str],
    exit: i32,
    said: &'static str,
}

/// The file every tool asserts of its input before it opens it, `IOUtil.java:495`.
const NO_FILE: &str =
    "htsjdk.samtools.SAMException: Cannot read non-existent file: file://{}/none.sam\n";

/// The same of an output, `IOUtil.java:551`.
const NO_DIRECTORY: &str = "htsjdk.samtools.SAMException: Cannot write file: {}/none/o.txt. \
                            Neither file nor parent directory exist.\n";

const CASES: &[Case] = &[
    // CollectMultipleMetricsTest: SortSam.java:152 and 153, IOUtil.java:551.
    Case {
        tool: env!("CARGO_BIN_EXE_SortSam"),
        args: &["I={}/none.sam", "O={}/o.bam", "SO=coordinate"],
        exit: 1,
        said: NO_FILE,
    },
    Case {
        tool: env!("CARGO_BIN_EXE_SortSam"),
        args: &["I={}/in.sam", "O={}/none/o.bam", "SO=coordinate"],
        exit: 1,
        said: "htsjdk.samtools.SAMException: Cannot write file: {}/none/o.bam. Neither file nor \
               parent directory exist.\n",
    },
    // SortSamTest.bugTest: SAMLineParser.java:228.
    Case {
        tool: env!("CARGO_BIN_EXE_SortSam"),
        args: &["I={}/text.sam", "O={}/o.bam", "SO=coordinate"],
        exit: 1,
        said: "htsjdk.samtools.SAMFormatException: Error parsing text SAM file. Not enough \
               fields; File {}/text.sam; Line 1\nLine: not valid sam input\n",
    },
    // ConvertSequencingArtifactToOxoGTest and CreateSequenceDictionaryTest, on a checkout that
    // cannot be written: CollectOxoGMetrics.java:234, CollectSequencingArtifactMetrics.java:193,
    // CreateSequenceDictionary.java:233.
    Case {
        tool: env!("CARGO_BIN_EXE_CollectOxoGMetrics"),
        args: &["I={}/m5.sam", "O={}/none/o.txt", "R={}/ref.fasta"],
        exit: 1,
        said: NO_DIRECTORY,
    },
    Case {
        tool: env!("CARGO_BIN_EXE_CollectSequencingArtifactMetrics"),
        args: &["I={}/downsampled.sam", "O={}/none/o", "R={}/ref.fasta"],
        exit: 1,
        said: "htsjdk.samtools.SAMException: Cannot write file: \
               {}/none/o.pre_adapter_summary_metrics. Neither file nor parent directory exist.\n",
    },
    Case {
        tool: env!("CARGO_BIN_EXE_CreateSequenceDictionary"),
        args: &["O={}/none/o.txt", "R={}/ref.fasta"],
        exit: 1,
        said: NO_DIRECTORY,
    },
    // PositionBasedDownsampleSamTest.TestInvalidTwice: PositionBasedDownsampleSam.java:311, which
    // logs the refusal before it throws it.
    Case {
        tool: env!("CARGO_BIN_EXE_PositionBasedDownsampleSam"),
        args: &["I={}/downsampled.sam", "O={}/o.bam", "F=0.5"],
        exit: 1,
        said: "\tPositionBasedDownsampleSam\tFound previous Program Record that indicates that \
               this file has been downsampled already with this program. Operation not supported! \
               Previous PG: SAMProgramRecord{PN=PositionBasedDownsampleSam, CL=x y}\n",
    },
    // A tool that reads its input whole asserts it too.
    Case {
        tool: env!("CARGO_BIN_EXE_CollectInsertSizeMetrics"),
        args: &["I={}/none.sam", "O={}/o.txt", "H={}/o.pdf"],
        exit: 1,
        said: NO_FILE,
    },
    // ValidateSamFileTest.test: ValidateSamFile.java:210, whose `doWork` logs what it catches and
    // returns -1.
    Case {
        tool: env!("CARGO_BIN_EXE_ValidateSamFile"),
        args: &["I={}/none.sam"],
        exit: 255,
        said: "\tValidateSamFile\tCannot read non-existent file: file://{}/none.sam\n",
    },
    // MergeBamAlignmentTest.testHeaderFromMappedBreaks validates a file nothing was written to:
    // `new SAMFileHeader()` has a version, SAMFileHeader.java:108.
    Case {
        tool: env!("CARGO_BIN_EXE_ValidateSamFile"),
        args: &["I={}/empty.sam"],
        exit: 3,
        said: "ERROR::MISSING_READ_GROUP:Read groups is empty\n",
    },
    // GenotypeConcordanceGA4GHSchemeWithMissingTest: GenotypeConcordance.java:279, before the files
    // are opened.
    Case {
        tool: env!("CARGO_BIN_EXE_GenotypeConcordance"),
        args: &[
            "TRUTH_VCF={}/in.sam",
            "CALL_VCF={}/in.sam",
            "O={}/o",
            "MISSING_SITES_HOM_REF=true",
        ],
        exit: 1,
        said: "\n\nYou cannot use the MISSING_HOM option without also supplying an interval list over \
               which missing sites are considered confident homozygous reference calls.\n",
    },
    Case {
        tool: env!("CARGO_BIN_EXE_GenotypeConcordance"),
        args: &[
            "TRUTH_VCF={}/in.sam",
            "CALL_VCF={}/in.sam",
            "O={}/o",
            "USE_VCF_INDEX=true",
        ],
        exit: 1,
        said: "The index file was not found for the TRUTH VCF.  Note that if intervals are \
               specified, the VCF files must be indexed.\nThe index file was not found for the CALL \
               VCF.  Note that if intervals are specified, the VCF files must be indexed.\n",
    },
    // CollectAlignmentSummaryMetricsTest.testNoPFReads: AlignmentSummaryMetricsCollector.java:304.
    Case {
        tool: env!("CARGO_BIN_EXE_CollectAlignmentSummaryMetrics"),
        args: &["I={}/no_pf.sam", "O={}/o.txt"],
        exit: 1,
        said: "\"main\" picard.PicardException: Input file contains no PF_READS.\n",
    },
    // AddCommentsToBamTest.testUsingNewlines: CommandLineProgram.java:215 keeps the line it parsed
    // as a header, before the tool looks at its input.
    Case {
        tool: env!("CARGO_BIN_EXE_AddCommentsToBam"),
        args: &["I={}/in.sam", "O={}/o.bam", "C=one\ntwo"],
        exit: 1,
        said: "java.lang.IllegalArgumentException: Supplied String contains illegal character \
               '\n'.\n",
    },
    // CollectMultipleMetricsTest.testMultipleMetricsFailing: CollectMultipleMetrics.java:751 parses
    // the extra arguments before the input is looked for.
    Case {
        tool: env!("CARGO_BIN_EXE_CollectMultipleMetrics"),
        args: &[
            "I={}/none.sam",
            "O={}/o",
            "EXTRA_ARGUMENT=CollectInsertSizeMetrics::OUTPUT =hi.out",
        ],
        exit: 1,
        said: "ERROR: Invalid argument 'OUTPUT'.\n",
    },
    Case {
        tool: env!("CARGO_BIN_EXE_CollectMultipleMetrics"),
        args: &[
            "I={}/none.sam",
            "O={}/o",
            "EXTRA_ARGUMENT=CollectInsertSizeMetrics::BLAH=58",
        ],
        exit: 1,
        said: "ERROR: Unrecognized option: BLAH\n",
    },
    Case {
        tool: env!("CARGO_BIN_EXE_CollectMultipleMetrics"),
        args: &[
            "I={}/none.sam",
            "O={}/o",
            "EXTRA_ARGUMENT=CollectInsertSizeMetrics::HISTOGRAM_WIDTH=",
        ],
        exit: 1,
        said: "ERROR: Problem constructing Integer from the string ''.\n",
    },
    Case {
        tool: env!("CARGO_BIN_EXE_CollectMultipleMetrics"),
        args: &[
            "I={}/none.sam",
            "O={}/o",
            "EXTRA_ARGUMENT=CollectInsertSizeMetrics::OUTPUT=",
        ],
        exit: 1,
        said: NO_FILE,
    },
    // RevertSamTest: RevertSam.java:912 asserts the output before the input is opened, and
    // testOutputByReadGroupWithOutputMap names a directory that is gone, SAMFileWriterFactory.java:391.
    Case {
        tool: env!("CARGO_BIN_EXE_RevertSam"),
        args: &["I={}/text.sam", "O={}/none/o.bam"],
        exit: 1,
        said: "htsjdk.samtools.SAMException: Cannot write file: {}/none/o.bam. Neither file nor \
               parent directory exist.\n",
    },
    Case {
        tool: env!("CARGO_BIN_EXE_RevertSam"),
        args: &["I={}/in.sam", "OM={}/map.txt", "OBR=true"],
        exit: 1,
        said: "htsjdk.samtools.util.RuntimeIOException: Error opening file: file:///none/0.sam\n",
    },
    // ReorderSamTest: ReorderSam.java:139 logs what `buildSequenceDictionaryMap` throws, at 251
    // and 273.
    Case {
        tool: env!("CARGO_BIN_EXE_ReorderSam"),
        args: &["I={}/in.sam", "O={}/o.sam", "SD={}/shorter.dict"],
        exit: 1,
        said: "picard.PicardException: Discordant contig lengths: read chr1 LN=1000, ref chr1 \
               LN=900\n",
    },
    Case {
        tool: env!("CARGO_BIN_EXE_ReorderSam"),
        args: &["I={}/in.sam", "O={}/o.sam", "SD={}/other.dict"],
        exit: 1,
        said: "picard.PicardException: New reference sequence does not contain a matching contig \
               for chr1\n",
    },
    // CheckFingerprintTest.testBadData: CheckFingerprint.java:242.
    Case {
        tool: env!("CARGO_BIN_EXE_CheckFingerprint"),
        args: &["I={}/none.sam", "O={}/o", "G={}/none.vcf", "H={}/none.txt"],
        exit: 1,
        said: NO_FILE,
    },
    // SplitSamByLibraryTest.testNoLibrarySpecified: SplitSamByLibrary.java:143.
    Case {
        tool: env!("CARGO_BIN_EXE_SplitSamByLibrary"),
        args: &["I={}/in.sam", "O={}"],
        exit: 2,
        said: "\tSplitSamByLibrary\tNo individual libraries are specified in the header of \
               {}/in.sam\n",
    },
    // SplitSamByNumberOfReadsTest.testStreamWithoutTotalReads: SplitSamByNumberOfReads.java:114.
    Case {
        tool: env!("CARGO_BIN_EXE_SplitSamByNumberOfReads"),
        args: &["I=/dev/stdin", "O={}", "SPLIT_TO_N_READS=5"],
        exit: 1,
        said: "\tSplitSamByNumberOfReads\tINPUT is not a regular file: /dev/stdin. If \
               TOTAL_READS_IN_INPUT is not supplied, INPUT cannot be a stream.\n",
    },
    // SplitSamByNumberOfReadsTest.testNegativeTotalReads: SplitSamByNumberOfReads.java:190.
    Case {
        tool: env!("CARGO_BIN_EXE_SplitSamByNumberOfReads"),
        args: &["I={}/in.sam", "O={}", "SPLIT_TO_N_READS=5", "TOTAL_READS_IN_INPUT=-1"],
        exit: 1,
        said: "Cannot set TOTAL_READS_IN_INPUT to a number less than 1, found -1.\n",
    },
    // MergeBamAlignmentTest.testHeaderFromMappedBreaks: SAMSequenceDictionary.java:374.
    Case {
        tool: env!("CARGO_BIN_EXE_MergeBamAlignment"),
        args: &["UNMAPPED={}/unmapped.sam", "ALIGNED={}/m5.sam", "O={}/o.sam", "R={}/ref.fasta"],
        exit: 1,
        said: "\tSAMSequenceDictionary\tCannot merge dictionaries. Found sequence entry for which \
               tags differ: chr1 and tag M5 has the two values: dummy! and 0123.\n",
    },
    // The directives in order, the first of which opens with a colon that is not a term:
    // CollectSamErrorMetrics.java:738, ParsingUtils.split.
    Case {
        tool: env!("CARGO_BIN_EXE_CollectSamErrorMetrics"),
        args: &[
            "I={}/in.sam",
            "O={}/o",
            "R={}/ref.fasta",
            "ERROR_METRICS=null",
            "ERROR_METRICS=:ERROR:CYCLE",
            "ERROR_METRICS=ERROR:CYCLE",
            "ERROR_METRICS=NONE",
        ],
        exit: 1,
        said: "java.lang.IllegalArgumentException: Duplicated suffix (error_by_cycle) found in \
               aggregator class picard.sam.SamErrorMetric.BaseErrorAggregation.\n",
    },
    Case {
        tool: env!("CARGO_BIN_EXE_CollectSamErrorMetrics"),
        args: &[
            "I={}/in.sam",
            "O={}/o",
            "R={}/ref.fasta",
            "ERROR_METRICS=null",
            "ERROR_METRICS=:",
        ],
        exit: 1,
        said: "java.lang.IllegalArgumentException: Found no directives at all. Cannot process.\n",
    },
    // CollectSamErrorMetricsTest.testTooManyDirectives: CollectSamErrorMetrics.java:794.
    Case {
        tool: env!("CARGO_BIN_EXE_CollectSamErrorMetrics"),
        args: &[
            "I={}/in.sam",
            "O={}/o",
            "R={}/ref.fasta",
            "ERROR_METRICS=ERROR:ALL:ALL:ALL:ALL:ALL:ALL:ALL:ALL:ALL:ALL:ALL:ALL:ALL:ALL:ALL:ALL:\
             ALL:ALL:ALL:ALL:ALL:ALL:ALL:ALL:ALL:ALL:ALL:ALL:ALL:ALL:ALL:ALL:ALL",
        ],
        exit: 1,
        said: "java.lang.IllegalArgumentException: Cannot parse more than the number of different \
               stratifiers plus one (33) terms in a single directive. (What are you trying to \
               do?)\n",
    },
    // No test of Picard's names a file that is missing to these four, which check it all the same:
    // AddCommentsToBam.java:54, GatherBamFiles.java:102, ReplaceSamHeader.java:98-99 and, for
    // CreateSequenceDictionary, IOUtil.java:699.
    Case {
        tool: env!("CARGO_BIN_EXE_AddCommentsToBam"),
        args: &["I={}/none.sam", "O={}/o.bam", "C=x"],
        exit: 1,
        said: NO_FILE,
    },
    Case {
        tool: env!("CARGO_BIN_EXE_GatherBamFiles"),
        args: &["I={}/in.sam", "I={}/none.sam", "O={}/o.bam"],
        exit: 1,
        said: NO_FILE,
    },
    Case {
        tool: env!("CARGO_BIN_EXE_ReplaceSamHeader"),
        args: &["I={}/in.sam", "HEADER={}/none.sam", "O={}/o.sam"],
        exit: 1,
        said: NO_FILE,
    },
    Case {
        tool: env!("CARGO_BIN_EXE_CreateSequenceDictionary"),
        args: &["R={}/none.fasta", "O={}/none.dict"],
        exit: 1,
        said: "htsjdk.samtools.SAMException: Error opening file: {}/none.fasta\n",
    },
    // A SAM writer has no file to name: SAMFileWriterFactory.java:387, SAMFileWriterImpl.java:210.
    Case {
        tool: env!("CARGO_BIN_EXE_GatherBamFiles"),
        args: &["I={}/in.sam", "I={}/m5.sam", "O={}/o.sam"],
        exit: 1,
        said: "java.lang.IllegalArgumentException: Alignments added out of order in \
               SAMFileWriterImpl.addAlignment for null. Sort order is coordinate. Offending \
               records are at [chr1:1] and [chr1:1]\n",
    },
    // CrosscheckFingerprintsTest.testCramsWithNoReference: CrosscheckFingerprints.java:443.
    Case {
        tool: env!("CARGO_BIN_EXE_CrosscheckFingerprints"),
        args: &["I={}/none.cram", "O={}/o.txt", "H={}/none.txt"],
        exit: 1,
        said: "REFERENCE must be provided when using CRAM as input.\n",
    },
];

fn write_inputs(dir: &Path) {
    let sam = |flags: u16| {
        format!(
            "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n@RG\tID:0\tSM:s\n\
             r\t{flags}\tchr1\t10\t60\t4M\t*\t0\t0\tACGT\tIIII\tRG:Z:0\n"
        )
    };
    let dictionary =
        |name: &str, length: u32| format!("@HD\tVN:1.6\n@SQ\tSN:{name}\tLN:{length}\n");
    for (name, text) in [
        ("in.sam", sam(0)),
        ("no_pf.sam", sam(0x200)),
        ("empty.sam", String::new()),
        ("text.sam", "not valid sam input".to_string()),
        ("shorter.dict", dictionary("chr1", 900)),
        ("other.dict", dictionary("chr2", 1000)),
        (
            "unmapped.sam",
            "@HD\tVN:1.6\tSO:queryname\n@RG\tID:0\tSM:s\n\
             r\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\tRG:Z:0\n"
                .to_string(),
        ),
        (
            "m5.sam",
            "@HD\tVN:1.6\tSO:queryname\n@SQ\tSN:chr1\tLN:4\tM5:dummy!\n\
             r\t0\tchr1\t1\t60\t4M\t*\t0\t0\tACGT\tIIII\n"
                .to_string(),
        ),
        (
            "downsampled.sam",
            "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:4\tM5:0123\n@RG\tID:0\tSM:s\n\
             @PG\tID:1\tPN:PositionBasedDownsampleSam\tCL:x y\n\
             r\t0\tchr1\t1\t60\t4M\t*\t0\t0\tACGT\tIIII\tRG:Z:0\n"
                .to_string(),
        ),
        ("ref.fasta", ">chr1\nACGT\n".to_string()),
        (
            "ref.dict",
            "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:4\tM5:0123\n".to_string(),
        ),
        (
            "map.txt",
            "READ_GROUP_ID\tOUTPUT\n0\t/none/0.sam\n".to_string(),
        ),
    ] {
        std::fs::write(dir.join(name), text).unwrap();
    }
}

#[test]
fn a_tool_stops_with_picards_words_and_status() {
    let dir = std::env::temp_dir().join(format!("refusals-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    write_inputs(&dir);
    let shown = dir.display().to_string();
    let mut wrong = Vec::new();
    for case in CASES {
        let args: Vec<String> = case.args.iter().map(|a| a.replace("{}", &shown)).collect();
        let ran = common::run(case.tool, &args);
        if ran.code != case.exit || !ran.said.contains(&case.said.replace("{}", &shown)) {
            let end: Vec<&str> = ran.said.lines().rev().take(3).collect();
            wrong.push(format!(
                "{} {args:?}: exit {}, {end:?}",
                case.tool.rsplit('/').next().unwrap_or_default(),
                ran.code
            ));
        }
    }
    std::fs::remove_dir_all(&dir).unwrap();
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}
