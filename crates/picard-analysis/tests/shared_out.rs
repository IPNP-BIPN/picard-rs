//! Most tools share a clean BAM out among threads, and all of them read SAM text in turn, which is
//! also what they do with a BAM that is not clean: the same records are to make the same files.

use std::collections::BTreeMap;
use std::path::Path;
use std::process::Command;

macro_rules! runs {
    ($($tool:literal $args:literal,)*) => {
        [$(($tool, env!(concat!("CARGO_BIN_EXE_", $tool)), $args)),*]
    };
}

/// `in.bam` is by coordinate, `names.bam` by name, `marked.bam` has its duplicates marked and
/// `one.bam` is of one library. `back.bam` is not in the order it says it is, which is refused.
const RUNS: [(&str, &str, &str); 65] = runs![
    "AddOATag" "I=in.bam O=out/a.bam",
    "AddOATag" "I=back.bam O=out/a.bam",
    "AddOrReplaceReadGroups" "I=in.bam O=out/a.bam RGLB=l RGPL=p RGPU=u RGSM=s",
    "AddOrReplaceReadGroups" "I=in.bam O=out/a.bam RGLB=l RGPL=p RGPU=u RGSM=s SO=queryname",
    "BamToBfq" "I=names.bam ANALYSIS_DIR=out FLOWCELL_BARCODE=F LANE=1 READ_NAME_PREFIX=x PAIRED_RUN=true",
    "CheckDuplicateMarking" "I=marked.bam O=out/a.txt MODE=ALL",
    "CleanSam" "I=in.bam O=out/a.bam CREATE_INDEX=true",
    "CleanSam" "I=back.bam O=out/a.sam",
    "CollectAlignmentSummaryMetrics" "I=in.bam O=out/a.txt R=../ref.fa LEVEL=ALL_READS LEVEL=READ_GROUP",
    "CollectDuplicateMetrics" "I=marked.bam M=out/a.txt",
    "CollectHsMetrics" "I=in.bam O=out/a.txt R=../ref.fa BI=../targets.interval_list TI=../targets.interval_list PER_TARGET_COVERAGE=out/t.txt",
    "CollectHsMetrics" "I=in.bam O=out/a.txt R=../ref.fa BI=../targets.interval_list TI=../targets.interval_list COVERAGE_CAP=5",
    "CollectJumpingLibraryMetrics" "I=in.bam O=out/a.txt",
    "CollectOxoGMetrics" "I=in.bam O=out/a.txt R=../ref.fa",
    "CollectQualityYieldMetrics" "I=in.bam O=out/a.txt",
    "CollectRawWgsMetrics" "I=in.bam O=out/a.txt R=../ref.fa INCLUDE_BQ_HISTOGRAM=true",
    "CollectRnaSeqMetrics" "I=in.bam O=out/a.txt REF_FLAT=../refflat.txt STRAND=NONE",
    "CollectSequencingArtifactMetrics" "I=in.bam O=out/a R=../ref.fa",
    "CollectTargetedPcrMetrics" "I=in.bam O=out/a.txt R=../ref.fa AI=../targets.interval_list TI=../targets.interval_list",
    "CollectUmiPrevalenceMetrics" "I=in.bam O=out/a.txt",
    "CollectWgsMetrics" "I=in.bam O=out/a.txt R=../ref.fa",
    "CollectWgsMetrics" "I=in.bam O=out/a.txt R=../ref.fa LOCUS_ACCUMULATION_CAP=6 CAP=4 COUNT_UNPAIRED=true",
    "CollectWgsMetrics" "I=in.bam O=out/a.txt R=../ref.fa INTERVALS=../targets.interval_list",
    "CompareSAMs" "in.bam in.bam O=out/a.txt",
    "CompareSAMs" "names.bam names.bam O=out/a.txt",
    "DownsampleSam" "I=in.bam O=out/a.bam P=0.4 M=out/a.txt",
    "DownsampleSam" "I=in.bam O=out/a.bam P=0.4 STRATEGY=HighAccuracy",
    "EstimateLibraryComplexity" "I=in.bam O=out/a.txt",
    "EstimateLibraryComplexity" "I=in.bam O=out/a.txt BARCODE_TAG=RX MAX_RECORDS_IN_RAM=3000",
    "FilterSamReads" "I=names.bam O=out/a.bam FILTER=includeAligned",
    "FilterSamReads" "I=names.bam O=out/a.bam FILTER=excludeAligned SO=coordinate",
    "FilterSamReads" "I=in.bam O=out/a.bam FILTER=includePairedIntervals INTERVAL_LIST=../targets.interval_list",
    "FilterSamReads" "I=in.bam O=out/a.bam FILTER=includeTagValues TAG=RX TAG_VALUE=ACGT",
    "FixMateInformation" "I=in.bam O=out/a.bam",
    "FixMateInformation" "I=names.bam O=out/a.bam SO=coordinate CREATE_INDEX=true",
    "MarkDuplicates" "I=in.bam O=out/a.bam M=out/a.txt CREATE_INDEX=true TAGGING_POLICY=All",
    "MarkDuplicates" "I=in.bam O=out/a.bam M=out/a.txt REMOVE_DUPLICATES=true BARCODE_TAG=RX",
    "MarkDuplicates" "I=names.bam O=out/a.bam M=out/a.txt ASSUME_SORT_ORDER=queryname",
    "MarkDuplicatesWithMateCigar" "I=in.bam O=out/a.bam M=out/a.txt",
    "MarkIlluminaAdapters" "I=names.bam O=out/a.bam M=out/a.txt",
    "MarkIlluminaAdapters" "I=names.bam O=out/a.bam M=out/a.txt PRUNE_ADAPTER_LIST_AFTER_THIS_MANY_ADAPTERS_SEEN=1300 NUM_ADAPTERS_TO_KEEP=2",
    "MarkIlluminaAdapters" "I=names.bam M=out/a.txt PRUNE_ADAPTER_LIST_AFTER_THIS_MANY_ADAPTERS_SEEN=0",
    "MergeSamFiles" "I=in.bam I=marked.bam O=out/a.bam",
    "MergeSamFiles" "I=in.bam I=marked.bam O=out/a.bam SO=queryname",
    "PositionBasedDownsampleSam" "I=in.bam O=out/a.bam FRACTION=0.4",
    "ReorderSam" "I=in.bam O=out/a.bam SD=../ref.dict CREATE_INDEX=true",
    "RevertOriginalBaseQualitiesAndAddMateCigar" "I=in.bam O=out/a.bam",
    "RevertSam" "I=in.bam O=out/a.bam",
    "RevertSam" "I=in.bam O=out/a.bam SANITIZE=true",
    "RevertSam" "I=in.bam O=out/a.bam SO=coordinate REMOVE_ALIGNMENT_INFORMATION=false",
    "SamFormatConverter" "I=in.bam O=out/a.bam CREATE_INDEX=true",
    "SamFormatConverter" "I=in.bam O=out/a.sam",
    "SamToFastq" "I=in.bam F=out/1.fq F2=out/2.fq",
    "SamToFastq" "I=names.bam OUTPUT_PER_RG=true RG_TAG=ID OUTPUT_DIR=out",
    "SamToFastqWithTags" "I=in.bam F=out/1.fq F2=out/2.fq SEQUENCE_TAG_GROUP=RX QUALITY_TAG_GROUP=QX",
    "SetNmMdAndUqTags" "I=in.bam O=out/a.bam R=../ref.fa",
    "SimpleMarkDuplicatesWithMateCigar" "I=in.bam O=out/a.bam M=out/a.txt",
    "SortSam" "I=in.bam O=out/a.bam SO=queryname",
    "SortSam" "I=names.bam O=out/a.bam SO=coordinate CREATE_INDEX=true MAX_RECORDS_IN_RAM=3000",
    "SplitSamByLibrary" "I=in.bam O=out",
    "SplitSamByNumberOfReads" "I=in.bam O=out SPLIT_TO_N_FILES=3",
    "SplitSamByNumberOfReads" "I=names.bam O=out SPLIT_TO_N_READS=9001",
    "UmiAwareMarkDuplicatesWithMateCigar" "I=one.bam O=out/a.bam M=out/a.txt UMI_METRICS=out/u.txt",
    "ValidateSamFile" "I=in.bam MODE=SUMMARY R=../ref.fa IGNORE_WARNINGS=true",
    "ViewSam" "I=in.bam ALIGNMENT_STATUS=Aligned",
];

/// Numbers that are the same each time.
struct Any(u32);

impl Any {
    fn below(&mut self, n: usize) -> usize {
        self.0 = self.0.wrapping_mul(1_103_515_245).wrapping_add(12345);
        (self.0 >> 16) as usize % n
    }

    fn of(&mut self, letters: &[u8], count: usize) -> Vec<u8> {
        (0..count)
            .map(|_| letters[self.below(letters.len())])
            .collect()
    }
}

fn run(tool: (&str, &str, &str), dir: &Path) -> Vec<u8> {
    let (name, binary, args) = tool;
    let mut command = Command::new(binary);
    let out = command.args(args.split(' ')).current_dir(dir).output();
    let out = out.expect("it runs");
    let (done, said) = (out.status.success(), String::from_utf8_lossy(&out.stderr));
    assert_eq!(
        done,
        !args.starts_with("I=back.bam"),
        "{name} {args}: {said}"
    );
    match done {
        true => out.stdout,
        false => out.stderr,
    }
}

fn reverse_complement(bases: &[u8]) -> Vec<u8> {
    let complement = |base: &u8| b"TGCAN"[b"ACGTN".iter().position(|b| b == base).unwrap()];
    bases.iter().rev().map(complement).collect()
}

const LENGTH: usize = 200_000;

/// Pairs, more than enough for several pieces: some clipped, some unmapped, many of them duplicates,
/// with a mismatch here and there and now and then the adapters read into.
fn sam(contigs: &[Vec<u8>; 2]) -> String {
    let mut text = String::from("@HD\tVN:1.6\tSO:unsorted\n");
    for i in 0..contigs.len() {
        text += &format!("@SQ\tSN:c{}\tLN:{LENGTH}\n", i + 1);
    }
    text += "@RG\tID:a\tSM:s\tLB:l\tPL:ILLUMINA\n@RG\tID:b\tSM:s\tLB:m\tPL:ILLUMINA\n";
    let adapters: [&[u8]; 2] = [
        b"AGATCGGAAGAGCACACGTCTGAACTCCAGTCACNNNNNNNNATCTCGTATGCCGTCTTCTGCTTG",
        b"AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCGGTGGTCGCCGTATCATT",
    ];
    let mut any = Any(11);
    for pair in 0..20_000 {
        let mapped = any.below(12) != 0;
        let contig = any.below(2);
        let start = any.below(9000) * 20;
        let starts = [start, start + 60 + any.below(3) * 10];
        let clip = [0, 0, 5][any.below(3)];
        let adapter = (any.below(25) == 0).then(|| any.below(60));
        let group = any.below(2);
        let umi = [["ACGT", "ACGA", "TTTT"], ["CCGT", "TCGA", "GTTT"]][group][any.below(3)];
        for second in 0..2 {
            let length = 74 + second;
            let start = starts[second];
            let mut bases = contigs[contig][start..start + length].to_vec();
            if any.below(4) == 0 {
                bases[any.below(length)] = b"ACGTN"[any.below(5)];
            }
            if let Some(from) = adapter {
                let mut read = match second {
                    0 => bases,
                    _ => reverse_complement(&bases),
                };
                let ends = adapters[second].iter().chain(b"AAAAAAAAAAAAAAAAAAAAAA");
                let ends = read[from..].iter_mut().zip(ends);
                ends.for_each(|(base, end)| *base = *end);
                bases = match second {
                    0 => read,
                    _ => reverse_complement(&read),
                };
            }
            let qualities = any.of(b"#+5:?DGI", length);
            let original = any.of(b"#+5:?DGI", length);
            let cigar = |second: usize| match (second, clip) {
                (0, 5) => "5S69M".to_string(),
                _ => format!("{}M", 74 + second),
            };
            let at = |second: usize| match (second, clip) {
                (0, 5) => starts[0] + 6,
                _ => starts[second] + 1,
            };
            let size = starts[1] + 75 + 1 - at(0);
            let (flags, place, size, mate) = match (mapped, second) {
                (true, 0) => (0x63, (at(0), cigar(0), at(1)), format!("{size}"), cigar(1)),
                (true, _) => (0x93, (at(1), cigar(1), at(0)), format!("-{size}"), cigar(0)),
                (false, 0) => (0x4D, Default::default(), "0".to_string(), String::new()),
                (false, _) => (0x8D, Default::default(), "0".to_string(), String::new()),
            };
            let name = format!(
                "A:1:F:1:{}:{}:{pair}",
                1101 + pair % 4,
                1000 + pair * 7919 % 20_000
            );
            text += &match mapped {
                true => {
                    let (at, cigar, next) = place;
                    format!(
                        "{name}\t{flags}\tc{}\t{at}\t60\t{cigar}\t=\t{next}",
                        contig + 1
                    )
                }
                false => format!("{name}\t{flags}\t*\t0\t0\t*\t*\t0"),
            };
            let ascii = |bytes: Vec<u8>| String::from_utf8(bytes).expect("ASCII");
            text += &format!(
                "\t{size}\t{}\t{}\tRG:Z:{}\tOQ:Z:{}\tRX:Z:{umi}\tQX:Z:IIII",
                ascii(bases),
                ascii(qualities),
                ["a", "b"][group],
                ascii(original),
            );
            if mapped {
                text += &format!("\tMC:Z:{mate}\tMQ:i:60");
            }
            text.push('\n');
        }
    }
    text
}

fn files(dir: &Path) -> BTreeMap<String, Vec<u8>> {
    let entries = std::fs::read_dir(dir).expect("a directory");
    let read = |entry: std::io::Result<std::fs::DirEntry>| {
        let entry = entry.expect("an entry");
        let name = entry.file_name().to_string_lossy().into_owned();
        let bytes = std::fs::read(entry.path()).expect("a file");
        // A metrics file says when the run began.
        let lines = bytes.split_inclusive(|&byte| byte == b'\n');
        let kept = lines.filter(|line| !line.starts_with(b"# Started on: "));
        (name, kept.collect::<Vec<_>>().concat())
    };
    entries.map(read).collect()
}

#[test]
fn a_bam_shared_out_makes_the_files_its_records_make_in_turn() {
    let dir = std::env::temp_dir().join(format!("shared-out-{}", std::process::id()));
    let (shared, in_turn) = (dir.join("shared"), dir.join("in-turn"));
    std::fs::create_dir_all(&shared).expect("a directory");
    std::fs::create_dir_all(&in_turn).expect("a directory");

    let mut any = Any(5);
    let contigs = [any.of(b"ACGT", LENGTH), any.of(b"ACGT", LENGTH)];
    let (mut fasta, mut index) = (Vec::new(), String::new());
    let (mut targets, mut genes) = (String::new(), String::new());
    for (i, bases) in contigs.iter().enumerate() {
        fasta.extend(format!(">c{}\n", i + 1).bytes());
        index += &format!(
            "c{}\t{LENGTH}\t{}\t{LENGTH}\t{}\n",
            i + 1,
            fasta.len(),
            LENGTH + 1
        );
        fasta.extend(bases);
        fasta.push(b'\n');
        for start in (1000..LENGTH - 5000).step_by(5000) {
            targets += &format!("c{}\t{start}\t{}\t+\tt{i}_{start}\n", i + 1, start + 300);
            genes += &format!(
                "g{i}_{start}\tx{i}_{start}\tc{}\t+\t{start}\t{}\t{}\t{}\t2\t{start},{},\t{},{},\n",
                i + 1,
                start + 3000,
                start + 200,
                start + 2800,
                start + 2000,
                start + 1000,
                start + 3000,
            );
        }
    }
    let write = |name: &str, bytes: &[u8]| std::fs::write(dir.join(name), bytes).expect("written");
    write("ref.fa", &fasta);
    write("ref.fa.fai", index.as_bytes());
    write("refflat.txt", genes.as_bytes());
    let make = runs![
        "CreateSequenceDictionary" "R=ref.fa O=ref.dict",
        "SortSam" "I=all.sam O=shared/in.bam SO=coordinate",
        "SortSam" "I=all.sam O=shared/names.bam SO=queryname",
        "MarkDuplicates" "I=shared/in.bam O=shared/marked.bam M=marked.txt",
        "AddOrReplaceReadGroups" "I=shared/in.bam O=shared/one.bam RGLB=l RGPL=p RGPU=u RGSM=s",
        "SamFormatConverter" "I=shared/in.bam O=in.sam",
        "SamFormatConverter" "I=shared/names.bam O=names.sam",
        "SamFormatConverter" "I=shared/marked.bam O=marked.sam",
        "SamFormatConverter" "I=shared/one.bam O=one.sam",
    ];
    let all = sam(&contigs);
    write("all.sam", all.as_bytes());
    // No tool writes a BAM that is not in the order it says.
    let back = all.replace("SO:unsorted", "SO:coordinate");
    write("back.sam", back.as_bytes());
    let (header, records) = htsjdk_bam::sam_file::read_sam(&back).expect("a SAM");
    let mut bam = htsjdk_bam::writer::BamWriter::new(Vec::new(), &header).expect("a header");
    records
        .iter()
        .for_each(|record| bam.write(record).expect("written"));
    write("shared/back.bam", &bam.finish().expect("closed"));
    for tool in make {
        run(tool, &dir);
    }
    let dict = std::fs::read_to_string(dir.join("ref.dict")).expect("a dictionary");
    write("targets.interval_list", (dict + &targets).as_bytes());
    // What a file holds says what it is, not its name.
    for name in ["in", "names", "marked", "one", "back"] {
        let text = dir.join(format!("{name}.sam"));
        std::fs::rename(text, in_turn.join(format!("{name}.bam"))).expect("moved");
    }

    let converter = (
        "SamFormatConverter",
        env!("CARGO_BIN_EXE_SamFormatConverter"),
    );
    let here = dir.join("here");
    for tool in RUNS {
        let made = |dir: &Path| {
            // Some reports have the whole path of the file that they are of.
            std::fs::rename(dir, &here).expect("moved");
            let out = here.join("out");
            std::fs::create_dir(&out).expect("a directory");
            let said = run(tool, &here);
            std::fs::write(out.join("said"), said).expect("written");
            let mut made = files(&out);
            if tool.0.starts_with("SplitSam") {
                // They write what they read, a SAM or a BAM.
                for name in made.keys().filter_map(|name| name.strip_suffix(".sam")) {
                    let args = format!("I={name}.sam O={name}.bam");
                    run((converter.0, converter.1, &args), &out);
                    std::fs::remove_file(out.join(format!("{name}.sam"))).expect("removed");
                }
                made = files(&out);
            }
            std::fs::remove_dir_all(&out).expect("removed");
            std::fs::rename(&here, dir).expect("moved back");
            made
        };
        let ((name, _, args), ours, theirs) = (tool, made(&shared), made(&in_turn));
        let names = |files: &BTreeMap<String, Vec<u8>>| files.keys().cloned().collect::<Vec<_>>();
        assert_eq!(names(&ours), names(&theirs), "{name} {args}");
        for (file, bytes) in &ours {
            assert!(*bytes == theirs[file], "{name} {args}: {file} differs");
        }
    }
    std::fs::remove_dir_all(&dir).expect("removed");
}
