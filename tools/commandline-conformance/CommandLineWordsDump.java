import java.io.File;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import java.util.concurrent.Future;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

/**
 * What Picard makes of the words of a command line: the line it records when it goes on to run the
 * tool, or what it prints and exits with instead.
 *
 * `CommandLineDump` asks a few questions of every tool, for the texts that differ from one tool to
 * the next. This asks many questions of a few tools, because the answers are the two parsers', not
 * the tools': which words are options, which are values, what each value may be, what is read from
 * a file named on the line, and which of two faults is reported.
 *
 * Each command line is a real `java -jar picard.jar` process, run in a directory that holds
 * [`FILES`]. A tool that runs prints its command line first, as the parser rebuilt it from what it
 * read, and that line is the row; how the run ends is not, so the inputs only have to be there.
 *
 * Clocks are replaced as `CommandLineDump` replaces them. An exception's stack frames are dropped:
 * they name the reference's classes, and nothing else is removed.
 *
 * Rows, `\`, newline, tab and carriage return escaped, the words joined by `|`:
 * `file <name> <content>`, `runs <tool> <words> <command line>`, and
 * `stops <tool> <words> <exit> <stdout> <stderr>`.
 */
public class CommandLineWordsDump {
    static final String SAM = "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:1000\n@RG\tID:g\tSM:s\n"
        + "r1\t0\tchr1\t10\t60\t4M\t*\t0\t0\tACGT\tIIII\tRG:Z:g\n";

    static final String[][] FILES = {
        {"in.sam", SAM},
        {"in2.sam", SAM},
        // Barclay's `--arguments_file`: words, split on blanks, no quoting.
        {"args.txt", "--INPUT in.sam\n--OUTPUT oargs.sam\n--STRATEGY ConstantMemory\n"},
        {"args2.txt", "-S\tConstantMemory\n"},
        {"nested.txt", "--arguments_file nested2.txt\n-I in.sam\n"},
        {"nested2.txt", "# comment\n-S ConstantMemory   --CREATE_INDEX false\n"},
        {"quoted.txt", "-I in.sam -O \"oq.sam\" -S ConstantMemory\n"},
        {"legacy.txt", "I=in.sam O=ol.sam S=ConstantMemory\n"},
        // What a collection takes for a list of values.
        {"files.list", "in.sam\n# a comment\n\n  in2.sam  \n"},
        {"at.list", "@HD\tVN:1.6\nin.sam\n"},
        {"one.args", "in.sam\n"},
        {"empty.list", ""},
        // The legacy parser's `OPTIONS_FILE=`: one `NAME=value` a line.
        {"options.txt", "# comment\nI=in.sam\n\nO=oo.sam\nSTRATEGY=ConstantMemory\nNOPE=1\n"},
        {"options2.txt", "OPTIONS_FILE=options.txt\nCREATE_INDEX=TRUE\n"},
        {"strange.txt", "I=in.sam\nstrange\n"},
        {"bad.txt", "S=nonsense\n"},
        {"bad2.txt", "OPTIONS_FILE=bad.txt\n"},
    };

    static final String[] LINES = {
        // Which words are options, and which are their values.
        "MergeBamAlignment|--MAX_INSERTIONS_OR_DELETIONS|-1",
        "DownsampleSam|--INPUT=in.sam|--OUTPUT|o.sam|--STRATEGY|ConstantMemory",
        "DownsampleSam|--INPUT|in.sam|--OUTPUT|o.sam|--STRATEGY=a:b",
        "DownsampleSam|-I=in.sam",
        "DownsampleSam|-NOPE|1",
        "DownsampleSam|--NOPE|1",
        "DownsampleSam|-N",
        "DownsampleSam|-I",
        "DownsampleSam|--OUTPUT",
        "DownsampleSam|--INPUT|in.sam|--OUTPUT|--STRATEGY|ConstantMemory",
        "DownsampleSam|--INPUT|in.sam|--OUTPUT|--STRATEGY|--STRATEGY|ConstantMemory",
        "DownsampleSam|--input|in.sam",
        "DownsampleSam|-Iin.sam|-O|o.sam|-S|ConstantMemory",
        "DownsampleSam|-IO|in.sam|o.sam",
        "DownsampleSam|-INPUT|in.sam|-OUTPUT|o.sam|-STRATEGY|ConstantMemory",
        "DownsampleSam|--I|in.sam|--O|o.sam|--S|ConstantMemory",
        "DownsampleSam|---INPUT|in.sam",
        "AddOrReplaceReadGroups|-I|in.sam|-O|o.sam|-SM",
        "AddOrReplaceReadGroups|-I|in.sam|-O|o.sam|--RGSM",
        // Barclay's names, which are not the legacy parser's.
        "SortGff|-I|in.gff|-O|o.gff|--nRecordsInMemory|5",
        "SortGff|-I|in.gff|-O|o.gff|--NRECORDSINMEMORY|5",
        "CollectQualityYieldMetricsFlow|-I|in.sam|-O|o.txt|--flow-ignore-t0-tag|T|--flow-fill-empty-bins-value|0.50",
        "CollectQualityYieldMetricsFlow|-I|in.sam|-O|o.txt|--IGNORET0TAG|true",
        "CollectInsertSizeMetrics|-I|in.sam|-O|o.txt|--Histogram_FILE|h//x.pdf",
        "CollectInsertSizeMetrics|-I|in.sam|-O|o.txt|--HISTOGRAM_FILE|h.pdf",
        // Bare words, and `--`, which ends the options.
        "DownsampleSam|-I|in.sam|-O|o.sam|-S|ConstantMemory|extra",
        "DownsampleSam|-I|in.sam|-O|o.sam|-S|ConstantMemory|extra|more",
        "DownsampleSam|--INPUT|in.sam|--|--OUTPUT|o.sam",
        "DownsampleSam|-I|in.sam|-O|o.sam|-S|ConstantMemory|--",
        "DownsampleSam|--INPUT|-",
        "DownsampleSam|-",
        "DownsampleSam|-|-h",
        "DownsampleSam|in.sam",
        "DownsampleSam|in.sam|o.sam|ConstantMemory",
        "DownsampleSam|INPUT=in.sam|--OUTPUT|o.sam|--STRATEGY|ConstantMemory",
        "DownsampleSam|",
        "CompareSAMs|in.sam",
        "CompareSAMs|in.sam|in.sam|in.sam",
        "CompareSAMs|in.sam|.//in.sam|--LENIENT_HEADER|true",
        "CompareSAMs|--LENIENT_HEADER|true|in.sam|in.sam",
        "CompareSAMs|--LENIENT_HEADER|in.sam|in.sam",
        "CompareSAMs|--LENIENT_HEADER|true|--|in.sam|in.sam",
        "CompareSAMs|O=x|in.sam|--LENIENT_HEADER|true",
        "CompareSAMs|files.list",
        "CompareSAMs|files.list|in.sam",
        "CompareSAMs|in.sam|missing.list",
        // Tags, which no argument of Picard's keeps.
        "DownsampleSam|--INPUT:tag|in.sam",
        "DownsampleSam|--INPUT:tag",
        "DownsampleSam|--INPUT:|in.sam",
        "DownsampleSam|--:tag|in.sam",
        "DownsampleSam|--:tag",
        "DownsampleSam|--INPUT:tag:x|in.sam|-O|o.sam|-S|ConstantMemory",
        "DownsampleSam|--INPUT:a=b|in.sam|-O|o.sam|-S|ConstantMemory",
        "DownsampleSam|--STRATEGY=a:b|in.sam",
        "DownsampleSam|-I:tag|in.sam|-O|o.sam|-S|ConstantMemory",
        "DownsampleSam|-S:tag|nonsense",
        "AddOrReplaceReadGroups|-SM:t|x|-I|in.sam",
        "DownsampleSam|--NOPE:tag|in.sam",
        "DownsampleSam|--CREATE_INDEX:tag|-I|in.sam",
        "DownsampleSam|--CREATE_INDEX:tag|true|-I|in.sam",
        "MarkDuplicates|-I:a|in.sam|-I:a|in.sam|-O|o.sam",
        // Help and version, which wait for the words to parse.
        "DownsampleSam|-help",
        "DownsampleSam|--h",
        "DownsampleSam|-h|false",
        "DownsampleSam|-h|-I",
        "DownsampleSam|--help|--NOPE",
        "DownsampleSam|--version|-NOPE",
        "DownsampleSam|--version|false",
        "DownsampleSam|--version|true|-h",
        "DownsampleSam|-h|--showHidden",
        "BedToIntervalList|-h|--showHidden",
        "BedToIntervalList|-h|--showHidden|false",
        "DownsampleSam|--showHidden|-I|in.sam|-O|o.sam|-S|ConstantMemory",
        "DownsampleSam|-h|true|-h|true",
        "DownsampleSam|--help|false|-I|in.sam|-O|o.sam|-S|ConstantMemory|--version|F",
        // A value given twice, a flag alone and with a value.
        "DownsampleSam|-I|in.sam|-I|in.sam|-O|o.sam|-S|ConstantMemory",
        "DownsampleSam|-I|in.sam|-O|o.sam|-S|ConstantMemory|--CREATE_INDEX|true|--CREATE_INDEX|false",
        "DownsampleSam|-I|in.sam|-O|o.sam|-S|ConstantMemory|--CREATE_INDEX|yes",
        "DownsampleSam|--CREATE_INDEX|--CREATE_INDEX|-I|in.sam|-O|o.sam|-S|ConstantMemory",
        "DownsampleSam|--CREATE_INDEX|--CREATE_INDEX|f|-I|in.sam|-O|o.sam|-S|ConstantMemory",
        "DownsampleSam|--CREATE_INDEX|FALSE|--CREATE_INDEX|-I|in.sam|-O|o.sam|-S|ConstantMemory",
        "AddOrReplaceReadGroups|-I|in.sam|-O|o.sam|-SM|a|-SM|b",
        // What each type takes.
        "DownsampleSam|-I|in.sam|-O|o.sam|-S|nonsense",
        "DownsampleSam|-I|in.sam|-O|o.sam|-S|constantMemory",
        "DownsampleSam|-I|in.sam|-O|o.sam|-S|ConstantMemory|--MAX_RECORDS_IN_RAM|abc",
        "DownsampleSam|-I|in.sam|-O|o.sam|-S|ConstantMemory|--MAX_RECORDS_IN_RAM|99999999999",
        "DownsampleSam|-I|in.sam|-O|o.sam|-S|ConstantMemory|--MAX_RECORDS_IN_RAM|+0042",
        "DownsampleSam|-I|in.sam|-O|o.sam|-P|abc",
        "DownsampleSam|-I|in.sam|-O|o.sam|-P|1e-1",
        "MarkDuplicates|-I|in.sam|-O|o.sam|-M|m.txt|--MAX_OPTICAL_DUPLICATE_SET_SIZE|abc",
        "CollectInsertSizeMetrics|-I|in.sam|-O|o.txt|-H|h.pdf|--LEVEL|NOPE",
        "AddOrReplaceReadGroups|-I|in.sam|-O|o.sam|-LB|l|-PL|p|-PU|u|-SM|",
        "ExtractFingerprint|-I|in.sam|-O|o.vcf|-H|map.txt|-R|r.fa|--CONTAMINATION|2",
        "ExtractFingerprint|-I|in.sam|-O|o.vcf|-H|map.txt|-R|r.fa|--CONTAMINATION|-1e-9",
        "ExtractFingerprint|-I|in.sam|-O|o.vcf|-H|map.txt|-R|r.fa|--CONTAMINATION|null",
        "CrosscheckFingerprints|-I|in.sam|-H|map.txt|--MAX_EFFECT_OF_EACH_HAPLOTYPE_BLOCK|-1",
        "CollectUmiPrevalenceMetrics|-I|in.sam|-O|o.txt|--MINIMUM_MQ|256",
        "CollectUmiPrevalenceMetrics|-I|in.sam|-O|o.txt|--MINIMUM_MQ|null",
        "AddOrReplaceReadGroups|-I|in.sam|-O|o.sam|-DT|yesterday",
        "AddOrReplaceReadGroups|-I|in.sam|-O|o.sam|-LB|l|-PL|p|-PU|u|-SM|s|-DT|2011-04-23T10:20:30.5+0200",
        "IlluminaBasecallsToSam|--RUN_START_DATE|yesterday",
        "IlluminaBasecallsToSam|-B|d|-L|1|--RUN_BARCODE|r|-RS|4T04B|--LIBRARY_PARAMS|l|--SEQUENCING_CENTER|c|--RUN_START_DATE|2011/04/23",
        "IlluminaBasecallsToSam|-B|d|-L|1|--RUN_BARCODE|r|-RS|4T04B|--LIBRARY_PARAMS|l|--SEQUENCING_CENTER|c|--RUN_START_DATE|4/23/11 1:05 pm PDT",
        "IlluminaBasecallsToSam|-B|d|-L|1|--RUN_BARCODE|r|-RS|4T04B|--LIBRARY_PARAMS|l|--SEQUENCING_CENTER|c|--RUN_START_DATE|Sat, 23 Apr 2011 10:20:30 GMT+0430",
        "CollectIlluminaLaneMetrics|--READ_STRUCTURE|4Z",
        // `null`, which only an argument that may be left out takes.
        "DownsampleSam|-I|in.sam|-O|o.sam|-S|ConstantMemory|--COMPRESSION_LEVEL|null",
        "DownsampleSam|--INPUT|null|-O|o.sam|-S|ConstantMemory",
        "DownsampleSam|-I|in.sam|-O|o.sam|-S|null",
        "DownsampleSam|--CREATE_INDEX|null|-I|in.sam|-O|o.sam|-S|ConstantMemory",
        "DownsampleSam|-I|in.sam|-I|null|-O|o.sam|-S|ConstantMemory",
        "DownsampleSam|-I|in.sam|-O|o.sam|-S|ConstantMemory|--REFERENCE_SEQUENCE|null",
        "DownsampleSam|-I|in.sam|-O|o.sam|-S|ConstantMemory|--MAX_RECORDS_IN_RAM|null",
        "MarkDuplicates|--INPUT|null|-O|o.sam",
        "MarkDuplicates|-I|in.sam|-I|null|-O|o.sam",
        "MarkDuplicates|-I|null|-I|in.sam|-O|o.sam",
        "MarkDuplicates|-I|in.sam|-O|o.sam|-M|m.txt|--TMP_DIR|null",
        "CollectAlignmentSummaryMetrics|-I|in.sam|-O|o.txt|--ADAPTER_SEQUENCE|XA",
        "CollectAlignmentSummaryMetrics|-I|in.sam|-O|o.txt|--ADAPTER_SEQUENCE|null|--ADAPTER_SEQUENCE|XA",
        "CollectAlignmentSummaryMetrics|-I|in.sam|-O|o.txt|--ADAPTER_SEQUENCE|XA|--ADAPTER_SEQUENCE|null",
        // Which of two faults is reported: `OptionSet.asMap()`'s order, not the line's.
        "DownsampleSam|-I|in.sam|-O|o.sam|-S|nonsense|--MAX_RECORDS_IN_RAM|abc",
        "DownsampleSam|-I|in.sam|-O|o.sam|--MAX_RECORDS_IN_RAM|abc|-S|nonsense",
        "DownsampleSam|-I|in.sam|-O|o.sam|--VERBOSITY|zz|--MAX_RECORDS_IN_RAM|abc|--COMPRESSION_LEVEL|q",
        "DownsampleSam|-I|in.sam|-O|o.sam|--COMPRESSION_LEVEL|q|--MAX_RECORDS_IN_RAM|abc|--VERBOSITY|zz",
        "DownsampleSam|-I|in.sam|-O|o.sam|--VERBOSITY|zz|extra",
        "DownsampleSam|-O|o.sam|--VERBOSITY|zz",
        "DownsampleSam|-O|o.sam|extra",
        // Lists of values read from a file.
        "MarkDuplicates|-I|files.list|-O|o.sam|-M|m.txt",
        "MarkDuplicates|-I|missing.list|-O|o.sam|-M|m.txt",
        "MarkDuplicates|-I|at.list|-O|o.sam|-M|m.txt",
        "MarkDuplicates|-I|empty.list|-O|o.sam|-M|m.txt",
        "MarkDuplicates|-I|one.args|-O|o.sam|-M|m.txt",
        "MarkDuplicates|-I|.//in.sam|-I|files.list|-O|o.sam|-M|m.txt",
        "CollectAlignmentSummaryMetrics|-I|in.sam|-O|o.txt|--ADAPTER_SEQUENCE|one.args",
        "CollectInsertSizeMetrics|-I|files.list|-O|o.txt|-H|h.pdf",
        "CollectInsertSizeMetrics|-I|in.sam|-O|o.txt|-H|h.pdf|--LEVEL|one.args",
        // Words read from a file.
        "DownsampleSam|--arguments_file|args.txt",
        "DownsampleSam|--arguments_file|args2.txt|-I|in.sam|-O|o.sam",
        "DownsampleSam|--arguments_file|missing.txt",
        "DownsampleSam|--arguments_file|null|-I|in.sam|-O|o.sam|-S|ConstantMemory",
        "DownsampleSam|--arguments_file|args.txt|--OUTPUT|o.sam",
        "DownsampleSam|--arguments_file|.//args.txt|--CREATE_INDEX|true",
        "DownsampleSam|--arguments_file|nested.txt|-O|o.sam",
        "DownsampleSam|--arguments_file|quoted.txt",
        "DownsampleSam|--arguments_file|legacy.txt",
        "DownsampleSam|--arguments_file|args.txt|--arguments_file|args.txt",
        "DownsampleSam|--arguments_file|args.txt|-h",
        "CollectQualityYieldMetrics|--arguments_file|one.args",
        "CollectQualityYieldMetrics|-I|in.sam|-O|o.txt|--arguments_file|empty.list",
        // What the whole line must hold.
        "RevertSam|-I|in.sam|-O|a|--OUTPUT_MAP|b",
        "RevertSam|-I|in.sam|--OUTPUT_BY_READGROUP|true",
        "SamToFastq|-I|in.sam|--OUTPUT_DIR|d|--FASTQ|f",
        "SamToFastq|-I|in.sam|--OUTPUT_DIR|d|--OUTPUT_PER_RG|true",
        "SamToFastq|--INPUT|in.sam",
        "BamToBfq|-I|in.sam|--ANALYSIS_DIR|d|--OUTPUT_FILE_PREFIX|p|--RUN_BARCODE|r|--READ_NAME_PREFIX|q|--PAIRED_RUN|false",
        "ViewSam|-I|in.sam",
        "ViewSam|--VERBOSITY|INFO",
        "CollectHsMetrics|-I|in.sam",
        "CompareMetrics|--OUTPUT|x",
        "CompareSAMs|--OUTPUT|x",
        "MergeBamAlignment|--ALIGNED|in.sam|--READ1_ALIGNED_BAM|in.sam|-R|r.fa|--UNMAPPED|in.sam|-O|o.sam",
        "MergeBamAlignment|--ALIGNED|empty.list|--READ1_ALIGNED_BAM|in.sam|-R|r.fa|--UNMAPPED|in.sam|-O|o.sam",
        // The legacy parser: the same questions, and its options file.
        "DownsampleSam|I=|in.sam|O=|o.sam|S=ConstantMemory",
        "DownsampleSam|i=in.sam|o=.//o.sam|Strategy=ConstantMemory|CREATE_INDEX=T",
        "DownsampleSam|I=null|O=o.sam|S=ConstantMemory",
        "DownsampleSam|I=in.sam|O=o.sam|S=ConstantMemory|R=null",
        "DownsampleSam|I=in.sam|O=o.sam|S=ConstantMemory|O=o2.sam",
        "CollectQualityYieldMetrics|I=in.sam|OUTPUT=m1.txt|o=m2.txt",
        "CollectQualityYieldMetrics|I=in.sam|O=m1.txt|I=x.sam",
        "CollectQualityYieldMetrics|I=in.sam|O=m1.txt|O=m2.txt|BAD=1",
        "CollectQualityYieldMetrics|I=in.sam|O=m1.txt|BAD=1|O=m2.txt",
        "CollectQualityYieldMetrics|I=in.sam|O=m1.txt|VALIDATION_STRINGENCY=strict",
        "CollectQualityYieldMetrics|I=in.sam|O=m1.txt|VALIDATION_STRINGENCY=",
        "CollectQualityYieldMetrics|I=in.sam|O=m1.txt|MAX_RECORDS_IN_RAM=99999999999",
        "MarkDuplicates|I=in.sam|O=d.sam|M=dm.txt|MAX_OPTICAL_DUPLICATE_SET_SIZE=abc",
        "DownsampleSam|I=in.sam|O=d.sam|PROBABILITY=abc",
        "DownsampleSam|I=in.sam|O=d.sam|PROBABILITY=1e-1d",
        "AddOrReplaceReadGroups|I=in.sam|O=o.sam|DT=yesterday",
        "CollectAlignmentSummaryMetrics|I=in.sam|O=o.txt|R=null|ADAPTER_SEQUENCE=A|ADAPTER_SEQUENCE=C",
        "CollectAlignmentSummaryMetrics|I=in.sam|O=o.txt|ADAPTER_SEQUENCE=null|ADAPTER_SEQUENCE=XA",
        "MarkDuplicates|I=files.list|O=o.sam|M=m.txt",
        "CollectUmiPrevalenceMetrics|I=in.sam|O=o.txt|MINIMUM_MQ=256",
        "DownsampleSam|OPTIONS_FILE=options.txt",
        "DownsampleSam|OPTIONS_FILE=options.txt|O=o.sam",
        "DownsampleSam|OPTIONS_FILE=options2.txt",
        "DownsampleSam|O=o.sam|OPTIONS_FILE=options.txt",
        "DownsampleSam|OPTIONS_FILE=missing.txt",
        "ExtractFingerprint|OPTIONS_FILE=missing.txt",
        "DownsampleSam|OPTIONS_FILE=strange.txt",
        "DownsampleSam|OPTIONS_FILE=bad.txt",
        "DownsampleSam|OPTIONS_FILE=bad2.txt",
        "CompareMetrics|I=a",
        "CompareMetrics|I=a|I=b|I=c",
        "CompareSAMs|in.sam|LENIENT_HEADER=true",
        "CompareSAMs|in.sam|in.sam|in.sam|LENIENT_HEADER=true",
        "CompareSAMs|in.sam|LENIENT_HEADER=true|.//in.sam",
        "SamToFastq|I=in.sam|OUTPUT_DIR=d|FASTQ=f",
        "SamToFastq|I=in.sam",
        "SamToFastqWithTags|I=in.sam|FASTQ=1.fq|SECOND_END_FASTQ=2.fq",
        "RevertSam|I=in.sam|OUTPUT_BY_READGROUP=true|O=d|OUTPUT_MAP=m",
        "RevertSam|I=in.sam|OUTPUT_MAP=m",
        "CollectDuplicateMetrics|I=in.sam",
        "ViewSam|I=in.sam",
        "BamToBfq|I=in.sam|ANALYSIS_DIR=d|OUTPUT_FILE_PREFIX=p|RUN_BARCODE=r|READ_NAME_PREFIX=q|PAIRED_RUN=false",
        "IlluminaBasecallsToSam|BASECALLS_DIR=d|LANE=1|READ_STRUCTURE=4T|RUN_BARCODE=r",
        // What a tool refuses by itself of a line its parser takes: `customCommandLineValidation`.
        "AddOrReplaceReadGroups|-I|in.sam|-O|o.sam|-LB||-PL|p|-PU|u|-SM|s|-PG|",
        "AddOrReplaceReadGroups|I=in.sam|O=o.sam|LB=l|PL=p|PU=u|SM=",
        "BaitDesigner|-T|t|--DESIGN_NAME|d|-R|r.fa|--LEFT_PRIMER|ACGN|--RIGHT_PRIMER|5",
        "CheckFingerprint|-I|in.sam|-G|g.vcf|-H|h.txt|-O|o|--OBSERVED_SAMPLE_ALIAS|s",
        "CheckIlluminaDirectory|-B|.|-RS|4T|-L|0|-L|-1",
        "CollectArraysVariantCallingMetrics|-I|g.vcf|-O|o|--DBSNP|d.vcf|--CALL_RATE_PF_THRESHOLD|0",
        "CollectHiSeqXPfFailMetrics|-B|.|-O|o|-L|1|--N_CYCLES|-1|-P|2",
        "CollectHsMetrics|-I|in.sam|-O|o|-BI|b|-TI|t|--PER_TARGET_COVERAGE|p|-LEVEL|SAMPLE",
        "CollectInsertSizeMetrics|-I|in.sam|-O|o|-M|1e7",
        "CollectInsertSizeMetrics|I=in.sam|O=o|M=-0.01",
        "CollectMultipleMetrics|-I|in.sam|-O|o|--PROGRAM|null|--DO_NOT_CREATE_PLOTS|true",
        "CollectOxoGMetrics|-I|in.sam|-O|o|-R|r.fa|--CONTEXTS|AC|--CONTEXTS|AGA|--CONTEXTS|CCA|-MIN_INS|-1|-MAX_INS|-2",
        "CollectRnaSeqMetrics|-I|in.sam|-O|o|--REF_FLAT|f|-STRAND|NONE|--RRNA_FRAGMENT_PERCENTAGE|0",
        "CollectRrbsMetrics|-I|in.sam|-M|p|-R|r.fa|--MAX_MISMATCH_RATE|2|--C_QUALITY_THRESHOLD|-1|--NEXT_BASE_QUALITY_THRESHOLD|-1|--MINIMUM_READ_LENGTH|0|--DO_NOT_CREATE_PLOTS|true",
        "CollectSamErrorMetrics|-I|in.sam|-O|o|-R|r.fa|--ERROR_VALUE|ERROR|--STRATIFIER_VALUE|ALL|-MQ|-1|-BQ|-2|-PE|-3|-MAX|-4|-LH|-5|-P|6",
        "CollectSequencingArtifactMetrics|-I|in.sam|-O|o|-R|r.fa|--CONTEXT_SIZE|-1|--CONTEXTS_TO_PRINT|ACA|-MIN_INS|-1|-MAX_INS|-2",
        "CollectSequencingArtifactMetrics|-I|in.sam|-O|o|-R|r.fa|-MIN_INS|9|-MAX_INS|8",
        "CollectTargetedPcrMetrics|-I|in.sam|-O|o|-AI|a|-TI|t|--PER_TARGET_COVERAGE|p",
        "CompareMetrics|-I|a|-I|b|-MARC|x|-MARC|x:y|-MARC|x:0",
        "ConvertSequencingArtifactToOxoG|-R|r.fa",
        "CreateExtendedIlluminaManifest|-I|in.sam|-O|o|-RF|r|-R|in.sam|-TB|38|-FD|true|-SB|b",
        "CreateExtendedIlluminaManifest|-I|in.sam|-O|o|-RF|r|-R|in.sam|-SB|a|-SB|b|-SR|in.sam|-SC|in.sam",
        "CrosscheckFingerprints|-I|a.cram|-H|h.txt",
        "CrosscheckReadGroupFingerprints|-I|in.sam|-H|h.txt|-MO|m|--CROSSCHECK_BY|SAMPLE",
        "CrosscheckReadGroupFingerprints|-I|in.sam|-H|h.txt|-SI|in2.sam",
        "DownsampleSam|-I|in.sam|-O|o.sam|-P|2",
        "DownsampleSam|I=in.sam|O=o.sam|P=-1e-9",
        "EstimateLibraryComplexity|-I|in.sam|-O|o|--MAX_READ_LENGTH|4",
        "EstimateLibraryComplexity|-I|in.sam|-O|o|--MIN_IDENTICAL_BASES|0",
        "ExtractIlluminaBarcodes|-B|.|-L|1|-RS|4T4B|--BARCODE|ACGT|--BARCODE|ACGT|-M|m",
        "FastqToSam|-F1|a.fq|-O|o.sam|-SM|s|--MIN_Q|-1",
        "FastqToSam|-F1|a.fq|-O|o.sam|-SM|s|--MAX_Q|94",
        "FastqToSam|-F1|/dev/null|-O|o.sam|-SM|s",
        "FilterSamReads|-I|in.sam|-O|in.sam|--FILTER|includeJavascript|-RLF|l|-IL|i|-T|XX",
        "FilterSamReads|I=in.sam|O=o.sam|FILTER=includeReadList",
        "FindMendelianViolations|-I|g.vcf|-PED|p|-O|o|--MALE_CHROMS|chrX|--MALE_CHROMS|X|--MALE_CHROMS|1",
        "FixVcfHeader|-I|g.vcf|-O|o.vcf|-H|h.vcf|-N|0",
        "GenotypeConcordance|-TV|in.sam|-CV|in.sam|-O|o|-MISSING_HOM|true|--USE_VCF_INDEX|true",
        "IlluminaBasecallsToFastq|-B|.|-L|1|-O|o|-RS|4T|--RUN_BARCODE|r|--READ_NAME_FORMAT|CASAVA_1_8|--FIVE_PRIME_ADAPTER|A",
        "IlluminaBasecallsToSam|-B|.|-L|1|-O|o|-ALIAS|a|-LIB|l|-RS|4T4B1M|--RUN_BARCODE|r|--SEQUENCING_CENTER|c|--THREE_PRIME_ADAPTER|A|--TAG_PER_MOLECULAR_INDEX|XA|--TAG_PER_MOLECULAR_INDEX|XB",
        "IntervalListTools|-I|a|--SCATTER_COUNT|0|-BRK|-1|--ACTION|SUBTRACT|--COUNT_OUTPUT|c",
        "IntervalListTools|-I|a|-SI|b",
        "MarkIlluminaAdapters|-I|in.sam|-M|m|--FIVE_PRIME_ADAPTER|A",
        "MergeBamAlignment|-UNMAPPED|in.sam|-ALIGNED|in.sam|-R|r.fa|-O|o.sam|-PG|1",
        "MergeBamAlignment|-UNMAPPED|in.sam|-R1_ALIGNED|in.sam|-R|r.fa|-O|o.sam",
        "MergeBamAlignment|-UNMAPPED|in.sam|-R|r.fa|-O|o.sam",
        "MergeSamFiles|-I|in.sam|-O|o.bam|-SO|queryname|--CREATE_INDEX|true",
        "PositionBasedDownsampleSam|-I|in.sam|-O|o.sam|-F|1.5",
        "RevertSam|-I|in.sam|-O|o.sam|--SANITIZE|true|-SO|coordinate",
        "RevertSam|-I|in.sam|-O|o.sam|--KEEP_FIRST_DUPLICATE|true",
        "SamToFastq|-I|in.sam|-F|a|-F2|b|-INTER|true|-CLIP_ACT|z",
        "SamToFastq|-I|in.sam|-F|a|-FU|u",
        "SamToFastq|-I|in.sam|-OPRG|true|-RGT|null",
        "SamToFastq|-I|in.sam|-OPRG|true|-ODIR|.|-RGT|SM",
        "SamToFastqWithTags|-I|in.sam|-F|a|-STG|CR|-QTG|CY|-QTG|UY|-SEP|A|-SEP|C",
        "SplitSamByNumberOfReads|-I|in.sam|-O|.|-N_READS|2|-TOTAL_READS|-1",
        "SplitSamByNumberOfReads|-I|in.sam|-O|.|-N_FILES|1",
        "ValidateSamFile|-I|in.sam|--VALIDATE_INDEX|false",
        "ValidateSamFile|-I|in.sam|--INDEX_VALIDATION_STRINGENCY|NONE",
        "ViewSam|-I|in.sam|--ALIGNMENT_STATUS|All|--PF_STATUS|All|--HEADER_ONLY|true|--RECORDS_ONLY|true",
    };

    static final Pattern FRAMES = Pattern.compile("(?m)^(\tat |\t\\.\\.\\. \\d).*\n");

    public static void main(final String[] args) throws Exception {
        final Path directory = Files.createTempDirectory("words");
        System.out.println("# CommandLineWordsDump: what Picard makes of the words of a command line");
        for (final String[] file : FILES) {
            Files.writeString(directory.resolve(file[0]), file[1]);
            System.out.println(String.join("\t", "file", file[0], CommandLineDump.escape(file[1])));
        }
        final ExecutorService pool = Executors.newFixedThreadPool(Runtime.getRuntime().availableProcessors());
        final List<Future<String>> rows = new ArrayList<>();
        for (final String line : LINES) {
            rows.add(pool.submit(() -> row(line, directory.toFile())));
        }
        for (final Future<String> row : rows) {
            System.out.println(row.get());
        }
        pool.shutdown();
    }

    static String row(final String line, final File directory) throws Exception {
        final String[] parts = line.split("\\|", 2);
        final List<String> command = new ArrayList<>(CommandLineDump.jvm());
        command.addAll(Arrays.asList(line.split("\\|", -1)));
        final String[] answer = CommandLineDump.answer(command, directory);
        final Matcher started = Pattern.compile("(?m)^\\[[^\\]]+\\] (" + parts[0] + " .*)$").matcher(answer[2]);
        if (started.find()) {
            return String.join("\t", "runs", parts[0], parts[1], CommandLineDump.escape(started.group(1)));
        }
        return String.join("\t", "stops", parts[0], parts[1], answer[0], CommandLineDump.escape(answer[1]),
            CommandLineDump.escape(FRAMES.matcher(answer[2]).replaceAll("")));
    }
}
