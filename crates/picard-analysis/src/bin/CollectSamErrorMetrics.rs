//! `CollectSamErrorMetrics` as a runnable binary: the covering array's port side.
//!
//! Ports `picard.sam.SamErrorMetric.CollectSamErrorMetrics.doWork` at tag 3.4.0 around the counters
//! in `picard_analysis::collect_sam_error_metrics`:
//!
//! * `--ERROR_METRICS` is a collection with a default, so each value is APPENDED to the twenty-six
//!   the tool carries and `null` empties the list first; the aggregators are built before any file
//!   is read, and two with the same suffix are refused;
//! * `customCommandLineValidation`, every message at once;
//! * the VCF must be indexed, in both of the tool's modes, and `INTERVAL_ITERATOR` without a VCF
//!   dereferences a reader that was never opened at the first locus it looks at;
//! * the sort-order refusal, and `SamLocusIterator` as the tool configures it: indels included,
//!   only covered loci, the two cutoffs, and with `INTERVALS` only the loci inside every list;
//! * the loop: a draw from `Random(42)` per locus against `PROBABILITY`, the known sites taken out,
//!   `MAX_LOCI` counted over what is left, then one file per aggregator, named
//!   `<OUTPUT>.<suffix><FILE_EXTENSION>`.
//!
//! The reference and the reads are placed on one concatenated coordinate (every contig after the
//! one before it, with one position between them), which is what lets the single-contig counters
//! of the library walk a file of several contigs without knowing.

use htsjdk_bam::cigar::Op;
use htsjdk_bam::tag::{Tag, TagValue};
use htsjdk_metrics::file::{MetricBean, MetricsFile, Value};
use picard_analysis::collect_sam_error_metrics::{
    suffixes, terms, Aggregation, Attribute, Calculator, Locus, Options, PileupBuilder, Read,
    Stratifier, Table, DEFAULT_ERROR_METRICS,
};
use picard_analysis::fasta_records::Reference;
use picard_analysis::metrics_cli::{
    fail, open_input, read_interval_list, refuse_validation, sort_order, thrown, Args, DbSnpMask,
    IntervalMask,
};

const TOOL: &str = "CollectSamErrorMetrics";

/// One row of any of the three tables.
struct Row {
    class: &'static str,
    columns: &'static [&'static str],
    values: Vec<Value>,
}

impl MetricBean for Row {
    fn class_name(&self) -> &str {
        self.class
    }
    fn columns(&self) -> &[&'static str] {
        self.columns
    }
    fn values(&self) -> Vec<Value> {
        self.values.clone()
    }
}

const BASE_COLUMNS: &[&str] = &["ERROR_BASES", "Q_SCORE", "COVARIATE", "TOTAL_BASES"];
const OVERLAPPING_COLUMNS: &[&str] = &[
    "NUM_BASES_WITH_OVERLAPPING_READS",
    "NUM_DISAGREES_WITH_REFERENCE_ONLY",
    "DISAGREES_WITH_REFERENCE_ONLY_Q",
    "NUM_DISAGREES_WITH_REF_AND_MATE",
    "DISAGREES_WITH_REF_AND_MATE_ONLY_Q",
    "NUM_THREE_WAYS_DISAGREEMENT",
    "THREE_WAYS_DISAGREEMENT_ONLY_Q",
    "COVARIATE",
    "TOTAL_BASES",
];
const INDEL_COLUMNS: &[&str] = &[
    "NUM_INSERTIONS",
    "NUM_INSERTED_BASES",
    "INSERTIONS_Q",
    "NUM_DELETIONS",
    "NUM_DELETED_BASES",
    "DELETIONS_Q",
    "ERROR_BASES",
    "Q_SCORE",
    "COVARIATE",
    "TOTAL_BASES",
];

fn long(value: u64) -> Value {
    Value::Long(value as i64)
}

fn int(value: i32) -> Value {
    Value::Long(i64::from(value))
}

/// The metrics file one table is written as.
fn file_of(table: &Table) -> MetricsFile {
    let mut file = MetricsFile::new();
    for header in picard_analysis::command_line::default_headers(TOOL) {
        file.add_header(&header);
    }
    match table {
        Table::Base(rows) => {
            for row in rows {
                file.add_metric(&Row {
                    class: "picard.sam.SamErrorMetric.BaseErrorMetric",
                    columns: BASE_COLUMNS,
                    values: vec![
                        long(row.error_bases),
                        int(row.q_score),
                        Value::Str(row.covariate.clone()),
                        long(row.total_bases),
                    ],
                });
            }
        }
        Table::Overlapping(rows) => {
            for row in rows {
                file.add_metric(&Row {
                    class: "picard.sam.SamErrorMetric.OverlappingErrorMetric",
                    columns: OVERLAPPING_COLUMNS,
                    values: vec![
                        long(row.bases_with_overlapping_reads),
                        long(row.disagrees_with_reference_only),
                        int(row.disagrees_with_reference_only_q),
                        long(row.disagrees_with_ref_and_mate),
                        int(row.disagrees_with_ref_and_mate_q),
                        long(row.three_ways_disagreement),
                        int(row.three_ways_disagreement_q),
                        Value::Str(row.covariate.clone()),
                        long(row.total_bases),
                    ],
                });
            }
        }
        Table::Indel(rows) => {
            for row in rows {
                file.add_metric(&Row {
                    class: "picard.sam.SamErrorMetric.IndelErrorMetric",
                    columns: INDEL_COLUMNS,
                    values: vec![
                        long(row.insertions),
                        long(row.inserted_bases),
                        int(row.insertions_q),
                        long(row.deletions),
                        long(row.deleted_bases),
                        int(row.deletions_q),
                        long(row.error_bases),
                        int(row.q_score),
                        Value::Str(row.covariate.clone()),
                        long(row.total_bases),
                    ],
                });
            }
        }
    }
    file
}

/// `MAX_DIRECTIVES`: the 32 stratifiers, and one.
const MAX_DIRECTIVES: usize = 33;

/// One directive, `ERROR(:STRATIFIER)*`, as the calculator and the stratifiers it names.
fn parse_directive(directive: &str) -> (Calculator, Vec<Stratifier>) {
    if terms(directive).count() > MAX_DIRECTIVES {
        thrown(&format!(
            "java.lang.IllegalArgumentException: Cannot parse more than the number of different \
             stratifiers plus one ({MAX_DIRECTIVES}) terms in a single directive. (What are you \
             trying to do?)"
        ));
    }
    if directive == ":" {
        thrown("java.lang.IllegalArgumentException: Found no directives at all. Cannot process.");
    }
    let mut terms = terms(directive);
    let calculator = terms.next().unwrap_or("");
    let stratifiers = terms
        .map(|name| {
            Stratifier::parse(name).unwrap_or_else(|| {
                thrown(&format!(
                    "java.lang.IllegalArgumentException: No enum constant \
                     picard.sam.SamErrorMetric.ReadBaseStratification.Stratifier.{name}"
                ))
            })
        })
        .collect();
    let calculator = Calculator::parse(calculator).unwrap_or_else(|| {
        thrown(&format!(
            "java.lang.IllegalArgumentException: No enum constant \
             picard.sam.SamErrorMetric.ErrorType.{calculator}"
        ))
    });
    (calculator, stratifiers)
}

/// A tag as `getIntegerAttribute` will meet it.
fn attribute(record: &htsjdk_bam::record::BamRecord, tag: &[u8; 2]) -> Attribute {
    match record.tags.find(Tag::new(tag)).as_deref() {
        None => Attribute::Absent,
        Some(TagValue::Int(value)) => Attribute::Int(*value),
        Some(TagValue::Float(value)) => Attribute::Float(value.to_bits()),
        Some(TagValue::Char(_)) => Attribute::Other("java.lang.Character"),
        Some(TagValue::Str(_)) => Attribute::Other("java.lang.String"),
        Some(TagValue::ByteArray { .. }) => Attribute::Other("[B"),
        Some(TagValue::ShortArray { .. }) => Attribute::Other("[S"),
        Some(TagValue::IntArray { .. }) => Attribute::Other("[I"),
        Some(_) => Attribute::Other("[F"),
    }
}

/// The last reference position a read covers, one before its start when it covers none.
fn end(read: &Read) -> i32 {
    read.start - 1
        + read
            .cigar
            .iter()
            .filter(|(_, operator)| matches!(operator, 'M' | 'D' | 'N' | '=' | 'X'))
            .map(|&(length, _)| length as i32)
            .sum::<i32>()
}

/// The index file `VCFFileReader(path, true)` demands next to a VCF.
fn has_index(vcf: &str) -> bool {
    let index = if vcf.ends_with(".gz") { ".tbi" } else { ".idx" };
    std::path::Path::new(&format!("{vcf}{index}")).exists()
}

fn main() {
    picard_analysis::argument_check::check("CollectSamErrorMetrics");
    picard_analysis::output::install();
    let args = Args::from_env(&[
        ("I", "INPUT"),
        ("O", "OUTPUT"),
        ("R", "REFERENCE_SEQUENCE"),
        ("V", "VCF"),
        ("L", "INTERVALS"),
        ("MQ", "MIN_MAPPING_Q"),
        ("BQ", "MIN_BASE_Q"),
        ("PE", "PRIOR_Q"),
        ("MAX", "MAX_LOCI"),
        ("LH", "LONG_HOMOPOLYMER"),
        ("LBS", "LOCATION_BIN_SIZE"),
        ("P", "PROBABILITY"),
        ("EXT", "FILE_EXTENSION"),
    ]);
    let input = args.required("INPUT");
    let output = args.required("OUTPUT");
    let reference = args.required("REFERENCE_SEQUENCE");
    let vcf = args.get("VCF").map(str::to_string);
    let interval_iterator = args.bool("INTERVAL_ITERATOR", false);
    let extension = args.get("FILE_EXTENSION").unwrap_or("").to_string();
    let min_mapping_q = args.int("MIN_MAPPING_Q", 20);
    let min_base_q = args.int("MIN_BASE_Q", 20);
    let prior_q = args.int("PRIOR_Q", 30);
    let max_loci = args.int("MAX_LOCI", 0);
    let long_homopolymer = args.int("LONG_HOMOPOLYMER", 6);
    let location_bin_size = args.int("LOCATION_BIN_SIZE", 2500);
    let probability = args.double("PROBABILITY", 1.0);

    // customCommandLineValidation.
    let mut messages = Vec::new();
    if args.get("ERROR_VALUE").is_some() {
        messages.push(
            "ERROR_VALUE is a fake argument that is only there to show what are the different \
             Error aggregation options. Please use it within the ERROR_METRICS argument."
                .to_string(),
        );
    }
    if args.get("STRATIFIER_VALUE").is_some() {
        messages.push(
            "STRATIFIER_VALUE is a fake argument that is only there to show what are the \
             different Stratification options. Please use it within the STRATIFIER_VALUE \
             argument."
                .to_string(),
        );
    }
    if min_mapping_q < 0 {
        messages.push(format!(
            "MIN_MAPPING_Q must be non-negative. found value: {min_mapping_q}"
        ));
    }
    if min_base_q < 0 {
        messages.push(format!(
            "MIN_BASE_Q must be non-negative. found value: {min_base_q}"
        ));
    }
    if prior_q < 0 {
        messages.push(format!("PRIOR_Q must be 2 or more. found value: {prior_q}"));
    }
    if max_loci < 0 {
        messages.push(format!(
            "MAX_LOCI must be non-negative. found value: {max_loci}"
        ));
    }
    if long_homopolymer < 0 {
        messages.push(format!(
            "LONG_HOMOPOLYMER must be non-negative. found value: {long_homopolymer}"
        ));
    }
    if !(0.0..=1.0).contains(&probability) {
        messages.push(format!(
            "PROBABILITY must be between 0 and 1. found value: {probability:?}"
        ));
    }
    if !messages.is_empty() {
        refuse_validation(TOOL, &messages);
    }

    // initializeAggregationState: the aggregators, before a file is read.
    let directives = args.collection("ERROR_METRICS", &DEFAULT_ERROR_METRICS);
    let mut aggregators = Vec::new();
    let mut written = Vec::new();
    // Each is parsed and claims its suffix before the next is looked at.
    for (i, directive) in directives.iter().enumerate() {
        aggregators.push(parse_directive(directive));
        written = suffixes(&directives[..=i]).unwrap_or_else(|refusal| {
            thrown(&format!(
                "java.lang.IllegalArgumentException: {}",
                refusal.message()
            ))
        });
    }

    // processData: the reader, the reference walker, then the variant source.
    // Checked whole as before, then decoded a record at a time as the walk takes them.
    let opened = open_input(&input);
    let streamed = opened.streams();
    let (header, records) = opened.into_parts();
    let contigs = Reference::open(&reference).unwrap_or_else(|e| fail(&format!("{e:?}")));
    if let Some(path) = &vcf {
        if !has_index(path) {
            if interval_iterator {
                // The reader that failed to open is closed in `finally`, and that NPE replaces
                // the Tribble exception it hides.
                thrown(
                    "java.lang.NullPointerException: Cannot invoke \
                     \"htsjdk.variant.vcf.VCFFileReader.close()\" because \
                     \"this.vcfFileReader\" is null",
                );
            }
            // Its header is read first.
            picard_analysis::vcf_io::VcfReader::open(path).unwrap_or_else(|e| thrown(&e));
            thrown(&format!(
                "htsjdk.tribble.TribbleException: An index is required, but none found with \
                 file ending .idx, for input source: file://{path}"
            ));
        }
    }

    // createSamLocusAndReferenceIterator.
    if sort_order(&header) != "coordinate" {
        thrown("picard.PicardException: Input BAM must be sorted by coordinate");
    }
    let mut masks: Vec<IntervalMask> = Vec::new();
    for path in args.all("INTERVALS") {
        masks.push(IntervalMask::new(&read_interval_list(&path)));
    }

    let to_read = |record: htsjdk_bam::record::BamRecord| -> Read {
        let group = match record.tags.find(Tag::new(b"RG")).as_deref() {
            Some(TagValue::Str(id)) => id.to_string(),
            _ => String::new(),
        };
        // Asked of reads on this read's contig alone.
        let mate_start = if record.mate_reference_index == record.reference_index {
            record.mate_alignment_start
        } else {
            0
        };
        Read {
            nm: attribute(&record, b"NM"),
            has_sa: record.tags.contains(Tag::new(b"SA")),
            first_strand_copies: attribute(&record, b"aD"),
            second_strand_copies: attribute(&record, b"bD"),
            both_strands_copies: attribute(&record, b"cD"),
            name: record.read_name,
            start: record.alignment_start,
            bases: record.read_bases,
            qualities: record.base_qualities,
            flags: record.flags,
            mate_start,
            cigar: record
                .cigar
                .elements
                .iter()
                .map(|e| {
                    let operator = match e.op {
                        Op::Eq => '=',
                        op => char::from(op.to_char()),
                    };
                    (e.length as usize, operator)
                })
                .collect(),
            mapping_quality: record.mapping_quality,
            read_group: group,
            insert_size: record.inferred_insert_size,
            reference_index: record.reference_index,
            mate_reference_index: record.mate_reference_index,
        }
    };

    // The sites the VCF takes out: every unfiltered record's whole span.
    let known_sites = vcf.as_deref().map(DbSnpMask::passing);
    let options = Options {
        min_mapping_q: min_mapping_q.clamp(0, 255) as u8,
        min_base_q: min_base_q.clamp(0, 255) as u8,
        prior_q: prior_q as i32,
        max_loci: max_loci as u64,
        // Asked here, contig by contig, before the loci reach the library.
        known_sites: Vec::new(),
        probability,
        long_homopolymer: long_homopolymer as i32,
        location_bin_size: location_bin_size as i32,
    };
    // The loci are walked as htsjdk's locus iterator hands them out, a batch at a time: a locus is
    // complete once a read starts past it, so only the loci a read can still reach are held, and
    // only the reads those loci can still show. Every core takes a share of each batch; the masks,
    // the draw from Random(42), the known sites and MAX_LOCI take the loci in order, and the walk
    // reads no further than MAX_LOCI or an exception needs. A batch is of one contig, whose bases
    // alone are held. A file whose reads are not in order is piled up whole, as it always was: a
    // walk that meets one after it has handed on a batch starts again.
    // INTERVAL_ITERATOR without a VCF, which throws at the first counted locus, is piled up whole
    // too, so it throws once the whole file is read, as it did.
    //
    // Observations per batch: enough that the threads seldom wait on each other, few enough to stay in tens of megabytes however deep the reads pile up.
    const BATCH: usize = 1 << 19;
    let threads = rayon::current_num_threads();
    type Walked = Result<Vec<Table>, picard_analysis::collect_sam_error_metrics::Thrown>;
    let run = |records: picard_analysis::bam_stream::Records, stream: bool| -> Option<Walked> {
        let mut builder = PileupBuilder::new(&options);
        let mut aggregation = Aggregation::new(&aggregators, &options, threads);
        let mut draw = picard_analysis::theoretical_sensitivity::JavaRandom::new(42);
        let mut interval_draw = picard_analysis::theoretical_sensitivity::JavaRandom::new(42);
        let mut walked = 0usize;
        let mut bases = contigs.spots();
        // Whether there is more to walk, or the exception a base throws.
        let mut walk = |loci: Vec<Locus>, reads: &[Read], first_read: usize| {
            if loci.is_empty() {
                return Ok(true);
            }
            let mut more = true;
            let index = reads[0].reference_index;
            let contig = &contigs.names()[index as usize];
            let mut batch = Vec::with_capacity(loci.len());
            for mut locus in loci {
                let position = locus.position;
                if !masks.iter().all(|mask| mask.get(index, position)) {
                    continue;
                }
                // `checkLocus` reads the reader the run never opened, at the first locus that
                // survives the draw.
                if interval_iterator && vcf.is_none() && interval_draw.next_double() <= probability
                {
                    thrown(
                        "java.lang.NullPointerException: Cannot invoke \
                         \"htsjdk.variant.vcf.VCFFileReader.query(htsjdk.samtools.util.Locatable)\" \
                         because \"vcfFileReader\" is null",
                    );
                }
                // `processed_loci`: the draw, then the known sites, then the cap.
                if draw.next_double() > options.probability
                    || known_sites
                        .as_ref()
                        .is_some_and(|sites| sites.is_db_snp_site(contig, position))
                {
                    continue;
                }
                for observation in &mut locus.records {
                    observation.read -= first_read;
                }
                batch.push(locus);
                if options.max_loci != 0 && (walked + batch.len()) as u64 >= options.max_loci {
                    more = false;
                    break;
                }
            }
            let (Some(from), Some(to)) = (batch.first(), batch.last()) else {
                return Ok(more);
            };
            // A locus off the contig, which only a read running off it shows, has no base.
            let length = bases.length(index as usize);
            let start = (from.position.max(1) - 1) as usize;
            let bases = bases
                .get(
                    index as usize,
                    start.min(length)..(to.position.max(0) as usize).min(length),
                )
                .unwrap_or_default();
            let start = start as i32 + 1;
            aggregation.add(reads, first_read, bases, start, &batch, walked)?;
            walked += batch.len();
            Ok(more)
        };
        // The reads still held, the first of them the walk's `first_read`-th.
        let mut reads: std::collections::VecDeque<Read> = std::collections::VecDeque::new();
        let mut first_read = 0usize;
        let (mut in_order, mut handed_on, mut previous) = (stream, false, None);
        let mut contig = -1;
        let placed = records.filter(|record| record.reference_index >= 0);
        let mut placed: Box<dyn Iterator<Item = Read>> = Box::new(placed.map(to_read));
        if !stream {
            let mut all: Vec<Read> = placed.collect();
            all.sort_by_key(|read| read.reference_index);
            placed = Box::new(all.into_iter());
        }
        let mut more = Ok(true);
        for read in placed {
            if !matches!(more, Ok(true)) {
                break;
            }
            if read.reference_index != contig {
                if read.reference_index < contig {
                    return None;
                }
                let done = std::mem::replace(&mut builder, PileupBuilder::new(&options));
                more = walk(done.finish(), reads.make_contiguous(), first_read);
                first_read += reads.len();
                reads.clear();
                contig = read.reference_index;
                (in_order, handed_on, previous) = (stream, false, None);
            }
            if previous.is_some_and(|start| start > read.start) && !read.is_unmapped() {
                if handed_on {
                    return None;
                }
                in_order = false;
            }
            previous = Some(read.start);
            if in_order && builder.observations() >= BATCH && !read.is_unmapped() {
                let before = read.start - 1;
                more = walk(
                    builder.take_before(before),
                    reads.make_contiguous(),
                    first_read,
                );
                handed_on = true;
                // A read that ends before every locus still held is shown at none of them.
                while reads.front().is_some_and(|held| end(held) < before) {
                    reads.pop_front();
                    first_read += 1;
                }
            }
            if builder.add(first_read + reads.len(), &read) {
                reads.push_back(read);
            }
        }
        if let Ok(true) = more {
            more = walk(builder.finish(), reads.make_contiguous(), first_read);
        }
        Some(more.map(|_| aggregation.finish()))
    };
    let stream = !(interval_iterator && vcf.is_none());
    let walked = run(records, stream).unwrap_or_else(|| {
        let again = picard_analysis::bam_stream::Input::reopen(&input, streamed)
            .unwrap_or_else(|e| fail(&e.message()));
        run(again.into_parts().1, false).expect("a walk that does not stream never starts again")
    });
    let tables = walked.unwrap_or_else(|exception| thrown(&exception.message));
    for (table, suffix) in tables.iter().zip(&written) {
        let path = format!("{output}.{suffix}{extension}");
        if let Err(e) = std::fs::write(&path, file_of(table).write()) {
            fail(&format!("{e}"));
        }
    }
}
