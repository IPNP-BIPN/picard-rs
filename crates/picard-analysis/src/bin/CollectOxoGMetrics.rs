//! `CollectOxoGMetrics` as a runnable binary: the covering array's port side.
//!
//! Ports `picard.analysis.CollectOxoGMetrics.doWork` at tag 3.4.0 around the counters in
//! `picard_analysis::collect_oxo_g_metrics`:
//!
//! * `customCommandLineValidation`, every message at once, the contexts in `HashSet` order;
//! * the read-group requirement, then dbSNP, then the locus iterator, whose constructor refuses a
//!   header sorted any way but by coordinate;
//! * htsjdk 4.2.0's `SamLocusIterator` as this tool configures it: no quality cutoff, the
//!   mapping-quality and PF cutoffs, the tool's own record filters in place of the default ones
//!   (so supplementary records are counted), only covered loci, and with `INTERVALS` only the
//!   loci inside them. An emitted locus carries every aligned base of every passing record;
//! * the rows in the iteration order of the `ListMap` keyed by context, libraries in the order of
//!   the `HashSet` they were read into.

use std::collections::BTreeMap;

use htsjdk_bam::alignment_block::alignment_blocks;
use htsjdk_metrics::file::{MetricBean, MetricsFile, Value};
use picard_analysis::collect_oxo_g_metrics::{finish, Counts, Metrics};
use picard_analysis::fasta_records::{Reference, Spots};
use picard_analysis::java_hash_map::JavaHashMap;
use picard_analysis::metrics_cli::{
    fail, open_input, original_qualities, read_group, read_interval_list, refuse_validation,
    sort_order, thrown, Args, DbSnpMask, IntervalMask,
};

const TOOL: &str = "CollectOxoGMetrics";
const UNKNOWN_LIBRARY: &str = "UnknownLibrary";
const UNKNOWN_SAMPLE: &str = "UnknownSample";

const PAIRED: u16 = 0x1;
const UNMAPPED: u16 = 0x4;
const REVERSE: u16 = 0x10;
const SECOND: u16 = 0x80;
const SECONDARY: u16 = 0x100;
const QC_FAIL: u16 = 0x200;
const DUPLICATE: u16 = 0x400;

struct Row {
    sample_alias: String,
    library: String,
    context: String,
    sites: i64,
    metrics: Metrics,
}

impl MetricBean for Row {
    fn class_name(&self) -> &str {
        "picard.analysis.CollectOxoGMetrics$CpcgMetrics"
    }
    fn columns(&self) -> &[&'static str] {
        &[
            "SAMPLE_ALIAS",
            "LIBRARY",
            "CONTEXT",
            "TOTAL_SITES",
            "TOTAL_BASES",
            "REF_NONOXO_BASES",
            "REF_OXO_BASES",
            "REF_TOTAL_BASES",
            "ALT_NONOXO_BASES",
            "ALT_OXO_BASES",
            "OXIDATION_ERROR_RATE",
            "OXIDATION_Q",
            "C_REF_REF_BASES",
            "G_REF_REF_BASES",
            "C_REF_ALT_BASES",
            "G_REF_ALT_BASES",
            "C_REF_OXO_ERROR_RATE",
            "C_REF_OXO_Q",
            "G_REF_OXO_ERROR_RATE",
            "G_REF_OXO_Q",
        ]
    }
    fn values(&self) -> Vec<Value> {
        let m = &self.metrics;
        vec![
            Value::Str(self.sample_alias.clone()),
            Value::Str(self.library.clone()),
            Value::Str(self.context.clone()),
            Value::Long(self.sites),
            Value::Long(m.total_bases),
            Value::Long(m.ref_nonoxo_bases),
            Value::Long(m.ref_oxo_bases),
            Value::Long(m.ref_total_bases),
            Value::Long(m.alt_nonoxo_bases),
            Value::Long(m.alt_oxo_bases),
            Value::Double(m.oxidation_error_rate),
            Value::Double(m.oxidation_q),
            Value::Long(m.c_ref_ref_bases),
            Value::Long(m.g_ref_ref_bases),
            Value::Long(m.c_ref_alt_bases),
            Value::Long(m.g_ref_alt_bases),
            Value::Double(m.c_ref_oxo_error_rate),
            Value::Double(m.c_ref_oxo_q),
            Value::Double(m.g_ref_oxo_error_rate),
            Value::Double(m.g_ref_oxo_q),
        ]
    }
}

/// One `Calculator`: a library, a context, and what it has counted.
#[derive(Clone)]
struct Calculator {
    library: String,
    context: String,
    sites: i64,
    counts: Counts,
}

/// `SequenceUtil.reverseComplement`, which upper-cases as it complements.
fn reverse_complement(bases: &[u8]) -> Vec<u8> {
    bases
        .iter()
        .rev()
        .map(|b| htsjdk_bam::sequence::complement(b.to_ascii_uppercase()))
        .collect()
}

/// The library a record's read group names, or the NullPointerException a record without one
/// raises in `computeAlleleFraction`.
fn library_of(group: Option<&htsjdk_bam::header::ReadGroup>) -> &str {
    match group {
        Some(group) => group.attributes.get("LB").unwrap_or(UNKNOWN_LIBRARY),
        None => thrown(
            "java.lang.NullPointerException: Cannot invoke \
             \"htsjdk.samtools.SAMReadGroupRecord.getLibrary()\" because the return value of \
             \"htsjdk.samtools.SAMRecord.getReadGroup()\" is null",
        ),
    }
}

/// Loci per entry of the walk's map: one entry per base was most of the walk.
const CHUNK: usize = 64;

/// The bases counted, and whether each is over a `G`: `C` and the `A` it may turn to over a `C`,
/// their complements over a `G`.
const COUNTED: [(u8, bool); 4] = [(b'A', false), (b'C', false), (b'T', true), (b'G', true)];

/// A run of loci, what `computeAlleleFraction` asks of each counted as the reads go by.
struct Chunk {
    /// The place in the calculators of each locus that may be a site, and whether its reference
    /// base is a `G`.
    places: [Option<(u32, bool)>; CHUNK],
    /// Whether a read aligns a base there.
    covered: [bool; CHUNK],
    /// By library, then by locus: the reads of each of [`COUNTED`] that are controls and those
    /// that may be oxidated.
    counts: Vec<[[u32; CHUNK]; 8]>,
    faults: Vec<(usize, Fault)>,
}

/// What a read lacks that `computeAlleleFraction` needs of it, which fails the run only where its
/// locus is counted.
#[derive(Clone, Copy, PartialEq)]
enum Fault {
    Quality,
    ReadGroup,
    Base,
    /// A base the Java only meets in a later library's pass, after every other fault.
    BaseLater,
}

fn main() {
    picard_analysis::argument_check::check("CollectOxoGMetrics");
    picard_analysis::output::install();
    let args = Args::from_env(&[
        ("I", "INPUT"),
        ("O", "OUTPUT"),
        ("R", "REFERENCE_SEQUENCE"),
        ("Q", "MINIMUM_QUALITY_SCORE"),
        ("MQ", "MINIMUM_MAPPING_QUALITY"),
        ("MIN_INS", "MINIMUM_INSERT_SIZE"),
        ("MAX_INS", "MAXIMUM_INSERT_SIZE"),
        ("NON_PF", "INCLUDE_NON_PF_READS"),
    ]);
    let input = args.required("INPUT");
    let output = args.required("OUTPUT");
    let reference = args.required("REFERENCE_SEQUENCE");
    let intervals_path = args.get("INTERVALS").map(str::to_string);
    let db_snp_path = args.get("DB_SNP").map(str::to_string);
    let minimum_quality = args.int("MINIMUM_QUALITY_SCORE", 20);
    let minimum_mapping_quality = args.int("MINIMUM_MAPPING_QUALITY", 30);
    let minimum_insert = args.int("MINIMUM_INSERT_SIZE", 60);
    let maximum_insert = args.int("MAXIMUM_INSERT_SIZE", 600);
    let include_non_pf = args.bool("INCLUDE_NON_PF_READS", true);
    let use_oq = args.bool("USE_OQ", true);
    let context_size = args.int("CONTEXT_SIZE", 1);
    let stop_after = args.int("STOP_AFTER", i64::from(i32::MAX));

    let mut requested: JavaHashMap<()> = JavaHashMap::new();
    for context in args.all("CONTEXTS") {
        requested.put(&context, ());
    }

    // customCommandLineValidation.
    let size = 1 + 2 * context_size;
    let mut messages = Vec::new();
    for (context, _) in requested.iter() {
        if context.chars().count() as i64 != size {
            messages.push(format!(
                "Context {context} is not {size} long as implied by CONTEXT_SIZE={context_size}"
            ));
        } else if context.as_bytes()[context.len() / 2] != b'C' {
            messages.push(format!(
                "Middle base of context sequence {context} must be C"
            ));
        }
    }
    if minimum_insert < 0 {
        messages.push("MINIMUM_INSERT_SIZE cannot be negative".to_string());
    }
    if maximum_insert < 0 {
        messages.push("MAXIMUM_INSERT_SIZE cannot be negative".to_string());
    }
    if maximum_insert < minimum_insert {
        messages.push("MAXIMUM_INSERT_SIZE cannot be less than MINIMUM_INSERT_SIZE".to_string());
    }
    if !messages.is_empty() {
        refuse_validation(TOOL, &messages);
    }
    let context_size = context_size.max(0) as usize;

    // doWork.
    let contigs = Reference::open(&reference).unwrap_or_else(|e| fail(&format!("{e:?}")));
    let input_file = open_input(&input);
    let streamed = input_file.streams();
    let (header, records) = input_file.into_parts();
    if header.read_groups.is_empty() {
        thrown(
            "picard.PicardException: This analysis requires a read group entry in the alignment \
             file header",
        );
    }
    let mut samples: JavaHashMap<()> = JavaHashMap::new();
    let mut libraries: JavaHashMap<()> = JavaHashMap::new();
    for group in &header.read_groups {
        samples.put(group.attributes.get("SM").unwrap_or(UNKNOWN_SAMPLE), ());
        libraries.put(group.attributes.get("LB").unwrap_or(UNKNOWN_LIBRARY), ());
    }

    // The contexts: the requested set, or makeContextStrings' set of every kmer centred on C,
    // inserted in `generateAllKmers` order.
    let contexts: JavaHashMap<()> = if requested.is_empty() {
        let mut all: Vec<String> = vec![String::new()];
        for _ in 0..size {
            all = all
                .iter()
                .flat_map(|p| b"ACGT".iter().map(move |&b| format!("{p}{}", b as char)))
                .collect();
        }
        let mut set = JavaHashMap::new();
        for kmer in all {
            if kmer.as_bytes()[context_size] == b'C' {
                set.put(&kmer, ());
            }
        }
        set
    } else {
        requested
    };
    // `ListMap<String, Calculator>`: a HashMap keyed by context, each list in library order.
    let mut calculators: JavaHashMap<Vec<Calculator>> = JavaHashMap::new();
    for (context, _) in contexts.iter() {
        let list = libraries
            .iter()
            .map(|(library, _)| Calculator {
                library: library.to_string(),
                context: context.to_string(),
                sites: 0,
                counts: Counts::default(),
            })
            .collect();
        calculators.put(context, list);
    }
    let calculators: Vec<(String, Vec<Calculator>)> = {
        let order: Vec<String> = calculators.iter().map(|(k, _)| k.to_string()).collect();
        order
            .into_iter()
            .map(|k| {
                let v = calculators.remove(&k).expect("context");
                (k, v)
            })
            .collect()
    };

    let db_snp = db_snp_path.as_deref().map(|p| DbSnpMask::load(p, None));

    // The locus iterator's constructor.
    let order = sort_order(&header);
    if order != "unsorted" && order != "coordinate" {
        thrown(
            "htsjdk.samtools.SAMException: SamLocusIterator cannot operate on a SAM file that is \
             not coordinate sorted.",
        );
    }
    let intervals = intervals_path.as_deref().map(read_interval_list);
    let mask = intervals.as_ref().map(IntervalMask::new);

    // Every covered locus, with the counts of its aligned bases. A coordinate sorted input is
    // counted a locus at a time, as soon as no later record can reach it.
    let insert_filter = minimum_insert > 0 || maximum_insert > 0;
    // Each context's place in `calculators`, and the calculator of each read group's library in
    // every list (lists share the library order), so a pile is not matched by String per read.
    let context_index: foldhash::HashMap<Vec<u8>, usize> = calculators
        .iter()
        .enumerate()
        .map(|(i, (context, _))| (context.as_bytes().to_vec(), i))
        .collect();
    let group_library: Vec<Option<usize>> = header
        .read_groups
        .iter()
        .map(|group| {
            let library = library_of(Some(group));
            calculators
                .first()
                .and_then(|(_, list)| list.iter().position(|c| c.library == library))
        })
        .collect();
    // The place in `calculators` of a locus, unless something keeps it from being a site.
    let place = |(sequence, position): (i32, i32),
                 reference: &mut Spots,
                 context: &mut Vec<u8>|
     -> Option<(u32, bool)> {
        if let Some(m) = &mask {
            if !m.get(sequence, position) {
                return None;
            }
        }
        let (sequence, pos) = (sequence as usize, position as usize);
        if pos <= context_size || pos > reference.length(sequence).checked_sub(context_size)? {
            return None;
        }
        let index = pos - 1;
        let window = reference
            .get(sequence, index - context_size..index + context_size + 1)
            .expect("bases of the contig");
        let base = window[context_size].to_ascii_uppercase();
        if base != b'C' && base != b'G' {
            return None;
        }
        if let Some(db) = &db_snp {
            if db.is_db_snp_site(&contigs.names()[sequence], position) {
                return None;
            }
        }
        if base == b'C' {
            context.clear();
            context.extend(window.iter().map(|b| b.to_ascii_uppercase()));
        } else {
            *context = reverse_complement(window);
        }
        // A window that is not ASCII is looked up as the String it decodes to.
        let found = if context.is_ascii() {
            context_index.get(context.as_slice())
        } else {
            context_index.get(String::from_utf8_lossy(&context[..]).as_bytes())
        };
        found.map(|&found| (found as u32, base == b'G'))
    };
    // One locus, counted into `calculators`: whether it was a site.
    let libraries = calculators.first().map_or(0, |(_, list)| list.len());
    let count = |calculators: &mut Vec<(String, Vec<Calculator>)>, chunk: &Chunk, i: usize| {
        let Some((found, over_g)) = chunk.places[i].filter(|_| chunk.covered[i]) else {
            return false;
        };
        let faults = || chunk.faults.iter().filter(|(at, _)| *at == i);
        match faults().find(|fault| fault.1 != Fault::BaseLater) {
            Some((_, Fault::Quality)) => panic!("a quality for every aligned base"),
            Some((_, Fault::ReadGroup)) => {
                library_of(None);
            }
            Some(_) => panic!("a base for every aligned base"),
            None => assert!(faults().next().is_none(), "a base for every aligned base"),
        }
        // computeAlleleFraction, every library's calculator at once.
        let calculators = &mut calculators[found as usize].1;
        for (calculator, counts) in calculators.iter_mut().zip(&chunk.counts) {
            let first = 4 * usize::from(over_g);
            let counts: [u32; 4] = std::array::from_fn(|which| counts[first + which][i]);
            if counts != [0; 4] {
                calculator.sites += 1;
                let [control_a, oxidated_a, control_c, oxidated_c] = counts.map(i64::from);
                let c = &mut calculator.counts;
                if over_g {
                    c.ref_g_control_a += control_a;
                    c.ref_g_oxidated_a += oxidated_a;
                    c.ref_g_control_c += control_c;
                    c.ref_g_oxidated_c += oxidated_c;
                } else {
                    c.ref_c_control_a += control_a;
                    c.ref_c_oxidated_a += oxidated_a;
                    c.ref_c_control_c += control_c;
                    c.ref_c_oxidated_c += oxidated_c;
                }
            }
        }
        true
    };
    // A quality is compared as the signed byte it is in Java; none reaches more than 127.
    let lowest_counted = i8::try_from(minimum_quality.max(i64::from(i8::MIN))).ok();
    // Every site, in locus order, until STOP_AFTER of them; `None` when a record of a file counted
    // as it was read reaches back before a locus already counted, which only a whole read answers.
    let walk = |records: picard_analysis::bam_stream::Records, as_read: bool| {
        let mut calculators = calculators.clone();
        let mut sites = 0i64;
        // By (sequence, position / CHUNK).
        let mut chunks: BTreeMap<(i32, i32), Chunk> = BTreeMap::new();
        let mut context = Vec::new();
        let mut reference = contigs.spots();
        // Counts the loci before `until`; whether STOP_AFTER was reached.
        let flush = |chunks: &mut BTreeMap<(i32, i32), Chunk>,
                     calculators: &mut Vec<(String, Vec<Calculator>)>,
                     sites: &mut i64,
                     until: (i32, i32)| {
            while let Some(mut entry) = chunks.first_entry() {
                let (sequence, chunk) = *entry.key();
                let first = chunk * CHUNK as i32;
                if (sequence, first) >= until {
                    break;
                }
                for i in 0..CHUNK {
                    if (sequence, first + i as i32) >= until {
                        return false;
                    }
                    let chunk = entry.get_mut();
                    if count(calculators, chunk, i) {
                        *sites += 1;
                        if *sites >= stop_after {
                            return true;
                        }
                    }
                    chunk.covered[i] = false;
                }
                entry.remove();
            }
            false
        };
        let mut counted_before = (i32::MIN, i32::MIN);
        let mut records = records.lend();
        while let Some(record) = records.next_record() {
            let flags = record.flags;
            // The tool's filters, which replace the iterator's defaults.
            if flags & SECONDARY != 0 || flags & DUPLICATE != 0 {
                continue;
            }
            if insert_filter {
                if flags & PAIRED == 0 {
                    continue;
                }
                let ins = i64::from(record.inferred_insert_size.unsigned_abs());
                if ins < minimum_insert || ins > maximum_insert {
                    continue;
                }
            }
            if record.reference_index == -1 {
                break;
            }
            if flags & UNMAPPED != 0
                || i64::from(record.mapping_quality) < minimum_mapping_quality
                || (!include_non_pf && flags & QC_FAIL != 0)
            {
                continue;
            }
            if as_read {
                let start = (record.reference_index, record.alignment_start);
                if start < counted_before {
                    return None;
                }
                if flush(&mut chunks, &mut calculators, &mut sites, start) {
                    return Some((calculators, sites));
                }
                counted_before = start;
            }
            let library = read_group(&header, record).map(|group| {
                let mut groups = header.read_groups.iter();
                let group = groups.position(|g| std::ptr::eq(g, group));
                group_library[group.expect("a group of this header")]
            });
            let original = if use_oq {
                original_qualities(record)
            } else {
                None
            };
            let (bases, qualities) = (&record.read_bases, &record.base_qualities);
            // `original_qualities(..).map(|q| q[offset]).unwrap_or(base_qualities[offset])`.
            let read = original.as_ref().unwrap_or(qualities);
            let covered = bases.len().min(qualities.len()).min(read.len());
            let second = flags & PAIRED != 0 && flags & SECOND != 0;
            // Read one carrying a `G` as read, or read two a `C`, may be oxidated: by the base of
            // the reference, `C` or `G`, the two ends and strands answer as one.
            let oxidated = |over_g: bool| ((flags & REVERSE != 0) != second) != over_g;
            let oxidated = [usize::from(oxidated(false)), usize::from(oxidated(true))];
            for block in alignment_blocks(&record.cigar, record.alignment_start) {
                let start = block.reference_start;
                let mut i = 0;
                while i < block.length {
                    let key = (start + i).div_euclid(CHUNK as i32);
                    let first = (start + i).rem_euclid(CHUNK as i32) as usize;
                    let length = (CHUNK - first).min((block.length - i) as usize);
                    let offset = (block.read_start + i - 1) as usize;
                    i += length as i32;
                    let sequence = record.reference_index;
                    let chunk = chunks.entry((sequence, key)).or_insert_with(|| Chunk {
                        places: std::array::from_fn(|i| {
                            let position = key * CHUNK as i32 + i as i32;
                            place((sequence, position), &mut reference, &mut context)
                        }),
                        covered: [false; CHUNK],
                        counts: vec![[[0; CHUNK]; 8]; libraries],
                        faults: Vec::new(),
                    });
                    chunk.covered[first..first + length].fill(true);
                    // The bases that have all that is asked of them, then those that lack something.
                    let whole = match library {
                        Some(Some(_)) => covered.saturating_sub(offset).min(length),
                        _ => 0,
                    };
                    for (locus, offset) in (first + whole..first + length).zip(offset + whole..) {
                        let quality = qualities.get(offset).and_then(|_| read.get(offset));
                        let fault = match (quality, library) {
                            (None, _) => Fault::Quality,
                            (Some(&q), _) if i64::from(q as i8) < minimum_quality => continue,
                            (_, None) => Fault::ReadGroup,
                            (_, Some(None)) => continue,
                            (_, Some(Some(0))) => Fault::Base,
                            (_, Some(Some(_))) => Fault::BaseLater,
                        };
                        chunk.faults.push((locus, fault));
                    }
                    let (Some(Some(library)), Some(minimum), 1..) =
                        (library, lowest_counted, whole)
                    else {
                        continue;
                    };
                    // Each base in its own pass, which the compiler turns into vectors.
                    for (which, &(counted, over_g)) in COUNTED.iter().enumerate() {
                        let which = 2 * which + oxidated[usize::from(over_g)];
                        let counts = &mut chunk.counts[library][which][first..first + whole];
                        let bases = bases[offset..offset + whole].iter();
                        for (n, (&base, &quality)) in counts
                            .iter_mut()
                            .zip(bases.zip(&read[offset..offset + whole]))
                        {
                            *n += u32::from((base == counted) & (quality as i8 >= minimum));
                        }
                    }
                }
            }
        }
        flush(
            &mut chunks,
            &mut calculators,
            &mut sites,
            (i32::MAX, i32::MAX),
        );
        Some((calculators, sites))
    };
    let coordinate = order == "coordinate";
    let (mut calculators, _) = walk(records, coordinate).unwrap_or_else(|| {
        let again = picard_analysis::bam_stream::Input::reopen(&input, streamed)
            .unwrap_or_else(|e| fail(&e.message()));
        walk(again.into_iter(), false).expect("a whole read is never out of order")
    });

    let sample_alias = samples
        .iter()
        .map(|(s, _)| s.to_string())
        .collect::<Vec<_>>()
        .join(",");
    let mut file = MetricsFile::new();
    for header in picard_analysis::command_line::default_headers(TOOL) {
        file.add_header(&header);
    }
    for (_, list) in calculators.drain(..) {
        for calculator in list {
            file.add_metric(&Row {
                sample_alias: sample_alias.clone(),
                library: calculator.library,
                context: calculator.context,
                sites: calculator.sites,
                metrics: finish(&calculator.counts),
            });
        }
    }
    if let Err(e) = std::fs::write(&output, file.write()) {
        fail(&format!("{e}"));
    }
}
