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

/// What `computeAlleleFraction` reads of one aligned base, in place of the record it came from.
/// A quality or base the record does not have is `None`, and fails only where it is read.
struct Base {
    quality: Option<u8>,
    read_base: Option<u8>,
    flags: u16,
    /// The record's read group, as its index in the header, or [`NO_READ_GROUP`].
    read_group: u16,
}

const NO_READ_GROUP: u16 = u16::MAX;

/// Loci per pileup entry: one map entry per base was most of the walk.
const CHUNK: usize = 64;
type Chunk = Box<[Vec<Base>; CHUNK]>;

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

    // The pileups: every covered locus, with what is read of each aligned base. A coordinate
    // sorted input is counted a locus at a time, as soon as no later record can reach it.
    let insert_filter = minimum_insert > 0 || maximum_insert > 0;
    assert!(header.read_groups.len() < usize::from(NO_READ_GROUP));
    // One locus, counted into `calculators`: whether it was a site.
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
    let count = |calculators: &mut Vec<(String, Vec<Calculator>)>,
                 (sequence, position): (i32, i32),
                 pile: &[Base],
                 reference: &mut Spots,
                 context: &mut Vec<u8>,
                 counts: &mut Vec<[i64; 4]>|
     -> bool {
        if let Some(m) = &mask {
            if !m.get(sequence, position) {
                return false;
            }
        }
        if let Some(db) = &db_snp {
            if db.is_db_snp_site(&contigs.names()[sequence as usize], position) {
                return false;
            }
        }
        let (sequence, pos) = (sequence as usize, position as usize);
        if pos <= context_size || pos > reference.length(sequence) - context_size {
            return false;
        }
        let index = pos - 1;
        let window = reference
            .get(sequence, index - context_size..index + context_size + 1)
            .expect("bases of the contig");
        let base = window[context_size].to_ascii_uppercase();
        if base != b'C' && base != b'G' {
            return false;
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
        let Some(&found) = found else {
            return false;
        };
        let list = &mut calculators[found].1;
        if list.is_empty() {
            return true;
        }
        // computeAlleleFraction, every library's calculator in one pass over the pile:
        // controlA, oxidatedA, controlC, oxidatedC by library.
        counts.clear();
        counts.resize(list.len(), [0i64; 4]);
        let alternate = if base == b'C' { b'A' } else { b'T' };
        // A missing base the Java only meets in a later library's pass.
        let mut missing_base = false;
        for read in pile {
            let quality = read.quality.expect("a quality for every aligned base");
            if i64::from(quality as i8) < minimum_quality {
                continue;
            }
            let library = match group_library.get(usize::from(read.read_group)) {
                Some(&library) => library,
                None => {
                    library_of(None);
                    unreachable!()
                }
            };
            let Some(library) = library else { continue };
            let Some(read_base) = read.read_base else {
                if library == 0 {
                    panic!("a base for every aligned base");
                }
                missing_base = true;
                continue;
            };
            let as_read = if read.flags & REVERSE != 0 {
                htsjdk_bam::sequence::complement(read_base)
            } else {
                read_base
            };
            let end = if read.flags & PAIRED != 0 && read.flags & SECOND != 0 {
                2
            } else {
                1
            };
            let counts = &mut counts[library];
            if read_base == base {
                match (as_read, end) {
                    (b'G', 1) | (b'C', 2) => counts[3] += 1,
                    (b'G', 2) | (b'C', 1) => counts[2] += 1,
                    _ => {}
                }
            } else if read_base == alternate {
                match (as_read, end) {
                    (b'T', 1) | (b'A', 2) => counts[1] += 1,
                    (b'T', 2) | (b'A', 1) => counts[0] += 1,
                    _ => {}
                }
            }
        }
        assert!(!missing_base, "a base for every aligned base");
        for (calculator, counts) in list.iter_mut().zip(counts.iter()) {
            if counts.iter().sum::<i64>() > 0 {
                calculator.sites += 1;
                let c = &mut calculator.counts;
                if base == b'C' {
                    c.ref_c_control_a += counts[0];
                    c.ref_c_oxidated_a += counts[1];
                    c.ref_c_control_c += counts[2];
                    c.ref_c_oxidated_c += counts[3];
                } else {
                    c.ref_g_control_a += counts[0];
                    c.ref_g_oxidated_a += counts[1];
                    c.ref_g_control_c += counts[2];
                    c.ref_g_oxidated_c += counts[3];
                }
            }
        }
        true
    };
    // Every site, in locus order, until STOP_AFTER of them; `None` when a record of a file counted
    // as it was read reaches back before a locus already counted, which only a whole read answers.
    let walk = |records: picard_analysis::bam_stream::Records, as_read: bool| {
        let mut calculators = calculators.clone();
        let mut sites = 0i64;
        // The piles by (sequence, position / CHUNK), a chunk of loci per entry.
        let mut pileups: BTreeMap<(i32, i32), Chunk> = BTreeMap::new();
        let (mut context, mut counts) = (Vec::new(), Vec::new());
        let mut reference = contigs.spots();
        // Counts the loci before `until`; whether STOP_AFTER was reached.
        let mut flush = |pileups: &mut BTreeMap<(i32, i32), Chunk>,
                         calculators: &mut Vec<(String, Vec<Calculator>)>,
                         sites: &mut i64,
                         until: (i32, i32)| {
            while let Some(mut entry) = pileups.first_entry() {
                let (sequence, chunk) = *entry.key();
                let first = chunk * CHUNK as i32;
                if (sequence, first) >= until {
                    break;
                }
                for (i, pile) in entry.get_mut().iter_mut().enumerate() {
                    let locus = (sequence, first + i as i32);
                    if locus >= until {
                        return false;
                    }
                    if pile.is_empty() {
                        continue;
                    }
                    let pile = std::mem::take(pile);
                    if count(
                        calculators,
                        locus,
                        &pile,
                        &mut reference,
                        &mut context,
                        &mut counts,
                    ) {
                        *sites += 1;
                        if *sites >= stop_after {
                            return true;
                        }
                    }
                }
                entry.remove();
            }
            false
        };
        let mut counted_before = (i32::MIN, i32::MIN);
        for record in records {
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
                if flush(&mut pileups, &mut calculators, &mut sites, start) {
                    return Some((calculators, sites));
                }
                counted_before = start;
            }
            let read_group = read_group(&header, &record).map_or(NO_READ_GROUP, |group| {
                header
                    .read_groups
                    .iter()
                    .position(|g| std::ptr::eq(g, group))
                    .expect("a group of this header") as u16
            });
            let original = if use_oq {
                original_qualities(&record)
            } else {
                None
            };
            for block in alignment_blocks(&record.cigar, record.alignment_start) {
                for i in 0..block.length {
                    let offset = (block.read_start + i - 1) as usize;
                    // `original_qualities(..).map(|q| q[offset]).unwrap_or(base_qualities[offset])`.
                    let quality =
                        record
                            .base_qualities
                            .get(offset)
                            .and_then(|&quality| match &original {
                                Some(original) => original.get(offset).copied(),
                                None => Some(quality),
                            });
                    let position = block.reference_start + i;
                    pileups
                        .entry((record.reference_index, position.div_euclid(CHUNK as i32)))
                        .or_insert_with(|| Box::new(std::array::from_fn(|_| Vec::new())))
                        [position.rem_euclid(CHUNK as i32) as usize]
                        .push(Base {
                            quality,
                            read_base: record.read_bases.get(offset).copied(),
                            flags,
                            read_group,
                        });
                }
            }
        }
        flush(
            &mut pileups,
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
