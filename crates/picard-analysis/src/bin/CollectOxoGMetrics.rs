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

use std::collections::btree_map::Entry;
use std::collections::BTreeMap;

use htsjdk_bam::alignment_block::alignment_blocks;
use htsjdk_bam::record::BamRecord;
use htsjdk_metrics::file::{MetricBean, MetricsFile, Value};
use picard_analysis::bam_stream::{AsRead, Records};
use picard_analysis::collect_oxo_g_metrics::{finish, Counts, Metrics};
use picard_analysis::fasta_records::{Reference, Spots};
use picard_analysis::java_hash_map::JavaHashMap;
use picard_analysis::metrics_cli::{
    fail, open_input, original_qualities, read_interval_list, refuse_validation, sort_order,
    thrown, Args, DbSnpMask, IntervalMask,
};
use picard_analysis::stream_output::{check_file_is_readable, check_file_is_writable};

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

/// A run of loci, what `computeAlleleFraction` asks of each counted as the reads go by. The sets of
/// loci have a bit for each.
struct Chunk {
    /// The loci that may be sites, those of them over a `G`, and the place of each in the
    /// calculators.
    sites: u64,
    over_g: u64,
    places: [u32; CHUNK],
    /// The loci a read aligns a base to.
    covered: u64,
    /// The libraries that have reads here: a file may have hundreds, and few of them at a place.
    counts: Vec<(usize, Counted)>,
    faults: Vec<(usize, Fault)>,
}

impl Chunk {
    /// What is counted of `library`.
    fn of(&mut self, library: usize) -> &mut Counted {
        let at = self.counts.iter().position(|(of, _)| *of == library);
        let at = at.unwrap_or_else(|| {
            self.counts.push((library, Counted::NONE));
            self.counts.len() - 1
        });
        &mut self.counts[at].1
    }

    /// Counts the reads that `other`, of the same loci, has too.
    fn merge(&mut self, other: Chunk) {
        self.covered |= other.covered;
        for (library, other) in other.counts {
            self.of(library).merge(other);
        }
        self.faults.extend(other.faults);
    }
}

/// By locus, the reads of each of [`COUNTED`] that are controls and those that may be oxidated.
struct Counted {
    /// A byte each, so that the compiler counts sixteen loci at a time.
    few: [[u8; CHUNK]; 8],
    /// How many reads those are of.
    reads: u8,
    /// Those of the reads before, where there are more than a byte counts.
    more: Option<Box<[[u32; CHUNK]; 8]>>,
}

impl Counted {
    const NONE: Counted = Counted {
        few: [[0; CHUNK]; 8],
        reads: 0,
        more: None,
    };

    /// Counts a read's `letters`, 0 where it has none to count.
    fn add(&mut self, letters: &[u8; CHUNK], oxidated: [usize; 2]) {
        if self.reads == u8::MAX {
            self.more();
        }
        self.reads += 1;
        for (which, &(counted, over_g)) in COUNTED.iter().enumerate() {
            let few = &mut self.few[2 * which + oxidated[usize::from(over_g)]];
            for (n, &letter) in few.iter_mut().zip(letters) {
                *n += u8::from(letter == counted);
            }
        }
    }

    /// `self.more`, with those of the bytes put there.
    fn more(&mut self) -> &mut [[u32; CHUNK]; 8] {
        let more = self.more.get_or_insert_with(|| Box::new([[0; CHUNK]; 8]));
        for (more, few) in more.iter_mut().zip(&mut self.few) {
            for (more, few) in more.iter_mut().zip(few) {
                *more += u32::from(std::mem::take(few));
            }
        }
        self.reads = 0;
        more
    }

    /// Counts the reads that `other` has too.
    fn merge(&mut self, mut other: Counted) {
        for (more, other) in self.more().iter_mut().zip(other.more()) {
            for (more, other) in more.iter_mut().zip(other) {
                *more += *other;
            }
        }
    }

    fn at(&self, which: usize, locus: usize) -> i64 {
        let more = self.more.as_ref().map_or(0, |more| more[which][locus]);
        i64::from(more) + i64::from(self.few[which][locus])
    }
}

/// The runs of loci by (sequence, position / CHUNK).
type Chunks = BTreeMap<(i32, i32), Chunk>;

/// What a thread has counted.
struct Walk<'r> {
    chunks: Chunks,
    calculators: Vec<(String, Vec<Calculator>)>,
    sites: i64,
    /// The start of the first record counted since the last turn, and that of the last one.
    ends: Option<[(i32, i32); 2]>,
    /// Whether the records have reached one that is not placed, after which none counts.
    ended: bool,
    reference: Spots<'r>,
    /// Reused.
    context: Vec<u8>,
}

/// What becomes of a record.
enum Taken {
    No,
    Yes,
    /// It and what follows are not looked at.
    End,
}

/// The set of `length` loci from `first`.
fn loci(first: usize, length: usize) -> u64 {
    (u64::MAX >> (CHUNK - length)) << first
}

/// The place of each context spelled with `A`, `C`, `G` and `T` alone, two bits a base.
struct Codes(Vec<Option<u32>>);

impl Codes {
    /// `None` for contexts too long for a table of all.
    fn new<'a>(size: usize, contexts: impl Iterator<Item = &'a str>) -> Option<Codes> {
        let mut places = (size <= 9).then(|| vec![None; 1 << (2 * size)])?;
        for (place, context) in contexts.enumerate() {
            if let Some(code) = Codes::of(context.bytes()) {
                places[code] = Some(place as u32);
            }
        }
        Some(Codes(places))
    }

    fn of(bases: impl Iterator<Item = u8>) -> Option<usize> {
        let mut code = 0;
        for base in bases {
            let base = match base {
                b'A' => 0,
                b'C' => 1,
                b'G' => 2,
                b'T' => 3,
                _ => return None,
            };
            code = code << 2 | base;
        }
        Some(code)
    }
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
    // `doWork` checks the files before it opens one.
    check_file_is_readable(&input)
        .and_then(|()| check_file_is_writable(&output))
        .unwrap_or_else(|e| thrown(&e));
    let contigs = Reference::open(&reference).unwrap_or_else(|e| fail(&format!("{e:?}")));
    let keep: &[&[u8; 2]] = &[b"OQ"];
    let input_file = open_input(&input).keeping_tags(keep);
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
    let names = calculators.iter().map(|(context, _)| context.as_str());
    let codes = Codes::new(size as usize, names);
    // The place in `calculators` of a locus over a `C` or a `G`, unless something keeps it from being
    // a site.
    let place =
        |(sequence, position): (i32, i32), window: &[u8], context: &mut Vec<u8>| -> Option<u32> {
            if let Some(m) = &mask {
                if !m.get(sequence, position) {
                    return None;
                }
            }
            if let Some(db) = &db_snp {
                if db.is_db_snp_site(&contigs.names()[sequence as usize], position) {
                    return None;
                }
            }
            let over_c = window[context_size] == b'C';
            let complement = htsjdk_bam::sequence::complement;
            let code = match over_c {
                true => Codes::of(window.iter().copied()),
                false => Codes::of(window.iter().rev().map(|&base| complement(base))),
            };
            if let (Some(codes), Some(code)) = (&codes, code) {
                return codes.0[code];
            }
            context.clear();
            match over_c {
                true => context.extend_from_slice(window),
                false => context.extend(window.iter().rev().map(|&base| complement(base))),
            }
            // A window that is not ASCII is looked up as the String it decodes to.
            let found = if context.is_ascii() {
                context_index.get(context.as_slice())
            } else {
                context_index.get(String::from_utf8_lossy(&context[..]).as_bytes())
            };
            found.map(|&found| found as u32)
        };
    // The loci from `first` that may be sites, those of them over a `G`, and their places.
    let places = |(sequence, first): (i32, i32), reference: &mut Spots, context: &mut Vec<u8>| {
        let (mut sites, mut over_g, mut places) = (0u64, 0u64, [0; CHUNK]);
        // Those with a context on either side, from 0.
        let (first, length) = (i64::from(first) - 1, reference.length(sequence as usize));
        let from = first.max(context_size as i64) as usize;
        let to = (first + CHUNK as i64).min(length as i64 - context_size as i64);
        if to > from as i64 {
            let window = from - context_size..to as usize + context_size;
            let bases = reference.get(sequence as usize, window);
            let bases = bases.expect("bases of the contig").to_ascii_uppercase();
            for (window, index) in bases.windows(2 * context_size + 1).zip(from..) {
                let base = window[context_size];
                if base != b'C' && base != b'G' {
                    continue;
                }
                let locus = (index as i64 - first) as usize;
                if let Some(place) = place((sequence, index as i32 + 1), window, context) {
                    sites |= 1 << locus;
                    over_g |= u64::from(base == b'G') << locus;
                    places[locus] = place;
                }
            }
        }
        (sites, over_g, places)
    };
    // One site, counted into `calculators`.
    let count = |calculators: &mut Vec<(String, Vec<Calculator>)>, chunk: &Chunk, i: usize| {
        let over_g = chunk.over_g >> i & 1 == 1;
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
        let calculators = &mut calculators[chunk.places[i] as usize].1;
        for (library, counts) in &chunk.counts {
            let calculator = &mut calculators[*library];
            let first = 4 * usize::from(over_g);
            let counts: [i64; 4] = std::array::from_fn(|which| counts.at(first + which, i));
            if counts != [0; 4] {
                calculator.sites += 1;
                let [control_a, oxidated_a, control_c, oxidated_c] = counts;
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
    };
    // A quality is compared as the signed byte it is in Java; none reaches more than 127.
    let lowest_counted = i8::try_from(minimum_quality.max(i64::from(i8::MIN))).ok();
    let start_of = |record: &BamRecord| (record.reference_index, record.alignment_start);
    // The tool's filters, which replace the iterator's defaults.
    let taken = |record: &BamRecord| {
        let flags = record.flags;
        if flags & SECONDARY != 0 || flags & DUPLICATE != 0 {
            return Taken::No;
        }
        if insert_filter {
            if flags & PAIRED == 0 {
                return Taken::No;
            }
            let ins = i64::from(record.inferred_insert_size.unsigned_abs());
            if ins < minimum_insert || ins > maximum_insert {
                return Taken::No;
            }
        }
        if record.reference_index == -1 {
            return Taken::End;
        }
        if flags & UNMAPPED != 0
            || i64::from(record.mapping_quality) < minimum_mapping_quality
            || (!include_non_pf && flags & QC_FAIL != 0)
        {
            return Taken::No;
        }
        Taken::Yes
    };
    let begin = || Walk {
        chunks: Chunks::new(),
        calculators: calculators.clone(),
        sites: 0,
        ends: None,
        ended: false,
        reference: contigs.spots(),
        context: Vec::new(),
    };
    // Counts the bases of a record that is taken over the loci they are at.
    let add = |walk: &mut Walk, lent: &AsRead| {
        let Walk {
            chunks,
            reference,
            context,
            ..
        } = walk;
        let record = &*lent.record;
        let flags = record.flags;
        let group = lent.group_place(&header.read_groups);
        let library = group.map(|group| group_library[group]);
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
                let chunk = chunks.entry((sequence, key)).or_insert_with(|| {
                    let start = (sequence, key * CHUNK as i32);
                    let (sites, over_g, places) = places(start, reference, context);
                    Chunk {
                        sites,
                        over_g,
                        places,
                        covered: 0,
                        counts: Vec::with_capacity(1),
                        faults: Vec::new(),
                    }
                });
                chunk.covered |= loci(first, length);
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
                let (Some(Some(library)), Some(minimum), 1..) = (library, lowest_counted, whole)
                else {
                    continue;
                };
                let mut letters = [0; CHUNK];
                let bases = bases[offset..offset + whole].iter();
                for (letter, (&base, &quality)) in letters[first..]
                    .iter_mut()
                    .zip(bases.zip(&read[offset..offset + whole]))
                {
                    *letter = if quality as i8 >= minimum { base } else { 0 };
                }
                chunk.of(library).add(&letters, oxidated);
            }
        }
    };
    // Counts the sites before `until` in locus order; whether STOP_AFTER was reached.
    let flush = |walk: &mut Walk, until: (i32, i32)| {
        while let Some(mut entry) = walk.chunks.first_entry() {
            let (sequence, chunk) = *entry.key();
            let first = chunk * CHUNK as i32;
            if (sequence, first) >= until {
                break;
            }
            let chunk = entry.get_mut();
            // The loci of it before `until`.
            let done = match i64::from(until.1) - i64::from(first) {
                left if sequence == until.0 && left < CHUNK as i64 => loci(0, left as usize),
                _ => u64::MAX,
            };
            let mut left = chunk.covered & chunk.sites & done;
            while left != 0 {
                count(&mut walk.calculators, chunk, left.trailing_zeros() as usize);
                walk.sites += 1;
                if walk.sites >= stop_after {
                    return true;
                }
                left &= left - 1;
            }
            if done != u64::MAX {
                chunk.covered &= !done;
                return false;
            }
            entry.remove();
        }
        false
    };
    const EVERY: (i32, i32) = (i32::MAX, i32::MAX);
    // Every site, until STOP_AFTER of them; `None` when a record of a file counted as it was read
    // reaches back before a locus already counted, which only a whole read answers.
    let walk = |records: Records, as_read: bool| {
        let mut walk = begin();
        let mut counted_before = (i32::MIN, i32::MIN);
        let mut records = records.lend();
        while let Some(lent) = records.next_encoded() {
            match taken(lent.record) {
                Taken::No => continue,
                Taken::End => break,
                Taken::Yes => {}
            }
            if as_read {
                let start = start_of(lent.record);
                if start < counted_before {
                    return None;
                }
                if flush(&mut walk, start) {
                    return Some(walk.calculators);
                }
                counted_before = start;
            }
            add(&mut walk, &lent);
        }
        flush(&mut walk, EVERY);
        Some(walk.calculators)
    };
    // The same on several threads, for a file with nothing to refuse: each counts the reads of a
    // stretch of the records, adds what the one before has of the loci they may share, and leaves
    // to the next those that its reads may reach. `Err` where it takes one after the other.
    let share = |records: Records| -> Result<_, Records> {
        let accept = |walk: &mut Walk, lent: &mut AsRead| {
            match taken(lent.record) {
                _ if walk.ended => return true,
                Taken::No => return true,
                Taken::End => walk.ended = true,
                Taken::Yes => {
                    let start = start_of(lent.record);
                    let ends = walk.ends.get_or_insert([start; 2]);
                    if start < ends[1] {
                        return false;
                    }
                    ends[1] = start;
                    add(walk, lent);
                }
            }
            true
        };
        // The loci still open, the start of the last record, and whether there are to be no more.
        let none = (Chunks::new(), (i32::MIN, i32::MIN), false);
        let turn = |walk: &mut Walk, (open, last, ended): &mut (Chunks, (i32, i32), bool)| {
            if *ended {
                walk.chunks.clear();
                return true;
            }
            if let Some([first, own]) = walk.ends.take() {
                if first < std::mem::replace(last, own) {
                    return false;
                }
            }
            for (at, chunk) in std::mem::take(open) {
                match walk.chunks.entry(at) {
                    Entry::Vacant(own) => {
                        own.insert(chunk);
                    }
                    Entry::Occupied(mut own) => own.get_mut().merge(chunk),
                }
            }
            *ended = walk.ended;
            if !*ended {
                *open = (walk.chunks).split_off(&(last.0, last.1.div_euclid(CHUNK as i32)));
            }
            true
        };
        let close = |walk: &mut Walk| {
            walk.chunks.values().all(|chunk| chunk.faults.is_empty()) && !flush(walk, EVERY)
        };
        let (walks, (open, ..)) = records.fold_in_turn(begin, accept, none, turn, close)?;
        let mut all = begin();
        all.chunks = open;
        let mut settled = close(&mut all);
        for walk in walks {
            all.sites += walk.sites;
            let lists = all.calculators.iter_mut().zip(walk.calculators);
            for (all, own) in lists.flat_map(|(all, own)| all.1.iter_mut().zip(own.1)) {
                all.sites += own.sites;
                all.counts += own.counts;
            }
        }
        settled &= all.sites < stop_after;
        Ok(settled.then_some(all.calculators))
    };
    let again = || {
        picard_analysis::bam_stream::Input::reopen(&input, streamed)
            .unwrap_or_else(|e| fail(&e.message()))
            .keeping_tags(keep)
            .into_iter()
    };
    let coordinate = order == "coordinate";
    let shared = match coordinate {
        true => share(records),
        false => Err(records),
    };
    let one_after_the_other = |records| {
        walk(records, coordinate)
            .unwrap_or_else(|| walk(again(), false).expect("a whole read is never out of order"))
    };
    let mut calculators = match shared {
        Ok(Some(calculators)) => calculators,
        Ok(None) => one_after_the_other(again()),
        Err(records) => one_after_the_other(records),
    };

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
