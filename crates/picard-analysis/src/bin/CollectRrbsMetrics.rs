//! `CollectRrbsMetrics` as a runnable binary: the covering array's port side.
//!
//! Ports `picard.analysis.CollectRrbsMetrics.doWork` and `RrbsMetricsCollector` at tag 3.4.0:
//!
//! * `customCommandLineValidation`, every message at once;
//! * the prefix that gains a `.` unless it ends in one, the sort refusal unless `ASSUME_SORTED`
//!   (whose default is false here), and the reference walker that refuses to rewind once it is
//!   assumed;
//! * every mapped record on a contig `SEQUENCE_NAMES` keeps, unfiltered otherwise: secondary,
//!   supplementary and duplicate records all count;
//! * `MultiLevelCollector`'s units, levels in declaration order and units in header order;
//! * per read: the length and mismatch filters, then each alignment block read on the strand it
//!   was sequenced from. The CpG branch reads the block's own qualities and the non-CpG branch the
//!   whole read's, with the same index, which is Picard's and is kept;
//! * each unit's CpG sites in `CpgLocation` order: contig name as a string, then the 0-based
//!   position.
//!
//! The chart is drawn by R unless `DO_NOT_CREATE_PLOTS`, and skipped with a warning where there is
//! no R (`r_charts`); the reference ignores R's exit status.

use std::collections::BTreeMap;
use std::io::{self, Write};

use htsjdk_bam::alignment_block::{alignment_blocks, AlignmentBlock};
use htsjdk_bam::header::ReadGroup;
use htsjdk_bam::sequence::complement;
use htsjdk_metrics::file::{MetricBean, MetricsFile, Value};
use htsjdk_metrics::format::format_double;
use picard_analysis::bam_stream::AsRead;
use picard_analysis::base_class::{self, all_letters, mismatches, BaseClasses};
use picard_analysis::fasta_records::{Reference, Spots, Stretch};
use picard_analysis::java_hash_map::JavaHashMap;
use picard_analysis::metrics_cli::{
    absolute, fail, open_input, refuse_validation, thrown, Args, ReferenceWalker,
};

const TOOL: &str = "CollectRrbsMetrics";
const UNKNOWN: &str = "unknown";
const UNMAPPED: u16 = 0x4;
const REVERSE: u16 = 0x10;

#[derive(Clone, Copy, PartialEq, Eq)]
enum Level {
    AllReads,
    Sample,
    Library,
    ReadGroup,
}

/// `PerUnitRrbsMetricsCollector`.
#[derive(Default, Clone)]
struct Unit {
    sample: Option<String>,
    library: Option<String>,
    read_group: Option<String>,
    cyto_converted: i64,
    cyto_total: i64,
    /// `Histogram<CpgLocation>` of the sites seen and of those converted, by contig.
    sites: Vec<Sites>,
    mapped: i64,
    small: i64,
    mismatched: i64,
    no_cpg: i64,
}

/// The CpG sites of a contig in order of position, once [`Sites::finish`] has run.
#[derive(Default, Clone)]
struct Sites(Vec<Site>);

#[derive(Clone, Copy)]
struct Site {
    position: i32,
    // shortcut: u32 counts, so at most 4G reads over a site.
    total: u32,
    converted: u32,
}

impl Sites {
    /// Counts a read at `position`: with the sites last added, where the reads of a sorted file
    /// have theirs, or as a site of its own, which [`Self::finish`] adds to the one there is.
    fn add(&mut self, position: i32, converted: bool) {
        let recent = self.0.len().saturating_sub(256);
        let at = recent + self.0[recent..].partition_point(|site| site.position < position);
        if self.0.get(at).is_none_or(|site| site.position != position) {
            let site = Site {
                position,
                total: 0,
                converted: 0,
            };
            self.0.insert(at, site);
        }
        self.0[at].total += 1;
        self.0[at].converted += u32::from(converted);
    }

    fn finish(&mut self) {
        self.0.sort_by_key(|site| site.position);
        self.0.dedup_by(|next, site| {
            let same = next.position == site.position;
            if same {
                site.total += next.total;
                site.converted += next.converted;
            }
            same
        });
    }
}

fn opt(value: &Option<String>) -> Value {
    match value {
        Some(s) => Value::Str(s.clone()),
        None => Value::Null,
    }
}

struct Summary<'a>(&'a Unit);

impl MetricBean for Summary<'_> {
    fn class_name(&self) -> &str {
        "picard.analysis.RrbsSummaryMetrics"
    }
    fn columns(&self) -> &[&'static str] {
        &[
            "READS_ALIGNED",
            "NON_CPG_BASES",
            "NON_CPG_CONVERTED_BASES",
            "PCT_NON_CPG_BASES_CONVERTED",
            "CPG_BASES_SEEN",
            "CPG_BASES_CONVERTED",
            "PCT_CPG_BASES_CONVERTED",
            "MEAN_CPG_COVERAGE",
            "MEDIAN_CPG_COVERAGE",
            "READS_WITH_NO_CPG",
            "READS_IGNORED_SHORT",
            "READS_IGNORED_MISMATCHES",
            "SAMPLE",
            "LIBRARY",
            "READ_GROUP",
        ]
    }
    fn values(&self) -> Vec<Value> {
        let u = self.0;
        // finish().
        let cyto_rate = if u.cyto_total == 0 {
            0.0
        } else {
            u.cyto_converted as f64 / u.cyto_total as f64
        };
        let sites = || u.sites.iter().flat_map(|sites| &sites.0);
        let total: i64 = sites().map(|site| i64::from(site.total)).sum();
        let converted: i64 = sites().map(|site| i64::from(site.converted)).sum();
        let seen = total as i32;
        let converted = converted as i32;
        let cpg_rate = if seen == 0 {
            0.0
        } else {
            f64::from(converted) / f64::from(seen)
        };
        // Histogram.getMeanBinSize and getMedianBinSize.
        let bins = sites().count();
        let mean = total as f64 / bins as f64;
        // How many sites have each count, for the count of the one at a place in their order.
        let mut depths: BTreeMap<u32, usize> = BTreeMap::new();
        for site in sites() {
            *depths.entry(site.total).or_default() += 1;
        }
        let nth = |n: usize| {
            let mut before = 0;
            let holds = depths.iter().find(|(_, sites)| {
                before += **sites;
                n < before
            });
            holds.map_or(0.0, |(depth, _)| f64::from(*depth))
        };
        let median = match bins {
            0 => 0.0,
            _ if bins.is_multiple_of(2) => (nth(bins / 2) + nth(bins / 2 - 1)) / 2.0,
            _ => nth(bins / 2),
        };
        vec![
            Value::Long(u.mapped),
            Value::Long(u.cyto_total),
            Value::Long(u.cyto_converted),
            Value::Double(cyto_rate),
            Value::Long(i64::from(seen)),
            Value::Long(i64::from(converted)),
            Value::Double(cpg_rate),
            Value::Double(mean),
            Value::Long(median as i32 as i64),
            Value::Long(u.no_cpg),
            Value::Long(u.small),
            Value::Long(u.mismatched),
            opt(&u.sample),
            opt(&u.library),
            opt(&u.read_group),
        ]
    }
}

/// Writes the metrics file of `RrbsCpgDetailMetrics`, whose rows are a site each and too many to
/// hold: each unit's by contig name as a string and then position.
fn write_details(
    path: &str,
    headers: &MetricsFile,
    distributors: &[(Level, Units)],
    sequences: &[&str],
) -> io::Result<()> {
    let mut out = io::BufWriter::new(std::fs::File::create(path)?);
    let empty = headers.write();
    let (before, after) = empty.split_at(empty.len() - 2);
    out.write_all(before.as_bytes())?;
    let mut order: Vec<usize> = (0..sequences.len()).collect();
    order.sort_by_key(|&contig| sequences[contig]);
    let mut first = true;
    for (_, unit) in distributors.iter().flat_map(|(_, units)| units) {
        let of = [&unit.sample, &unit.library, &unit.read_group]
            .map(|value| value.as_deref().unwrap_or(""))
            .join("\t");
        for &contig in &order {
            let Some(sites) = unit.sites.get(contig) else {
                continue;
            };
            for site in &sites.0 {
                if std::mem::take(&mut first) {
                    out.write_all(
                        b"## METRICS CLASS\tpicard.analysis.RrbsCpgDetailMetrics\n\
                        SEQUENCE_NAME\tPOSITION\tTOTAL_SITES\tCONVERTED_SITES\tPCT_CONVERTED\t\
                        SAMPLE\tLIBRARY\tREAD_GROUP\n",
                    )?;
                }
                let Site {
                    position,
                    total,
                    converted,
                } = *site;
                write!(
                    out,
                    "{}\t{position}\t{total}\t{converted}\t",
                    sequences[contig]
                )?;
                match converted {
                    0 => out.write_all(b"0")?,
                    _ if converted == total => out.write_all(b"1")?,
                    _ => {
                        let pct = f64::from(converted) / f64::from(total);
                        out.write_all(format_double(pct).as_bytes())?;
                    }
                }
                writeln!(out, "\t{of}")?;
            }
        }
    }
    out.write_all(after.as_bytes())?;
    out.flush()
}

/// One level's units, keyed the way `Distributor` keys them (`None` for a read group without the
/// attribute), in the order they were made.
type Units = Vec<(Option<String>, Unit)>;

/// What a thread has counted, and what it goes through the reference with.
struct Part<'r> {
    distributors: Vec<(Level, Units)>,
    walker: ReferenceWalker,
    reference: Spots<'r>,
}

struct Thresholds {
    min_read_length: i64,
    max_mismatch_rate: f64,
    c_quality: i64,
    next_quality: i64,
}

/// `isAboveCytoQcThreshold`.
fn above_threshold(quality: u8, next: u8, t: &Thresholds) -> bool {
    i64::from(quality as i8) >= t.c_quality && i64::from(next as i8) >= t.next_quality
}

/// `SequenceUtil.countMismatches` of a bisulfite read.
fn count_mismatches(
    read: &[u8],
    blocks: &[AlignmentBlock],
    reference: Stretch,
    negative: bool,
) -> i64 {
    let bisulfite = if negative { (b'G', b'A') } else { (b'C', b'T') };
    let of = |block: &AlignmentBlock| {
        let length = block.length as usize;
        let read = &read[block.read_start as usize - 1..][..length];
        let start = block.reference_start as usize - 1;
        mismatches(read, reference.slice(start..start + length), bisulfite)
    };
    blocks.iter().map(of).sum()
}

impl Unit {
    fn sites_of(&mut self, contig: usize) -> &mut Sites {
        if self.sites.len() <= contig {
            self.sites.resize(contig + 1, Sites::default());
        }
        &mut self.sites[contig]
    }

    fn add_site(&mut self, contig: usize, position: i32, converted: bool) {
        self.sites_of(contig).add(position, converted);
    }

    /// Counts the reads that `other` has too.
    fn merge(&mut self, other: Unit) {
        self.cyto_converted += other.cyto_converted;
        self.cyto_total += other.cyto_total;
        self.mapped += other.mapped;
        self.small += other.small;
        self.mismatched += other.mismatched;
        self.no_cpg += other.no_cpg;
        for (contig, mut sites) in other.sites.into_iter().enumerate() {
            self.sites_of(contig).0.append(&mut sites.0);
        }
    }
}

/// A CpG that counts, one that was converted, any other cytosine that counts, one converted.
const CPG: u8 = 1;
const CPG_CONVERTED: u8 = 2;
const CYTOSINE: u8 = 4;
const CONVERTED: u8 = 8;

/// What each two bases of a block are, by the first of them on the reference, many at a time.
/// `qualities` are the block's, `whole` as many from the read's first; the bases are
/// [`all_letters`].
fn call_each(
    calls: &mut Vec<u8>,
    bases: &[u8],
    read: &[u8],
    qualities: &[u8],
    whole: &[u8],
    negative: bool,
    t: &Thresholds,
) {
    calls.clear();
    let Some(count) = bases.len().checked_sub(1) else {
        return;
    };
    calls.resize(count, 0);
    // The letters on this strand of what was sequenced as a C, a T and a G, and where the first
    // and the second of a pair begin.
    let ([c, thymine, g], first, second) = if negative {
        (*b"GAC", 1, 0)
    } else {
        (*b"CTG", 0, 1)
    };
    let (under, next_under) = (&bases[first..][..count], &bases[second..][..count]);
    let (base, next_base) = (&read[first..][..count], &read[second..][..count]);
    let (quality, next) = (&qualities[first..][..count], &qualities[second..][..count]);
    // The other cytosines' are read by the place on the strand sequenced.
    let mut turned = Vec::new();
    let whole = if negative {
        turned.extend(whole.iter().rev());
        &turned
    } else {
        whole
    };
    let (own, own_next) = (&whole[first..][..count], &whole[second..][..count]);
    // More than any quality where the threshold is.
    let least = |threshold: i64| threshold.min(128) as u8;
    let (c_quality, next_quality) = (least(t.c_quality), least(t.next_quality));
    let above = |quality: u8, next: u8| {
        u8::from(quality < 128)
            & u8::from(next < 128)
            & u8::from(quality >= c_quality)
            & u8::from(next >= next_quality)
    };
    for (i, call) in calls.iter_mut().enumerate() {
        let is = |base: u8, letter: u8| u8::from(base & !0x20 == letter);
        let converted = is(base[i], thymine);
        let cytosine = is(under[i], c) & (converted | is(base[i], c));
        let same = u8::from(next_under[i] & !0x20 == next_base[i] & !0x20);
        let before_g = is(next_under[i], g);
        let cpg = cytosine & before_g & same & above(quality[i], next[i]);
        let next_same = same | is(next_under[i], c) & is(next_base[i], thymine);
        let other = cytosine & (1 - before_g) & next_same & above(own[i], own_next[i]);
        *call = (cpg | (cpg & converted) << 1) | (other << 2 | (other & converted) << 3);
    }
}

/// `PerUnitRrbsMetricsCollector.acceptRecord`.
fn accept(
    unit: &mut Unit,
    record: &htsjdk_bam::record::BamRecord,
    contig: usize,
    reference: Stretch,
    t: &Thresholds,
) {
    unit.mapped += 1;
    let length = record.read_bases.len() as i64;
    let negative = record.flags & REVERSE != 0;
    let blocks = alignment_blocks(&record.cigar, record.alignment_start);
    if length < t.min_read_length {
        unit.small += 1;
        return;
    }
    let bound = (length as f64 * t.max_mismatch_rate + 0.5).floor() as i64;
    if count_mismatches(&record.read_bases, &blocks, reference, negative) > bound {
        unit.mismatched += 1;
        return;
    }
    let classes = BaseClasses::get();
    let equal = |lhs, rhs| classes.equal(lhs, rhs);
    let mut calls = Vec::new();
    // A base on the strand the read was sequenced from.
    let sequenced = |base: u8| if negative { complement(base) } else { base };
    let cytosine = sequenced(b'C');
    let mut record_cpgs = 0;
    for block in &blocks {
        let length = block.length as usize;
        let ref_start = (block.reference_start - 1) as usize;
        let read_start = (block.read_start - 1) as usize;
        let bases = reference.slice(ref_start..ref_start + length);
        let read = &record.read_bases[read_start..read_start + length];
        let qualities = &record.base_qualities[read_start..read_start + length];
        if all_letters(bases) && all_letters(read) {
            let whole = &record.base_qualities[..length];
            call_each(&mut calls, bases, read, qualities, whole, negative, t);
            let sum = |bit: u8| base_class::count(&calls, |call| call & bit != 0);
            unit.cyto_total += sum(CYTOSINE);
            unit.cyto_converted += sum(CONVERTED);
            for (eight, eight_calls) in calls.chunks(8).enumerate() {
                if !base_class::any(eight_calls, |call| call & CPG != 0) {
                    continue;
                }
                for (at, call) in eight_calls.iter().enumerate() {
                    if call & CPG != 0 {
                        record_cpgs += 1;
                        let position = ref_start + 8 * eight + at;
                        unit.add_site(contig, position as i32, call & CPG_CONVERTED != 0);
                    }
                }
            }
            continue;
        }
        // Every site begins at a C, one with a base after it: before it, on the other strand.
        let places = usize::from(negative)..length - usize::from(!negative);
        for at in places {
            if bases[at] & !0x20 != cytosine {
                continue;
            }
            let next = if negative { at - 1 } else { at + 1 };
            let converted = equal(sequenced(read[at]), b'T');
            if !(converted || equal(sequenced(read[at]), b'C')) {
                continue;
            }
            let (under, base) = (sequenced(bases[next]), sequenced(read[next]));
            if equal(under, b'G') {
                if equal(under, base) && above_threshold(qualities[at], qualities[next], t) {
                    record_cpgs += 1;
                    let position = ref_start + at.min(next);
                    unit.add_site(contig, position as i32, converted);
                }
                continue;
            }
            // The whole read's qualities, by the place in the block.
            let index = if negative { length - 1 - at } else { at };
            if above_threshold(
                record.base_qualities[index],
                record.base_qualities[index + 1],
                t,
            ) && (equal(base, under) || equal(under, b'C') && equal(base, b'T'))
            {
                unit.cyto_total += 1;
                unit.cyto_converted += i64::from(converted);
            }
        }
    }
    if record_cpgs == 0 {
        unit.no_cpg += 1;
    }
}

fn main() {
    picard_analysis::argument_check::check("CollectRrbsMetrics");
    picard_analysis::output::install();
    let args = Args::from_env(&[
        ("I", "INPUT"),
        ("M", "METRICS_FILE_PREFIX"),
        ("R", "REFERENCE"),
        ("AS", "ASSUME_SORTED"),
        ("LEVEL", "METRIC_ACCUMULATION_LEVEL"),
    ]);
    let input = args.required("INPUT");
    let mut prefix = args.required("METRICS_FILE_PREFIX");
    let reference = args.required("REFERENCE");
    // `getReferenceSequence` is overridden to answer `REFERENCE`, which is what the reader gets.
    picard_analysis::cram_input::set_reader_reference(Some(reference.clone()));
    let t = Thresholds {
        min_read_length: args.int("MINIMUM_READ_LENGTH", 5),
        max_mismatch_rate: args.double("MAX_MISMATCH_RATE", 0.1),
        c_quality: args.int("C_QUALITY_THRESHOLD", 20),
        next_quality: args.int("NEXT_BASE_QUALITY_THRESHOLD", 10),
    };
    let mut sequence_names: JavaHashMap<()> = JavaHashMap::new();
    for name in args.all("SEQUENCE_NAMES") {
        sequence_names.put(&name, ());
    }
    let assume_sorted = args.bool("ASSUME_SORTED", false);
    let mut levels = Vec::new();
    for value in args.collection("METRIC_ACCUMULATION_LEVEL", &["ALL_READS"]) {
        let level = match value.as_str() {
            "ALL_READS" => Level::AllReads,
            "SAMPLE" => Level::Sample,
            "LIBRARY" => Level::Library,
            "READ_GROUP" => Level::ReadGroup,
            other => fail(&format!(
                "Argument 'METRIC_ACCUMULATION_LEVEL' cannot be set to '{other}'"
            )),
        };
        if !levels.contains(&level) {
            levels.push(level);
        }
    }

    // customCommandLineValidation.
    let mut messages = Vec::new();
    if t.max_mismatch_rate < 0.0 || t.max_mismatch_rate > 1.0 {
        messages.push("MAX_MISMATCH_RATE must be in the range of 0-1".to_string());
    }
    if t.c_quality < 0 {
        messages.push("C_QUALITY_THRESHOLD must be >= 0".to_string());
    }
    if t.next_quality < 0 {
        messages.push("NEXT_BASE_QUALITY_THRESHOLD must be >= 0".to_string());
    }
    if t.min_read_length <= 0 {
        messages.push("MINIMUM_READ_LENGTH must be > 0".to_string());
    }
    // DO_NOT_CREATE_PLOTS, new in Picard 3.5.0.
    let plots = !args.bool("DO_NOT_CREATE_PLOTS", false);
    if plots && picard_analysis::metrics_cli::running_in_gatk_lite_docker() {
        messages.push(picard_analysis::metrics_cli::NO_R_IN_GATK_LITE.to_string());
    }
    if !messages.is_empty() {
        refuse_validation(TOOL, &messages);
    }

    // doWork.
    if !prefix.ends_with('.') {
        prefix.push('.');
    }
    let summary_out = format!("{prefix}rrbs_summary_metrics");
    let details_out = format!("{prefix}rrbs_detail_metrics");
    let (header, records) = open_input(&input).keeping_tags(&[]).into_parts();
    if !assume_sorted && header.attributes.get("SO") != Some("coordinate") {
        thrown(&format!(
            "picard.PicardException: The input file {} does not appear to be coordinate sorted",
            absolute(&input)
        ));
    }
    let contigs = Reference::open(&reference).unwrap_or_else(|e| fail(&format!("{e:?}")));

    // MultiLevelCollector.setup: units keyed per level, in header order.
    let key_of = |level: Level, group: &ReadGroup| -> Option<String> {
        let attribute = match level {
            Level::AllReads => return None,
            Level::Sample => "SM",
            Level::Library => "LB",
            Level::ReadGroup => "PU",
        };
        group.attributes.get(attribute).map(str::to_string)
    };
    let make = |level: Level, group: Option<&ReadGroup>| -> Unit {
        let get = |a: &str| match group {
            Some(g) => g.attributes.get(a).map(str::to_string),
            None => Some(UNKNOWN.to_string()),
        };
        match level {
            Level::AllReads => Unit::default(),
            Level::Sample => Unit {
                sample: get("SM"),
                ..Unit::default()
            },
            Level::Library => Unit {
                sample: get("SM"),
                library: get("LB"),
                ..Unit::default()
            },
            Level::ReadGroup => Unit {
                sample: get("SM"),
                library: get("LB"),
                read_group: get("PU"),
                ..Unit::default()
            },
        }
    };
    let mut distributors: Vec<(Level, Units)> = Vec::new();
    for level in [
        Level::AllReads,
        Level::Sample,
        Level::Library,
        Level::ReadGroup,
    ] {
        if !levels.contains(&level) {
            continue;
        }
        let mut units: Vec<(Option<String>, Unit)> = Vec::new();
        if level == Level::AllReads {
            units.push((None, Unit::default()));
        } else {
            for group in &header.read_groups {
                let key = key_of(level, group);
                if !units.iter().any(|(k, _)| *k == key) {
                    units.push((key, make(level, Some(group))));
                }
            }
        }
        distributors.push((level, units));
    }

    let begin = || Part {
        distributors: distributors.clone(),
        walker: ReferenceWalker::default(),
        reference: contigs.spots(),
    };
    // Counts a record, or says what the tool throws for it.
    let take = |part: &mut Part, read: &AsRead| -> Result<(), String> {
        let record = &*read.record;
        if record.flags & UNMAPPED != 0 {
            return Ok(());
        }
        let contig = record.reference_index.max(0) as usize;
        let sequence = header
            .sequences
            .get(contig)
            .map(|s| s.name.as_str())
            .unwrap_or("*");
        if !sequence_names.is_empty() && !sequence_names.contains_key(sequence) {
            return Ok(());
        }
        part.walker.get(record.reference_index);
        let bases = (part.reference)
            .under(record, 0)
            .expect("a contig of the reference");
        for (level, units) in part.distributors.iter_mut() {
            let index = if *level == Level::AllReads {
                0
            } else {
                let key = (read.group_place(&header.read_groups))
                    .and_then(|group| key_of(*level, &header.read_groups[group]))
                    .unwrap_or_else(|| UNKNOWN.to_string());
                match units.iter().position(|(k, _)| k.as_deref() == Some(&key)) {
                    Some(i) => i,
                    None => {
                        if key != UNKNOWN {
                            return Err(format!(
                                "picard.PicardException: Could not find collector for {key}"
                            ));
                        }
                        units.push((Some(key), make(*level, None)));
                        units.len() - 1
                    }
                }
            };
            accept(&mut units[index].1, record, contig, bases, &t);
        }
        Ok(())
    };
    let shared = records.fold(true, begin, |part, read| take(part, read).is_ok());
    let distributors = shared.map(|parts| {
        let mut parts = parts.into_iter().map(|part| part.distributors);
        let mut all = parts.next().expect("a thread");
        for own in parts {
            for ((_, units), (_, own)) in all.iter_mut().zip(own) {
                for (place, (key, unit)) in own.into_iter().enumerate() {
                    match units.get_mut(place) {
                        Some((_, all)) => all.merge(unit),
                        None => units.push((key, unit)),
                    }
                }
            }
        }
        all
    });
    let mut distributors = distributors.unwrap_or_else(|records| {
        let mut part = begin();
        let mut records = records.lend();
        while let Some(read) = records.next_encoded() {
            take(&mut part, &read).unwrap_or_else(|thrown_for_it| thrown(&thrown_for_it));
        }
        part.distributors
    });

    let mut summary_file = MetricsFile::new();
    let mut details_file = MetricsFile::new();
    for file in [&mut summary_file, &mut details_file] {
        for header in picard_analysis::command_line::default_headers(TOOL) {
            file.add_header(&header);
        }
    }
    for (_, unit) in distributors.iter_mut().flat_map(|(_, units)| units) {
        unit.sites.iter_mut().for_each(Sites::finish);
        summary_file.add_metric(&Summary(unit));
    }
    let sequences: Vec<&str> = header.sequences.iter().map(|s| s.name.as_str()).collect();
    if let Err(e) = std::fs::write(&summary_out, summary_file.write())
        .and_then(|()| write_details(&details_out, &details_file, &distributors, &sequences))
    {
        fail(&format!("{e}"));
    }
    if plots {
        use picard_analysis::r_charts as r;
        // Picard ignores the script's return code.
        let _ = r::run(
            TOOL,
            r::Script::RrbsQc,
            &[
                r::absolute(&details_out),
                r::absolute(&summary_out),
                r::chart_path(&format!(
                    "{prefix}{}",
                    picard_analysis::collect_rrbs_metrics::PDF_FILE_EXTENSION
                )),
            ],
        );
    }
}
