//! The engine behind `CollectHsMetrics` and `CollectTargetedPcrMetrics`: one pass over the
//! records, one `PerUnitTargetMetricCollector` per accumulation unit, and the `TargetMetrics` row
//! each converts into its tool's metric class.
//!
//! [`crate::collect_hs_metrics`] and [`crate::collect_targeted_pcr_metrics`] hold the partition
//! and the derived arithmetic in isolation. This applies them to a file, and reproduces two
//! things a tidier design would not:
//!
//! * **The depth and quality histograms belong to the collector, not to the unit.** Every unit's
//!   `finish` adds its targets to the same `highQualityDepthHistogram` and
//!   `unfilteredDepthHistogram`, so the second unit's median and sensitivity are computed over
//!   both units' bases, and its own consistency check -- "numbers of bases in the base quality
//!   histogram and the coverage histogram are not equal" -- compares its own quality counts
//!   against both. Any run with two units that saw on-target bases ends in that exception.
//! * **The metrics file is given the shared histograms once per unit**, so a run that survives
//!   with N units writes each histogram column N times.
//!
//! Ported from Picard 3.4.0 `TargetMetricsCollector` (and its `PerUnitTargetMetricCollector` and
//! `Coverage`), `MultiLevelCollector`, `HsMetricCollector.convertMetric`/`calculateHsPenalty`,
//! `TargetedPcrMetricsCollector.convertMetric`, and htsjdk 4.2.0
//! `SAMUtils.getNumOverlappingAlignedBasesToClip`/`clipOverlappingAlignedBases`.

use std::borrow::Cow;

use htsjdk_bam::cigar::{soft_clip_end_of_read, Cigar, CigarElement, Op};
use htsjdk_bam::record::BamRecord;
use htsjdk_metrics::histogram::Histogram;

use crate::adapter::AdapterUtility;
use crate::bam_pieces::{Relay, Work};
use crate::bam_stream::{cores, AsRead, Records};
use crate::base_class::{count, ByteCounts};
use crate::mark_duplicates::{estimate_library_size, estimate_roi};
use crate::theoretical_sensitivity::{het_snp_sensitivity, java_round, normalize};

const PAIRED: u16 = 0x1;
const UNMAPPED: u16 = 0x4;
const MATE_UNMAPPED: u16 = 0x8;
const FIRST_OF_PAIR: u16 = 0x40;
const SECONDARY: u16 = 0x100;
const VENDOR_FAILED: u16 = 0x200;
const DUPLICATE: u16 = 0x400;
const SUPPLEMENTARY: u16 = 0x800;

const LOG_ODDS_THRESHOLD: f64 = 3.0;

/// A Java exception, as `Exception in thread "main"` prints it.
pub type Thrown = String;

/// `MetricAccumulationLevel`, in the order `MultiLevelCollector.setup` lays the levels out.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Level {
    AllReads,
    Sample,
    Library,
    ReadGroup,
}

/// One `@RG`, in the three attributes the levels key on.
#[derive(Debug, Clone)]
pub struct ReadGroup {
    pub id: String,
    pub sample: Option<String>,
    pub library: Option<String>,
    pub platform_unit: Option<String>,
}

#[derive(Debug, Clone)]
pub struct Options {
    pub levels: Vec<Level>,
    pub near_distance: i32,
    pub minimum_mapping_quality: i32,
    pub minimum_base_quality: i32,
    pub clip_overlapping_reads: bool,
    pub include_indels: bool,
    pub coverage_cap: i32,
    pub sample_size: i32,
    pub probe_set_name: String,
}

/// `(sequence, start, end)`, 1-based inclusive.
pub type Span = (i32, i32, i32);

/// The panel: uniqued targets and probes, the raw target count, the genome size, and each
/// target's GC when a reference was given.
#[derive(Debug, Clone)]
pub struct Panel {
    pub targets: Vec<Span>,
    pub probes: Vec<Span>,
    pub raw_target_count: usize,
    pub genome_size: i64,
    pub target_gc: Option<Vec<f64>>,
}

/// Spans by contig and start, for the overlap queries each read makes: the same answers as a scan
/// of the whole list, in its order, without the scan.
#[derive(Debug, Clone, Default)]
pub struct SpanIndex {
    contigs: Vec<ContigSpans>,
}

/// One contig's `(start, end, index in the list)` by start, and its longest `end - start`.
type ContigSpans = (Vec<(i32, i32, usize)>, i64);

impl SpanIndex {
    pub fn new(spans: &[Span]) -> Self {
        let mut contigs: Vec<ContigSpans> = Vec::new();
        for (i, s) in spans.iter().enumerate() {
            let at = s.0 as usize;
            if contigs.len() <= at {
                contigs.resize_with(at + 1, Default::default);
            }
            let entry = &mut contigs[at];
            entry.0.push((s.1, s.2, i));
            entry.1 = entry.1.max(i64::from(s.2) - i64::from(s.1));
        }
        for (list, _) in &mut contigs {
            list.sort_unstable();
        }
        SpanIndex { contigs }
    }

    /// The list indices, ascending, of the spans on `contig` with `start <= hi` and `end >= lo`,
    /// in `found`.
    pub fn overlapping(&self, contig: i32, lo: i64, hi: i64, found: &mut Vec<usize>) {
        found.clear();
        let contig = usize::try_from(contig).ok();
        let Some((list, longest)) = contig.and_then(|contig| self.contigs.get(contig)) else {
            return;
        };
        let from = list.partition_point(|&(start, _, _)| i64::from(start) < lo - longest);
        let near = (list[from..].iter()).take_while(|&&(start, _, _)| i64::from(start) <= hi);
        let over = near.filter(|&&(_, end, _)| i64::from(end) >= lo);
        found.extend(over.map(|&(_, _, i)| i));
        found.sort_unstable();
    }
}

/// `TargetMetrics`, before its conversion.
#[derive(Debug, Clone, Default)]
pub struct TargetMetrics {
    pub probe_set: Option<String>,
    pub probe_territory: i64,
    pub on_probe_bases: i64,
    pub near_probe_bases: i64,
    pub off_probe_bases: i64,
    pub pct_selected_bases: f64,
    pub pct_off_probe: f64,
    pub on_probe_vs_selected: f64,
    pub mean_probe_coverage: f64,
    pub fold_enrichment: f64,
    // TargetMetricsBase
    pub pf_selected_pairs: i64,
    pub pf_selected_unique_pairs: i64,
    pub on_target_from_pair_bases: i64,
    // PanelMetricsBase
    pub target_territory: i64,
    pub genome_size: i64,
    pub total_reads: i64,
    pub pf_reads: i64,
    pub pf_bases: i64,
    pub pf_unique_reads: i64,
    pub pf_uq_reads_aligned: i64,
    pub pf_bases_aligned: i64,
    pub pf_uq_bases_aligned: i64,
    pub on_target_bases: i64,
    pub pct_pf_reads: f64,
    pub pct_pf_uq_reads: f64,
    pub pct_pf_uq_reads_aligned: f64,
    pub mean_target_coverage: f64,
    pub median_target_coverage: f64,
    pub max_target_coverage: i64,
    pub min_target_coverage: i64,
    pub zero_cvg_targets_pct: f64,
    pub pct_exc_dupe: f64,
    pub pct_exc_adapter: f64,
    pub pct_exc_mapq: f64,
    pub pct_exc_baseq: f64,
    pub pct_exc_overlap: f64,
    pub pct_exc_off_target: f64,
    pub fold_80_base_penalty: f64,
    /// `PCT_TARGET_BASES_1X` .. `PCT_TARGET_BASES_100000X`, seventeen of them.
    pub pct_target_bases: Vec<f64>,
    pub at_dropout: f64,
    pub gc_dropout: f64,
    pub het_snp_sensitivity: f64,
    pub het_snp_q: f64,
    // MultilevelMetrics
    pub sample: Option<String>,
    pub library: Option<String>,
    pub read_group: Option<String>,
}

struct Coverage {
    depths: Vec<i32>,
    read_count: i64,
}

impl Coverage {
    fn new(length: i32) -> Self {
        Coverage {
            depths: vec![0; length.max(0) as usize],
            read_count: 0,
        }
    }

    fn has_coverage(&self) -> bool {
        self.depths.iter().any(|&d| d > 0)
    }

    fn total(&self) -> i64 {
        self.depths.iter().map(|&depth| i64::from(depth)).sum()
    }
}

/// How many bases of a target the reads of a piece are piled on together.
const STRETCH: usize = 1 << 10;

/// [`STRETCH`] bases of a target.
struct Stretch {
    target: usize,
    number: usize,
    /// How many bases of the piece's reads are on each, and how many of a high quality.
    unfiltered: [i32; STRETCH],
    high_quality: [i32; STRETCH],
    /// How deep each was before the piece, where the cap is passed in it.
    before: Option<Box<[i32; STRETCH]>>,
}

/// Bases of a read that follow one another on a stretch.
struct Run {
    stretch: usize,
    at: usize,
    length: usize,
    /// Where their qualities are.
    from: usize,
}

/// What the reads of a piece are piled on.
#[derive(Default)]
struct Piles {
    /// The first [`Self::used`] of them are the piece's.
    stretches: Vec<Box<Stretch>>,
    used: usize,
    places: foldhash::HashMap<(usize, usize), usize>,
    /// The stretch a base was on last.
    last: usize,
    /// The reads' bases in their order, for those over the cap to be told from the others.
    runs: Vec<Run>,
    qualities: Vec<u8>,
    /// The targets each read has a base of a high quality on.
    covered: Vec<usize>,
}

impl Piles {
    fn stretch(&mut self, target: usize, number: usize) -> usize {
        let last = self.stretches[..self.used].get(self.last);
        if last.is_some_and(|last| (last.target, last.number) == (target, number)) {
            return self.last;
        }
        let next = self.used;
        let at = *self.places.entry((target, number)).or_insert(next);
        if at == next {
            if let Some(free) = self.stretches.get_mut(next) {
                (free.target, free.number) = (target, number);
                free.unfiltered.fill(0);
                free.high_quality.fill(0);
                free.before = None;
            } else {
                self.stretches.push(Box::new(Stretch {
                    target,
                    number,
                    unfiltered: [0; STRETCH],
                    high_quality: [0; STRETCH],
                    before: None,
                }));
            }
            self.used += 1;
        }
        self.last = at;
        at
    }

    /// Puts bases of these qualities on a target from its base `at` on. Whether one of them, being
    /// over 2 too, is at least `minimum`.
    fn add(&mut self, target: usize, mut at: usize, qualities: &[u8], minimum: i32) -> bool {
        let minimum = minimum.max(3);
        let (mut rest, mut covered) = (qualities, false);
        while !rest.is_empty() {
            let stretch = self.stretch(target, at / STRETCH);
            let within = at % STRETCH;
            let (here, after) = rest.split_at(rest.len().min(STRETCH - within));
            let piled = &mut *self.stretches[stretch];
            let mut high = 0;
            for ((&quality, unfiltered), depth) in (here.iter())
                .zip(&mut piled.unfiltered[within..])
                .zip(&mut piled.high_quality[within..])
            {
                let quality = i32::from(quality as i8);
                *unfiltered += i32::from(quality > 2);
                *depth += i32::from(quality >= minimum);
                high += i32::from(quality >= minimum);
            }
            covered |= high > 0;
            self.runs.push(Run {
                stretch,
                at: within,
                length: here.len(),
                from: self.qualities.len(),
            });
            self.qualities.extend_from_slice(here);
            at += here.len();
            rest = after;
        }
        covered
    }
}

struct Unit {
    metrics: TargetMetrics,
    base_q: [i64; 127],
    uncapped_base_q: [i64; 127],
    high_quality: Vec<Coverage>,
    unfiltered: Vec<Coverage>,
    hq_max_depth: i64,
    adapter_bases: i64,
    mapq_bases: i64,
}

/// What the reads that a thread takes add to a unit.
struct Share {
    /// Whether there is any.
    any: bool,
    /// Counts alone.
    metrics: TargetMetrics,
    adapter_bases: i64,
    mapq_bases: i64,
    /// The bases on the targets by quality, and those of them that were over the cap.
    qualities: ByteCounts<256>,
    over_cap: [i64; 127],
    piles: Piles,
    /// The targets and the probes that a read is near, reused.
    targets: Vec<usize>,
    probes: Vec<usize>,
}

/// What a read is looked at by.
struct Terms<'a> {
    panel: &'a Panel,
    targets: SpanIndex,
    probes: SpanIndex,
    options: &'a Options,
    adapter: AdapterUtility,
}

/// The histograms the units share.
struct Shared {
    high_quality_depth: Histogram,
    unfiltered_depth: Histogram,
    unfiltered_base_q: Histogram,
    uncapped_base_q: Histogram,
}

/// Whether the element is one of an alignment block.
fn aligns(e: &CigarElement) -> bool {
    matches!(e.op, Op::M | Op::Eq | Op::X)
}

fn aligned_bases(cigar: &Cigar) -> i64 {
    let blocks = cigar.elements.iter().filter(|e| aligns(e));
    blocks.map(|e| i64::from(e.length)).sum()
}

/// How many positions `start..=end` and the span share.
fn shared(start: i32, end: i32, span: &Span) -> i32 {
    (end.min(span.2) - start.max(span.1) + 1).max(0)
}

fn reference_length(cigar: &Cigar) -> i32 {
    cigar.reference_length() as i32
}

/// `SAMUtils.getNumOverlappingAlignedBasesToClip`.
fn overlapping_bases_to_clip(record: &BamRecord) -> i32 {
    if record.flags & PAIRED == 0
        || record.flags & UNMAPPED != 0
        || record.flags & MATE_UNMAPPED != 0
    {
        return 0;
    }
    // Only the left-most end of an overlapping pair is clipped; on a shared start, the first end.
    if record.mate_alignment_start < record.alignment_start
        || (record.mate_alignment_start == record.alignment_start
            && record.flags & FIRST_OF_PAIR != 0)
    {
        return 0;
    }
    let mut clip = 0;
    let ref_start = record.mate_alignment_start;
    let mut ref_pos = record.alignment_start;
    for e in &record.cigar.elements {
        let ref_len = if e.op.consumes_reference_bases() {
            e.length as i32
        } else {
            0
        };
        // `refStartPos <= refPos + refBasesLength - 1`
        if ref_start < ref_pos + ref_len {
            match e.op {
                Op::M => {
                    if ref_start < ref_pos {
                        clip += ref_len;
                    } else {
                        clip += (ref_pos + ref_len) - ref_start;
                    }
                }
                Op::S | Op::H | Op::P | Op::N => {}
                _ => {
                    if e.op.consumes_read_bases() {
                        clip += e.length as i32;
                    }
                }
            }
        }
        ref_pos += ref_len;
    }
    clip.max(0)
}

/// The elements a unit walks after `clipOverlappingAlignedBases`, or `None` when the clip made the
/// record unmapped (the mate starts at or before it).
fn clipped_cigar(record: &BamRecord, to_clip: i32) -> Option<Cow<'_, [CigarElement]>> {
    let elements = &record.cigar.elements;
    if to_clip <= 0 || record.flags & UNMAPPED != 0 || record.flags & MATE_UNMAPPED != 0 {
        return Some(Cow::Borrowed(elements));
    }
    if record.mate_alignment_start <= record.alignment_start {
        return None;
    }
    let mut clip_from = record.read_length() as i32 - to_clip + 1;
    if let Some(last) = elements.last() {
        if last.op == Op::S {
            clip_from -= last.length as i32;
        }
    }
    Some(Cow::Owned(soft_clip_end_of_read(clip_from, elements)))
}

impl Unit {
    fn new(
        panel: &Panel,
        options: &Options,
        [sample, library, read_group]: [Option<String>; 3],
    ) -> Self {
        let territory = |spans: &[Span]| spans.iter().map(|s| (s.2 - s.1 + 1) as i64).sum();
        let metrics = TargetMetrics {
            probe_set: Some(options.probe_set_name.clone()),
            probe_territory: territory(&panel.probes),
            target_territory: territory(&panel.targets),
            genome_size: panel.genome_size,
            sample,
            library,
            read_group,
            ..TargetMetrics::default()
        };
        let coverage = || {
            panel
                .targets
                .iter()
                .map(|t| Coverage::new(t.2 - t.1 + 1))
                .collect::<Vec<_>>()
        };
        Unit {
            metrics,
            base_q: [0; 127],
            uncapped_base_q: [0; 127],
            high_quality: coverage(),
            unfiltered: coverage(),
            hq_max_depth: 0,
            adapter_bases: 0,
            mapq_bases: 0,
        }
    }

    /// Puts the bases of a piece's reads on the targets.
    fn pile(&mut self, piles: &mut Piles, cap: i32) {
        for stretch in &mut piles.stretches[..piles.used] {
            let from = stretch.number * STRETCH;
            let all = &mut self.high_quality[stretch.target].depths[from..];
            for (all, here) in all.iter_mut().zip(&stretch.high_quality) {
                *all += here;
            }
            let all = &mut self.unfiltered[stretch.target].depths[from..];
            let sums = (all.iter().zip(&stretch.unfiltered)).map(|(all, here)| all + here);
            if sums.fold(0, i32::max) > cap {
                let mut before = Box::new([0; STRETCH]);
                (before.iter_mut().zip(&*all)).for_each(|(before, &all)| *before = all);
                stretch.before = Some(before);
            }
            for (all, here) in all.iter_mut().zip(&stretch.unfiltered) {
                *all += here;
            }
        }
        for target in piles.covered.drain(..) {
            self.high_quality[target].read_count += 1;
        }
    }

    /// Counts a thread's reads, once they are all piled.
    fn count(&mut self, share: &Share) {
        let (all, more) = (&mut self.metrics, &share.metrics);
        for (all, more) in [
            (&mut all.total_reads, more.total_reads),
            (&mut all.pf_reads, more.pf_reads),
            (&mut all.pf_unique_reads, more.pf_unique_reads),
            (&mut all.pf_uq_reads_aligned, more.pf_uq_reads_aligned),
            (&mut all.pf_bases, more.pf_bases),
            (&mut all.pf_bases_aligned, more.pf_bases_aligned),
            (&mut all.pf_uq_bases_aligned, more.pf_uq_bases_aligned),
            (&mut all.pf_selected_pairs, more.pf_selected_pairs),
            (
                &mut all.pf_selected_unique_pairs,
                more.pf_selected_unique_pairs,
            ),
            (&mut all.on_probe_bases, more.on_probe_bases),
            (&mut all.near_probe_bases, more.near_probe_bases),
            (&mut all.off_probe_bases, more.off_probe_bases),
            (&mut all.on_target_bases, more.on_target_bases),
            (
                &mut all.on_target_from_pair_bases,
                more.on_target_from_pair_bases,
            ),
            (&mut self.adapter_bases, share.adapter_bases),
            (&mut self.mapq_bases, share.mapq_bases),
        ] {
            *all += more;
        }
        // Whole numbers, to which the order they are added in is nothing.
        for (all, more) in [
            (&mut all.pct_exc_dupe, more.pct_exc_dupe),
            (&mut all.pct_exc_baseq, more.pct_exc_baseq),
            (&mut all.pct_exc_overlap, more.pct_exc_overlap),
            (&mut all.pct_exc_off_target, more.pct_exc_off_target),
        ] {
            *all += more;
        }
        for quality in 3..128 {
            let bases = share.qualities.of(quality);
            if bases > 0 {
                self.uncapped_base_q[quality] += bases;
                self.base_q[quality] += bases - share.over_cap[quality];
            }
        }
    }

    fn finish(
        &mut self,
        panel: &Panel,
        options: &Options,
        shared: &mut Shared,
    ) -> Result<(), Thrown> {
        let m = &mut self.metrics;
        m.pct_pf_reads = m.pf_reads as f64 / m.total_reads as f64;
        m.pct_pf_uq_reads = m.pf_unique_reads as f64 / m.total_reads as f64;
        m.pct_pf_uq_reads_aligned = m.pf_uq_reads_aligned as f64 / m.pf_unique_reads as f64;
        let denominator = (m.on_probe_bases + m.near_probe_bases + m.off_probe_bases) as f64;
        m.pct_selected_bases = (m.on_probe_bases + m.near_probe_bases) as f64 / denominator;
        m.pct_off_probe = m.off_probe_bases as f64 / denominator;
        m.on_probe_vs_selected =
            m.on_probe_bases as f64 / (m.on_probe_bases + m.near_probe_bases) as f64;
        m.mean_probe_coverage = m.on_probe_bases as f64 / m.probe_territory as f64;
        m.fold_enrichment = (m.on_probe_bases as f64 / denominator)
            / (m.probe_territory as f64 / m.genome_size as f64);
        let aligned = m.pf_bases_aligned as f64;
        m.pct_exc_dupe /= aligned;
        m.pct_exc_adapter = self.adapter_bases as f64 / aligned;
        m.pct_exc_mapq = self.mapq_bases as f64 / aligned;
        m.pct_exc_baseq /= aligned;
        m.pct_exc_overlap /= aligned;
        m.pct_exc_off_target /= aligned;

        // calculateTargetCoverageMetrics
        let hq = &mut shared.high_quality_depth;
        let depths = || self.high_quality.iter().flat_map(|c| &c.depths);
        let deepest = depths().copied().max().unwrap_or(0);
        self.hq_max_depth = i64::from(deepest);
        for i in 0..self.hq_max_depth {
            hq.increment_by(i as f64, 0.0);
        }
        let covered = self.high_quality.iter().filter(|c| c.has_coverage());
        let zero_targets = self.high_quality.len() - covered.count();
        const DEPTHS: [i64; 18] = [
            0, 1, 2, 10, 20, 30, 40, 50, 100, 250, 500, 1000, 2500, 5000, 10000, 25000, 50000,
            100000,
        ];
        let mut target_bases = [0i64; 18];
        let mut total_coverage: i64 = 0;
        let mut min_depth = if zero_targets > 0 { 0 } else { i64::MAX };
        // How many bases of the targets are how deep.
        let mut bases = vec![0i64; deepest as usize + 1];
        depths().for_each(|&depth| bases[depth as usize] += 1);
        for (depth, &bases) in (0i64..).zip(&bases).filter(|&(_, &bases)| bases > 0) {
            total_coverage += depth * bases;
            hq.increment_by(depth as f64, bases as f64);
            min_depth = min_depth.min(depth);
            let reached = DEPTHS.partition_point(|&threshold| threshold <= depth);
            for target_bases in &mut target_bases[..reached] {
                *target_bases += bases;
            }
        }
        m.mean_target_coverage = total_coverage as f64 / m.target_territory as f64;
        m.median_target_coverage = hq.median();
        m.max_target_coverage = self.hq_max_depth;
        m.min_target_coverage = min_depth.min(self.hq_max_depth);
        let p20 = hq.percentile(0.2).map_err(|_| {
            "java.lang.IllegalStateException: Cannot calculate percentiles when total is zero."
                .to_string()
        })?;
        m.fold_80_base_penalty = m.mean_target_coverage / p20;
        m.zero_cvg_targets_pct = zero_targets as f64 / panel.raw_target_count as f64;
        m.pct_target_bases = (1..18)
            .map(|i| target_bases[i] as f64 / target_bases[0] as f64)
            .collect();

        // calculateTheoreticalHetSensitivity
        let cap = options.coverage_cap;
        let uf = &mut shared.unfiltered_depth;
        for i in 0..cap.max(0) {
            uf.increment_by(i as f64, 0.0);
        }
        let mut bases = vec![0i64; cap.max(0) as usize + 1];
        for c in &self.unfiltered {
            if !c.has_coverage() {
                uf.increment_by(0.0, c.depths.len() as f64);
                continue;
            }
            for &depth in &c.depths {
                bases[depth.min(cap).max(0) as usize] += 1;
            }
        }
        for (depth, &bases) in (0i32..).zip(&bases).filter(|&(_, &bases)| bases > 0) {
            uf.increment_by(depth.min(cap) as f64, bases as f64);
        }
        let base_q_total: i64 = self.base_q.iter().sum();
        if base_q_total as f64 != uf.sum() {
            return Err("picard.PicardException: numbers of bases in the base quality histogram and the coverage histogram are not equal".to_string());
        }
        for (i, &v) in self.base_q.iter().enumerate() {
            shared.unfiltered_base_q.increment_by(i as f64, v as f64);
        }
        for (i, &v) in self.uncapped_base_q.iter().enumerate() {
            shared.uncapped_base_q.increment_by(i as f64, v as f64);
        }
        let depth_values = histogram_as_array(uf);
        let base_q_values = histogram_as_array(&shared.unfiltered_base_q);
        let sensitivity = het_snp_sensitivity(
            &normalize(&depth_values),
            &normalize(&base_q_values),
            options.sample_size,
            LOG_ODDS_THRESHOLD,
        )?;
        m.het_snp_sensitivity = sensitivity;
        m.het_snp_q =
            crate::theoretical_sensitivity::phred_from_error_probability(1.0 - sensitivity) as f64;

        // calculateGcMetrics
        if let Some(gc) = &panel.target_gc {
            let mut target_by_gc = [0i64; 101];
            let mut aligned_by_gc = [0i64; 101];
            for (t, c) in self.high_quality.iter().enumerate() {
                let length = c.depths.len() as i64;
                if length <= 0 {
                    continue;
                }
                let bin = java_round(gc[t] * 100.0) as i32;
                target_by_gc[bin as usize] += length;
                aligned_by_gc[bin as usize] += c.total();
            }
            let total_target: i64 = target_by_gc.iter().sum();
            let total_bases: i64 = aligned_by_gc.iter().sum();
            for i in 0..101 {
                let target_pct = target_by_gc[i] as f64 / total_target as f64;
                let aligned_pct = aligned_by_gc[i] as f64 / total_bases as f64;
                let mut dropout = (aligned_pct - target_pct) * 100.0;
                if dropout < 0.0 {
                    dropout = dropout.abs();
                    if i <= 50 {
                        m.at_dropout += dropout;
                    }
                    if i >= 50 {
                        m.gc_dropout += dropout;
                    }
                }
            }
        }
        Ok(())
    }
}

impl Share {
    fn new() -> Share {
        Share {
            any: false,
            metrics: TargetMetrics::default(),
            adapter_bases: 0,
            mapq_bases: 0,
            qualities: ByteCounts::default(),
            over_cap: [0; 127],
            piles: Piles::default(),
            targets: Vec::new(),
            probes: Vec::new(),
        }
    }

    /// Ends a piece whose reads are piled: tells the bases that were over the cap.
    fn settle(&mut self, cap: i32) {
        let piles = &mut self.piles;
        if (piles.stretches[..piles.used].iter()).any(|stretch| stretch.before.is_some()) {
            for run in &piles.runs {
                let Some(before) = &mut piles.stretches[run.stretch].before else {
                    continue;
                };
                let qualities = &piles.qualities[run.from..run.from + run.length];
                for (depth, &quality) in before[run.at..].iter_mut().zip(qualities) {
                    if quality as i8 > 2 {
                        *depth += 1;
                        self.over_cap[usize::from(quality)] += i64::from(*depth > cap);
                    }
                }
            }
        }
        piles.runs.clear();
        piles.qualities.clear();
        piles.places.clear();
        piles.used = 0;
    }

    fn accept(&mut self, record: &BamRecord, terms: &Terms) {
        let Terms { panel, options, .. } = *terms;
        self.any = true;
        let flags = record.flags;
        if flags & SECONDARY != 0 {
            return;
        }
        let unmapped = flags & UNMAPPED != 0;
        let supplementary = flags & SUPPLEMENTARY != 0;
        let duplicate = flags & DUPLICATE != 0;
        let mapped_in_pair =
            flags & PAIRED != 0 && !unmapped && flags & MATE_UNMAPPED == 0 && !supplementary;
        let qualities = &record.base_qualities;
        let bases_aligned = if unmapped {
            0
        } else {
            aligned_bases(&record.cigar)
        };
        let m = &mut self.metrics;
        if !supplementary {
            m.total_reads += 1;
            if flags & VENDOR_FAILED == 0 {
                m.pf_reads += 1;
                if !duplicate {
                    m.pf_unique_reads += 1;
                    if !unmapped {
                        m.pf_uq_reads_aligned += 1;
                    }
                }
            }
        }
        if flags & VENDOR_FAILED != 0 {
            return;
        }
        if !supplementary {
            m.pf_bases += record.read_length() as i64;
        }
        if !unmapped {
            m.pf_bases_aligned += bases_aligned;
            if !duplicate {
                m.pf_uq_bases_aligned += bases_aligned;
            }
        }
        if unmapped {
            return;
        }

        let read_start = record.alignment_start;
        let read_end = record.alignment_start + reference_length(&record.cigar) - 1;
        let sequence = record.reference_index;
        let (from, to) = (i64::from(read_start), i64::from(read_end));
        (terms.targets).overlapping(sequence, from, to, &mut self.targets);
        let near = i64::from(options.near_distance);
        (terms.probes).overlapping(sequence, from - near, to + near, &mut self.probes);
        let (targets, probes) = (&self.targets, &self.probes);

        if !supplementary
            && flags & PAIRED != 0
            && flags & FIRST_OF_PAIR != 0
            && flags & MATE_UNMAPPED == 0
            && !probes.is_empty()
        {
            m.pf_selected_pairs += 1;
            if !duplicate {
                m.pf_selected_unique_pairs += 1;
            }
        }

        if !probes.is_empty() {
            let mut on_bait: i64 = 0;
            let mut start = record.alignment_start;
            for e in &record.cigar.elements {
                if aligns(e) {
                    let end = start + e.length as i32 - 1;
                    let on = probes
                        .iter()
                        .map(|&bait| i64::from(shared(start, end, &panel.probes[bait])));
                    on_bait += on.sum::<i64>();
                }
                if e.op.consumes_reference_bases() {
                    start += e.length as i32;
                }
            }
            m.on_probe_bases += on_bait;
            m.near_probe_bases += bases_aligned - on_bait;
        } else {
            m.off_probe_bases += bases_aligned;
        }

        if duplicate {
            m.pct_exc_dupe += bases_aligned as f64;
            return;
        }
        if terms.adapter.is_adapter(record) {
            self.adapter_bases += bases_aligned;
            return;
        }
        if (record.mapping_quality as i32) < options.minimum_mapping_quality {
            self.mapq_bases += bases_aligned;
            return;
        }

        let cigar = if options.clip_overlapping_reads {
            let to_clip = overlapping_bases_to_clip(record);
            let clipped = clipped_cigar(record, to_clip);
            self.metrics.pct_exc_overlap += to_clip as f64;
            match clipped {
                Some(c) => c,
                None => return,
            }
        } else {
            Cow::Borrowed(&record.cigar.elements[..])
        };

        let m = &mut self.metrics;
        // From here on are the targets that this read is counted for.
        let counted = self.piles.covered.len();
        let minimum = options.minimum_base_quality;
        let mut read_offset: usize = 0;
        let mut ref_pos = record.alignment_start;
        for e in cigar.iter() {
            let op = e.op;
            if aligns(e) {
                // Every base of the element at once: the targets do not overlap, so those on one
                // are those of each.
                let length = e.length as usize;
                let quals = &qualities[read_offset..read_offset + length];
                let high = |quals: &[u8]| count(quals, |q| i32::from(q as i8) >= minimum);
                let high_qual = high(quals);
                let mut on_target = 0;
                for &t in targets {
                    let span = &panel.targets[t];
                    let on = shared(ref_pos, ref_pos + length as i32 - 1, span) as usize;
                    if on == 0 {
                        continue;
                    }
                    let from = (span.1 - ref_pos).max(0) as usize;
                    let quals = &quals[from..from + on];
                    on_target += high(quals);
                    let at = (ref_pos - span.1).max(0) as usize;
                    self.qualities.add(quals);
                    if self.piles.add(t, at, quals, minimum)
                        && !self.piles.covered[counted..].contains(&t)
                    {
                        self.piles.covered.push(t);
                    }
                }
                m.pct_exc_baseq += (length as i64 - high_qual) as f64;
                m.pct_exc_off_target += (high_qual - on_target) as f64;
                m.on_target_bases += on_target;
                if mapped_in_pair {
                    m.on_target_from_pair_bases += on_target;
                }
                read_offset += length;
                ref_pos += length as i32;
                continue;
            }
            let indel = matches!(op, Op::I | Op::D);
            if !(options.include_indels && indel) {
                if op.consumes_read_bases() {
                    read_offset += e.length as usize;
                }
                if op.consumes_reference_bases() {
                    ref_pos += e.length as i32;
                }
                continue;
            }
            for _ in 0..e.length {
                let qual = qualities[read_offset] as i8 as i32;
                let high_qual = qual >= options.minimum_base_quality;
                let on_target = targets.iter().any(|&t| {
                    let t = panel.targets[t];
                    ref_pos >= t.1 && ref_pos <= t.2
                });
                let per_target = op != Op::I;
                if !high_qual {
                    m.pct_exc_baseq += 1.0;
                } else if !on_target {
                    m.pct_exc_off_target += 1.0;
                } else {
                    m.on_target_bases += 1;
                    if mapped_in_pair {
                        m.on_target_from_pair_bases += 1;
                    }
                }
                if qual > 2 && per_target && on_target {
                    for &t in targets {
                        let span = panel.targets[t];
                        if ref_pos >= span.1 && ref_pos <= span.2 {
                            let quals = &qualities[read_offset..=read_offset];
                            self.qualities.add(quals);
                            let at = (ref_pos - span.1) as usize;
                            if self.piles.add(t, at, quals, minimum)
                                && !self.piles.covered[counted..].contains(&t)
                            {
                                self.piles.covered.push(t);
                            }
                        }
                    }
                }
                if op.consumes_read_bases() {
                    read_offset += 1;
                }
                if op.consumes_reference_bases() {
                    ref_pos += 1;
                }
            }
        }
    }
}

/// `normalizeHistogram`'s view of a histogram: `get(i)` for `i` in `0..size()`, a missing key
/// reading as zero.
fn histogram_as_array(h: &Histogram) -> Vec<f64> {
    (0..h.size())
        .map(|i| h.get(i as f64).unwrap_or(0.0))
        .collect()
}

/// What a run produces: one converted row per unit, in output order, and the two shared
/// histograms as they stand at the end (each written once per unit).
#[derive(Debug)]
pub struct Outcome {
    pub rows: Vec<TargetMetrics>,
    pub high_quality_depth: Vec<(i64, f64)>,
    pub uncapped_base_q: Vec<(i64, f64)>,
    /// The collector's own `getDepthHistogram` and `getBaseQualityHistogram`, as every unit left
    /// them, which `THEORETICAL_SENSITIVITY_OUTPUT` is computed from.
    pub unfiltered_depth: Vec<(f64, f64)>,
    pub unfiltered_base_q: Vec<(f64, f64)>,
    /// Each unit's high-quality coverage per target, in the order the units finished: what the
    /// per-target and per-base files are written from.
    pub units: Vec<UnitCoverage>,
}

/// One unit's `highQualityCoverageByTarget`, and the mean the per-target file normalises by.
#[derive(Debug)]
pub struct UnitCoverage {
    pub depths: Vec<Vec<i32>>,
    pub read_counts: Vec<i64>,
    pub mean_target_coverage: f64,
}

fn key_of(level: Level, group: &ReadGroup) -> Option<String> {
    match level {
        Level::AllReads => None,
        Level::Sample => group.sample.clone(),
        Level::Library => group.library.clone(),
        Level::ReadGroup => group.platform_unit.clone(),
    }
}

/// The collector's part in a read of the records, which are shared out among threads.
struct Sharing<'a, G> {
    terms: Terms<'a>,
    /// The sample, the library and the read group of each unit. A read that has no unit in a level
    /// goes to a last one of that, which there is only once it has one.
    labels: Vec<[Option<String>; 3]>,
    /// For each level the units its read groups are of, none where all reads are of one, and the
    /// one of a read in no group.
    places: Vec<(Vec<usize>, usize)>,
    group_of: G,
    units: Relay<Vec<Option<Unit>>>,
}

impl<'a, G> Sharing<'a, G> {
    fn new(
        group_of: G,
        groups: &[ReadGroup],
        panel: &'a Panel,
        options: &'a Options,
    ) -> Sharing<'a, G> {
        let (mut labels, mut places, mut units) = (Vec::new(), Vec::new(), Vec::new());
        let unit = |labels: &[Option<String>; 3]| Some(Unit::new(panel, options, labels.clone()));
        for level in [
            Level::AllReads,
            Level::Sample,
            Level::Library,
            Level::ReadGroup,
        ] {
            if !options.levels.contains(&level) {
                continue;
            }
            let label = |sample: &Option<String>, library: &Option<String>, unit| match level {
                Level::AllReads => [None, None, None],
                Level::Sample => [sample.clone(), None, None],
                Level::Library => [sample.clone(), library.clone(), None],
                Level::ReadGroup => [sample.clone(), library.clone(), unit],
            };
            let first = labels.len();
            if level == Level::AllReads {
                labels.push(label(&None, &None, None));
                units.push(unit(&labels[first]));
                places.push((Vec::new(), first));
                continue;
            }
            let mut keys: Vec<Option<String>> = Vec::new();
            for g in groups {
                let key = key_of(level, g);
                if !keys.contains(&key) {
                    keys.push(key);
                    labels.push(label(&g.sample, &g.library, g.platform_unit.clone()));
                    units.push(unit(&labels[labels.len() - 1]));
                }
            }
            let unknown = Some("unknown".to_string());
            let place_of = |key: &Option<String>| keys.iter().position(|other| other == key);
            let none = place_of(&unknown).unwrap_or_else(|| {
                labels.push(label(&unknown, &unknown, unknown.clone()));
                units.push(None);
                keys.len()
            });
            let groups = groups.iter().map(|g| key_of(level, g));
            let groups = groups.map(|key| match key {
                Some(_) => first + place_of(&key).expect("a unit of each"),
                None => first + none,
            });
            places.push((groups.collect(), first + none));
        }
        Sharing {
            terms: Terms {
                panel,
                targets: SpanIndex::new(&panel.targets),
                probes: SpanIndex::new(&panel.probes),
                options,
                adapter: AdapterUtility::with_defaults(),
            },
            labels,
            places,
            group_of,
            units: Relay::new(cores(), units),
        }
    }
}

impl<G: Fn(&AsRead) -> Option<usize> + Sync> Work for Sharing<'_, G> {
    type Part = Vec<Share>;

    fn begin(&self) -> Vec<Share> {
        self.labels.iter().map(|_| Share::new()).collect()
    }

    fn accept(&self, part: &mut Vec<Share>, read: &mut AsRead) -> bool {
        for (groups, none) in &self.places {
            let group = (!groups.is_empty())
                .then(|| (self.group_of)(read))
                .flatten();
            let unit = group.map_or(*none, |group| groups[group]);
            part[unit].accept(read.record, &self.terms);
        }
        true
    }

    fn end(&self, part: &mut Vec<Share>, number: u64) -> bool {
        let Terms { panel, options, .. } = self.terms;
        let cap = options.coverage_cap;
        let piled = self.units.pass(number, |units| {
            let shares = part.iter_mut().zip(units).zip(&self.labels);
            for ((share, unit), labels) in shares.filter(|((share, _), _)| share.any) {
                unit.get_or_insert_with(|| Unit::new(panel, options, labels.clone()))
                    .pile(&mut share.piles, cap);
            }
        });
        part.iter_mut().for_each(|share| share.settle(cap));
        piled.is_some()
    }

    fn stop(&self) {
        self.units.stop();
    }
}

/// Runs the collector over `records`. `group_of` gives each record's `@RG`, if it has one the
/// header knows.
pub fn collect(
    records: Records,
    group_of: impl Fn(&AsRead) -> Option<usize> + Sync,
    groups: &[ReadGroup],
    panel: &Panel,
    options: &Options,
) -> Result<Outcome, Thrown> {
    let mut sharing = Sharing::new(&group_of, groups, panel, options);
    let parts = records
        .share(false, false, &sharing)
        .unwrap_or_else(|records| {
            sharing = Sharing::new(&group_of, groups, panel, options);
            let (mut part, mut pieces, mut taken) = (sharing.begin(), 0, 0u64);
            let mut records = records.lend();
            while let Some(mut read) = records.next_encoded() {
                sharing.accept(&mut part, &mut read);
                taken += 1;
                if taken % 4096 == 0 {
                    sharing.end(&mut part, pieces);
                    pieces += 1;
                }
            }
            sharing.end(&mut part, pieces);
            vec![part]
        });
    let (_, units) = sharing.units.into_inner().expect("no thread stopped");
    let mut units: Vec<Option<Unit>> = units;
    for part in &parts {
        for (unit, share) in units.iter_mut().zip(part) {
            unit.iter_mut().for_each(|unit| unit.count(share));
        }
    }

    let mut shared = Shared {
        high_quality_depth: Histogram::new(
            "coverage_or_base_quality",
            "high_quality_coverage_count",
        ),
        unfiltered_depth: Histogram::new("coverage_or_base_quality", "unfiltered_coverage_count"),
        unfiltered_base_q: Histogram::new("baseq", "unfiltered_baseq_count"),
        uncapped_base_q: Histogram::new("baseq", "unfiltered_baseq_count"),
    };
    let mut units: Vec<Unit> = units.into_iter().flatten().collect();
    for unit in &mut units {
        unit.finish(panel, options, &mut shared)?;
    }
    let (units, rows) = (units.into_iter())
        .map(|unit| {
            let targets = unit.high_quality.into_iter();
            let (depths, read_counts) = targets.map(|c| (c.depths, c.read_count)).unzip();
            let coverage = UnitCoverage {
                depths,
                read_counts,
                mean_target_coverage: unit.metrics.mean_target_coverage,
            };
            (coverage, unit.metrics)
        })
        .unzip();
    let bins = |h: &Histogram| h.bins().map(|(k, v)| (k as i64, v)).collect::<Vec<_>>();
    let raw = |h: &Histogram| h.bins().collect::<Vec<(f64, f64)>>();
    Ok(Outcome {
        rows,
        high_quality_depth: bins(&shared.high_quality_depth),
        uncapped_base_q: bins(&shared.uncapped_base_q),
        unfiltered_depth: raw(&shared.unfiltered_depth),
        unfiltered_base_q: raw(&shared.unfiltered_base_q),
        units,
    })
}

/// `HsMetricCollector.calculateHsPenalty`.
pub fn hs_penalty(library_size: Option<i64>, m: &TargetMetrics, goal: i32) -> f64 {
    let Some(size) = library_size else {
        return 0.0;
    };
    let mean_coverage = m.on_target_from_pair_bases as f64 / m.target_territory as f64;
    let fold80 = m.fold_80_base_penalty;
    let pairs = m.pf_selected_pairs;
    let unique_pairs = m.pf_selected_unique_pairs;
    let on_target_pct = m.on_target_bases as f64 / m.pf_uq_bases_aligned as f64;
    let goal_multiplier = (goal as f64 / mean_coverage) * fold80;
    let mut pair_multiplier = goal_multiplier;
    let mut increment = 1.0;
    let mut going_up = goal_multiplier >= 1.0;
    let mut final_multiplier = -1.0;
    for _ in 0..10000 {
        let unique_multiplier = estimate_roi(size, pair_multiplier, pairs, unique_pairs);
        if (unique_multiplier - goal_multiplier).abs() / goal_multiplier <= 0.001 {
            final_multiplier = pair_multiplier;
            break;
        } else if (unique_multiplier > goal_multiplier && going_up)
            || (unique_multiplier < goal_multiplier && !going_up)
        {
            increment /= 2.0;
            going_up = !going_up;
        }
        pair_multiplier += if going_up { increment } else { -increment };
    }
    if final_multiplier == -1.0 {
        -1.0
    } else {
        let unique_fraction =
            (unique_pairs as f64 * goal_multiplier) / (pairs as f64 * final_multiplier);
        (1.0 / unique_fraction) * fold80 * (1.0 / on_target_pct)
    }
}

/// `DuplicationMetrics.estimateLibrarySize`, re-exported for the HS conversion.
pub fn library_size(m: &TargetMetrics) -> Option<i64> {
    estimate_library_size(m.pf_selected_pairs, m.pf_selected_unique_pairs)
}

/// `SequenceUtil.calculateGc`.
pub fn calculate_gc(bases: &[u8]) -> f64 {
    let gcs = bases
        .iter()
        .filter(|&&b| matches!(b, b'C' | b'G' | b'c' | b'g'))
        .count();
    gcs as f64 / bases.len() as f64
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_index_answers_as_the_scan() {
        // A small LCG: spans of every shape, some longer than others, some reversed.
        let mut x: u64 = 7;
        let mut next = |m: u64| {
            x = x
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            ((x >> 33) % m) as i32
        };
        let spans: Vec<Span> = (0..500)
            .map(|_| {
                let start = next(10_000);
                (next(3), start, start + next(400) - 20)
            })
            .collect();
        let index = SpanIndex::new(&spans);
        let mut found = Vec::new();
        for _ in 0..2000 {
            let (contig, lo) = (next(4), i64::from(next(10_500)) - 200);
            let hi = lo + i64::from(next(300));
            let scan: Vec<usize> = (0..spans.len())
                .filter(|&i| {
                    let s = spans[i];
                    s.0 == contig && i64::from(s.1) <= hi && i64::from(s.2) >= lo
                })
                .collect();
            index.overlapping(contig, lo, hi, &mut found);
            assert_eq!(found, scan);
        }
    }

    #[test]
    fn shared_out_the_reads_count_the_same() {
        let dir = std::env::temp_dir().join(format!("targeted.{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let at = |name: &str| dir.join(name).display().to_string();
        let head = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:a\tLN:100000\n";
        let text = crate::bam_pieces::tests::write_bam(
            &at("reads.bam"),
            head,
            |i, bases, quals| {
                let (start, length) = (1 + i * 3, bases.len());
                let flags = 0x1 + 0x400 * usize::from(i % 13 == 0) + (0x40 << (i % 2));
                let quality = if i % 11 == 0 { 3 } else { 60 };
                let cigar = match i % 4 {
                    0 => format!("5S{}M", length - 5),
                    1 => format!("30M9D{}M", length - 30),
                    2 => format!("30M2I{}M", length - 32),
                    _ => format!("{length}M"),
                };
                let mate = start + 40 + i % 50;
                format!("r{i}\t{flags}\ta\t{start}\t{quality}\t{cigar}\t=\t{mate}\t0\t{bases}\t{quals}\n")
            },
        );
        // Read in turn, its pieces are others.
        std::fs::write(at("reads.sam"), text).unwrap();
        let targets = vec![(0, 100, 2200), (0, 5000, 5001), (0, 20_000, 60_000)];
        let panel = Panel {
            raw_target_count: targets.len(),
            probes: vec![(0, 50, 2300), (0, 30_000, 50_000)],
            genome_size: 100_000,
            target_gc: Some(vec![0.25, 0.5, 0.75]),
            targets,
        };
        let groups = [ReadGroup {
            id: "g".to_string(),
            sample: None,
            library: None,
            platform_unit: Some("p".to_string()),
        }];
        for (level, coverage_cap, include_indels) in [
            (Level::AllReads, 200, false),
            (Level::AllReads, 9, true),
            (Level::ReadGroup, 1, false),
        ] {
            let options = Options {
                levels: vec![level],
                near_distance: 250,
                minimum_mapping_quality: 20,
                minimum_base_quality: 20,
                clip_overlapping_reads: true,
                include_indels,
                coverage_cap,
                sample_size: 100,
                probe_set_name: "probes".to_string(),
            };
            let outcome = |name: &str| {
                let records = crate::bam_stream::Input::open(&at(name)).unwrap();
                collect(records.into_parts().1, |_| None, &groups, &panel, &options).unwrap()
            };
            let shared = outcome("reads.bam");
            assert_eq!(format!("{shared:?}"), format!("{:?}", outcome("reads.sam")));
            let all = &shared.units[shared.units.len() - 1];
            assert_eq!(
                shared.units.len(),
                1 + usize::from(level == Level::ReadGroup)
            );
            assert!(all.read_counts[2] > 9000 && all.read_counts[1] > 10);
            let counted = |bins: &[(f64, f64)]| bins.iter().map(|bin| bin.1).sum::<f64>();
            assert_eq!(
                counted(&shared.unfiltered_depth) as usize / shared.units.len(),
                42_104
            );
            // A base over the cap is counted without one alone.
            let capped = counted(&shared.unfiltered_base_q);
            let uncapped: f64 = shared.uncapped_base_q.iter().map(|bin| bin.1).sum();
            assert_eq!(capped < uncapped, coverage_cap < 200);
        }
        std::fs::remove_dir_all(&dir).unwrap();
    }
}
