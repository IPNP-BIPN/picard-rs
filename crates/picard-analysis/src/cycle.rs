//! `MeanQualityByCycle` and `CollectBaseDistributionByCycle`.
//!
//! Ported from `picard.analysis.MeanQualityByCycle` with `picard.analysis.HistogramGenerator`,
//! and `picard.analysis.CollectBaseDistributionByCycle` with its private inner
//! `HistogramGenerator`, tag 3.4.0.
//!
//! The two are stratum-mates in the calibration gate, and they are ported **in one module on
//! purpose**: they share a cycle-indexing convention that is stated in neither of them, and
//! writing it once is exactly the amortisation the gate is trying to measure.
//!
//! ## The shared convention
//!
//! A cycle is **1-based** and, for a reverse-strand read, **counted from the other end**:
//!
//! ```text
//! cycle = if reverse { length - i } else { i + 1 }
//! ```
//!
//! Note the asymmetry: the forward form is `i + 1` and the reverse form is `length - i`, so a
//! reverse-strand read's first base is cycle `length` and its last is cycle 1. The arrays are
//! therefore sized `length + 1` and index 0 is never written, which is why every output loop
//! starts at 0 and relies on the count being zero there rather than skipping it explicitly.
//!
//! The second end's cycles are offset by `firstReadLength`, which is **the last cycle that had
//! any first-end data**, not the read length. On uniform input the two coincide; on a file of
//! mixed lengths they do not.

use htsjdk_bam::header::SamHeader;
use htsjdk_bam::record::BamRecord;
use htsjdk_bam::tag::{Tag, TagValue};
use htsjdk_metrics::file::{Histogram as OutHistogram, MetricBean, Value};

use crate::bam_stream::AsRead;
use crate::single_pass_driver::Tally;

const READ_PAIRED: u16 = 0x1;
const READ_UNMAPPED: u16 = 0x4;
const READ_REVERSE: u16 = 0x10;
const SECOND_OF_PAIR: u16 = 0x80;
const VENDOR_FAILED: u16 = 0x200;
const SECONDARY: u16 = 0x100;
const SUPPLEMENTARY: u16 = 0x800;

/// Shared filter for both tools, from their `acceptRead`.
fn skip(rec: &BamRecord, pf_reads_only: bool, aligned_reads_only: bool) -> bool {
    (pf_reads_only && rec.flags & VENDOR_FAILED != 0)
        || (aligned_reads_only && rec.flags & READ_UNMAPPED != 0)
        || rec.flags & (SECONDARY | SUPPLEMENTARY) != 0
}

/// Adds `amount` of each of a read's values to its cycle's sum: `cycle = rc ? length - i : i + 1`,
/// the convention both tools index by, with `sums` starting at cycle one.
fn add_by_cycle<T: std::ops::AddAssign>(
    sums: &mut [T],
    values: &[u8],
    reverse: bool,
    amount: impl Fn(u8) -> T,
) {
    // Two loops, so that each is one the compiler vectorises.
    if reverse {
        for (sum, &value) in sums.iter_mut().rev().zip(values) {
            *sum += amount(value);
        }
    } else {
        for (sum, &value) in sums.iter_mut().zip(values) {
            *sum += amount(value);
        }
    }
}

/// How many reads reached each cycle, from how many there are of each length: all those at least
/// as long. No read has a cycle zero.
fn reads_by_cycle(lengths: &[i64]) -> Vec<i64> {
    let mut counts = lengths.to_vec();
    for cycle in (1..counts.len()).rev() {
        counts[cycle - 1] += counts[cycle];
    }
    if let Some(zero) = counts.first_mut() {
        *zero = 0;
    }
    counts
}

/// How many reads the narrow sums below hold before they go to the wide ones: as many as a byte
/// counts, and as an `i16` holds qualities of.
const FEW: usize = 255;

fn is_second_of_pair(rec: &BamRecord) -> bool {
    rec.flags & READ_PAIRED != 0 && rec.flags & SECOND_OF_PAIR != 0
}

/// `SAMUtils.fastqToPhred`, for the `OQ` tag.
/// The `byte` values as their bits: the reader takes them `as i8`.
fn fastq_to_phred(s: &str) -> Vec<u8> {
    s.chars()
        .map(|c| (c as u32 as u8).wrapping_sub(33))
        .collect()
}

// ---------------------------------------------------------------------------------------
// MeanQualityByCycle
// ---------------------------------------------------------------------------------------

/// `picard.analysis.HistogramGenerator`, reduced to what `MeanQualityByCycle` reads from it.
///
/// The class also accumulates error probabilities, which no path in this tool consults; they
/// exist for a flow-space method on the same class. Not porting them is a deliberate omission
/// rather than an oversight, and it is recorded here so a later reader does not have to
/// rediscover that the field is unused.
#[derive(Clone, Debug, Default)]
struct QualityByCycle {
    use_original_qualities: bool,
    first: QualitySums,
    second: QualitySums,
}

/// One end's qualities summed by cycle.
#[derive(Clone, Debug, Default)]
struct QualitySums {
    /// How many reads there are of each length.
    lengths: Vec<i64>,
    /// The sums but for the last few reads', whole numbers as the reference's doubles are.
    totals: Vec<i64>,
    few: Vec<i16>,
    reads: usize,
}

impl QualitySums {
    /// The qualities are Java `byte`s: one above 127 counts as negative.
    fn add(&mut self, quals: &[u8], reverse: bool) {
        let length = quals.len();
        if self.lengths.len() <= length {
            self.lengths.resize(length + 1, 0);
            self.totals.resize(length + 1, 0);
            self.few.resize(length + 1, 0);
        }
        self.lengths[length] += 1;
        add_by_cycle(&mut self.few[1..=length], quals, reverse, |q| {
            i16::from(q as i8)
        });
        self.reads += 1;
        if self.reads == FEW {
            self.settle();
        }
    }

    fn settle(&mut self) {
        for (total, few) in self.totals.iter_mut().zip(&mut self.few) {
            *total += i64::from(std::mem::take(few));
        }
        self.reads = 0;
    }
}

/// Adds `more` to `sums`, which are of as many cycles at least afterwards.
fn add_sums(sums: &mut Vec<i64>, more: &[i64]) {
    if sums.len() < more.len() {
        sums.resize(more.len(), 0);
    }
    sums.iter_mut()
        .zip(more)
        .for_each(|(sum, more)| *sum += more);
}

impl QualitySums {
    fn merge(&mut self, mut other: QualitySums) {
        self.settle();
        other.settle();
        add_sums(&mut self.lengths, &other.lengths);
        add_sums(&mut self.totals, &other.totals);
        self.few.resize(self.lengths.len(), 0);
    }
}

impl QualityByCycle {
    fn new(use_original_qualities: bool) -> Self {
        QualityByCycle {
            use_original_qualities,
            ..Default::default()
        }
    }

    fn add(&mut self, rec: &BamRecord) {
        // `getOriginalBaseQualities()` returns null when OQ is absent, and `addRecord` returns
        // immediately rather than falling back. That is the opposite of what
        // CollectQualityYieldMetrics does with the same tag.
        let original;
        let quals: &[u8] = if self.use_original_qualities {
            match rec.tags.find(Tag::new(b"OQ")).as_deref() {
                Some(TagValue::Str(s)) if !s.is_empty() => {
                    original = fastq_to_phred(s);
                    &original
                }
                _ => return,
            }
        } else {
            &rec.base_qualities
        };

        let end = if is_second_of_pair(rec) {
            &mut self.second
        } else {
            &mut self.first
        };
        end.add(quals, rec.flags & READ_REVERSE != 0);
    }

    fn is_empty(&self) -> bool {
        self.first.lengths.is_empty() && self.second.lengths.is_empty()
    }

    /// `getMeanQualityHistogram`.
    ///
    /// The first-end loop tests `firstReadTotalsByCycle[cycle] > 0`, on the **total** rather
    /// than the count, while the second-end loop tests the count. A cycle whose qualities are
    /// all zero therefore appears for a second end and not for a first.
    fn mean_quality_histogram(&mut self) -> OutHistogram {
        let label = if self.use_original_qualities {
            "MEAN_ORIGINAL_QUALITY"
        } else {
            "MEAN_QUALITY"
        };
        let mut bins: Vec<(String, f64)> = Vec::new();
        let mut first_read_length = 0usize;
        self.first.settle();
        self.second.settle();
        let counts = reads_by_cycle(&self.first.lengths);
        for (cycle, (&total, count)) in self.first.totals.iter().zip(counts).enumerate() {
            if total > 0 {
                bins.push((cycle.to_string(), total as f64 / count as f64));
                first_read_length = cycle;
            }
        }
        let counts = reads_by_cycle(&self.second.lengths);
        for (i, (&total, count)) in self.second.totals.iter().zip(counts).enumerate() {
            if count > 0 {
                let cycle = first_read_length + i;
                bins.push((cycle.to_string(), total as f64 / count as f64));
            }
        }
        // The Java accumulates into a Histogram keyed by cycle, so the bins come out in key
        // order and a repeated cycle would be summed, not duplicated.
        bins.sort_by_key(|(k, _)| k.parse::<i64>().unwrap_or(0));
        OutHistogram {
            bin_label: "CYCLE".to_string(),
            value_label: label.to_string(),
            key_class: "java.lang.Integer".to_string(),
            bins,
        }
    }
}

/// `MeanQualityByCycle`.
#[derive(Clone, Debug)]
pub struct MeanQualityByCycle {
    pub pf_reads_only: bool,
    pub aligned_reads_only: bool,
    q: QualityByCycle,
    oq: QualityByCycle,
}

impl Default for MeanQualityByCycle {
    fn default() -> Self {
        MeanQualityByCycle {
            pf_reads_only: false,
            aligned_reads_only: false,
            q: QualityByCycle::new(false),
            oq: QualityByCycle::new(true),
        }
    }
}

impl Tally for MeanQualityByCycle {
    fn accept(&mut self, _: &SamHeader, read: &AsRead) -> Result<(), String> {
        self.accept(read.record);
        Ok(())
    }

    fn merge(&mut self, other: Self) {
        for (all, part) in [(&mut self.q, other.q), (&mut self.oq, other.oq)] {
            all.first.merge(part.first);
            all.second.merge(part.second);
        }
    }
}

impl MeanQualityByCycle {
    pub fn accept(&mut self, rec: &BamRecord) {
        if skip(rec, self.pf_reads_only, self.aligned_reads_only) {
            return;
        }
        self.q.add(rec);
        self.oq.add(rec);
    }

    /// `finish`: the primary histogram always, the `OQ` one only if it saw anything.
    pub fn finish(&mut self) -> Vec<OutHistogram> {
        let mut out = vec![self.q.mean_quality_histogram()];
        if !self.oq.is_empty() {
            out.push(self.oq.mean_quality_histogram());
        }
        out
    }
}

// ---------------------------------------------------------------------------------------
// CollectBaseDistributionByCycle
// ---------------------------------------------------------------------------------------

/// `BaseDistributionByCycleMetrics`.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct BaseDistributionByCycleMetrics {
    pub read_end: i32,
    pub cycle: i32,
    pub pct_a: f64,
    pub pct_c: f64,
    pub pct_g: f64,
    pub pct_t: f64,
    pub pct_n: f64,
}

const BASE_DIST_COLUMNS: &[&str] = &[
    "READ_END", "CYCLE", "PCT_A", "PCT_C", "PCT_G", "PCT_T", "PCT_N",
];

impl MetricBean for BaseDistributionByCycleMetrics {
    fn class_name(&self) -> &str {
        // Extends MetricBase, not MultilevelMetrics, so there are no inherited columns.
        "picard.analysis.BaseDistributionByCycleMetrics"
    }
    fn columns(&self) -> &[&'static str] {
        BASE_DIST_COLUMNS
    }
    fn values(&self) -> Vec<Value> {
        vec![
            Value::Long(self.read_end as i64),
            Value::Long(self.cycle as i64),
            Value::Double(self.pct_a),
            Value::Double(self.pct_c),
            Value::Double(self.pct_g),
            Value::Double(self.pct_t),
            Value::Double(self.pct_n),
        ]
    }
}

/// `CollectBaseDistributionByCycle`.
#[derive(Clone, Debug, Default)]
pub struct CollectBaseDistributionByCycle {
    pub pf_reads_only: bool,
    pub aligned_reads_only: bool,
    first: BaseCounts,
    second: BaseCounts,
}

/// One end's bases counted by cycle.
#[derive(Clone, Debug, Default)]
struct BaseCounts {
    /// How many reads there are of each length.
    lengths: Vec<i64>,
    /// `[base][cycle]`, the bases in the order of [`BASES`], but for the last few reads' counts.
    totals: [Vec<i64>; 4],
    few: [Vec<u8>; 4],
    reads: usize,
}

/// The tool's own `baseToInt`: A, C, G, T in either case, and **everything else** as a fifth.
///
/// Not just `N`: any byte that is not one of the four, including `=` and every IUPAC ambiguity
/// code, silently becomes `PCT_N`. So `PCT_N` means "not one of the four bases", not "N", and is
/// counted here as the bases that are none of them.
///
/// The case folding is **unreachable through BAM input**, and this is worth stating because a
/// sabotage test was written for it and found nothing. BAM stores bases as nibbles and decoding
/// always yields upper case (see htsjdk-rs decision 0008), so a lower-case base cannot survive
/// the file format. The branch matters only for SAM text input, which is not yet ported. The
/// ambiguity codes *do* survive, and sabotaging their mapping diverges all 7 corpus cases.
const BASES: [u8; 4] = *b"acgt";

impl BaseCounts {
    fn add(&mut self, bases: &[u8], reverse: bool) {
        let length = bases.len();
        if self.lengths.len() <= length {
            self.lengths.resize(length + 1, 0);
            for (totals, few) in self.totals.iter_mut().zip(&mut self.few) {
                totals.resize(length + 1, 0);
                few.resize(length + 1, 0);
            }
        }
        self.lengths[length] += 1;
        for (few, wanted) in self.few.iter_mut().zip(BASES) {
            // Setting the bit folds the case, and no other byte becomes one of the four.
            add_by_cycle(&mut few[1..=length], bases, reverse, |base| {
                u8::from(base | 0x20 == wanted)
            });
        }
        self.reads += 1;
        if self.reads == FEW {
            self.settle();
        }
    }

    fn settle(&mut self) {
        for (totals, few) in self.totals.iter_mut().zip(&mut self.few) {
            for (total, few) in totals.iter_mut().zip(few) {
                *total += i64::from(std::mem::take(few));
            }
        }
        self.reads = 0;
    }

    /// A row for each cycle that was read, numbered from `offset`, and the last such cycle.
    fn rows(
        &mut self,
        read_end: i32,
        offset: usize,
        out: &mut Vec<BaseDistributionByCycleMetrics>,
    ) -> usize {
        self.settle();
        let mut last = 0;
        for (i, count) in reads_by_cycle(&self.lengths).into_iter().enumerate() {
            if count == 0 {
                continue;
            }
            let totals = self.totals.each_ref().map(|totals| totals[i]);
            let pct = |total: i64| 100.0 * total as f64 / count as f64;
            let [pct_a, pct_c, pct_g, pct_t] = totals.map(pct);
            out.push(BaseDistributionByCycleMetrics {
                read_end,
                cycle: (i + offset) as i32,
                pct_a,
                pct_c,
                pct_g,
                pct_t,
                pct_n: pct(count - totals.iter().sum::<i64>()),
            });
            last = i;
        }
        last
    }
}

impl BaseCounts {
    fn merge(&mut self, mut other: BaseCounts) {
        self.settle();
        other.settle();
        add_sums(&mut self.lengths, &other.lengths);
        for (totals, more) in self.totals.iter_mut().zip(&other.totals) {
            add_sums(totals, more);
        }
        for few in &mut self.few {
            few.resize(self.lengths.len(), 0);
        }
    }
}

impl Tally for CollectBaseDistributionByCycle {
    fn accept(&mut self, _: &SamHeader, read: &AsRead) -> Result<(), String> {
        self.accept(read.record);
        Ok(())
    }

    fn merge(&mut self, other: Self) {
        self.first.merge(other.first);
        self.second.merge(other.second);
    }
}

impl CollectBaseDistributionByCycle {
    pub fn accept(&mut self, rec: &BamRecord) {
        if skip(rec, self.pf_reads_only, self.aligned_reads_only) || rec.read_bases.is_empty() {
            return;
        }
        let end = if is_second_of_pair(rec) {
            &mut self.second
        } else {
            &mut self.first
        };
        end.add(&rec.read_bases, rec.flags & READ_REVERSE != 0);
    }

    /// `addToMetricsFile`.
    ///
    /// `firstReadLength` is the last cycle that had first-end data, and the second end's cycles
    /// are offset by it, exactly as in `MeanQualityByCycle`. The two tools reach that offset by
    /// separate code that happens to agree.
    pub fn finish(&mut self) -> Vec<BaseDistributionByCycleMetrics> {
        let mut out = Vec::new();
        let first_read_length = self.first.rows(1, 0, &mut out);
        self.second.rows(2, first_read_length, &mut out);
        out
    }

    pub fn is_empty(&self) -> bool {
        self.first.lengths.is_empty() && self.second.lengths.is_empty()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use htsjdk_bam::cigar::{Cigar, CigarElement, Op};

    fn read(bases: &[u8], quals: Vec<u8>, flags: u16) -> BamRecord {
        BamRecord {
            read_name: "r".into(),
            flags,
            reference_index: 0,
            alignment_start: 100,
            mapping_quality: 60,
            cigar: Cigar::new(vec![CigarElement {
                length: bases.len() as u32,
                op: Op::M,
            }]),
            mate_reference_index: -1,
            mate_alignment_start: 0,
            inferred_insert_size: 0,
            read_bases: bases.to_vec(),
            base_qualities: quals,
            tags: Default::default(),
        }
    }

    /// The convention is asymmetric: forward is `i + 1`, reverse is `length - i`. So a reverse
    /// read's first base is the LAST cycle, and its last base is cycle 1.
    #[test]
    fn the_cycle_convention_is_asymmetric() {
        let sums = |reverse| {
            let mut sums = [0i32; 6];
            add_by_cycle(&mut sums[1..=5], &[1, 2, 3, 4, 5], reverse, i32::from);
            sums
        };
        assert_eq!(sums(false), [0, 1, 2, 3, 4, 5]);
        assert_eq!(sums(true), [0, 5, 4, 3, 2, 1]);
    }

    /// The narrow sums go to the wide ones before they overflow, and a longer read after shorter
    /// ones keeps what those counted.
    #[test]
    fn many_reads_of_several_lengths_count_as_each_does() {
        let mut quality = MeanQualityByCycle::default();
        let mut bases = CollectBaseDistributionByCycle::default();
        for n in 0..1000 {
            let length = 2 + n / 400;
            let read = read(&b"ATTN"[..length], vec![127; length], 0);
            quality.accept(&read);
            bases.accept(&read);
        }
        let means = quality.finish().remove(0).bins;
        let expected: Vec<(String, f64)> = (1..=4).map(|c| (c.to_string(), 127.0)).collect();
        assert_eq!(means, expected);
        let rows: Vec<[f64; 3]> = bases
            .finish()
            .iter()
            .map(|row| [row.pct_a, row.pct_t, row.pct_n])
            .collect();
        let (a, t, n) = ([100.0, 0.0, 0.0], [0.0, 100.0, 0.0], [0.0, 0.0, 100.0]);
        assert_eq!(rows, [a, t, t, n]);
    }

    #[test]
    fn a_reverse_read_reverses_its_quality_profile() {
        let mut fwd = MeanQualityByCycle::default();
        fwd.accept(&read(b"ACGT", vec![10, 20, 30, 40], 0));
        let mut rev = MeanQualityByCycle::default();
        rev.accept(&read(b"ACGT", vec![10, 20, 30, 40], READ_REVERSE));

        let f: Vec<f64> = fwd.finish()[0].bins.iter().map(|(_, v)| *v).collect();
        let r: Vec<f64> = rev.finish()[0].bins.iter().map(|(_, v)| *v).collect();
        assert_eq!(f, vec![10.0, 20.0, 30.0, 40.0]);
        assert_eq!(r, vec![40.0, 30.0, 20.0, 10.0]);
    }

    /// `PCT_N` is "not one of the four bases", not "N". A `=` lands there too.
    #[test]
    fn pct_n_is_everything_that_is_not_acgt() {
        let mut c = CollectBaseDistributionByCycle::default();
        c.accept(&read(b"N=MRSVWYHKDB", vec![30; 12], 0));
        let rows = c.finish();
        assert_eq!(rows.len(), 12);
        assert!(rows.iter().all(|row| row.pct_n == 100.0));
    }

    /// The case folding exists and is unreachable through BAM, because BAM stores bases as
    /// nibbles that decode to upper case. Asserted here so the branch is covered by *something*
    /// while the conformance corpus honestly cannot reach it.
    #[test]
    fn case_folding_exists_but_no_bam_can_exercise_it() {
        let rows = |bases: &[u8]| {
            let mut c = CollectBaseDistributionByCycle::default();
            c.accept(&read(bases, vec![30; 4], 0));
            c.finish()
        };
        assert_eq!(rows(b"acgt"), rows(b"ACGT"));
        // What a BAM round trip actually yields:
        assert_eq!(
            htsjdk_bam::bases::compressed_bases_to_bytes(
                4,
                &htsjdk_bam::bases::bytes_to_compressed_bases(b"acgt").unwrap(),
                0
            ),
            b"ACGT",
            "lower case cannot survive the file format"
        );
    }

    #[test]
    fn base_percentages_are_out_of_a_hundred() {
        let mut c = CollectBaseDistributionByCycle::default();
        c.accept(&read(b"AACC", vec![30; 4], 0));
        c.accept(&read(b"AAGG", vec![30; 4], 0));
        let m = c.finish();
        assert_eq!(m.len(), 4);
        assert_eq!(m[0].pct_a, 100.0);
        assert_eq!(m[2].pct_c, 50.0);
        assert_eq!(m[2].pct_g, 50.0);
    }

    /// The `OQ` generator **returns without recording** when the tag is absent, rather than
    /// falling back to the primary qualities. That is the opposite of what
    /// `CollectQualityYieldMetrics` does with the same tag, and the two live in the same crate.
    #[test]
    fn the_oq_histogram_is_absent_rather_than_a_copy_of_the_primary_one() {
        let mut c = MeanQualityByCycle::default();
        c.accept(&read(b"ACGT", vec![30; 4], 0));
        assert_eq!(c.finish().len(), 1, "no OQ tag, so no second histogram");

        let mut r = read(b"ACGT", vec![30; 4], 0);
        r.tags.insert(Tag::new(b"OQ"), TagValue::Str("IIII".into()));
        let mut c2 = MeanQualityByCycle::default();
        c2.accept(&r);
        let out = c2.finish();
        assert_eq!(out.len(), 2);
        assert_eq!(out[1].value_label, "MEAN_ORIGINAL_QUALITY");
        assert_eq!(out[1].bins[0].1, 40.0);
    }

    #[test]
    fn secondary_and_supplementary_records_are_skipped_by_both_tools() {
        for flag in [SECONDARY, SUPPLEMENTARY] {
            let mut q = MeanQualityByCycle::default();
            q.accept(&read(b"ACGT", vec![30; 4], flag));
            assert!(q.finish()[0].bins.is_empty());

            let mut b = CollectBaseDistributionByCycle::default();
            b.accept(&read(b"ACGT", vec![30; 4], flag));
            assert!(b.finish().is_empty());
        }
    }

    /// The second end's cycles are offset by the last first-end cycle, not by the read length.
    #[test]
    fn the_second_end_is_offset_past_the_first() {
        let mut c = CollectBaseDistributionByCycle::default();
        c.accept(&read(b"AAAA", vec![30; 4], READ_PAIRED | 0x40));
        c.accept(&read(b"CCCC", vec![30; 4], READ_PAIRED | SECOND_OF_PAIR));
        let m = c.finish();
        let first: Vec<i32> = m
            .iter()
            .filter(|x| x.read_end == 1)
            .map(|x| x.cycle)
            .collect();
        let second: Vec<i32> = m
            .iter()
            .filter(|x| x.read_end == 2)
            .map(|x| x.cycle)
            .collect();
        assert_eq!(first, vec![1, 2, 3, 4]);
        assert_eq!(second, vec![5, 6, 7, 8]);
    }

    /// With no second end at all, the second-end block is skipped entirely rather than
    /// emitting zero rows.
    #[test]
    fn an_unpaired_file_emits_only_read_end_one() {
        let mut c = CollectBaseDistributionByCycle::default();
        c.accept(&read(b"ACGT", vec![30; 4], 0));
        assert!(c.finish().iter().all(|m| m.read_end == 1));
    }
}
