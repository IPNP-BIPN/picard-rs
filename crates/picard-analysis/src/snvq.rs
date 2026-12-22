//! `CollectQualityYieldMetricsSNVQ`.
//!
//! Ported from `picard.analysis.CollectQualityYieldMetricsSNVQ` and its inner
//! `QualityYieldMetrics` (a `MergeableMetricBase`), tag 3.4.0. A fan-out of the QualityYield
//! archetype: it counts base-quality yield at the 20/30/40 thresholds exactly as
//! `CollectQualityYieldMetrics` does, and adds the same counts for the **SNV qualities**, the
//! per-alternate-base qualities stored in the tags `qa`, `qc`, `qg`, `qt` (q + a lowercased base
//! of `ACGT`), FASTQ encoded.
//!
//! It is entirely integer counting plus ratio derivation, with no transcendental math, so it is
//! byte-identical without any of the `gatk-jmath` machinery. The default output (this port) is the
//! metrics row only; `INCLUDE_BQ_HISTOGRAM` adds `SeriesStats`-backed histograms and is a separate
//! surface not ported here.
//!
//! The SNVQ rule for one base position: for each of the four bases `ACGT` that is **not** the read
//! base at that position, the corresponding tag's quality is one SNVQ observation. A non-`ACGT`
//! base (an `N`) is unequal to all four, so it contributes four SNVQ observations.

use crate::bam_stream::AsRead;
use crate::base_class::ByteCounts;
use std::borrow::Cow;

use htsjdk_bam::header::SamHeader;
use htsjdk_bam::record::BamRecord;
use htsjdk_bam::tag::{Tag, TagValue};
use htsjdk_metrics::file::{Histogram, MetricBean, Value};

use crate::quality_yield_flow::integer_histogram;

const SECONDARY_ALIGNMENT: u16 = 0x100;
const READ_FAILS_VENDOR_QUALITY: u16 = 0x200;
const SUPPLEMENTARY_ALIGNMENT: u16 = 0x800;

/// `SNVQ_BASE_ORDER = "ACGT"`, and the tag for each is `q` + its lowercased letter.
const BASE_ORDER: [u8; 4] = *b"ACGT";
const SNVQ_TAGS: [&[u8; 2]; 4] = [b"qa", b"qc", b"qg", b"qt"];

/// `CollectQualityYieldMetricsSNVQ$QualityYieldMetrics`, fields in declaration order.
#[derive(Debug, Clone, Default)]
pub struct SnvqMetrics {
    pub total_reads: i64,
    pub pf_reads: i64,
    pub read_length: i64,
    pub total_bases: i64,
    pub pf_bases: i64,
    pub q20_bases: i64,
    pub pf_q20_bases: i64,
    pub q30_bases: i64,
    pub pf_q30_bases: i64,
    pub q40_bases: i64,
    pub pf_q40_bases: i64,
    pub pct_q20_bases: f64,
    pub pct_q30_bases: f64,
    pub pct_q40_bases: f64,
    pub pct_pf_q20_bases: f64,
    pub pct_pf_q30_bases: f64,
    pub pct_pf_q40_bases: f64,
    pub total_snvq: i64,
    pub pf_snvq: i64,
    pub q20_snvq: i64,
    pub pf_q20_snvq: i64,
    pub q30_snvq: i64,
    pub pf_q30_snvq: i64,
    pub q40_snvq: i64,
    pub pf_q40_snvq: i64,
    pub pct_q20_snvq: f64,
    pub pct_q30_snvq: f64,
    pub pct_q40_snvq: f64,
    pub pct_pf_q20_snvq: f64,
    pub pct_pf_q30_snvq: f64,
    pub pct_pf_q40_snvq: f64,
}

const COLUMNS: &[&str] = &[
    "TOTAL_READS",
    "PF_READS",
    "READ_LENGTH",
    "TOTAL_BASES",
    "PF_BASES",
    "Q20_BASES",
    "PF_Q20_BASES",
    "Q30_BASES",
    "PF_Q30_BASES",
    "Q40_BASES",
    "PF_Q40_BASES",
    "PCT_Q20_BASES",
    "PCT_Q30_BASES",
    "PCT_Q40_BASES",
    "PCT_PF_Q20_BASES",
    "PCT_PF_Q30_BASES",
    "PCT_PF_Q40_BASES",
    "TOTAL_SNVQ",
    "PF_SNVQ",
    "Q20_SNVQ",
    "PF_Q20_SNVQ",
    "Q30_SNVQ",
    "PF_Q30_SNVQ",
    "Q40_SNVQ",
    "PF_Q40_SNVQ",
    "PCT_Q20_SNVQ",
    "PCT_Q30_SNVQ",
    "PCT_Q40_SNVQ",
    "PCT_PF_Q20_SNVQ",
    "PCT_PF_Q30_SNVQ",
    "PCT_PF_Q40_SNVQ",
];

impl MetricBean for SnvqMetrics {
    fn class_name(&self) -> &str {
        "picard.analysis.CollectQualityYieldMetricsSNVQ$QualityYieldMetrics"
    }
    fn columns(&self) -> &[&'static str] {
        COLUMNS
    }
    fn values(&self) -> Vec<Value> {
        vec![
            Value::Long(self.total_reads),
            Value::Long(self.pf_reads),
            Value::Long(self.read_length),
            Value::Long(self.total_bases),
            Value::Long(self.pf_bases),
            Value::Long(self.q20_bases),
            Value::Long(self.pf_q20_bases),
            Value::Long(self.q30_bases),
            Value::Long(self.pf_q30_bases),
            Value::Long(self.q40_bases),
            Value::Long(self.pf_q40_bases),
            Value::Double(self.pct_q20_bases),
            Value::Double(self.pct_q30_bases),
            Value::Double(self.pct_q40_bases),
            Value::Double(self.pct_pf_q20_bases),
            Value::Double(self.pct_pf_q30_bases),
            Value::Double(self.pct_pf_q40_bases),
            Value::Long(self.total_snvq),
            Value::Long(self.pf_snvq),
            Value::Long(self.q20_snvq),
            Value::Long(self.pf_q20_snvq),
            Value::Long(self.q30_snvq),
            Value::Long(self.pf_q30_snvq),
            Value::Long(self.q40_snvq),
            Value::Long(self.pf_q40_snvq),
            Value::Double(self.pct_q20_snvq),
            Value::Double(self.pct_q30_snvq),
            Value::Double(self.pct_q40_snvq),
            Value::Double(self.pct_pf_q20_snvq),
            Value::Double(self.pct_pf_q30_snvq),
            Value::Double(self.pct_pf_q40_snvq),
        ]
    }
}

/// The collector. `INCLUDE_SECONDARY_ALIGNMENTS`/`INCLUDE_SUPPLEMENTAL_ALIGNMENTS` default false,
/// as in the tool; the default (`ALTERNATE_QUALITY_ATTRIBUTE = null`) quality source is the read's
/// own base qualities.
/// How many qualities there are, and how many of 20, 30 and 40 at least.
type Tally = [i64; 4];

/// Adds to `sums` those of the qualities `text` spells from `first` up, of the bases that are not
/// `own`: many at a time, in as many as a byte counts.
fn tally(sums: &mut Tally, text: &[u8], first: u8, bases: &[u8], own: Option<u8>) {
    for (text, bases) in text.chunks(255).zip(bases.chunks(255)) {
        let mut few = [0u8; 4];
        for (&c, &base) in text.iter().zip(bases) {
            let counts = own.map_or(1, |own| u8::from(base != own));
            let quality = c.wrapping_sub(first);
            few[0] += counts;
            few[1] += counts & u8::from(quality >= 20);
            few[2] += counts & u8::from(quality >= 30);
            few[3] += counts & u8::from(quality >= 40);
        }
        for (sum, few) in sums.iter_mut().zip(few) {
            *sum += i64::from(few);
        }
    }
}

#[derive(Clone, Default)]
pub struct SnvqCollector {
    /// Those of every read, and of the reads that pass the vendor filter.
    base_tallies: [Tally; 2],
    snvq_tallies: [Tally; 2],
    include_secondary: bool,
    include_supplemental: bool,
    metrics: SnvqMetrics,
    /// `ALTERNATE_QUALITY_ATTRIBUTE`: a tag of FASTQ-encoded qualities read instead of the base
    /// qualities.
    alternate_quality_attribute: Option<String>,
    /// `INCLUDE_BQ_HISTOGRAM`: how often each quality is met, and each of the bases a read does not
    /// have, those of each base apart.
    include_histogram: bool,
    base_counts: ByteCounts<256>,
    snvq_counts: [ByteCounts<256>; 4],
    /// The same two at each position of the read.
    quality_by_position: ByPosition,
    snvq_by_position: ByPosition,
    /// The qualities of a read's bases that are not one base, reused.
    others: Vec<u8>,
}

/// The sums and the counts `SeriesStats.getMean` divides, at each position of a read: whole numbers
/// as its doubles are.
#[derive(Clone, Default)]
struct ByPosition {
    /// Of the last reads, as many as two bytes hold the sums of.
    few: Vec<(u16, u16)>,
    reads: u32,
    all: Vec<(i64, i64)>,
}

impl ByPosition {
    /// The four qualities of a base add up to 4 * 93 at most, and one to 255.
    const READS: u32 = u16::MAX as u32 / (4 * 93);

    /// Makes room for a read of `length`.
    fn next_read(&mut self, length: usize) {
        if self.few.len() < length {
            self.few.resize(length, (0, 0));
            self.all.resize(length, (0, 0));
        }
        if self.reads == Self::READS {
            self.add_up();
        }
        self.reads += 1;
    }

    fn add_up(&mut self) {
        for (all, few) in self.all.iter_mut().zip(&mut self.few) {
            let (total, count) = std::mem::take(few);
            all.0 += i64::from(total);
            all.1 += i64::from(count);
        }
        self.reads = 0;
    }

    fn merge(&mut self, mut other: ByPosition) {
        self.add_up();
        other.add_up();
        if self.all.len() < other.all.len() {
            self.few.resize(other.all.len(), (0, 0));
            self.all.resize(other.all.len(), (0, 0));
        }
        for (all, more) in self.all.iter_mut().zip(other.all) {
            all.0 += more.0;
            all.1 += more.1;
        }
    }

    fn means(mut self) -> impl Iterator<Item = f64> {
        self.add_up();
        let mean = |(total, count)| total as f64 / count as f64;
        self.all.into_iter().map(mean)
    }
}

/// What a base's own character is counted as, being none: more than any FASTQ character gives.
const OWN_BASE: usize = 255;

impl crate::single_pass_driver::Tally for SnvqCollector {
    fn accept(&mut self, _: &SamHeader, read: &AsRead) -> Result<(), String> {
        self.try_accept(read.record)
    }

    fn merge(&mut self, other: Self) {
        let (all, more) = (&mut self.metrics, other.metrics);
        all.total_reads += more.total_reads;
        all.pf_reads += more.pf_reads;
        all.total_bases += more.total_bases;
        all.pf_bases += more.pf_bases;
        let tallies = self.base_tallies.iter_mut().chain(&mut self.snvq_tallies);
        let others = other.base_tallies.iter().chain(&other.snvq_tallies);
        for (sum, more) in tallies.flatten().zip(others.flatten()) {
            *sum += more;
        }
        self.base_counts.merge(&other.base_counts);
        for (counts, more) in self.snvq_counts.iter_mut().zip(&other.snvq_counts) {
            counts.merge(more);
        }
        self.quality_by_position.merge(other.quality_by_position);
        self.snvq_by_position.merge(other.snvq_by_position);
    }
}

impl SnvqCollector {
    pub fn new(include_secondary: bool, include_supplemental: bool) -> Self {
        SnvqCollector {
            include_secondary,
            include_supplemental,
            ..Default::default()
        }
    }

    /// The whole constructor: the alternate quality tag and the histogram switch as well.
    pub fn with_options(
        alternate_quality_attribute: Option<String>,
        include_secondary: bool,
        include_supplemental: bool,
        include_histogram: bool,
    ) -> Self {
        SnvqCollector {
            include_secondary,
            include_supplemental,
            alternate_quality_attribute,
            include_histogram,
            ..Default::default()
        }
    }

    pub fn accept(&mut self, rec: &BamRecord) {
        self.try_accept(rec)
            .unwrap_or_else(|message| panic!("{message}"));
    }

    /// `acceptRecord`. An `Err` is the Java exception, class and message.
    pub fn try_accept(&mut self, rec: &BamRecord) -> Result<(), String> {
        if !self.include_secondary && rec.flags & SECONDARY_ALIGNMENT != 0 {
            return Ok(());
        }
        if !self.include_supplemental && rec.flags & SUPPLEMENTARY_ALIGNMENT != 0 {
            return Ok(());
        }

        let alternate: Vec<u8>;
        let quals: &[u8] = match &self.alternate_quality_attribute {
            Some(name) => {
                let tag = name.as_bytes();
                let text =
                    match (tag.len() == 2)
                        .then(|| rec.tags.find(Tag::new(&[tag[0], tag[1]])))
                        .flatten()
                        .map(Cow::into_owned)
                    {
                        Some(TagValue::Str(s)) => s.into_bytes(),
                        _ => return Err(
                            "java.lang.NullPointerException: Cannot invoke \"String.getBytes()\" \
                             because the return value of \
                             \"htsjdk.samtools.SAMRecord.getStringAttribute(String)\" is null"
                                .to_string(),
                        ),
                    };
                let mut phred = Vec::with_capacity(text.len());
                for b in text {
                    if !(33..=126).contains(&b) {
                        return Err(format!(
                            "java.lang.IllegalArgumentException: Invalid fastq character: {}",
                            b as char
                        ));
                    }
                    phred.push(b - 33);
                }
                alternate = phred;
                &alternate
            }
            None => &rec.base_qualities,
        };
        let bases = &rec.read_bases;
        if quals.len() != bases.len() {
            return Err(
                "picard.PicardException: quality string length does not match bases string"
                    .to_string(),
            );
        }
        rec.tags.with_strs(SNVQ_TAGS.map(Tag::new), |texts| {
            let mut snvq: [&[u8]; 4] = [&[]; 4];
            for (snvq, text) in snvq.iter_mut().zip(texts) {
                *snvq = text
                    .ok_or(
                        "java.lang.NullPointerException: Cannot invoke \"String.getBytes()\" \
                         because the return value of \
                         \"htsjdk.samtools.SAMRecord.getStringAttribute(String)\" is null",
                    )?
                    .as_bytes();
            }
            self.count(
                rec.flags & READ_FAILS_VENDOR_QUALITY == 0,
                bases,
                quals,
                snvq,
            )
        })
    }

    /// One read that counts, `snvq` being its `qa`, `qc`, `qg` and `qt`.
    fn count(
        &mut self,
        is_pf: bool,
        bases: &[u8],
        quals: &[u8],
        snvq: [&[u8]; 4],
    ) -> Result<(), String> {
        for (own, text) in BASE_ORDER.into_iter().zip(snvq) {
            // Whether a base other than `own` has no character, or one `fastqToPhred` refuses.
            let short = bases.get(text.len()..).unwrap_or(&[]);
            let refused = bases.iter().zip(text).fold(0, |refused, (&base, &c)| {
                refused | u8::from(base != own) & u8::from(!(33..=126).contains(&c))
            });
            if refused != 0 || short.iter().any(|&base| base != own) {
                return Err(refusal(bases, snvq));
            }
        }

        let length = bases.len() as i64;
        let m = &mut self.metrics;
        m.total_reads += 1;
        m.total_bases += length;
        if is_pf {
            m.pf_reads += 1;
            m.pf_bases += length;
        }

        let passes = 1 + usize::from(is_pf);
        let (mut of_bases, mut of_snvqs) = ([0; 4], [0; 4]);
        tally(&mut of_bases, quals, 0, bases, None);
        for (own, text) in BASE_ORDER.into_iter().zip(snvq) {
            tally(&mut of_snvqs, text, 33, bases, Some(own));
        }
        for (tallies, read) in [
            (&mut self.base_tallies, of_bases),
            (&mut self.snvq_tallies, of_snvqs),
        ] {
            for tally in &mut tallies[..passes] {
                for (sum, read) in tally.iter_mut().zip(read) {
                    *sum += read;
                }
            }
        }
        if !self.include_histogram {
            return Ok(());
        }

        self.base_counts.add(quals);
        self.quality_by_position.next_read(bases.len());
        for (sum, &q) in self.quality_by_position.few.iter_mut().zip(quals) {
            sum.0 += u16::from(q);
            sum.1 += 1;
        }
        self.snvq_by_position.next_read(bases.len());
        for ((own, text), counts) in BASE_ORDER.into_iter().zip(snvq).zip(&mut self.snvq_counts) {
            let mut others = std::mem::take(&mut self.others);
            others.clear();
            let quality = |(&base, &c): (&u8, &u8)| match base == own {
                true => OWN_BASE as u8,
                false => c.wrapping_sub(33),
            };
            others.extend(bases.iter().zip(text).map(quality));
            counts.add(&others);
            for (sum, &quality) in self.snvq_by_position.few.iter_mut().zip(&others) {
                let other = u16::from(quality != OWN_BASE as u8);
                sum.0 += u16::from(quality) & other.wrapping_neg();
                sum.1 += other;
            }
            self.others = others;
        }
        Ok(())
    }

    /// `finish` and `addHistograms`: the metrics, and with `INCLUDE_BQ_HISTOGRAM` the four
    /// histograms the tool adds to its file, in its order.
    pub fn finish_with_histograms(mut self) -> (SnvqMetrics, Vec<Histogram>) {
        let mut histograms = Vec::new();
        if self.include_histogram {
            let counts = |label: &str, counts: &[ByteCounts<256>], below: usize| {
                let of = |q| counts.iter().map(|counts| counts.of(q)).sum::<i64>();
                let bins = (0..below).map(|q| (q as i64, of(q)));
                integer_histogram(
                    label,
                    bins.filter(|(_, n)| *n != 0)
                        .map(|(q, n)| (q, n as f64))
                        .collect(),
                )
            };
            let means = |label: &str, sums: &mut ByPosition| {
                let means = std::mem::take(sums).means();
                integer_histogram(label, (0..).zip(means).collect())
            };
            let own = std::slice::from_ref(&self.base_counts);
            histograms.push(counts("BQ_COUNT", own, 256));
            histograms.push(counts("SNVQ_COUNT", &self.snvq_counts, OWN_BASE));
            histograms.push(means("READ_INDEX_MEAN_BQ", &mut self.quality_by_position));
            histograms.push(means("READ_INDEX_MEAN_SNVQ", &mut self.snvq_by_position));
        }
        (self.finish(), histograms)
    }

    /// `calculateDerivedFields`: the ratios and the floored mean read length.
    pub fn finish(mut self) -> SnvqMetrics {
        let m = &mut self.metrics;
        let [_, q20, q30, q40] = self.base_tallies[0];
        (m.q20_bases, m.q30_bases, m.q40_bases) = (q20, q30, q40);
        let [_, q20, q30, q40] = self.base_tallies[1];
        (m.pf_q20_bases, m.pf_q30_bases, m.pf_q40_bases) = (q20, q30, q40);
        let [all, q20, q30, q40] = self.snvq_tallies[0];
        (m.total_snvq, m.q20_snvq, m.q30_snvq, m.q40_snvq) = (all, q20, q30, q40);
        let [all, q20, q30, q40] = self.snvq_tallies[1];
        (m.pf_snvq, m.pf_q20_snvq, m.pf_q30_snvq, m.pf_q40_snvq) = (all, q20, q30, q40);
        m.read_length = if m.total_reads == 0 {
            0
        } else {
            m.total_bases / m.total_reads // (int) truncation
        };

        if m.total_bases != 0 {
            let t = m.total_bases as f64;
            m.pct_q20_bases = m.q20_bases as f64 / t;
            m.pct_q30_bases = m.q30_bases as f64 / t;
            m.pct_q40_bases = m.q40_bases as f64 / t;
        }
        if m.pf_bases != 0 {
            let t = m.pf_bases as f64;
            m.pct_pf_q20_bases = m.pf_q20_bases as f64 / t;
            m.pct_pf_q30_bases = m.pf_q30_bases as f64 / t;
            m.pct_pf_q40_bases = m.pf_q40_bases as f64 / t;
        }
        if m.total_snvq != 0 {
            let t = m.total_snvq as f64;
            m.pct_q20_snvq = m.q20_snvq as f64 / t;
            m.pct_q30_snvq = m.q30_snvq as f64 / t;
            m.pct_q40_snvq = m.q40_snvq as f64 / t;
        }
        if m.pf_snvq != 0 {
            let t = m.pf_snvq as f64;
            m.pct_pf_q20_snvq = m.pf_q20_snvq as f64 / t;
            m.pct_pf_q30_snvq = m.pf_q30_snvq as f64 / t;
            m.pct_pf_q40_snvq = m.pf_q40_snvq as f64 / t;
        }
        self.metrics
    }
}

/// What the reference throws of a read [`SnvqCollector::count`] refuses: the first of its bases,
/// and of the bases it is not, whose character is missing or out of range.
fn refusal(bases: &[u8], snvq: [&[u8]; 4]) -> String {
    for (position, &base) in bases.iter().enumerate() {
        for (own, text) in BASE_ORDER.into_iter().zip(snvq) {
            match text.get(position) {
                _ if base == own => {}
                None => {
                    return format!(
                        "java.lang.ArrayIndexOutOfBoundsException: Index {position} out of bounds \
                         for length {}",
                        text.len()
                    )
                }
                Some(c) if !(33..=126).contains(c) => {
                    return format!(
                        "java.lang.IllegalArgumentException: Invalid fastq character: {}",
                        *c as char
                    )
                }
                Some(_) => {}
            }
        }
    }
    unreachable!("only a read with such a base is refused")
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn read_length_is_the_floored_mean() {
        // 16 bases over 3 reads floors to 5.
        let m = SnvqMetrics {
            total_reads: 3,
            total_bases: 16,
            ..Default::default()
        };
        let c = SnvqCollector {
            metrics: m,
            ..Default::default()
        };
        assert_eq!(c.finish().read_length, 5);
    }

    /// The bases a read has do not count, whatever their character, and the others do.
    #[test]
    fn a_read_counts_the_bases_it_does_not_have() {
        let mut c = SnvqCollector::with_options(None, false, false, true);
        let read = |c: &mut SnvqCollector, a: &[u8]| {
            c.count(true, b"ANA", &[30; 3], [a, b"5+?", b"555", b"??5"])
        };
        // The A at the last position has no character and needs none.
        assert_eq!(read(&mut c, b" !"), Ok(()));
        let answer = read(&mut c, b"! ");
        assert_eq!(
            answer,
            Err("java.lang.IllegalArgumentException: Invalid fastq character:  ".into())
        );
        let answer = read(&mut c, b"!");
        assert!(answer
            .unwrap_err()
            .ends_with("Index 1 out of bounds for length 1"));

        let (m, histograms) = c.finish_with_histograms();
        assert_eq!((m.total_reads, m.total_bases), (1, 3));
        assert_eq!((m.total_snvq, m.q20_snvq, m.q30_snvq), (10, 8, 3));
        let bins = |i: usize| histograms[i].bins.iter().map(|b| b.1).collect::<Vec<f64>>();
        assert_eq!(bins(1), [1.0, 1.0, 5.0, 3.0]);
        assert_eq!(bins(3), [70.0 / 3.0, 60.0 / 4.0, 70.0 / 3.0]);
    }

    #[test]
    fn a_zero_denominator_leaves_the_ratio_zero() {
        let c = SnvqCollector::default();
        let m = c.finish();
        assert_eq!(m.pct_q20_bases, 0.0);
        assert_eq!(m.read_length, 0);
    }
}
