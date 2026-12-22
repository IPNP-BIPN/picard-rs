//! `picard.flow`: a read as the flows of a flow-based sequencer rather than as bases.
//!
//! A flow sequencer (Ultima, 454) dispenses one nucleotide at a time in a fixed cycle, the flow
//! order, and measures how many of that nucleotide were incorporated: the homopolymer length in
//! that flow. A read's KEY is that list of lengths, a zero wherever a flow added nothing. Its
//! FLOW MATRIX holds, for every flow, the probability of each length from zero to `maxHmer`, and
//! it is built from the base qualities and the `tp` tag (which says, per base, how far the true
//! length is from the called one) and, unless told to ignore it, the `t0` tag (the quality of a
//! one-to-zero error, which has no base to sit on).
//!
//! Ported from `picard.flow.FlowBasedRead`, `FlowBasedKeyCodec.baseArrayToKey`,
//! `FlowReadGroupInfo` and `FlowBasedArgumentCollection` in Picard 3.4.0.

use crate::base_class::{any, fastq_to_phred};
use htsjdk_bam::header::ReadGroup;
use htsjdk_bam::record::BamRecord;

/// `FlowBasedRead.MAX_CLASS`, the longest homopolymer kept when the read group does not say.
pub const MAX_CLASS: i32 = 12;
/// `FlowBasedRead.MINIMAL_CALL_PROB`.
const MINIMAL_CALL_PROB: f64 = 0.1;

/// `FlowReadGroupInfo`.
#[derive(Debug, Clone)]
pub struct FlowReadGroupInfo {
    pub flow_order: Option<FlowOrder>,
    pub max_class: i32,
    pub is_flow_platform: bool,
}

impl FlowReadGroupInfo {
    /// The constructor: a flow platform is Ultima or LS454, its `mc` attribute is the longest
    /// homopolymer, and an Ultima group without a flow order is malformed.
    pub fn new(group: &ReadGroup) -> Result<Self, String> {
        let platform = group.attributes.get("PL");
        let is_flow_platform = matches!(platform, Some("ULTIMA") | Some("LS454"));
        let max_class = if is_flow_platform {
            match group.attributes.get("mc") {
                None => MAX_CLASS,
                Some(text) => text.parse::<i32>().map_err(|_| {
                    format!("java.lang.NumberFormatException: For input string: \"{text}\"")
                })?,
            }
        } else {
            0
        };
        let flow_order = group.attributes.get("FO").map(FlowOrder::new);
        if platform == Some("ULTIMA") && flow_order.is_none() {
            return Err(format!(
                "java.lang.RuntimeException: Malformed Ultima read group identified, aborting: {}",
                group_text(group)
            ));
        }
        Ok(FlowReadGroupInfo {
            flow_order,
            max_class,
            is_flow_platform,
        })
    }
}

/// `SAMReadGroupRecord.toString()`: `SAMReadGroupRecord[ID=...]` as htsjdk prints a record's
/// attributes, ID first.
fn group_text(group: &ReadGroup) -> String {
    let mut text = format!("SAMReadGroupRecord{{ID={}", group.id);
    for (key, value) in group.attributes.iter() {
        text.push_str(&format!(", {key}={value}"));
    }
    text.push('}');
    text
}

/// The order the bases flow in, over and over.
#[derive(Debug, Clone)]
pub struct FlowOrder {
    order: String,
    /// For each flow of the order, by the base of a read that comes next: how many flows on the one
    /// that takes it is, and which flow of the order that is.
    next: Vec<[(u32, u32); 256]>,
}

/// More flows on than any.
const NEVER: u32 = u32::MAX;

impl FlowOrder {
    pub fn new(order: &str) -> Self {
        let bases = order.as_bytes();
        let next_from = |flow: usize| {
            let mut next = [(NEVER, 0); 256];
            for on in (0..bases.len()).rev() {
                let at = (flow + on) % bases.len();
                next[usize::from(bases[at])] = (on as u32, at as u32);
            }
            next[usize::from(b'N')] = (0, flow as u32);
            next
        };
        FlowOrder {
            order: order.to_string(),
            next: (0..bases.len()).map(next_from).collect(),
        }
    }

    /// `FlowBasedKeyCodec.baseArrayToKey`.
    pub fn key(&self, bases: &[u8]) -> Result<Vec<i32>, String> {
        let mut key = vec![0; bases.len() * self.next.len()];
        let (mut flow, mut at) = (0, 0);
        for &base in bases {
            let (on, next) = self.next[at as usize][usize::from(base)];
            if on == NEVER {
                return Err(format!(
                    "picard.PicardException: baseArrayToKey periodGuard tripped, on {}, flowOrder: \
                     {} This probably indicates the presence of a base (value) in the \
                     sequence that is not included in the provided flow order",
                    String::from_utf8_lossy(bases),
                    self.order
                ));
            }
            flow += on as usize;
            at = next;
            key[flow] += 1;
        }
        key.truncate(if bases.is_empty() { 0 } else { flow + 1 });
        Ok(key)
    }
}

/// `FlowBasedArgumentCollection`.
#[derive(Debug, Clone, Copy)]
pub struct FlowArguments {
    /// `--flow-ignore-t0-tag`.
    pub ignore_t0_tag: bool,
    /// `--flow-fill-empty-bins-value`; zero means "estimate it from the read".
    pub filling_value: f64,
}

impl Default for FlowArguments {
    fn default() -> Self {
        FlowArguments {
            ignore_t0_tag: false,
            filling_value: 0.0,
        }
    }
}

/// `FlowBasedRead`: the key, and what the flow matrix is made of. The matrix is never held: a row
/// of it is worked out when a flow's quality is asked for.
#[derive(Debug, Clone)]
pub struct FlowBasedRead<'a> {
    key: Vec<i32>,
    max_hmer: i32,
    total_min_error_probability: f64,
    per_hmer_min_error_probability: f64,
    qualities: &'a [u8],
    /// The best base quality, or 40 when no base has one.
    best_quality: u8,
    tp: &'a [i8],
    /// The `t0` scores, when the flows without a base are given a probability from them.
    t0: Option<Vec<u8>>,
    /// The boundary flows whose probability is spread, minus one for none.
    spread: [i64; 2],
}

/// The qualities of the flows already worked out that depend on little: a flow whose `tp` says
/// nothing, by its call, and one without a base, by the `t0` scores around it; each by the best
/// quality of its read. For the reads of one longest homopolymer and one [`FlowArguments`].
#[derive(Debug, Clone, Default)]
pub struct KnownQualities {
    /// By best quality, then the calls up to the longest, then the scores. [`UNKNOWN`] at first.
    known: Vec<u8>,
    row: Vec<f64>,
    /// Where in `known` a flow without a base is, by the base of the read that comes next.
    around: Vec<usize>,
}

/// More than any flow's quality.
const UNKNOWN: u8 = u8::MAX;
/// How many scores a FASTQ character can give.
const SCORES: usize = 94;

fn pow10(exponent: f64) -> f64 {
    jmath::strict_math::pow(10.0, exponent)
}

/// `pow10(-q / 10.0)` for every integer quality a byte can hold, computed once: the matrix asks
/// for it twice per base, and `StrictMath.pow` is the cost of the whole tool otherwise.
fn phred_error(q: u8) -> f64 {
    static TABLE: std::sync::OnceLock<[f64; 256]> = std::sync::OnceLock::new();
    TABLE.get_or_init(|| std::array::from_fn(|q| pow10(-(q as f64) / 10.0)))[q as usize]
}

impl<'a> FlowBasedRead<'a> {
    /// The constructor, `tp` and `t0` being the read's tags: the key, and the boundary flows of an
    /// unmapped or hard-clipped read, which are spread across the lengths at least as long as the
    /// call.
    pub fn new(
        record: &'a BamRecord,
        flow_order: &FlowOrder,
        max_hmer: i32,
        arguments: &FlowArguments,
        tp: &'a [i8],
        t0: Option<&str>,
    ) -> Result<Self, String> {
        let qualities = &record.base_qualities;
        let best_quality = match qualities.iter().fold(0, |best, &quality| quality.max(best)) {
            0 => 40,
            best => best,
        };
        // `estimateFillingValue`: the error probability of the best quality.
        let total_min_error_probability = if arguments.filling_value == 0.0 {
            phred_error(best_quality)
        } else {
            arguments.filling_value
        };
        let key = flow_order.key(&record.read_bases)?;

        // `SAMUtils.fastqToPhred(getStringAttribute("t0"))`: null when the tag is absent.
        let mut scores = None;
        if let Some(text) = t0 {
            if any(text.as_bytes(), |byte| !(33..=126).contains(&byte)) {
                let refused = text.chars().find(|c| !('!'..='~').contains(c));
                return Err(format!(
                    "java.lang.IllegalArgumentException: Invalid fastq character: {}",
                    refused.expect("one of them")
                ));
            }
            scores = (!arguments.ignore_t0_tag).then(|| fastq_to_phred(text));
        }
        if let Some(scores) = &mut scores {
            if scores.len() != tp.len() {
                return Err(format!(
                    "picard.PicardException: Illegal read len(t0)!=len(qual): {}",
                    record.read_name
                ));
            }
            // One for each quality, or the read is refused here as it is there.
            scores.drain(qualities.len()..);
        }

        let unmapped = record.flags & 0x4 != 0;
        let hard = |end: Option<&htsjdk_bam::cigar::CigarElement>| {
            end.is_some_and(|e| e.op == htsjdk_bam::cigar::Op::H && e.length > 0)
        };
        let cigar = &record.cigar.elements;
        let spread = [
            if unmapped || hard(cigar.first()) {
                first_non_zero(&key)
            } else {
                -1
            },
            if unmapped || hard(cigar.last()) {
                last_non_zero(&key)
            } else {
                -1
            },
        ];
        Ok(FlowBasedRead {
            key,
            max_hmer,
            total_min_error_probability,
            per_hmer_min_error_probability: total_min_error_probability / max_hmer as f64,
            qualities,
            best_quality,
            tp,
            t0: scores,
            spread,
        })
    }

    /// The row of the flow matrix for `flow`, whose first base is the read's `at`th:
    /// `readFlowMatrix` and `spreadFlowLengthProbsAcrossCountsAtFlow` for one flow.
    fn fill_row(&self, flow: usize, at: usize, row: &mut [f64]) {
        let floor = self.per_hmer_min_error_probability;
        let call = self.key[flow];
        row.fill(floor);
        if call > 0 {
            // `parseSingleHmer`.
            for i in at..self.qualities.len().min(at + call as usize) {
                let shift = i32::from(self.tp[i]);
                if shift != 0 {
                    let cell = &mut row[(call + shift).min(self.max_hmer).max(0) as usize];
                    let probability = phred_error(self.qualities[i]);
                    if *cell == floor {
                        *cell = probability;
                    } else {
                        *cell += probability;
                    }
                }
            }
        } else if let Some(score) = self.score_around(at) {
            // `parseZeroQuals`.
            let neighbours = phred_error(score);
            row[1] = row[1].max(if neighbours <= self.total_min_error_probability {
                floor
            } else {
                neighbours
            });
        }

        let (lengths, _) = row.split_at_mut(self.max_hmer as usize);
        let total_error_prob = lengths.iter().fold(0.0, |sum, p| sum + p);
        row[call.min(self.max_hmer) as usize] = MINIMAL_CALL_PROB.max(1.0 - total_error_prob);
        // `clipProbs`.
        for (length, cell) in row[..self.max_hmer as usize].iter_mut().enumerate() {
            if *cell <= floor && call != length as i32 {
                *cell = floor;
            }
        }

        for spread in self.spread {
            if spread == flow as i64 && call <= self.max_hmer {
                let longer = &mut row[call as usize..];
                let total = longer.iter().fold(0.0, |sum, p| sum + p);
                longer.fill((total / longer.len() as f64).max(floor));
            }
        }
    }

    /// The better `t0` score of the bases either side of a flow without one, whose error
    /// probability is the smaller; none at the ends of the read, or without `t0`.
    fn score_around(&self, at: usize) -> Option<u8> {
        let t0 = self.t0.as_ref()?;
        (at != 0 && at != t0.len()).then(|| t0[at - 1].max(t0[at]))
    }

    /// `getFlowQualities` over `computeErrorProb`.
    pub fn flow_qualities(&self, known: &mut KnownQualities) -> Result<Vec<u8>, String> {
        let calls = self.max_hmer as usize + 1;
        if known.known.is_empty() {
            known.known = vec![UNKNOWN; 256 * (calls + SCORES)];
            known.row = vec![0.0; calls];
        }
        let known_here = usize::from(self.best_quality) * (calls + SCORES);
        let KnownQualities { known, row, around } = known;
        around.clear();
        around.resize(self.qualities.len() + 1, 0);
        if let Some(t0) = &self.t0 {
            for (around, two) in around[1..].iter_mut().zip(t0.windows(2)) {
                *around = calls + usize::from(two[0].max(two[1]));
            }
        }
        // The first base from here on whose `tp` says something, or that has none.
        let odd_from = |at: usize| {
            let tp = &self.tp[..self.tp.len().min(self.qualities.len())];
            let odd = tp.iter().skip(at).position(|&shift| shift != 0);
            let none = (self.tp.len() < self.qualities.len()).then_some(tp.len());
            odd.map(|odd| at + odd).or(none).unwrap_or(usize::MAX)
        };
        let mut odd = odd_from(0);
        let mut result = vec![0; self.key.len()];
        let mut at = 0usize;
        for ((flow, &call), result) in self.key.iter().enumerate().zip(&mut result) {
            let next = at + call as usize;
            let what = match (call, around.get(at)) {
                (0, Some(&what)) => what,
                (0, None) => (self.score_around(at)).map_or(0, |score| calls + usize::from(score)),
                _ => call.min(self.max_hmer) as usize,
            };
            let quality = known[known_here + what];
            if odd >= next && quality != UNKNOWN && !self.spread.contains(&(flow as i64)) {
                *result = quality;
                at = next;
                continue;
            }
            let end = self.qualities.len();
            let bases = at.min(end)..end.min(at + call as usize);
            if bases.end > self.tp.len() {
                return Err(format!(
                    "java.lang.ArrayIndexOutOfBoundsException: Index {} out of bounds for length {}",
                    at.max(self.tp.len()),
                    self.tp.len()
                ));
            }
            let depends_on = if self.spread.contains(&(flow as i64)) {
                None
            } else if call > 0 {
                self.tp[bases]
                    .iter()
                    .all(|&shift| shift == 0)
                    .then_some(what)
            } else {
                Some(what)
            };
            self.fill_row(flow, at, row);
            let quality = quality_of(row, call.min(self.max_hmer) as usize);
            if let Some(what) = depends_on {
                known[known_here + what] = quality;
            }
            *result = quality;
            at = next;
            if odd < at {
                odd = odd_from(at);
            }
        }
        Ok(result)
    }

    pub fn key(&self) -> &[i32] {
        &self.key
    }
}

/// The quality of a flow called `call`, from its row of the matrix, `getProb` capping each at one.
fn quality_of(row: &[f64], call: usize) -> u8 {
    let prob = |p: f64| if p <= 1.0 { p } else { 1.0 };
    let sum = row.iter().fold(0.0, |sum, &p| sum + prob(p));
    crate::quality_yield_flow::flow_quality(1.0 - prob(row[call]) / sum)
}

fn first_non_zero(array: &[i32]) -> i64 {
    array
        .iter()
        .position(|&v| v != 0)
        .map(|i| i as i64)
        .unwrap_or(-1)
}

fn last_non_zero(array: &[i32]) -> i64 {
    array
        .iter()
        .rposition(|&v| v != 0)
        .map(|i| i as i64)
        .unwrap_or(-1)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_key_counts_each_flows_homopolymer() {
        // TGCA flows over TTGAAA: two Ts, a G, no C, three As.
        assert_eq!(
            FlowOrder::new("TGCA").key(b"TTGAAA").unwrap(),
            vec![2, 1, 0, 3]
        );
    }

    /// A flow's quality is the one its own row gives, whatever reads went before.
    #[test]
    fn a_known_quality_is_the_one_worked_out() {
        let mut state = 5u32;
        let mut any = |of: u32| {
            state = state.wrapping_mul(1_103_515_245).wrapping_add(12_345);
            (state >> 16) % of
        };
        let mut known = KnownQualities::default();
        for n in 0..400 {
            let record = BamRecord {
                flags: if n % 5 == 0 { 0x4 } else { 0 },
                read_bases: (0..60).map(|_| b"TTTGCAAN"[any(8) as usize]).collect(),
                base_qualities: (0..60).map(|_| [3, 12, 30, 40][any(4) as usize]).collect(),
                ..BamRecord::default()
            };
            let tp: Vec<i8> = (0..60)
                .map(|_| [0, 0, 0, 1, -1, 2][any(6) as usize])
                .collect();
            let t0: String = (0..60)
                .map(|_| ['!', '+', ':', 'I'][any(4) as usize])
                .collect();
            let t0 = (n % 3 != 0).then_some(t0.as_str());
            let order = FlowOrder::new("TGCA");
            let arguments = FlowArguments::default();
            let read = FlowBasedRead::new(&record, &order, 12, &arguments, &tp, t0).unwrap();
            assert_eq!(
                read.flow_qualities(&mut known),
                read.flow_qualities(&mut KnownQualities::default()),
            );
            let (mut at, mut row) = (0, [0.0; 13]);
            for (flow, &quality) in read.flow_qualities(&mut known).unwrap().iter().enumerate() {
                read.fill_row(flow, at, &mut row);
                assert_eq!(quality, quality_of(&row, read.key[flow].min(12) as usize));
                at += read.key[flow] as usize;
            }
        }
    }

    #[test]
    fn a_base_that_does_not_flow_is_refused() {
        let order = FlowOrder::new("TGCATG");
        assert_eq!(order.key(b"NATT").unwrap(), vec![1, 0, 0, 1, 2]);
        assert_eq!(order.key(b"").unwrap(), Vec::<i32>::new());
        assert!(order
            .key(b"TGt")
            .unwrap_err()
            .contains("on TGt, flowOrder: TGCATG This"));
    }

    #[test]
    fn an_n_joins_the_run_it_is_in() {
        assert_eq!(FlowOrder::new("TGCA").key(b"TNG").unwrap(), vec![2, 1]);
    }
}
