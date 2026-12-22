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

use htsjdk_bam::header::ReadGroup;
use htsjdk_bam::record::BamRecord;

/// `FlowBasedRead.MAX_CLASS`, the longest homopolymer kept when the read group does not say.
pub const MAX_CLASS: i32 = 12;
/// `FlowBasedRead.MINIMAL_CALL_PROB`.
const MINIMAL_CALL_PROB: f64 = 0.1;

/// `FlowReadGroupInfo`.
#[derive(Debug, Clone)]
pub struct FlowReadGroupInfo {
    pub flow_order: Option<String>,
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
        let flow_order = group.attributes.get("FO").map(str::to_string);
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

/// `FlowBasedKeyCodec.baseArrayToKey`.
pub fn base_array_to_key(bases: &[u8], flow_order: &str) -> Result<Vec<i32>, String> {
    let order = flow_order.as_bytes();
    let period = order.len();
    let mut result = Vec::new();
    let mut loc = 0usize;
    let mut flow_number = 0usize;
    let mut period_guard = 0usize;
    while loc < bases.len() {
        let flow_base = order[flow_number % period];
        if bases[loc] != flow_base && bases[loc] != b'N' {
            result.push(0);
            period_guard += 1;
            if period_guard > period {
                return Err(format!(
                    "picard.PicardException: baseArrayToKey periodGuard tripped, on {}, flowOrder: \
                     {flow_order} This probably indicates the presence of a base (value) in the \
                     sequence that is not included in the provided flow order",
                    String::from_utf8_lossy(bases)
                ));
            }
        } else {
            let mut count = 0;
            while loc < bases.len() && (bases[loc] == flow_base || bases[loc] == b'N') {
                loc += 1;
                count += 1;
            }
            result.push(count);
            period_guard = 0;
        }
        flow_number += 1;
    }
    Ok(result)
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
        flow_order: &str,
        max_hmer: i32,
        arguments: &FlowArguments,
        tp: &'a [i8],
        t0: Option<&str>,
    ) -> Result<Self, String> {
        let qualities = &record.base_qualities;
        let best_quality = match qualities.iter().max() {
            None | Some(0) => 40,
            Some(&q) => q,
        };
        // `estimateFillingValue`: the error probability of the best quality.
        let total_min_error_probability = if arguments.filling_value == 0.0 {
            phred_error(best_quality)
        } else {
            arguments.filling_value
        };
        let key = base_array_to_key(&record.read_bases, flow_order)?;

        // `SAMUtils.fastqToPhred(getStringAttribute("t0"))`: null when the tag is absent.
        let mut scores = None;
        if let Some(text) = t0 {
            let mut phred = Vec::with_capacity(text.len());
            for c in text.chars() {
                let code = c as u32;
                if !(33..=126).contains(&code) {
                    return Err(format!(
                        "java.lang.IllegalArgumentException: Invalid fastq character: {c}"
                    ));
                }
                phred.push((code - 33) as u8);
            }
            scores = (!arguments.ignore_t0_tag).then_some(phred);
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
        let mut result = Vec::with_capacity(self.key.len());
        let mut at = 0usize;
        for (flow, &call) in self.key.iter().enumerate() {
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
                    .then(|| call.min(self.max_hmer) as usize)
            } else {
                Some(match self.score_around(at) {
                    Some(score) => calls + usize::from(score),
                    None => 0,
                })
            };
            result.push(match depends_on {
                Some(what) if known.known[known_here + what] != UNKNOWN => {
                    known.known[known_here + what]
                }
                _ => {
                    self.fill_row(flow, at, &mut known.row);
                    let quality = quality_of(&known.row, call.min(self.max_hmer) as usize);
                    if let Some(what) = depends_on {
                        known.known[known_here + what] = quality;
                    }
                    quality
                }
            });
            at += call as usize;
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
            base_array_to_key(b"TTGAAA", "TGCA").unwrap(),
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
            let read = FlowBasedRead::new(&record, "TGCA", 12, &FlowArguments::default(), &tp, t0)
                .unwrap();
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
    fn an_n_joins_the_run_it_is_in() {
        assert_eq!(base_array_to_key(b"TNG", "TGCA").unwrap(), vec![2, 1]);
    }
}
