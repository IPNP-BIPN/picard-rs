//! `MarkDuplicates FLOW_MODE=true`: the duplicates of a flow-based run, whose reads are single.
//!
//! A single read has the fragment's far end in it only when the sequencer reached the adapter, so
//! both ends of a read can be told apart: its start, always a coordinate, and its end, which is
//! [`INSIGNIFICANT`] when the read was cut for quality. Two reads are of one set when their starts,
//! and their ends where both are known, are within the uncertainty the arguments allow of a read
//! already in the set. The read that is kept is the best by the quality of its homopolymers.
//!
//! Ported from `picard.sam.markduplicates.MarkDuplicatesForFlowHelper`,
//! `MarkDuplicatesForFlowArgumentCollection`,
//! `picard.sam.markduplicates.util.ReadEndsForMarkDuplicates.isSingleEndReadKnownFragment` and
//! `picard.sam.FlowBasedDuplicationMetrics` in Picard 3.5.0.

use htsjdk_bam::header::SamHeader;
use htsjdk_bam::record::BamRecord;
use htsjdk_bam::tag::{Tag, TagValue};

use crate::{best, Packed, Span};

/// `END_INSIGNIFICANT_VALUE`: the end coordinate of a read that says nothing of its fragment's.
const INSIGNIFICANT: i32 = 0;
/// `DIST_FROM_END`.
const BASES_NEAR_THE_END: usize = 10;

/// `MarkDuplicatesForFlowArgumentCollection`, without `FLOW_MODE` itself.
#[derive(Debug, Clone)]
pub struct FlowArguments {
    /// `FLOW_DUP_STRATEGY=FLOW_END_QUALITY_STRATEGY`.
    pub end_quality: bool,
    pub use_end_in_unpaired_reads: bool,
    pub use_unpaired_clipped_end: bool,
    pub unpaired_end_uncertainty: i32,
    pub unpaired_start_uncertainty: i32,
    pub skip_first_n_flows: i32,
    pub q_is_known_end: bool,
    pub effective_quality_threshold: i32,
}

impl Default for FlowArguments {
    fn default() -> Self {
        FlowArguments {
            end_quality: false,
            use_end_in_unpaired_reads: false,
            use_unpaired_clipped_end: false,
            unpaired_end_uncertainty: 0,
            unpaired_start_uncertainty: 0,
            skip_first_n_flows: 0,
            q_is_known_end: false,
            effective_quality_threshold: 15,
        }
    }
}

/// What the flow mode puts in a mapped primary record's read ends in place of `MarkDuplicates`'.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct FlowEnds {
    pub read1_coordinate: i32,
    pub read2_coordinate: i32,
    pub score: i16,
}

/// What `FlowBasedDuplicationMetrics` counts beside `DuplicationMetrics`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct FlowCounts {
    pub unpaired_with_tlen: i64,
    pub unpaired_dups_without_tlen: i64,
    pub unpaired_dups_with_tlen: i64,
}

/// `values[index]`, or what Java throws.
fn at(values: &[u8], index: isize) -> Result<u8, String> {
    usize::try_from(index)
        .ok()
        .and_then(|index| values.get(index).copied())
        .ok_or_else(|| {
            format!(
                "java.lang.ArrayIndexOutOfBoundsException: Index {index} out of bounds for length {}",
                values.len()
            )
        })
}

impl FlowArguments {
    /// `validateFlowParameteres`.
    pub fn check(&self) -> Result<(), String> {
        if self.unpaired_end_uncertainty != 0 && !self.use_end_in_unpaired_reads {
            return Err(
                "java.lang.IllegalArgumentException: Invalid parameter combination. \
                 UNPAIRED_END_UNCERTAINTY can not be specified when USE_END_IN_UNPAIRED_READS not \
                 specified"
                    .to_string(),
            );
        }
        Ok(())
    }

    /// `buildReadEnds`, of a mapped primary record that is not paired.
    pub fn ends(&self, header: &SamHeader, record: &BamRecord) -> Result<FlowEnds, String> {
        let reverse = record.flags & 0x10 != 0;
        let span = Span::of(&record.cigar);
        let start = record.alignment_start;
        let read = Read {
            flow_order: flow_order(header, record),
            clipping: clipping(record)?,
            bases: &record.read_bases,
            start,
            unclipped_start: span.unclipped_start(start),
            end: span.unclipped_end(start) - span.trailing_clip,
            unclipped_end: span.unclipped_end(start),
        };
        let read2_coordinate = if self.use_end_in_unpaired_reads {
            self.coordinate(&read, reverse, false)?
        } else {
            // `ReadEnds.read2Coordinate`, as it is made.
            -1
        };
        Ok(FlowEnds {
            read1_coordinate: self.coordinate(&read, !reverse, true)?,
            read2_coordinate,
            score: self.score(record, reverse, read2_coordinate)?,
        })
    }

    /// `getReadEndCoordinate`: of the read's leftmost end with `leftmost`, else of its rightmost,
    /// which is `certain` where the read began.
    fn coordinate(&self, read: &Read, leftmost: bool, certain: bool) -> Result<i32, String> {
        let (aligned, unclipped) = if leftmost {
            (read.start, read.unclipped_start)
        } else {
            (read.end, read.unclipped_end)
        };
        let Some(flow_order) = read.flow_order else {
            return Ok(unclipped);
        };
        if self.use_unpaired_clipped_end {
            return Ok(aligned);
        }
        if certain && self.skip_first_n_flows != 0 {
            let skipped = self.skipped_bases(read.bases, leftmost, flow_order)?;
            return Ok(if leftmost {
                unclipped + skipped
            } else {
                unclipped - skipped
            });
        }
        let known: &[char] = if self.q_is_known_end {
            &['A']
        } else {
            &['A', 'Q']
        };
        if read.clipping.contains(known) {
            return Ok(unclipped);
        }
        if !certain && read.clipping.contains(['Q', 'Z']) {
            return Ok(INSIGNIFICANT);
        }
        Ok(unclipped)
    }

    /// The bases the first `FLOW_SKIP_FIRST_N_FLOWS` flows read, from the end the read began at.
    fn skipped_bases(&self, bases: &[u8], leftmost: bool, flow_order: &str) -> Result<i32, String> {
        let flows = flow_order.as_bytes();
        let length = bases.len() as isize;
        let base = |i: isize| at(bases, if leftmost { i } else { length - 1 - i });
        // The flows passed over on the way to the one that reads `base`.
        let mut flow = 0;
        let mut passed_to = |base: u8| -> Result<i32, String> {
            let ahead = |n: &usize| flows[(flow + n) % flows.len()] == base;
            let passed = (0..flows.len()).find(ahead).ok_or_else(|| {
                // Picard looks for it for ever.
                let base = char::from(base);
                format!("java.lang.IllegalArgumentException: no flow of {flow_order} reads {base}")
            })?;
            flow += passed;
            Ok(passed as i32)
        };
        let mut homopolymer = base(0)?;
        let mut left = self.skip_first_n_flows - passed_to(homopolymer)?;
        let mut size = 1;
        while size < length {
            let next = base(size)?;
            if next != homopolymer {
                // The flow that read the last homopolymer, then those that read nothing.
                left -= 1;
                if left <= 0 {
                    break;
                }
                homopolymer = next;
                left -= passed_to(homopolymer)? - 1;
                if left <= 0 {
                    break;
                }
            }
            size += 1;
        }
        Ok(size as i32)
    }

    /// `computeFlowDuplicateScore`.
    fn score(&self, record: &BamRecord, reverse: bool, end: i32) -> Result<i16, String> {
        if end == INSIGNIFICANT {
            return Ok(-1);
        }
        let (bases, qualities) = (&record.read_bases[..], &record.base_qualities[..]);
        let sum = if self.end_quality {
            quality_near_the_ends(bases, qualities)?
        } else {
            self.sum_of_qualities(bases, qualities, reverse)?
        };
        let score = sum.min(i32::from(i16::MAX / 2)) as i16;
        Ok(if record.flags & 0x200 != 0 {
            score + i16::MIN / 2
        } else {
            score
        })
    }

    /// `getFlowSumOfBaseQualities`: each base has the quality of the first of its homopolymer, in
    /// the direction of synthesis.
    fn sum_of_qualities(
        &self,
        bases: &[u8],
        qualities: &[u8],
        reverse: bool,
    ) -> Result<i32, String> {
        let (mut sum, mut last, mut quality) = (0, 0, 0);
        for i in 0..bases.len() {
            let i = if reverse { bases.len() - 1 - i } else { i };
            if bases[i] != last {
                quality = i32::from(at(qualities, i as isize)?);
            }
            if quality >= self.effective_quality_threshold {
                sum += quality;
            }
            last = bases[i];
        }
        Ok(sum)
    }

    /// `generateDuplicateIndexes` over the fragments, given in `ReadEndsMDComparator`'s order.
    pub(crate) fn sets(&self) -> Sets<'_> {
        Sets {
            flow: self,
            duplicates: Vec::new(),
            set: Vec::new(),
            first: 0,
            starts: EMPTY,
            ends: EMPTY,
        }
    }
}

/// The sets among the fragments, one of which is open.
pub(crate) struct Sets<'f> {
    flow: &'f FlowArguments,
    /// The index in the file of every duplicate of those that are closed.
    duplicates: Vec<usize>,
    set: Vec<Packed>,
    /// `firstOfNextChunk`, as its place in the set.
    first: usize,
    /// The least and greatest start and end coordinates of the set.
    starts: (i32, i32),
    ends: (i32, i32),
}

impl Sets<'_> {
    pub(crate) fn push(&mut self, next: Packed) {
        let flow = self.flow;
        let known = next.read2_coordinate != INSIGNIFICANT;
        let joins = self.set.get(self.first).is_some_and(|first| {
            first.library == next.library
                && first.barcode == next.barcode
                && first.read1_reference_index == next.read1_reference_index
                && first.orientation == next.orientation
                && within(
                    self.starts,
                    next.read1_coordinate,
                    flow.unpaired_start_uncertainty,
                )
                && (first.read2_coordinate == INSIGNIFICANT
                    || !known
                    || within(
                        self.ends,
                        next.read2_coordinate,
                        flow.unpaired_end_uncertainty,
                    ))
        });
        if !joins {
            self.close();
            self.first = 0;
            self.starts = (next.read1_coordinate, next.read1_coordinate);
            self.ends = if known {
                (next.read2_coordinate, next.read2_coordinate)
            } else {
                EMPTY
            };
        } else if known {
            self.starts = widened(self.starts, next.read1_coordinate);
            self.ends = widened(self.ends, next.read2_coordinate);
            if self.set[self.first].read2_coordinate == INSIGNIFICANT {
                self.first = self.set.len();
            }
        }
        self.set.push(next);
    }

    fn close(&mut self) {
        if !self.set.is_empty() {
            let keeper = best(&self.set);
            let others = self.set.drain(..).enumerate().filter(|(i, _)| *i != keeper);
            self.duplicates
                .extend(others.map(|(_, end)| end.read1_index_in_file));
        }
    }

    /// The index in the file of every duplicate.
    pub(crate) fn finish(mut self) -> Vec<usize> {
        self.close();
        self.duplicates
    }
}

/// A range of coordinates nothing is in yet.
const EMPTY: (i32, i32) = (i32::MAX, i32::MIN);

fn widened((least, greatest): (i32, i32), coordinate: i32) -> (i32, i32) {
    (least.min(coordinate), greatest.max(coordinate))
}

/// `endCoorInRangeWithUncertainty`.
fn within((least, greatest): (i32, i32), coordinate: i32, uncertainty: i32) -> bool {
    coordinate >= least.wrapping_sub(uncertainty)
        && coordinate <= greatest.wrapping_add(uncertainty)
}

/// `getFlowSumOfBaseQualitiesNearEnds`: the least quality of the homopolymers that reach into the
/// last bases at either end.
fn quality_near_the_ends(bases: &[u8], qualities: &[u8]) -> Result<i32, String> {
    let length = bases.len();
    let near = BASES_NEAR_THE_END.min(length);
    let mut least = 100;
    for from_the_right in [false, true] {
        let place = |i: usize| if from_the_right { length - 1 - i } else { i };
        let mut inside_a_homopolymer = false;
        let mut i = 0;
        while i < near || inside_a_homopolymer {
            inside_a_homopolymer = i + 1 < length && bases[place(i)] == bases[place(i + 1)];
            least = least.min(i32::from(at(qualities, place(i) as isize)?));
            i += 1;
        }
    }
    Ok(least)
}

/// The record's `tm` tag, a letter for each reason it was trimmed; `getStringAttribute` takes text
/// only.
fn clipping(record: &BamRecord) -> Result<&str, String> {
    match record.tags.get(Tag::new(b"tm")) {
        None => Ok(""),
        Some(TagValue::Str(value)) => Ok(value),
        Some(TagValue::Char(_)) => Err(
            "htsjdk.samtools.SAMException: Value for tag tm is not a String: class \
             java.lang.Character"
                .to_string(),
        ),
        Some(_) => {
            Err("htsjdk.samtools.SAMException: Value for tag tm is not a String".to_string())
        }
    }
}

/// `isSingleEndReadKnownFragment`: whether the metrics count the read's fragment as one of known
/// length.
pub fn is_known_fragment(record: &BamRecord) -> Result<bool, String> {
    if record.flags & (0x1 | 0x4) != 0 {
        return Ok(false);
    }
    let span = Span::of(&record.cigar);
    let far_end_clipped = if record.flags & 0x10 != 0 {
        span.leading_clip != 0
    } else {
        span.trailing_clip != 0
    };
    Ok(clipping(record)?.contains('A') || far_end_clipped)
}

/// `FlowOrder(rec)`: the flow order of the record's read group, else of the first that has one.
fn flow_order<'h>(header: &'h SamHeader, record: &BamRecord) -> Option<&'h str> {
    let order = |group: &'h htsjdk_bam::header::ReadGroup| group.attributes.get("FO");
    record
        .tags
        .with_str(Tag::new(b"RG"), |id| {
            header
                .read_groups
                .iter()
                .rfind(|group| Some(group.id.as_str()) == id)
        })
        .and_then(order)
        .or_else(|| header.read_groups.iter().find_map(order))
}

/// What [`FlowArguments::coordinate`] reads of a record.
struct Read<'r> {
    flow_order: Option<&'r str>,
    clipping: &'r str,
    bases: &'r [u8],
    start: i32,
    unclipped_start: i32,
    end: i32,
    unclipped_end: i32,
}

#[cfg(test)]
mod tests {
    use super::*;

    /// `MarkDuplicatesForFlowHelperTest.java:346` and `:374`, whose reads are shorter than the ten
    /// bases the second score looks at from either end.
    #[test]
    fn a_homopolymer_has_the_quality_of_its_first_base_or_its_least() {
        for (bases, qualities, sum, least) in [
            ("AAAA", vec![50, 50, 50, 50], 200, 50),
            ("AAAA", vec![50, 10, 10, 50], 200, 10),
            ("AAAA", vec![20, 10, 10, 20], 0, 10),
            ("AABBCC", vec![50, 50, 10, 10, 40, 40], 180, 10),
        ] {
            let arguments = FlowArguments {
                effective_quality_threshold: 30,
                ..FlowArguments::default()
            };
            let (bases, first) = (bases.as_bytes(), false);
            assert_eq!(
                arguments.sum_of_qualities(bases, &qualities, first),
                Ok(sum)
            );
            assert_eq!(quality_near_the_ends(bases, &qualities), Ok(least));
        }
    }

    /// `getReadEndCoordinate`, `MarkDuplicatesForFlowHelper.java:371`, of a read at 100-109 with two
    /// bases clipped before it and three after.
    #[test]
    fn where_a_read_ends_goes_by_why_it_was_trimmed() {
        let read = |clipping| Read {
            flow_order: Some("TGCA"),
            clipping,
            bases: b"TTGACCATTGACCAT",
            start: 100,
            unclipped_start: 98,
            end: 109,
            unclipped_end: 112,
        };
        let default = FlowArguments::default();
        let known = FlowArguments {
            q_is_known_end: true,
            ..FlowArguments::default()
        };
        for (clipping, by_default, q_is_known) in [
            ("", 112, 112),
            ("A", 112, 112),
            ("Q", 112, INSIGNIFICANT),
            ("Z", INSIGNIFICANT, INSIGNIFICANT),
            ("AZ", 112, 112),
        ] {
            let read = read(clipping);
            assert_eq!(default.coordinate(&read, false, false), Ok(by_default));
            assert_eq!(known.coordinate(&read, false, false), Ok(q_is_known));
            assert_eq!(known.coordinate(&read, true, true), Ok(98));
        }
        let clipped = FlowArguments {
            use_unpaired_clipped_end: true,
            ..FlowArguments::default()
        };
        assert_eq!(clipped.coordinate(&read("Z"), true, true), Ok(100));
        assert_eq!(clipped.coordinate(&read("Z"), false, false), Ok(109));
        // The flows T G C A read TT, G, nothing and A; and from the other end T, nothing twice and A.
        for (flows, from_the_left, from_the_right) in [(1, 100, 111), (3, 101, 111), (4, 102, 110)]
        {
            let skipping = FlowArguments {
                skip_first_n_flows: flows,
                ..FlowArguments::default()
            };
            let read = read("");
            let ends = [true, false].map(|leftmost| skipping.coordinate(&read, leftmost, true));
            assert_eq!(ends, [Ok(from_the_left), Ok(from_the_right)], "{flows}");
        }
    }
}
