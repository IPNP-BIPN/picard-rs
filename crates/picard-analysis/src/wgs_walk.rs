//! The walk behind `CollectWgsMetrics`, `CollectRawWgsMetrics` and
//! `CollectWgsMetricsWithNonZeroCoverage`: a locus iterator, the record filters it pulls through,
//! and the two collectors that turn its pileups into the histograms `WgsMetrics` is derived from.
//!
//! [`crate::collect_wgs_metrics`] holds the accounting rules in isolation. This is the machinery
//! that applies them to a file, ported line for line because the machinery leaks into the answer
//! in three places a cleaner design would lose:
//!
//! * **The filters count what the iterator has PULLED, not what the walk used.** The counting
//!   filters sit under a `FilteringSamIterator` that prefetches its next passing record, inside a
//!   `PeekableIterator` that prefetches again. With `STOP_AFTER` the walk ends mid-file, and the
//!   `PCT_EXC_*` columns then count every record up to two passing records past the last one the
//!   pileup saw. So the locus iterator is ported as the pull machine it is.
//! * **The fast iterator files a block's edges relative to the accumulator's head**, which is
//!   one locus earlier than the read whenever the previous read started one base before it. The
//!   fast collector reads positions from the edge itself and is mostly indifferent, but which
//!   locus processes an edge decides what `STOP_AFTER` cuts and what the overlap test sees.
//! * **The accumulation cap counts the head locus**, whichever locus that happens to be.
//!
//! The slow iterator's pileup is not built: what `WgsMetricsCollector.addInfo` counts at a locus is
//! counted there as each read comes, in the same order. What was counted at the loci still to come
//! when `STOP_AFTER` ends the walk is taken back, as the collector never sees them.
//!
//! Ported from htsjdk 4.2.0 `AbstractLocusIterator`, `SamLocusIterator`, `EdgeReadIterator`,
//! `EdgingRecordAndOffset`, `IntervalListReferenceSequenceMask`,
//! `WholeGenomeReferenceSequenceMask`, `FilteringSamIterator`, `PeekableIterator`,
//! `SamRecordIntervalIteratorFactory`, and Picard 3.4.0 `CollectWgsMetrics.WgsMetricsCollector`,
//! `FastWgsMetricsCollector`, `CounterManager`, `WgsMetricsProcessorImpl` and the `Counting*Filter`s.

use crate::bam_pieces::{Relay, Work};
use crate::bam_stream::{cores, AsRead, Records, Spares};
use crate::fasta_records::{Reference, Spots};
use std::cell::Cell;
use std::collections::VecDeque;
use std::hash::BuildHasher;
use std::ops::Index;
use std::sync::Arc;

use htsjdk_bam::alignment_block::alignment_blocks;
use htsjdk_bam::record::BamRecord;

use crate::adapter::AdapterUtility;
use crate::base_class::is_no_call;

const PAIRED: u16 = 0x1;
const UNMAPPED: u16 = 0x4;
const MATE_UNMAPPED: u16 = 0x8;
const SECONDARY: u16 = 0x100;
const VENDOR_FAILED: u16 = 0x200;
const DUPLICATE: u16 = 0x400;

/// A Java exception, as `Exception in thread "main"` prints it: `class: message`.
pub type Thrown = String;

/// The arguments the walk reads.
#[derive(Debug, Clone)]
pub struct WalkOptions {
    pub minimum_mapping_quality: i32,
    pub minimum_base_quality: i32,
    pub coverage_cap: i32,
    pub locus_accumulation_cap: i32,
    pub stop_after: i64,
    pub count_unpaired: bool,
    /// Picks the iterator: `EdgeReadIterator` when set, `SamLocusIterator` otherwise.
    pub use_fast_algorithm: bool,
    /// Picks the collector. `CollectWgsMetrics` pairs it with the iterator;
    /// `CollectWgsMetricsWithNonZeroCoverage` always uses the slow one, whatever the iterator.
    pub fast_collector: bool,
    pub read_length: i32,
}

/// How the records reach the locus iterator.
#[derive(Clone, Copy)]
pub enum Source<'a> {
    /// `samReader.iterator()`: every record, unmapped ones included.
    WholeFile,
    /// An interval query. `indexed` is `samReader.hasIndex()`, which decides between the index's
    /// overlap query and a filtering scan, and the two disagree about unmapped reads that sit at
    /// their mate's position: the query returns them, the scan does not.
    Intervals {
        intervals: &'a [(i32, i32, i32)],
        indexed: bool,
    },
}

impl Source<'_> {
    /// Whether this hands over a record of a file in coordinate order.
    fn gives(&self, record: &BamRecord) -> bool {
        let Source::Intervals { intervals, indexed } = self else {
            return true;
        };
        if record.reference_index < 0 {
            return false;
        }
        // `BAMQueryMultipleIntervalsIteratorFilter.compareIntervalToRecord`, OVERLAPPING: an
        // unmapped read placed at its mate's position ends where it starts.
        let placed = record.flags & UNMAPPED != 0 && record.alignment_start != 0;
        let end = if *indexed && placed {
            record.alignment_start
        } else {
            record.alignment_end()
        };
        // The intervals are `uniqued`: sorted and disjoint, so the first one ending at or after
        // the record's start is the only one that can overlap it.
        let at = intervals.partition_point(|&(seq, _, stop)| {
            (seq, stop) < (record.reference_index, record.alignment_start)
        });
        intervals
            .get(at)
            .is_some_and(|&(seq, start, _)| seq == record.reference_index && end >= start)
    }
}

/// What the walk produces: the collector's arrays and the filters' base counts.
#[derive(Debug, Clone, Default)]
pub struct WalkResult {
    pub high_quality_depth: Vec<i64>,
    pub unfiltered_depth: Vec<i64>,
    pub unfiltered_baseq: Vec<i64>,
    pub excluded_by_baseq: i64,
    pub excluded_by_overlap: i64,
    pub excluded_by_capping: i64,
    pub excluded_by_adapter: i64,
    pub excluded_by_mapq: i64,
    pub excluded_by_dupe: i64,
    pub excluded_by_pairing: i64,
}

impl WalkResult {
    fn sized(coverage_cap: i32) -> WalkResult {
        let depths = coverage_cap.max(0) as usize + 1;
        WalkResult {
            high_quality_depth: vec![0; depths],
            unfiltered_depth: vec![0; depths],
            unfiltered_baseq: vec![0; 127],
            ..WalkResult::default()
        }
    }

    /// Counts what `other` did as well.
    fn add(&mut self, other: &WalkResult) {
        for (all, other) in [
            (&mut self.high_quality_depth, &other.high_quality_depth),
            (&mut self.unfiltered_depth, &other.unfiltered_depth),
            (&mut self.unfiltered_baseq, &other.unfiltered_baseq),
        ] {
            all.iter_mut()
                .zip(other)
                .for_each(|(all, other)| *all += other);
        }
        self.excluded_by_baseq += other.excluded_by_baseq;
        self.excluded_by_overlap += other.excluded_by_overlap;
        self.excluded_by_capping += other.excluded_by_capping;
        self.excluded_by_adapter += other.excluded_by_adapter;
        self.excluded_by_mapq += other.excluded_by_mapq;
        self.excluded_by_dupe += other.excluded_by_dupe;
        self.excluded_by_pairing += other.excluded_by_pairing;
    }

    /// Counts what `filters` took.
    fn add_filtered(&mut self, filters: &Filters) {
        self.excluded_by_adapter += filters.adapter_bases;
        self.excluded_by_mapq += filters.mapq_bases;
        self.excluded_by_dupe += filters.dupe_bases;
        self.excluded_by_pairing += filters.pair_bases;
    }

    /// Counts a locus of the slow collector's, by its depth with and without the last tests.
    fn add_depth(&mut self, pileup: i32, unfiltered: i32, cap: i32) {
        let high_quality = pileup.min(cap);
        if high_quality < pileup {
            self.excluded_by_capping += (pileup - cap) as i64;
        }
        self.high_quality_depth[high_quality as usize] += 1;
        self.unfiltered_depth[unfiltered as usize] += 1;
    }
}

fn aligned_bases(record: &BamRecord) -> i64 {
    alignment_blocks(&record.cigar, record.alignment_start)
        .iter()
        .map(|b| b.length as i64)
        .sum()
}

// ------------------------------------------------------------------------------------------------
// The record stream: base iterator, counting filters, and the two lookaheads.
// ------------------------------------------------------------------------------------------------

struct Filters {
    adapter: AdapterUtility,
    minimum_mapping_quality: i32,
    count_unpaired: bool,
    adapter_bases: i64,
    mapq_bases: i64,
    dupe_bases: i64,
    pair_bases: i64,
}

impl Filters {
    fn new(options: &WalkOptions) -> Filters {
        Filters {
            adapter: AdapterUtility::with_defaults(),
            minimum_mapping_quality: options.minimum_mapping_quality,
            count_unpaired: options.count_unpaired,
            adapter_bases: 0,
            mapq_bases: 0,
            dupe_bases: 0,
            pair_bases: 0,
        }
    }

    /// `AggregateFilter.filterOut` over `[Secondary, Adapter, MapQ, Duplicate, (Paired)]`: the
    /// first filter that takes a record ends the chain, so a record is counted once at most.
    fn filter_out(&mut self, record: &BamRecord) -> bool {
        if record.flags & SECONDARY != 0 {
            return true;
        }
        if self.adapter.is_adapter(record) {
            self.adapter_bases += aligned_bases(record);
            return true;
        }
        if (record.mapping_quality as i32) < self.minimum_mapping_quality {
            self.mapq_bases += aligned_bases(record);
            return true;
        }
        if record.flags & DUPLICATE != 0 {
            self.dupe_bases += aligned_bases(record);
            return true;
        }
        if !self.count_unpaired && (record.flags & PAIRED == 0 || record.flags & MATE_UNMAPPED != 0)
        {
            self.pair_bases += aligned_bases(record);
            return true;
        }
        false
    }
}

/// The records the walk still refers to, numbered in the order they passed the filters: what the
/// walk used to index a whole-file slice with, without holding the file. A record is held for each
/// pileup entry or overlap-set entry that names it, or until the walk has passed its end, and
/// dropped from the front once nothing holds it and the iterator has moved past it.
#[derive(Default)]
struct Window {
    start: usize,
    records: VecDeque<Slot>,
    /// The last record accumulated of each name in the window, by the name's hash.
    names: foldhash::HashMap<u64, usize>,
    /// Where the records go that are done with.
    spares: Spares,
}

struct Slot {
    record: BamRecord,
    refs: Cell<u32>,
    /// The last place of a record whose bases were counted.
    end: Option<(i32, i32)>,
    /// The hash of that record's name, and the record accumulated before it with the same one.
    name: u64,
    previous: Option<usize>,
}

impl Index<usize> for Window {
    type Output = BamRecord;

    fn index(&self, index: usize) -> &BamRecord {
        &self.records[index - self.start].record
    }
}

impl Window {
    fn push(&mut self, record: BamRecord) -> usize {
        self.records.push_back(Slot {
            record,
            refs: Cell::new(0),
            end: None,
            name: 0,
            previous: None,
        });
        self.start + self.records.len() - 1
    }

    fn hold(&self, index: usize) {
        let refs = &self.records[index - self.start].refs;
        refs.set(refs.get() + 1);
    }

    fn release(&self, index: usize) {
        let refs = &self.records[index - self.start].refs;
        refs.set(refs.get() - 1);
    }

    fn release_locus(&self, locus: &Locus) {
        for entry in &locus.entries {
            self.release(entry.record);
        }
    }

    /// Keeps a record until the walk has passed `end`, and where records of its name find it.
    fn keep_until(&mut self, index: usize, end: (i32, i32)) {
        let slot = &mut self.records[index - self.start];
        slot.end = Some(end);
        slot.name = foldhash::fast::FixedState::default().hash_one(&slot.record.read_name);
        slot.previous = self.names.insert(slot.name, index);
    }

    /// The records of the same name accumulated before `index` that are still in the window.
    fn earlier_of_name(&self, index: usize) -> impl Iterator<Item = &BamRecord> {
        let slot = |index: usize| self.records.get(index.checked_sub(self.start)?);
        let this = slot(index);
        std::iter::successors(this, move |later| slot(later.previous?))
            .skip(1)
            .map(|earlier| &earlier.record)
            .filter(move |earlier| {
                this.is_some_and(|this| {
                    this.record.reference_index == earlier.reference_index
                        && this.record.read_name == earlier.read_name
                })
            })
    }

    /// Drops the records before `limit` that nothing holds any more, the walk being at `passed`.
    fn trim(&mut self, limit: usize, passed: (i32, i32)) {
        while self.start < limit
            && (self.records.front()).is_some_and(|slot| {
                slot.refs.get() == 0 && slot.end.is_none_or(|end| end <= passed)
            })
        {
            let slot = self.records.pop_front().expect("a front");
            if slot.end.is_some() && self.names.get(&slot.name) == Some(&self.start) {
                self.names.remove(&slot.name);
            }
            self.spares.give(slot.record);
            self.start += 1;
        }
    }
}

/// `PeekableIterator(FilteringSamIterator(base, filters))`.
struct SamStream<'a> {
    base: Box<dyn Iterator<Item = BamRecord> + 'a>,
    window: Window,
    filtering_next: Option<usize>,
    outer: Option<usize>,
    /// None where the records have been through them.
    filters: Option<Filters>,
}

impl<'a> SamStream<'a> {
    fn new(
        base: Box<dyn Iterator<Item = BamRecord> + 'a>,
        filters: Option<Filters>,
        spares: Spares,
    ) -> Self {
        let mut stream = SamStream {
            base,
            window: Window {
                spares,
                ..Window::default()
            },
            filtering_next: None,
            outer: None,
            filters,
        };
        // FilteringSamIterator's constructor prefetches; PeekableIterator's advances once.
        stream.filtering_next = stream.next_passing();
        stream.outer = stream.filtering_advance();
        stream
    }

    fn next_passing(&mut self) -> Option<usize> {
        for record in self.base.by_ref() {
            let filters = self.filters.as_mut();
            if filters.is_some_and(|filters| filters.filter_out(&record)) {
                self.window.spares.give(record);
                continue;
            }
            return Some(self.window.push(record));
        }
        None
    }

    fn filtering_advance(&mut self) -> Option<usize> {
        let result = self.filtering_next?;
        self.filtering_next = self.next_passing();
        Some(result)
    }

    fn peek(&self) -> Option<usize> {
        self.outer
    }

    fn next(&mut self) {
        self.outer = self.filtering_advance();
    }

    /// Drops what no entry holds, short of the record the iterator has yet to accumulate.
    fn trim(&mut self, passed: (i32, i32)) {
        self.window.trim(self.outer.unwrap_or(usize::MAX), passed);
    }
}

/// The records an interval query hands the locus iterator, in file order.
fn interval_base<'a>(
    records: impl Iterator<Item = BamRecord> + 'a,
    source: Source<'a>,
) -> Box<dyn Iterator<Item = BamRecord> + 'a> {
    let intervals = match source {
        Source::WholeFile => return Box::new(records),
        Source::Intervals { indexed: true, .. } => {
            return Box::new(records.filter(move |record| source.gives(record)))
        }
        Source::Intervals { intervals, .. } => intervals,
    };
    // `StopAfterFilteringIterator` over an `IntervalFilter`.
    let (stop_seq, stop_pos) = match intervals.last() {
        Some(&(seq, _, end)) => (seq, end),
        None => (-1, -1),
    };
    let mut current = 0usize;
    Box::new(
        records
            .take_while(move |record| {
                !(record.reference_index == -1
                    || record.reference_index > stop_seq
                    || (record.reference_index == stop_seq && record.alignment_start > stop_pos))
            })
            .filter(move |record| {
                while current < intervals.len()
                    && (intervals[current].0 < record.reference_index
                        || (intervals[current].0 == record.reference_index
                            && intervals[current].2 < record.alignment_start))
                {
                    current += 1;
                }
                current < intervals.len()
                    && intervals[current].0 == record.reference_index
                    && intervals[current].1 <= record.alignment_end()
            }),
    )
}

// ------------------------------------------------------------------------------------------------
// The reference-sequence mask.
// ------------------------------------------------------------------------------------------------

enum Mask {
    Whole {
        lengths: Vec<i32>,
    },
    Intervals {
        per_sequence: Vec<Vec<(i32, i32)>>,
        current: i32,
        last_sequence: i32,
        last_position: i32,
    },
}

impl Mask {
    fn whole(lengths: Vec<i32>) -> Mask {
        Mask::Whole { lengths }
    }

    /// The parts of `start..=end` that are in the mask.
    fn within(&self, sequence: i32, start: i32, end: i32) -> impl Iterator<Item = (i32, i32)> + '_ {
        let whole;
        let ranges: &[(i32, i32)] = match self {
            Mask::Whole { lengths } => {
                whole = lengths.get(sequence as usize).map(|&length| (1, length));
                &[]
            }
            Mask::Intervals { per_sequence, .. } => {
                whole = None;
                per_sequence.get(sequence as usize).map_or(&[], |r| r)
            }
        };
        let first = ranges.partition_point(|&(_, e)| e < start);
        (whole.into_iter())
            .chain(ranges[first..].iter().copied())
            .take_while(move |&(s, _)| s <= end)
            .map(move |(s, e)| (s.max(start), e.min(end)))
            .filter(|(s, e)| s <= e)
    }

    /// `intervals` are [`uniqued`].
    fn intervals(sequences: usize, intervals: &[(i32, i32, i32)]) -> Mask {
        let mut per_sequence = vec![Vec::new(); sequences];
        for &(seq, start, end) in intervals {
            if seq >= 0 && (seq as usize) < sequences {
                per_sequence[seq as usize].push((start, end));
            }
        }
        let (last_sequence, last_position) = match intervals.last() {
            Some(&(seq, _, end)) => (seq, end),
            None => (-1, 0),
        };
        Mask::Intervals {
            per_sequence,
            current: -1,
            last_sequence,
            last_position,
        }
    }

    /// What there is of the mask from one place up to before another.
    fn between(&self, from: (i32, i32), to: (i32, i32)) -> Mask {
        let sequences = self.sequences();
        let mut intervals = Vec::new();
        for sequence in from.0..=to.0.min(sequences as i32 - 1) {
            let start = if sequence == from.0 { from.1 } else { 1 };
            let end = if sequence == to.0 { to.1 - 1 } else { i32::MAX };
            let within = self.within(sequence, start, end);
            intervals.extend(within.map(|(start, end)| (sequence, start, end)));
        }
        Mask::intervals(sequences, &intervals)
    }

    /// How many sequences the dictionary has.
    fn sequences(&self) -> usize {
        match self {
            Mask::Whole { lengths } => lengths.len(),
            Mask::Intervals { per_sequence, .. } => per_sequence.len(),
        }
    }

    fn load(&mut self, sequence: i32) -> Result<(), Thrown> {
        if let Mask::Intervals { current, .. } = self {
            if sequence < *current {
                return Err(format!(
                    "java.lang.IllegalArgumentException: Cannot look at an earlier sequence.  Current: {current}; requested: {sequence}"
                ));
            }
            if sequence > *current {
                *current = sequence;
            }
        }
        Ok(())
    }

    fn get(&mut self, sequence: i32, position: i32) -> Result<bool, Thrown> {
        match self {
            Mask::Whole { lengths } => {
                if sequence < 0 {
                    return Err(format!(
                        "java.lang.IllegalArgumentException: Negative sequence index {sequence}"
                    ));
                }
                match lengths.get(sequence as usize) {
                    None => Ok(false),
                    Some(&length) => Ok(position <= length),
                }
            }
            Mask::Intervals { .. } => {
                self.load(sequence)?;
                if let Mask::Intervals { per_sequence, .. } = self {
                    let ranges = per_sequence
                        .get(sequence as usize)
                        .map(Vec::as_slice)
                        .unwrap_or(&[]);
                    let at = ranges.partition_point(|&(_, e)| e < position);
                    Ok(ranges.get(at).is_some_and(|&(s, _)| s <= position))
                } else {
                    unreachable!()
                }
            }
        }
    }

    fn next_position(&mut self, sequence: i32, position: i32) -> Result<i32, Thrown> {
        match self {
            Mask::Whole { .. } => {
                if self.get(sequence, position + 1)? {
                    Ok(position + 1)
                } else {
                    Ok(-1)
                }
            }
            Mask::Intervals { .. } => {
                self.load(sequence)?;
                if let Mask::Intervals { per_sequence, .. } = self {
                    let ranges = per_sequence
                        .get(sequence as usize)
                        .map(Vec::as_slice)
                        .unwrap_or(&[]);
                    let from = position + 1;
                    let at = ranges.partition_point(|&(_, e)| e < from);
                    Ok(ranges.get(at).map_or(-1, |&(s, _)| s.max(from)))
                } else {
                    unreachable!()
                }
            }
        }
    }

    fn max_sequence(&self) -> i32 {
        match self {
            Mask::Whole { lengths } => lengths.len() as i32 - 1,
            Mask::Intervals { last_sequence, .. } => *last_sequence,
        }
    }

    fn max_position(&self) -> i32 {
        match self {
            Mask::Whole { lengths } => *lengths.last().unwrap_or(&0),
            Mask::Intervals { last_position, .. } => *last_position,
        }
    }
}

// ------------------------------------------------------------------------------------------------
// The locus iterator.
// ------------------------------------------------------------------------------------------------

/// One `RecordAndOffset` (slow) or `EdgingRecordAndOffset` (fast).
#[derive(Debug, Clone, Copy)]
pub struct Entry {
    pub record: usize,
    pub offset: i32,
    /// The edge fields, which the slow iterator leaves at zero.
    pub length: i32,
    pub ref_pos: i32,
    pub begin: bool,
    /// For a BEGIN, its own id; for an END, the id of the BEGIN it closes.
    pub id: usize,
}

#[derive(Debug)]
pub struct Locus {
    pub sequence: i32,
    pub position: i32,
    /// The fast iterator's edges here.
    pub entries: Vec<Entry>,
    id: usize,
    /// What [`Depths`] had here.
    depth: Depth,
}

/// How many bases of the slow iterator are at a locus, and how many of them the collector counts
/// before and after its quality and overlap tests.
#[derive(Debug, Default, Clone, Copy)]
struct Depth {
    all: i32,
    unfiltered: i32,
    pileup: i32,
}

/// The [`Depth`] of each locus being accumulated, in the slow iterator's order. A list each, so
/// that a read is added to many loci at a time.
#[derive(Default)]
struct Depths {
    /// Where the first locus is: those before it are done with.
    head: usize,
    all: Vec<i32>,
    unfiltered: Vec<i32>,
    pileup: Vec<i32>,
}

impl Depths {
    fn lists(&mut self) -> [&mut Vec<i32>; 3] {
        [&mut self.all, &mut self.unfiltered, &mut self.pileup]
    }

    /// Makes room for `loci`, those that are new at zero.
    fn extend_to(&mut self, loci: usize) {
        let head = std::mem::take(&mut self.head);
        // What is done with goes once it is most of the lists.
        let keep = if head > 1 << 12 { head } else { 0 };
        self.head = head - keep;
        let length = self.head + loci;
        for list in self.lists() {
            list.drain(..keep);
            list.resize(length, 0);
        }
    }

    fn at(&self, locus: usize) -> Depth {
        let at = self.head + locus;
        self.all.get(at).map_or(Depth::default(), |&all| Depth {
            all,
            unfiltered: self.unfiltered[at],
            pileup: self.pileup[at],
        })
    }

    /// Lets the first `loci` go.
    fn pass(&mut self, loci: usize) {
        self.head = (self.head + loci).min(self.all.len());
    }
}

/// What the slow collector counts of each base, whatever its locus.
struct BaseCounts {
    unfiltered_baseq: Vec<i64>,
    /// The bases counted many at a time by their quality, those not over 2 too.
    qualities: crate::base_class::ByteCounts<256>,
    excluded_by_baseq: i64,
    excluded_by_overlap: i64,
}

impl BaseCounts {
    fn sized() -> BaseCounts {
        BaseCounts {
            unfiltered_baseq: vec![0; 127],
            qualities: Default::default(),
            excluded_by_baseq: 0,
            excluded_by_overlap: 0,
        }
    }

    /// `unfilteredBaseQHistogramArray`'s count of a quality.
    fn of_quality(&self, quality: usize) -> i64 {
        let many = if quality > 2 {
            self.qualities.of(quality)
        } else {
            0
        };
        self.unfiltered_baseq[quality] + many
    }
}

/// Counts the slow collector's bases at the loci they are over.
struct BaseCounter<'a> {
    reference: Spots<'a>,
    minimum_base_quality: i32,
    coverage_cap: i32,
    counts: BaseCounts,
    /// Whether each place a record spans has a base that counted of its mate.
    taken: Vec<bool>,
}

impl BaseCounter<'_> {
    /// Whether a base passes the quality tests.
    fn counts(&self, record: &BamRecord, offset: usize) -> bool {
        let quality = i32::from(record.base_qualities[offset] as i8);
        quality > 2
            && quality >= self.minimum_base_quality
            && !is_no_call(record.read_bases[offset])
    }

    /// `CollectWgsMetrics.WgsMetricsCollector.addInfo` for one record at every one of the loci in
    /// `depths`, which are contiguous from `head`: those before it are not looked at.
    fn add(&mut self, window: &Window, index: usize, mask: &Mask, head: i32, depths: &mut Depths) {
        let record = &window[index];
        let start = record.alignment_start;
        // `names.add(name)` fails where a record of the name has passed the tests before.
        let mut taken = std::mem::take(&mut self.taken);
        taken.clear();
        for earlier in window.earlier_of_name(index) {
            for block in alignment_blocks(&earlier.cigar, earlier.alignment_start) {
                for i in 0..block.length {
                    let Ok(at) = usize::try_from(block.reference_start + i - start) else {
                        continue;
                    };
                    if self.counts(earlier, (block.read_start + i - 1) as usize) {
                        if taken.len() <= at {
                            taken.resize(at + 1, false);
                        }
                        taken[at] = true;
                    }
                }
            }
        }
        for block in alignment_blocks(&record.cigar, start) {
            let from = block.reference_start.max(head);
            let to = block.reference_start + block.length - 1;
            if from > to {
                continue;
            }
            let first = depths.head;
            let loci = |from: i32, to: i32| {
                let at = first + (from - head) as usize;
                at..at + (to - from + 1) as usize
            };
            let whole = loci(from, to);
            for all in &mut depths.all[whole] {
                *all += 1;
            }
            for (from, to) in mask.within(record.reference_index, from, to) {
                let loci = loci(from, to);
                // The locus itself refuses a place that the reference does not have.
                let at = from as usize - 1;
                let Some(bases) =
                    (self.reference).get(record.reference_index as usize, at..at + loci.len())
                else {
                    continue;
                };
                let offset = (block.read_start + from - block.reference_start - 1) as usize;
                let run = Run {
                    bases,
                    qualities: &record.base_qualities,
                    read: &record.read_bases,
                    offset,
                    taken: taken.get((from - start) as usize..).unwrap_or(&[]),
                    unfiltered: &mut depths.unfiltered[loci.clone()],
                    pileup: &mut depths.pileup[loci],
                };
                run.count(
                    &mut self.counts,
                    self.minimum_base_quality,
                    self.coverage_cap,
                );
            }
        }
        self.taken = taken;
    }
}

/// Bases of a read over loci that follow one another.
struct Run<'a> {
    /// The reference's.
    bases: &'a [u8],
    /// The whole read's, and where in it the run begins.
    qualities: &'a [u8],
    read: &'a [u8],
    offset: usize,
    /// Whether each locus has a base of the read's mate, as far as this goes.
    taken: &'a [bool],
    unfiltered: &'a mut [i32],
    pileup: &'a mut [i32],
}

impl Run<'_> {
    fn count(self, counts: &mut BaseCounts, minimum_base_quality: i32, cap: i32) {
        let length = self.bases.len();
        let within = self.offset..self.offset + length;
        let no_call = crate::base_class::any(self.bases, is_no_call);
        let deepest = self
            .unfiltered
            .iter()
            .fold(0, |most, &depth| depth.max(most));
        if let (false, true, Some(qualities), Some(read)) = (
            no_call,
            deepest < cap,
            self.qualities.get(within.clone()),
            self.read.get(within),
        ) {
            // Nothing sets one base apart from the next but whether the mate has one there, so
            // they are counted many at a time.
            let minimum = minimum_base_quality.clamp(3, 128);
            let shared = self.taken.len().min(length);
            let (mut passed, mut overlapping) = (0, 0);
            let bases = (qualities.iter().zip(read))
                .zip(self.unfiltered.iter_mut().zip(self.pileup.iter_mut()));
            let mut add =
                |((&quality, &base), (unfiltered, pileup)): ((&u8, &u8), (&mut i32, _)),
                 taken: bool| {
                    let quality = i32::from(quality as i8);
                    *unfiltered += i32::from(quality > 2);
                    let passes = (quality >= minimum) & !is_no_call(base);
                    let pileup: &mut i32 = pileup;
                    *pileup += i32::from(passes & !taken);
                    passed += i32::from(passes);
                    overlapping += i32::from(passes & taken);
                };
            let mut bases = bases;
            for (&taken, base) in self.taken[..shared].iter().zip(bases.by_ref()) {
                add(base, taken);
            }
            for base in bases {
                add(base, false);
            }
            counts.excluded_by_baseq += length as i64 - i64::from(passed);
            counts.excluded_by_overlap += i64::from(overlapping);
            counts.qualities.add(qualities);
            return;
        }
        for i in 0..length {
            if is_no_call(self.bases[i]) {
                continue;
            }
            let quality = i32::from(self.qualities[self.offset + i] as i8);
            if quality <= 2 {
                counts.excluded_by_baseq += 1;
                continue;
            }
            if self.unfiltered[i] < cap {
                counts.unfiltered_baseq[quality as usize] += 1;
                self.unfiltered[i] += 1;
            }
            if quality < minimum_base_quality || is_no_call(self.read[self.offset + i]) {
                counts.excluded_by_baseq += 1;
            } else if self.taken.get(i) == Some(&true) {
                counts.excluded_by_overlap += 1;
            } else {
                self.pileup[i] += 1;
            }
        }
    }
}

/// `LocusComparator.compare`, which returns a difference rather than a sign.
fn compare(a: (i32, i32), b: (i32, i32)) -> i32 {
    let reference = a.0.wrapping_sub(b.0);
    if reference == 0 {
        a.1.wrapping_sub(b.1)
    } else {
        reference
    }
}

struct EdgeIntervals<'a> {
    intervals: &'a [(i32, i32, i32)],
    /// Index of `currentInterval`, and of the `PeekableIterator`'s next element.
    current: Option<usize>,
    peek: usize,
}

struct LocusIterator<'a> {
    fast: bool,
    sam: SamStream<'a>,
    mask: Mask,
    complete: VecDeque<Locus>,
    accumulator: VecDeque<Locus>,
    include_non_pf_reads: bool,
    mapping_quality_cutoff: i32,
    max_reads_per_locus: i32,
    enforced_limit: bool,
    last_sequence: i32,
    last_position: i32,
    finished_aligned_reads: bool,
    next_id: usize,
    edge_intervals: Option<EdgeIntervals<'a>>,
    bases: BaseCounter<'a>,
    depths: Depths,
}

impl<'a> LocusIterator<'a> {
    fn new(
        sam: SamStream<'a>,
        mask: Mask,
        reference: &'a Reference,
        options: &WalkOptions,
    ) -> LocusIterator<'a> {
        LocusIterator {
            fast: options.use_fast_algorithm,
            sam,
            mask,
            complete: VecDeque::new(),
            accumulator: VecDeque::new(),
            include_non_pf_reads: false,
            mapping_quality_cutoff: 0,
            max_reads_per_locus: if options.use_fast_algorithm {
                i32::MAX
            } else {
                options.locus_accumulation_cap
            },
            enforced_limit: false,
            last_sequence: 0,
            last_position: 0,
            finished_aligned_reads: false,
            next_id: 0,
            edge_intervals: None,
            bases: BaseCounter {
                reference: reference.spots(),
                minimum_base_quality: options.minimum_base_quality,
                coverage_cap: options.coverage_cap,
                counts: BaseCounts::sized(),
                taken: Vec::new(),
            },
            depths: Depths::default(),
        }
    }

    fn new_locus(&mut self, sequence: i32, position: i32) -> Locus {
        self.next_id += 1;
        Locus {
            sequence,
            position,
            entries: Vec::new(),
            id: self.next_id,
            depth: Depth::default(),
        }
    }

    fn sam_has_more(&self) -> bool {
        !self.finished_aligned_reads && self.sam.peek().is_some()
    }

    fn has_remaining_mask_bases(&mut self) -> Result<bool, Thrown> {
        let max = self.mask.max_sequence();
        if self.last_sequence < max {
            return Ok(true);
        }
        if self.last_sequence == max {
            let next = self
                .mask
                .next_position(self.last_sequence, self.last_position)?;
            return Ok(self.last_position < next);
        }
        Ok(false)
    }

    fn has_next(&mut self) -> Result<bool, Thrown> {
        while self.complete.is_empty()
            && (!self.accumulator.is_empty()
                || self.sam_has_more()
                || self.has_remaining_mask_bases()?)
        {
            if let Some(locus) = self.next()? {
                self.complete.push_front(locus);
            }
        }
        Ok(!self.complete.is_empty())
    }

    /// Where the next record starts, if there is one.
    fn next_start(&self) -> Option<(i32, i32)> {
        let record = &self.sam.window[self.sam.peek().filter(|_| self.sam_has_more())?];
        Some((record.reference_index, record.alignment_start))
    }

    /// Whether the first locus being accumulated is handed over before a record at `start` is.
    fn is_before(&self, start: (i32, i32)) -> bool {
        self.accumulator.front().is_some_and(|head| {
            compare((head.sequence, head.position), start) < -1 || head.sequence != start.0
        })
    }

    /// Takes the next record, at `start`, unless loci come before it.
    fn take_record(&mut self, start: (i32, i32)) -> Result<bool, Thrown> {
        let index = self.sam.peek().expect("sam_has_more");
        let record = &self.sam.window[index];
        if start.0 == -1 {
            self.finished_aligned_reads = true;
            return Ok(true);
        }
        if record.flags & UNMAPPED != 0
            || (record.mapping_quality as i32) < self.mapping_quality_cutoff
            || (!self.include_non_pf_reads && record.flags & VENDOR_FAILED != 0)
        {
            self.sam.next();
            return Ok(true);
        }
        if self.is_before(start) {
            return Ok(false);
        }
        if let Some(head) = self.accumulator.front() {
            if head.sequence != start.0 || start.1 - head.position > 1 {
                return Err("java.lang.IllegalStateException: Accumulator should be empty or aligned with current or previous SAMRecord".to_string());
            }
        }
        if !self.surpassed_accumulation_threshold() {
            if self.fast {
                self.accumulate_edges(index)?;
            } else {
                self.accumulate_bases(index);
            }
        }
        self.sam.next();
        Ok(true)
    }

    fn next(&mut self) -> Result<Option<Locus>, Thrown> {
        while self.complete.is_empty() {
            let Some(start) = self.next_start() else {
                break;
            };
            if self.take_record(start)? {
                continue;
            }
            let first = self.accumulator[0].id;
            self.populate_complete_queue(start)?;
            if let Some(locus) = self.complete.pop_front() {
                return Ok(Some(locus));
            }
            if !self.accumulator.is_empty() && self.accumulator[0].id == first {
                return Err("htsjdk.samtools.SAMException: Stuck in infinite loop".to_string());
            }
        }

        let end = (i32::MAX, i32::MAX);
        if self.complete.is_empty() && !self.sam_has_more() {
            while !self.accumulator.is_empty() {
                self.populate_complete_queue(end)?;
                if let Some(locus) = self.complete.pop_front() {
                    return Ok(Some(locus));
                }
            }
        }
        if let Some(locus) = self.complete.pop_front() {
            return Ok(Some(locus));
        }
        let after_last = (self.mask.max_sequence(), self.mask.max_position() + 1);
        self.create_next_uncovered_locus(after_last)
    }

    /// The loci, `most` at most, that [`Self::next`] would hand over one by one and alike, once it
    /// has taken the records it would take before the first: how many, right after the last locus
    /// handed over, and whether they have bases. None where it has more to do than that, which is
    /// left to it. For the fast iterator, loci with no edge only, which have no entries.
    fn run(&mut self, most: i32) -> Result<(usize, bool), Thrown> {
        let start = loop {
            match self.next_start() {
                None => break None,
                Some(start) if self.take_record(start)? => {}
                Some(start) => break Some(start),
            }
        };
        let last = (self.last_sequence, self.last_position);
        if last.0 > self.mask.max_sequence() {
            return Ok((0, false));
        }
        // How far the mask goes on from there.
        let in_mask = (self
            .mask
            .within(last.0, last.1 + 1, last.1.saturating_add(most)))
        .next()
        .filter(|&(from, _)| from == last.1 + 1)
        .map_or(0, |(from, to)| to - from + 1);
        let before = |stop: (i32, i32)| match last.0.cmp(&stop.0) {
            std::cmp::Ordering::Less => in_mask,
            std::cmp::Ordering::Equal => in_mask.min(stop.1 - 1 - last.1).max(0),
            std::cmp::Ordering::Greater => 0,
        };
        let Some(head) = self.accumulator.front() else {
            let after_last = (self.mask.max_sequence(), self.mask.max_position() + 1);
            return Ok((before(after_last) as usize, false));
        };
        let mut head = (head.sequence, head.position);
        if self.fast {
            // The first locus with an edge: those before it are skipped as they are handed over.
            let Some(edge) = self
                .accumulator
                .iter()
                .find(|locus| !locus.entries.is_empty())
            else {
                return Ok((0, false));
            };
            head.1 = edge.position;
        } else if self.depths.at(0).all == 0 {
            return Ok((0, false));
        }
        if start.is_some_and(|start| compare(start, head) <= 0) {
            return Ok((0, false));
        }
        let uncovered = before(head);
        if self.fast {
            return Ok((uncovered as usize, false));
        }
        if uncovered > 0 || last != (head.0, head.1 - 1) {
            return Ok((uncovered as usize, false));
        }
        // Up to the one before the record, which may still get bases.
        let covered = match start {
            Some(start) if start.0 == head.0 => in_mask.min(start.1 - 1 - head.1),
            _ => in_mask,
        };
        let all = &self.depths.all[self.depths.head..];
        let covered = all.iter().take(covered.max(0) as usize);
        Ok((covered.take_while(|&&all| all != 0).count(), true))
    }

    /// Hands over what [`Self::run`] found, or the first of it.
    fn pass_run(&mut self, loci: usize, covered: bool) {
        if covered {
            self.accumulator.drain(..loci);
            self.depths.pass(loci);
        } else if self.fast {
            let edge = (self.accumulator.iter()).position(|locus| !locus.entries.is_empty());
            let skipped = edge.unwrap_or(0);
            self.accumulator.drain(..skipped);
            self.depths.pass(skipped);
        }
        self.last_position += loci as i32;
    }

    fn surpassed_accumulation_threshold(&mut self) -> bool {
        let surpasses = match self.accumulator.front() {
            Some(head) => {
                head.entries.len() as i64 + i64::from(self.depths.at(0).all)
                    >= i64::from(self.max_reads_per_locus)
            }
            None => false,
        };
        if surpasses && !self.enforced_limit {
            self.enforced_limit = true;
        }
        surpasses
    }

    fn create_next_uncovered_locus(&mut self, stop: (i32, i32)) -> Result<Option<Locus>, Thrown> {
        while self.last_sequence <= stop.0 && self.last_sequence <= self.mask.max_sequence() {
            if self.last_sequence == stop.0 && self.last_position.wrapping_add(1) >= stop.1 {
                return Ok(None);
            }
            let next_bit = self
                .mask
                .next_position(self.last_sequence, self.last_position)?;
            if next_bit == -1 {
                if self.last_sequence == stop.0 {
                    self.last_position = stop.1;
                    return Ok(None);
                }
                self.last_sequence += 1;
                self.last_position = 0;
            } else if self.last_sequence < stop.0 || next_bit < stop.1 {
                self.last_position = next_bit;
                let locus = self.new_locus(self.last_sequence, self.last_position);
                return Ok(Some(locus));
            } else {
                return Ok(None);
            }
        }
        Ok(None)
    }

    fn populate_complete_queue(&mut self, stop: (i32, i32)) -> Result<(), Thrown> {
        // removeSkippedRegion
        let mut skipped = 0;
        while skipped < self.accumulator.len()
            && self.accumulator[skipped].entries.is_empty()
            && self.depths.at(skipped).all == 0
            && compare(
                (
                    self.accumulator[skipped].sequence,
                    self.accumulator[skipped].position,
                ),
                stop,
            ) < 0
        {
            skipped += 1;
        }
        self.accumulator.drain(..skipped);
        self.depths.pass(skipped);

        let Some(head) = self.accumulator.front() else {
            return Ok(());
        };
        let head_locus = (head.sequence, head.position);
        if compare(stop, head_locus) <= 0 {
            return Ok(());
        }
        if let Some(zero) = self.create_next_uncovered_locus(head_locus)? {
            self.complete.push_back(zero);
            return Ok(());
        }
        let mut locus = self.accumulator.pop_front().expect("non-empty");
        locus.depth = self.depths.at(0);
        self.depths.pass(1);
        let (sequence, position) = (locus.sequence, locus.position);
        if self.mask.get(sequence, position)? {
            self.complete.push_back(locus);
        } else {
            self.sam.window.release_locus(&locus);
        }
        self.last_sequence = sequence;
        self.last_position = position;
        Ok(())
    }

    /// `SamLocusIterator.accumulateSamRecord`, with the quality cutoff at zero (no check).
    fn accumulate_bases(&mut self, index: usize) {
        let record = &self.sam.window[index];
        let sequence = record.reference_index;
        let alignment_start = record.alignment_start;
        let alignment_end = record.alignment_end();
        let alignment_length = alignment_end - alignment_start;
        let acc_index_where_read_starts = match self.accumulator.front() {
            None => 0,
            Some(head) => alignment_start - head.position,
        };
        let new_loci =
            acc_index_where_read_starts + alignment_length - self.accumulator.len() as i32;
        let mut i = 0;
        while i <= new_loci {
            let locus = self.new_locus(sequence, alignment_end - new_loci + i);
            self.accumulator.push_back(locus);
            i += 1;
        }
        let head = self.accumulator[0].position;
        assert!(alignment_start >= head, "records in coordinate order");
        self.sam.window.keep_until(index, (sequence, alignment_end));
        self.depths.extend_to(self.accumulator.len());
        (self.bases).add(&self.sam.window, index, &self.mask, head, &mut self.depths);
    }

    /// What the slow collector counted of the loci it was given: all but those still accumulating.
    fn into_counts(mut self) -> (BaseCounts, Option<Filters>) {
        let counted = std::mem::replace(&mut self.bases.counts, BaseCounts::sized());
        if let Some(head) = self.accumulator.front() {
            let mut depths = Depths::default();
            depths.extend_to(self.accumulator.len());
            let window = &self.sam.window;
            for (at, slot) in window.records.iter().enumerate() {
                if slot.end.is_some() {
                    let index = window.start + at;
                    (self.bases).add(window, index, &self.mask, head.position, &mut depths);
                }
            }
        }
        let ahead = &self.bases.counts;
        let counts = BaseCounts {
            unfiltered_baseq: (0..counted.unfiltered_baseq.len())
                .map(|quality| counted.of_quality(quality) - ahead.of_quality(quality))
                .collect(),
            excluded_by_baseq: counted.excluded_by_baseq - ahead.excluded_by_baseq,
            excluded_by_overlap: counted.excluded_by_overlap - ahead.excluded_by_overlap,
            ..BaseCounts::sized()
        };
        (counts, self.sam.filters)
    }

    /// `EdgeReadIterator.advanceCurrentIntervalAndCheckIfIntervalContainsRead`.
    fn interval_contains_read(&mut self, read: (i32, i32, i32)) -> bool {
        let Some(edge) = self.edge_intervals.as_mut() else {
            return false;
        };
        let Some(mut current) = edge.current else {
            return false;
        };
        while edge.peek < edge.intervals.len() {
            let peek = edge.intervals[edge.peek];
            let mut order = read.0 - peek.0;
            if order == 0 {
                order = read.1 - peek.1;
            }
            if order == 0 {
                order = read.2 - peek.2;
            }
            if order > 0 {
                current = edge.peek;
                edge.peek += 1;
            } else {
                break;
            }
        }
        edge.current = Some(current);
        let interval = edge.intervals[current];
        interval.0 == read.0 && interval.1 <= read.1 && interval.2 >= read.2
    }

    /// `EdgeReadIterator.accumulateSamRecord`.
    fn accumulate_edges(&mut self, index: usize) -> Result<(), Thrown> {
        let record = &self.sam.window[index];
        let sequence = record.reference_index;
        let alignment_start = record.alignment_start;
        let read = (sequence, alignment_start, record.alignment_end());
        let read_length = record.read_length();
        let blocks = alignment_blocks(&record.cigar, record.alignment_start);
        let need_intervals = self.edge_intervals.is_some() && !self.interval_contains_read(read);
        for block in blocks {
            let offset_in_read = block.read_start - 1;
            let block_ref_start = block.reference_start;
            if self.accumulator.is_empty() {
                let locus = self.new_locus(sequence, alignment_start);
                self.accumulator.push_back(locus);
            }
            let next_position = self.accumulator[0].position + self.accumulator.len() as i32;
            if next_position != self.accumulator.back().expect("non-empty").position + 1 {
                return Err("java.lang.IllegalStateException: The accumulator has gotten into a funk. Cannot continue".to_string());
            }
            let mut locus_position = next_position;
            while locus_position <= block_ref_start + block.length {
                let locus = self.new_locus(sequence, locus_position);
                self.accumulator.push_back(locus);
                locus_position += 1;
            }
            let off_start = block_ref_start - alignment_start;
            let off_end = off_start + block.length;
            let mut pieces: Vec<(i32, i32, i32, i32, i32)> = Vec::new();
            if need_intervals {
                let query_end = block_ref_start + block.length;
                let intervals = self
                    .edge_intervals
                    .as_ref()
                    .expect("need_intervals")
                    .intervals;
                for &(seq, start, end) in intervals {
                    if seq != sequence || end < block_ref_start || start > query_end {
                        continue;
                    }
                    let start_in_block = if block_ref_start < start {
                        start - block_ref_start
                    } else {
                        0
                    };
                    let actual_start = off_start + start_in_block;
                    let ref_end_block = block_ref_start + block.length;
                    let actual_end = off_end
                        - if ref_end_block > end {
                            ref_end_block - end - 1
                        } else {
                            0
                        };
                    pieces.push((
                        actual_start,
                        actual_end,
                        offset_in_read + start_in_block,
                        actual_end - actual_start,
                        block_ref_start + start_in_block,
                    ));
                }
            } else {
                pieces.push((
                    off_start,
                    off_end,
                    offset_in_read,
                    off_end - off_start,
                    block_ref_start,
                ));
            }
            for (at_start, at_end, offset, length, ref_pos) in pieces {
                if length as usize > read_length {
                    return Err("java.lang.IllegalArgumentException: Block length cannot be larger than whole read length".to_string());
                }
                self.next_id += 1;
                let id = self.next_id;
                let begin = Entry {
                    record: index,
                    offset,
                    length,
                    ref_pos,
                    begin: true,
                    id,
                };
                let end = Entry {
                    begin: false,
                    ..begin
                };
                self.accumulator[at_start as usize].entries.push(begin);
                self.accumulator[at_end as usize].entries.push(end);
                self.sam.window.hold(index);
                self.sam.window.hold(index);
            }
        }
        Ok(())
    }
}

// ------------------------------------------------------------------------------------------------
// The collectors.
// ------------------------------------------------------------------------------------------------

/// `CounterManager`, with its two counters.
struct CounterManager {
    array_length: i32,
    read_length: i32,
    offset: i32,
    pileup: Vec<i32>,
    unfiltered: Vec<i32>,
}

const COUNTER_BOUNDS: &str = "is out of counter bounds. Possible cause of exception can be wrong READ_LENGTH parameter (much smaller than actual read length)";

impl CounterManager {
    fn new(array_length: i32, read_length: i32) -> Self {
        let length = array_length.max(0) as usize;
        CounterManager {
            array_length,
            read_length,
            offset: 0,
            pileup: vec![0; length],
            unfiltered: vec![0; length],
        }
    }

    fn check_out_of_bounds(&mut self, position: i32) -> Result<(), Thrown> {
        if position - self.offset + self.read_length >= self.array_length {
            if position - self.offset < self.array_length {
                if position < self.offset {
                    return Err("java.lang.IllegalArgumentException: Position in the reference sequence is lesser than offset.".to_string());
                }
                let skip = (position - self.offset) as usize;
                let length = self.array_length as usize;
                for array in [&mut self.pileup, &mut self.unfiltered] {
                    array.copy_within(skip..length, 0);
                    for value in &mut array[length - skip..length] {
                        *value = 0;
                    }
                }
                self.offset = position;
            } else {
                self.clear();
                self.offset = position;
            }
        }
        Ok(())
    }

    fn clear(&mut self) {
        self.pileup.iter_mut().for_each(|v| *v = 0);
        self.unfiltered.iter_mut().for_each(|v| *v = 0);
        self.offset = 0;
    }

    fn slot(&self, index: i32) -> Result<usize, Thrown> {
        let at = index - self.offset;
        if at < 0 || at >= self.array_length {
            return Err(format!(
                "java.lang.ArrayIndexOutOfBoundsException: The requested index {index} {COUNTER_BOUNDS}"
            ));
        }
        Ok(at as usize)
    }
}

struct Collector<'a> {
    reference: Spots<'a>,
    options: WalkOptions,
    result: WalkResult,
    counter: i64,
    // fast-only state
    previous_sequence: i32,
    counters: CounterManager,
    read_names: Option<foldhash::HashMap<String, Vec<Entry>>>,
    /// The reference under the block being counted, reused.
    under: Vec<u8>,
}

impl<'a> Collector<'a> {
    fn new(reference: &'a Reference, options: &WalkOptions) -> Collector<'a> {
        Collector {
            reference: reference.spots(),
            options: options.clone(),
            result: WalkResult::sized(options.coverage_cap),
            counter: 0,
            previous_sequence: -1,
            counters: CounterManager::new(
                options.read_length.wrapping_mul(2000),
                options.read_length,
            ),
            read_names: None,
            under: Vec::new(),
        }
    }

    /// `WgsMetricsProcessorImpl.processFile`: counts the loci that `iterator` has.
    fn process(&mut self, iterator: &mut LocusIterator) -> Result<(), Thrown> {
        let mut counter: i64 = 0;
        loop {
            let (loci, counted) = self.add_run(iterator, counter)?;
            if loci > 0 {
                counter += counted;
                self.counter = counter;
                let passed = (iterator.last_sequence, iterator.last_position);
                iterator.sam.trim(passed);
                continue;
            }
            if !iterator.has_next()? {
                return Ok(());
            }
            let locus = iterator.next()?.expect("has_next");
            let reference_n = self.reference_base_n(locus.sequence, locus.position)?;
            if self.options.fast_collector {
                self.add_info_fast(&locus, reference_n, &iterator.sam.window)?;
            } else {
                self.add_info_slow(&locus, reference_n)?;
            }
            iterator.sam.window.release_locus(&locus);
            iterator
                .sam
                .trim((iterator.last_sequence, iterator.last_position));
            if reference_n {
                continue;
            }
            counter += 1;
            if self.is_time_to_stop(counter) {
                return Ok(());
            }
            self.counter = counter;
        }
    }

    /// Counts what `iterator` did of the bases and records behind the loci it handed over.
    fn count(&mut self, iterator: LocusIterator) {
        let (bases, filters) = iterator.into_counts();
        self.result.add(&WalkResult {
            unfiltered_baseq: bases.unfiltered_baseq,
            excluded_by_baseq: bases.excluded_by_baseq,
            excluded_by_overlap: bases.excluded_by_overlap,
            ..WalkResult::default()
        });
        if let Some(filters) = filters {
            self.result.add_filtered(&filters);
        }
    }

    fn is_time_to_stop(&self, processed: i64) -> bool {
        self.options.stop_after > 0 && processed > self.options.stop_after - 1
    }

    fn reference_base_n(&mut self, sequence: i32, position: i32) -> Result<bool, Thrown> {
        let (sequence, index) = (sequence as usize, (position - 1) as usize);
        let base = self.reference.get(sequence, index..index.wrapping_add(1));
        base.map(|base| is_no_call(base[0])).ok_or_else(|| {
            format!(
                "java.lang.ArrayIndexOutOfBoundsException: Index {} out of bounds for length {}",
                position - 1,
                self.reference.length(sequence)
            )
        })
    }

    /// `CollectWgsMetrics.WgsMetricsCollector.addInfo`, its bases already counted.
    fn add_info_slow(&mut self, locus: &Locus, reference_n: bool) -> Result<(), Thrown> {
        if reference_n {
            return Ok(());
        }
        // The slow collector handed the fast iterator's edges: the enhanced `for` casts each
        // element to `SamLocusIterator.RecordAndOffset`, and the first one fails.
        if self.options.use_fast_algorithm {
            if let Some(first) = locus.entries.first() {
                let class = if first.begin {
                    "htsjdk.samtools.util.EdgingRecordAndOffset$StartEdgingRecordAndOffset"
                } else {
                    "htsjdk.samtools.util.EdgingRecordAndOffset$EndEdgingRecordAndOffset"
                };
                return Err(format!(
                    "java.lang.ClassCastException: class {class} cannot be cast to class htsjdk.samtools.util.SamLocusIterator$RecordAndOffset ({class} and htsjdk.samtools.util.SamLocusIterator$RecordAndOffset are in unnamed module of loader 'app')"
                ));
            }
        }
        let cap = self.options.coverage_cap;
        (self.result).add_depth(locus.depth.pileup, locus.depth.unfiltered, cap);
        Ok(())
    }

    /// Takes as many loci as follow one another alike from the iterator, and counts them as
    /// [`Self::add_info_slow`] or [`Self::add_info_fast`] does. How many there were, and how many
    /// of them count towards `STOP_AFTER`, which they do not reach.
    fn add_run(&mut self, loci: &mut LocusIterator, counted: i64) -> Result<(usize, i64), Thrown> {
        let mut most = 1 << 12;
        if self.options.stop_after > 0 {
            most = most.min(self.options.stop_after - 1 - counted);
        }
        if most <= 0 {
            return Ok((0, 0));
        }
        let (length, covered) = loci.run(most as i32)?;
        if length == 0 {
            return Ok((0, 0));
        }
        // A place the reference does not have is the locus's own to refuse.
        let from = loci.last_position as usize;
        let bases = (self.reference).get(loci.last_sequence as usize, from..from + length);
        let Some(bases) = bases else {
            return Ok((0, 0));
        };
        let mut no_calls = 0;
        if self.options.fast_collector {
            // The first locus of a contig has more to it.
            if self.previous_sequence != loci.last_sequence {
                return Ok((0, 0));
            }
            for (position, &base) in (loci.last_position + 1..).zip(bases) {
                self.counters.check_out_of_bounds(position)?;
                if is_no_call(base) {
                    no_calls += 1;
                } else {
                    let slot = self.counters.slot(position)?;
                    let (pileup, unfiltered) =
                        (self.counters.pileup[slot], self.counters.unfiltered[slot]);
                    let cap = self.options.coverage_cap;
                    self.result.add_depth(pileup, unfiltered, cap);
                }
            }
        } else if covered {
            let at = loci.depths.head;
            let depths = (loci.depths.pileup[at..].iter()).zip(&loci.depths.unfiltered[at..]);
            for (&base, (&pileup, &unfiltered)) in bases.iter().zip(depths) {
                if is_no_call(base) {
                    no_calls += 1;
                } else {
                    let cap = self.options.coverage_cap;
                    self.result.add_depth(pileup, unfiltered, cap);
                }
            }
        } else {
            no_calls = crate::base_class::count(bases, is_no_call) as usize;
            let depth_0 = (length - no_calls) as i64;
            self.result.high_quality_depth[0] += depth_0;
            self.result.unfiltered_depth[0] += depth_0;
        }
        loci.pass_run(length, covered);
        Ok((length, (length - no_calls) as i64))
    }

    /// `FastWgsMetricsCollector.addInfo`.
    fn add_info_fast(
        &mut self,
        locus: &Locus,
        reference_n: bool,
        records: &Window,
    ) -> Result<(), Thrown> {
        if self.read_names.is_none() {
            self.read_names = Some(foldhash::HashMap::default());
        }
        if self.previous_sequence != locus.sequence {
            let names = self.read_names.as_mut().expect("set");
            for entry in names.values().flatten() {
                records.release(entry.record);
            }
            names.clear();
            self.counters.clear();
            self.previous_sequence = locus.sequence;
        }
        self.counters.check_out_of_bounds(locus.position)?;
        for entry in &locus.entries {
            let name = records[entry.record].read_name.as_str();
            if entry.begin {
                self.process_record(locus.sequence, entry, name, records)?;
            } else {
                let names = self.read_names.as_mut().expect("set");
                if let Some(set) = names.get_mut(name) {
                    if set.len() == 1 {
                        records.release(set[0].record);
                        names.remove(name);
                    } else {
                        set.retain(|e| {
                            let keep = e.id != entry.id;
                            if !keep {
                                records.release(e.record);
                            }
                            keep
                        });
                    }
                }
            }
        }
        if !reference_n {
            let cap = self.options.coverage_cap;
            let slot = self.counters.slot(locus.position)?;
            let (pileup, unfiltered) = (self.counters.pileup[slot], self.counters.unfiltered[slot]);
            self.result.add_depth(pileup, unfiltered, cap);
        }
        Ok(())
    }

    fn process_record(
        &mut self,
        sequence: i32,
        entry: &Entry,
        name: &str,
        records: &Window,
    ) -> Result<(), Thrown> {
        let mut processed = self.counter;
        let set = self
            .read_names
            .as_mut()
            .expect("set")
            .remove(name)
            .unwrap_or_default();
        // The set is in the map while the record is processed; it is held here and put back.
        let record = &records[entry.record];
        let cap = self.options.coverage_cap;
        let mut outcome = Ok(());
        // All of the block at once, or a base at a time up to the one the reference does not have.
        let (from, length) = ((entry.ref_pos - 1) as usize, entry.length as usize);
        let under = (self.reference).get(sequence as usize, from..from.wrapping_add(length));
        self.under.clear();
        self.under.extend_from_slice(under.unwrap_or_default());
        for i in 0..entry.length {
            let index = i + entry.ref_pos;
            let reference_n = match self.under.get(i as usize) {
                Some(&base) => is_no_call(base),
                None => self.reference_base_n(sequence, index)?,
            };
            if reference_n {
                continue;
            }
            let quality = record.base_qualities[(i + entry.offset) as usize] as i8 as i32;
            if quality <= 2 {
                self.result.excluded_by_baseq += 1;
            } else {
                let slot = match self.counters.slot(index) {
                    Ok(slot) => slot,
                    Err(e) => {
                        outcome = Err(e);
                        break;
                    }
                };
                if self.counters.unfiltered[slot] < cap {
                    self.result.unfiltered_baseq[quality as usize] += 1;
                    self.counters.unfiltered[slot] += 1;
                }
                if quality < self.options.minimum_base_quality
                    || is_no_call(record.read_bases[(i + entry.offset) as usize])
                {
                    self.result.excluded_by_baseq += 1;
                } else {
                    let mut low = 0usize;
                    for other in &set {
                        if index - other.ref_pos >= other.length {
                            low += 1;
                            continue;
                        }
                        let quals = &records[other.record].base_qualities;
                        let relative = index - other.ref_pos + other.offset;
                        if relative < 0 || relative as usize >= quals.len() {
                            outcome = Err("java.lang.IllegalArgumentException: The requested position is not covered by this StartEdgingRecordAndOffset object. ".to_string());
                            break;
                        }
                        if (quals[relative as usize] as i8 as i32)
                            < self.options.minimum_base_quality
                        {
                            low += 1;
                        }
                    }
                    if outcome.is_err() {
                        break;
                    }
                    if set.len() - low > 0 {
                        self.result.excluded_by_overlap += 1;
                    } else {
                        self.counters.pileup[slot] += 1;
                    }
                }
            }
            processed += 1;
            if self.is_time_to_stop(processed) {
                break;
            }
        }
        outcome?;
        let mut set = set;
        set.push(*entry);
        records.hold(entry.record);
        self.read_names
            .as_mut()
            .expect("set")
            .insert(name.to_string(), set);
        Ok(())
    }
}

/// The loci of a fresh locus iterator, counted by a fresh collector.
///
/// `reference` has the dictionary's sequences, in its order; `lengths` is the dictionary's lengths,
/// which the whole-genome mask reads. `spares` gets the records once they are done with.
pub fn walk(
    records: impl Iterator<Item = BamRecord>,
    spares: Spares,
    reference: &Reference,
    lengths: &[i32],
    source: Source<'_>,
    options: &WalkOptions,
) -> Result<WalkResult, Thrown> {
    let base = interval_base(records, source);
    let sam = SamStream::new(base, Some(Filters::new(options)), spares);
    let mut iterator = LocusIterator::new(sam, mask(lengths, source), reference, options);
    if let (true, Source::Intervals { intervals, .. }) = (options.use_fast_algorithm, source) {
        iterator.edge_intervals = Some(EdgeIntervals {
            intervals,
            current: if intervals.is_empty() { None } else { Some(0) },
            peek: 1,
        });
    }
    let mut collector = Collector::new(reference, options);
    collector.process(&mut iterator)?;
    collector.count(iterator);
    Ok(collector.result)
}

fn mask(lengths: &[i32], source: Source) -> Mask {
    match source {
        Source::WholeFile => Mask::whole(lengths.to_vec()),
        Source::Intervals { intervals, .. } => Mask::intervals(lengths.len(), intervals),
    }
}

/// The longest stretch of a reference that a read may be over where the loci are shared out: it is
/// gone along once more for each of the pieces it reaches.
const LONGEST: i32 = 1 << 14;

/// [`walk`], the records of the file shared out among threads. Each has the loci from the last
/// record of the piece before its own up to the last one of its own, which no later record is over:
/// the records before its own that are over them come from the pieces before.
///
/// `Err` has the records back where only a walk from first to last can answer: that of the fast
/// iterator, one that stops, or one whose records are not in order, or are too many at a locus.
pub fn walk_shared(
    records: Records,
    reference: &Reference,
    lengths: &[i32],
    source: Source<'_>,
    options: &WalkOptions,
) -> Result<Result<WalkResult, Thrown>, Records> {
    if options.use_fast_algorithm || options.stop_after > 0 {
        return Err(records);
    }
    let mut regions = Regions {
        reference,
        source,
        options,
        mask: mask(lengths, source),
        joint: Relay::new(
            cores(),
            Joint {
                at: (0, 1),
                open: Vec::new(),
            },
        ),
    };
    let parts = records.share(false, true, &regions)?;
    let last = regions.joint.last().expect("no thread stopped");
    let mut rest = regions.begin();
    let walked = regions.walk(&mut rest, &last, (lengths.len() as i32, 1));
    // Where there are too many records at the last one's start, those passed over are the ones that
    // are in turn: all that are there are at hand, in their order.
    Ok(walked.map(|_| {
        let mut result = rest.collector.result;
        for part in &parts {
            result.add(&part.collector.result);
            result.add_filtered(&part.filters);
        }
        result
    }))
}

struct Regions<'a> {
    reference: &'a Reference,
    source: Source<'a>,
    options: &'a WalkOptions,
    mask: Mask,
    joint: Relay<Joint>,
}

/// Between the loci of one piece and those of the next.
#[derive(Clone)]
struct Joint {
    /// The first locus of the next: where the last record so far starts.
    at: (i32, i32),
    /// The records so far that the next may have to do with.
    open: Vec<Arc<BamRecord>>,
}

/// A thread's share.
struct Region<'a> {
    collector: Collector<'a>,
    filters: Filters,
    /// Those of the piece that pass the filters.
    records: Vec<BamRecord>,
    spares: Vec<BamRecord>,
}

fn place(record: &BamRecord) -> (i32, i32) {
    (record.reference_index, record.alignment_start)
}

/// Whether `record` is over the locus `at`, or the one before it, from which on
/// [`LocusIterator::surpassed_accumulation_threshold`] may count the records.
fn reaches(record: &BamRecord, at: (i32, i32)) -> bool {
    record.reference_index == at.0 && record.alignment_end() >= at.1 - 1
}

impl<'a> Regions<'a> {
    /// Walks the loci from `before` up to before `to`, with the part's records. Whether there were
    /// never too many of them at a locus.
    fn walk(&self, part: &mut Region<'a>, before: &Joint, to: (i32, i32)) -> Result<bool, Thrown> {
        let mask = self.mask.between(before.at, to);
        if mask.max_sequence() < 0 {
            part.spares.append(&mut part.records);
            return Ok(true);
        }
        let spares = Spares::from(std::mem::take(&mut part.spares));
        let open = before.open.clone().into_iter();
        let open = open.map(|record| BamRecord::clone(&record));
        let records = open.chain(std::mem::take(&mut part.records));
        let sam = SamStream::new(Box::new(records), None, spares.clone());
        let mut iterator = LocusIterator::new(sam, mask, self.reference, self.options);
        iterator.last_sequence = before.at.0;
        part.collector.process(&mut iterator)?;
        let all = !iterator.enforced_limit;
        part.collector.count(iterator);
        part.spares = spares.take_all();
        Ok(all)
    }
}

impl<'a> Work for Regions<'a> {
    type Part = Region<'a>;

    fn begin(&self) -> Region<'a> {
        Region {
            collector: Collector::new(self.reference, self.options),
            filters: Filters::new(self.options),
            records: Vec::new(),
            spares: Vec::new(),
        }
    }

    fn accept(&self, part: &mut Region<'a>, read: &mut AsRead) -> bool {
        let record = &mut *read.record;
        if record.reference_index < 0 {
            // The iterator stops among these, the filters having looked at some.
            return aligned_bases(record) == 0;
        }
        if !self.source.gives(record)
            || part.filters.filter_out(record)
            || record.flags & (UNMAPPED | VENDOR_FAILED) != 0
        {
            return true;
        }
        let (start, end) = (record.alignment_start, record.alignment_end());
        let in_order = (part.records.last()).is_none_or(|last| place(last) <= place(record));
        if !in_order || start < 1 || end < start || end - start >= LONGEST {
            return false;
        }
        let mut kept = part.spares.pop().unwrap_or_default();
        std::mem::swap(&mut kept, record);
        part.records.push(kept);
        true
    }

    fn end(&self, part: &mut Region<'a>, number: u64) -> bool {
        let ends = part.records.first().zip(part.records.last());
        let Some((first, last)) = ends.map(|(first, last)| (place(first), place(last))) else {
            return self.joint.pass(number, |_| ()).is_some();
        };
        let open = part.records.iter().filter(|record| reaches(record, last));
        let open: Vec<_> = open.map(|record| Arc::new(record.clone())).collect();
        let before = self.joint.pass(number, |joint| {
            let before = joint.clone();
            joint.at = last;
            joint.open.retain(|record| reaches(record, last));
            joint.open.extend(open);
            before
        });
        let most = self.options.locus_accumulation_cap;
        before.is_some_and(|before| {
            before.at <= first
                && (before.open.len() as i64) < i64::from(most)
                && self.walk(part, &before, last).unwrap_or(false)
        })
    }

    fn stop(&self) {
        self.joint.stop();
    }
}

/// `IntervalList.uniqued()` over `(sequence, start, end)`: sorted, then overlapping AND abutting
/// intervals merged.
pub fn uniqued(mut intervals: Vec<(i32, i32, i32)>) -> Vec<(i32, i32, i32)> {
    intervals.sort();
    let mut out: Vec<(i32, i32, i32)> = Vec::new();
    for interval in intervals {
        if let Some(last) = out.last_mut() {
            if last.0 == interval.0 && interval.1 <= last.2 + 1 {
                last.2 = last.2.max(interval.2);
                continue;
            }
        }
        out.push(interval);
    }
    out
}

// ------------------------------------------------------------------------------------------------
// WgsMetrics.
// ------------------------------------------------------------------------------------------------

/// The `WgsMetrics` columns, in declaration order.
pub const WGS_COLUMNS: [&str; 32] = [
    "GENOME_TERRITORY",
    "MEAN_COVERAGE",
    "SD_COVERAGE",
    "MEDIAN_COVERAGE",
    "MAD_COVERAGE",
    "PCT_EXC_ADAPTER",
    "PCT_EXC_MAPQ",
    "PCT_EXC_DUPE",
    "PCT_EXC_UNPAIRED",
    "PCT_EXC_BASEQ",
    "PCT_EXC_OVERLAP",
    "PCT_EXC_CAPPED",
    "PCT_EXC_TOTAL",
    "PCT_1X",
    "PCT_5X",
    "PCT_10X",
    "PCT_15X",
    "PCT_20X",
    "PCT_25X",
    "PCT_30X",
    "PCT_40X",
    "PCT_50X",
    "PCT_60X",
    "PCT_70X",
    "PCT_80X",
    "PCT_90X",
    "PCT_100X",
    "FOLD_80_BASE_PENALTY",
    "FOLD_90_BASE_PENALTY",
    "FOLD_95_BASE_PENALTY",
    "HET_SNP_SENSITIVITY",
    "HET_SNP_Q",
];

/// One `WgsMetrics` row: `GENOME_TERRITORY` and then every double, in column order.
#[derive(Debug, Clone)]
pub struct WgsMetricsRow {
    pub genome_territory: i64,
    /// The 31 double columns from `MEAN_COVERAGE` to `HET_SNP_Q`.
    pub doubles: Vec<f64>,
}

fn histogram_of(array: &[i64]) -> htsjdk_metrics::histogram::Histogram {
    let mut histogram = htsjdk_metrics::histogram::Histogram::new("coverage", "count");
    for (i, &value) in array.iter().enumerate() {
        histogram.increment_by(i as f64, value as f64);
    }
    histogram
}

const LOG_ODDS_THRESHOLD: f64 = 3.0;

/// `CollectWgsMetrics.generateWgsMetrics` (the counting overload) and the `WgsMetrics`
/// constructor's `calculateDerivedFields`.
pub fn wgs_metrics(
    high_quality_depth: &[i64],
    unfiltered_depth: &[i64],
    unfiltered_baseq: &[i64],
    walk: &WalkResult,
    coverage_cap: i32,
    sample_size: i32,
) -> Result<WgsMetricsRow, Thrown> {
    let high_quality = histogram_of(high_quality_depth);
    let total = high_quality.sum();
    let total_with_excludes = total
        + walk.excluded_by_dupe as f64
        + walk.excluded_by_adapter as f64
        + walk.excluded_by_mapq as f64
        + walk.excluded_by_pairing as f64
        + walk.excluded_by_baseq as f64
        + walk.excluded_by_overlap as f64
        + walk.excluded_by_capping as f64;
    let pct = |count: i64| {
        if total_with_excludes == 0.0 {
            0.0
        } else {
            count as f64 / total_with_excludes
        }
    };
    let pct_total = if total_with_excludes == 0.0 {
        0.0
    } else {
        (total_with_excludes - total) / total_with_excludes
    };

    if sample_size <= 0 {
        return Err("picard.PicardException: Sample size is required when a baseQ histogram is given when deriving metrics.".to_string());
    }
    let mut depth_array = vec![0i64; coverage_cap as usize + 1];
    for (id, value) in high_quality.bins() {
        let depth = (id as i32).min(coverage_cap);
        depth_array[depth as usize] += value as i64;
    }
    let territory = high_quality.sum_of_values() as i64;
    let mean = high_quality.mean();
    let sd = high_quality.standard_deviation();
    let median = high_quality.median();
    let mad = high_quality.median_absolute_deviation();
    let at_least = |depth: usize| {
        let sum: i64 = depth_array.iter().skip(depth).sum();
        sum as f64 / territory as f64
    };
    let (fold80, fold90, fold95) = if high_quality.count() > 0.0 {
        let p = |q: f64| high_quality.percentile(q).unwrap_or(f64::NAN);
        (mean / p(0.2), mean / p(0.1), mean / p(0.05))
    } else {
        (0.0, 0.0, 0.0)
    };
    let depth_distribution = crate::theoretical_sensitivity::normalize(
        &unfiltered_depth
            .iter()
            .map(|&v| v as f64)
            .collect::<Vec<_>>(),
    );
    let baseq_distribution = crate::theoretical_sensitivity::normalize(
        &unfiltered_baseq
            .iter()
            .map(|&v| v as f64)
            .collect::<Vec<_>>(),
    );
    let sensitivity = crate::theoretical_sensitivity::het_snp_sensitivity(
        &depth_distribution,
        &baseq_distribution,
        sample_size,
        LOG_ODDS_THRESHOLD,
    )?;
    let q = crate::theoretical_sensitivity::phred_from_error_probability(1.0 - sensitivity);

    let mut doubles = vec![
        mean,
        sd,
        median,
        mad,
        pct(walk.excluded_by_adapter),
        pct(walk.excluded_by_mapq),
        pct(walk.excluded_by_dupe),
        pct(walk.excluded_by_pairing),
        pct(walk.excluded_by_baseq),
        pct(walk.excluded_by_overlap),
        pct(walk.excluded_by_capping),
        pct_total,
    ];
    for depth in [1, 5, 10, 15, 20, 25, 30, 40, 50, 60, 70, 80, 90, 100] {
        doubles.push(at_least(depth));
    }
    doubles.extend([fold80, fold90, fold95, sensitivity, q as f64]);
    Ok(WgsMetricsRow {
        genome_territory: territory,
        doubles,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use htsjdk_bam::cigar::Cigar;

    #[test]
    fn shared_out_the_loci_count_the_same() {
        let dir = std::env::temp_dir().join(format!("wgs_shared.{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let at = |name: &str| dir.join(name).display().to_string();
        let lengths = [170_000, 40_000, 9000];
        let mut fasta = String::new();
        for (name, length) in ["a", "b", "c"].iter().zip(lengths) {
            let base = |i: i32| char::from(b"ACGTGCANAC"[((i / 7 * 3 + i) % 10) as usize]);
            fasta += &format!(">{name}\n{}\n", (0..length).map(base).collect::<String>());
        }
        std::fs::write(at("r.fasta"), fasta).unwrap();
        let reference = Reference::open(&at("r.fasta")).unwrap();
        let head = "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:a\tLN:170000\n@SQ\tSN:b\tLN:40000\n\
                    @SQ\tSN:c\tLN:9000\n";
        // The last read placed is at `last`, or where it is less than none a hundred are at one start.
        let write = |name: &str, last: i32| {
            crate::bam_pieces::tests::write_bam(&at(name), head, |i, bases, qualities| {
                // Mates that are over one another, reads left out, and two gaps in the coverage.
                let name = if i / 3 % 2 == 0 { i } else { i - 3 };
                let flags = 0x1 + 0x400 * i32::from(i % 13 == 0) + 0x200 * i32::from(i % 17 == 0);
                let flags = flags + (0x40 << (i / 3 % 2));
                let quality = if i % 11 == 0 { 3 } else { 60 };
                let (contig, start) = match i as i32 {
                    ..20_000 => ("a", 1 + i as i32 * 6 + 40_000 * i32::from(i > 9000)),
                    29_999 if last > 0 => ("b", last),
                    29_000.. => ("*", 0),
                    28_900.. if last < 0 => ("b", 36_100),
                    i => ("b", 500 + (i - 20_000) * 4),
                };
                let cigar = match i % 5 {
                    _ if contig == "*" => "*".to_string(),
                    0 => format!("5S{}M", bases.len() - 5),
                    1 => format!("30M90D{}M", bases.len() - 30),
                    2 => format!("30M2I{}M", bases.len() - 32),
                    _ => format!("{}M", bases.len()),
                };
                let (flags, quality, mate) = match contig {
                    "*" => (0x4, 0, "*"),
                    _ => (flags, quality, "="),
                };
                format!(
                    "r{name}\t{flags}\t{contig}\t{start}\t{quality}\t{cigar}\t{mate}\t{start}\t0\t\
                     {bases}\t{qualities}\n"
                )
            });
        };
        write("in_order.bam", 0);
        write("not.bam", 7);
        write("piled.bam", -1);
        let intervals = [(0, 5, 600), (0, 7000, 70_100), (1, 3000, 3001), (2, 8, 90)];
        let within = |indexed| Source::Intervals {
            intervals: &intervals,
            indexed,
        };
        let read = |name: &str| crate::bam_stream::Input::open(&at(name)).unwrap();
        for (source, coverage_cap, most, stop_after, file) in [
            (Source::WholeFile, 250, 1000, -1, "in_order.bam"),
            (Source::WholeFile, 3, 1000, -1, "in_order.bam"),
            (within(true), 4, 1000, -1, "in_order.bam"),
            (within(false), 250, 1000, -1, "in_order.bam"),
            (Source::WholeFile, 250, 10, -1, "in_order.bam"),
            (Source::WholeFile, 250, 60, -1, "piled.bam"),
            (Source::WholeFile, 250, 1000, 5000, "in_order.bam"),
            (Source::WholeFile, 250, 1000, -1, "not.bam"),
        ] {
            let options = WalkOptions {
                minimum_mapping_quality: 20,
                minimum_base_quality: 20,
                coverage_cap,
                locus_accumulation_cap: most,
                stop_after,
                count_unpaired: true,
                use_fast_algorithm: false,
                fast_collector: false,
                read_length: 100,
            };
            let records = read(file).into_parts().1;
            let shared = walk_shared(records, &reference, &lengths, source, &options);
            let shareable = most > 10 && stop_after < 0 && file != "not.bam";
            assert_eq!(shared.is_ok(), shareable, "{most} {stop_after} {file}");
            let Ok(shared) = shared else { continue };
            let spares = Spares::default();
            let records = read(file).into_parts().1.lend().taken(&spares);
            let in_turn = walk(records, spares, &reference, &lengths, source, &options).unwrap();
            assert_eq!(format!("{:?}", shared.unwrap()), format!("{in_turn:?}"));
            assert!(in_turn.excluded_by_overlap > 1000 && in_turn.excluded_by_dupe > 1000);
            assert_eq!(in_turn.excluded_by_capping > 0, coverage_cap < 20);
            let depths = &in_turn.unfiltered_depth;
            let deepest = depths.iter().rposition(|&loci| loci > 0).unwrap();
            // The cap is on the locus before where they start, which those at one start are not over.
            assert_eq!(deepest > 60, most == 60, "{deepest}");
        }
        std::fs::remove_dir_all(&dir).unwrap();
    }

    /// `CollectWgsMetrics.WgsMetricsCollector.addInfo` over the pileups themselves, for as many
    /// loci as `STOP_AFTER` leaves.
    fn over_pileups(
        records: &[BamRecord],
        bases: &[&[u8]],
        options: &WalkOptions,
        masked: impl Fn(i32, i32) -> bool,
    ) -> WalkResult {
        let cap = options.coverage_cap;
        let mut result = WalkResult {
            high_quality_depth: vec![0; cap as usize + 1],
            unfiltered_depth: vec![0; cap as usize + 1],
            unfiltered_baseq: vec![0; 127],
            ..WalkResult::default()
        };
        let mut counted = 0;
        for (sequence, bases) in bases.iter().enumerate() {
            for (position, base) in (1..).zip(*bases) {
                if is_no_call(*base) || !masked(sequence as i32, position) {
                    continue;
                }
                let mut names = std::collections::HashSet::new();
                let (mut pileup, mut unfiltered) = (0, 0);
                let here = records
                    .iter()
                    .filter(|r| r.reference_index == sequence as i32);
                for record in here {
                    for block in alignment_blocks(&record.cigar, record.alignment_start) {
                        let into = position - block.reference_start;
                        if !(0..block.length).contains(&into) {
                            continue;
                        }
                        let offset = (block.read_start - 1 + into) as usize;
                        let quality = i32::from(record.base_qualities[offset]);
                        if quality > 2 && unfiltered < cap {
                            result.unfiltered_baseq[quality as usize] += 1;
                            unfiltered += 1;
                        }
                        if quality <= 2
                            || quality < options.minimum_base_quality
                            || is_no_call(record.read_bases[offset])
                        {
                            result.excluded_by_baseq += 1;
                        } else if !names.insert(&record.read_name) {
                            result.excluded_by_overlap += 1;
                        } else {
                            pileup += 1;
                        }
                    }
                }
                result.excluded_by_capping += i64::from((pileup - cap).max(0));
                result.high_quality_depth[pileup.min(cap) as usize] += 1;
                result.unfiltered_depth[unfiltered as usize] += 1;
                counted += 1;
                if counted == options.stop_after {
                    return result;
                }
            }
        }
        result
    }

    #[test]
    fn counting_as_reads_come_is_counting_over_pileups() {
        let mut state = 11u32;
        let mut any = |of: u32| {
            state = state.wrapping_mul(1_103_515_245).wrapping_add(12_345);
            (state >> 16) % of
        };
        let mut draw = |length: usize| -> Vec<u8> {
            (0..length)
                .map(|_| b"ACGTACGTACGTN"[any(13) as usize])
                .collect()
        };
        let (first, second) = (draw(300), draw(40));
        let dir = std::env::temp_dir().join(format!("wgs_walk.{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("r.fasta");
        let fasta = [b">a\n", &first[..], b"\n>b\n", &second[..], b"\n"].concat();
        std::fs::write(&path, fasta).unwrap();
        let reference = Reference::open(path.to_str().unwrap()).unwrap();
        std::fs::remove_dir_all(&dir).unwrap();

        let cigars = ["20M", "5S15M", "8M3D12M", "6M2I12M", "10M40N10M"];
        let mut records: Vec<BamRecord> = (0..120)
            .map(|n| BamRecord {
                read_name: format!("read{}", n / 2),
                flags: PAIRED,
                reference_index: i32::from(n >= 110),
                // Pairs that overlap, and a stretch that no read covers.
                alignment_start: if n < 110 {
                    1 + (n / 2 * 2) + any(9) as i32 + if n > 60 { 90 } else { 0 }
                } else {
                    3
                },
                mapping_quality: 60,
                cigar: htsjdk_bam::text_parse::parse_cigar(
                    cigars[any(5) as usize * usize::from(n < 110)],
                )
                .unwrap_or_else(|_| Cigar::default()),
                read_bases: (0..20)
                    .map(|_| b"ACGTACGTACGTN"[any(13) as usize])
                    .collect(),
                base_qualities: (0..20).map(|_| [2, 10, 25, 37][any(4) as usize]).collect(),
                ..BamRecord::default()
            })
            .collect();
        records.sort_by_key(|r| (r.reference_index, r.alignment_start));
        let lengths = [300, 40];
        let intervals = [(0, 5, 60), (0, 70, 71), (0, 130, 260), (1, 10, 12)];
        for stop_after in [-1, 1, 2, 17, 40, 41, 42, 90, 150, 230, 285] {
            let options = WalkOptions {
                minimum_mapping_quality: 0,
                minimum_base_quality: 20,
                coverage_cap: 4,
                locus_accumulation_cap: 1_000,
                stop_after,
                count_unpaired: true,
                use_fast_algorithm: false,
                fast_collector: false,
                read_length: 20,
            };
            let walked = |source| {
                let records = records.iter().cloned();
                walk(
                    records,
                    Spares::default(),
                    &reference,
                    &lengths,
                    source,
                    &options,
                )
                .unwrap()
            };
            let whole = walked(Source::WholeFile);
            let expected = over_pileups(&records, &[&first, &second], &options, |_, _| true);
            assert_eq!(
                format!("{whole:?}"),
                format!("{expected:?}"),
                "{stop_after}"
            );
            let within = walked(Source::Intervals {
                intervals: &intervals,
                indexed: true,
            });
            let expected = over_pileups(&records, &[&first, &second], &options, |seq, at| {
                (intervals.iter()).any(|&(s, start, end)| s == seq && (start..=end).contains(&at))
            });
            assert_eq!(
                format!("{within:?}"),
                format!("{expected:?}"),
                "{stop_after}"
            );
            assert!(
                stop_after > 0 || whole.excluded_by_overlap > 50 && whole.excluded_by_capping > 0
            );
        }
    }

    #[test]
    fn the_window_drops_only_unheld_records_before_the_limit() {
        let mut window = Window::default();
        for _ in 0..4 {
            window.push(BamRecord::default());
        }
        window.hold(1);
        window.trim(3, (0, 0));
        // Record 0 goes; record 1 is held, so it and everything after it stay.
        assert_eq!((window.start, window.records.len()), (1, 3));
        window.release(1);
        window.trim(3, (0, 0));
        // Records 1 and 2 go; record 3 is the one the iterator has yet to accumulate.
        assert_eq!((window.start, window.records.len()), (3, 1));
        assert_eq!(window.push(BamRecord::default()), 4);
        let _ = &window[4];
    }
}
