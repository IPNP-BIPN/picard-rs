//! htsjdk's `DuplicateSetIterator`: the third way this repository marks duplicates.
//!
//! `MarkDuplicates` sorts every read end and cuts sets on equal keys.
//! [`crate::mate_cigar_iterator`] keeps a window and decides as ends arrive. This one walks the
//! coordinate-sorted file once and cuts a new set wherever the record it is looking at is no
//! longer comparable to the set's REPRESENTATIVE, then marks inside the set by read name.
//!
//! `SimpleMarkDuplicatesWithMateCigar` is `MarkDuplicates`'s subclass driving this, which is why
//! it can differ from both of the others on the same file.
//!
//! Two comparators do the work, and the difference between them is one boolean each:
//!
//!   * `duplicateSetCompare` collapses the orientation, so a fragment on the forward strand is
//!     comparable to a pair whose first end is forward, and it does not look at how many ends are
//!     mapped. That is set MEMBERSHIP;
//!   * `compare` keeps the orientations apart, does look at the ends, and then continues into the
//!     duplicate score (with the mate cigar), the read name and which end of the pair it is. That
//!     is ORDER, and its first record is the representative.
//!
//! Ported from `htsjdk.samtools.DuplicateSetIterator`, `htsjdk.samtools.DuplicateSet` and
//! `htsjdk.samtools.SAMRecordDuplicateComparator` at tag 4.2.0.

use std::cmp::Ordering;
use std::io;
use std::sync::Arc;

use crate::liftover_vcf::LineSpool;
use crate::mark_duplicates::{duplicate_score_compare, Options, Record, ScoringStrategy, Span};

/// `SAMRecordDuplicateComparator`'s own orientation constants, which are NOT `ReadEnds`': here a
/// fragment sits BETWEEN the paired orientations rather than before them.
const FF: u8 = 0;
const FR: u8 = 1;
const F: u8 = 2;
const RF: u8 = 3;
const RR: u8 = 4;
const R: u8 = 5;

fn paired_and_both_mapped(record: &Record) -> bool {
    record.paired() && !record.unmapped() && !record.mate_unmapped()
}

fn has_unmapped_end(record: &Record) -> bool {
    record.unmapped() || (record.paired() && record.mate_unmapped())
}

fn has_mapped_end(record: &Record) -> bool {
    !record.unmapped() || (record.paired() && !record.mate_unmapped())
}

/// `Attr.ReadCoordinate`: the unclipped end the strand points away from.
pub fn read_coordinate(record: &Record) -> i32 {
    if record.reverse_strand() {
        record.unclipped_end()
    } else {
        record.unclipped_start()
    }
}

/// `Attr.MateCoordinate`, off the `MC` tag, and `-1` where there is no mapped mate.
fn mate_coordinate(record: &Record) -> i32 {
    if !paired_and_both_mapped(record) {
        return -1;
    }
    let coordinate = if record.mate_reverse_strand() {
        record.mate_unclipped_end()
    } else {
        record.mate_unclipped_start()
    };
    coordinate.unwrap_or(-1)
}

fn mate_reference_index(record: &Record) -> i32 {
    if paired_and_both_mapped(record) {
        record.mate_reference_index
    } else {
        -1
    }
}

/// `getPairedOrientation`: the pair's two strands, or the fragment's one.
fn paired_orientation(record: &Record) -> u8 {
    if paired_and_both_mapped(record) {
        match (record.reverse_strand(), record.mate_reverse_strand()) {
            (true, true) => RR,
            (true, false) => RF,
            (false, true) => FR,
            (false, false) => FF,
        }
    } else if record.reverse_strand() {
        R
    } else {
        F
    }
}

/// `compareOrientationByteCollapseOrientation`: a FRAGMENT is comparable to any pair whose own
/// first end points the same way, which is how a fragment joins a pair's set.
fn compare_orientation_collapsed(left: u8, right: u8) -> Ordering {
    if left == F || left == R {
        if left == F && matches!(right, F | FR | FF) {
            return Ordering::Equal;
        }
        if left == R && matches!(right, R | RF | RR) {
            return Ordering::Equal;
        }
    } else if right == F || right == R {
        return compare_orientation_collapsed(right, left).reverse();
    }
    left.cmp(&right)
}

/// `SAMRecordDuplicateComparator.fileOrderCompare(a, b, collapseOrientation, considerEnds)`.
fn file_order_compare(
    left: &Record,
    right: &Record,
    left_library: i32,
    right_library: i32,
    collapse_orientation: bool,
    consider_ends: bool,
) -> Ordering {
    let mut cmp = left_library.cmp(&right_library);

    if cmp == Ordering::Equal {
        // An unmapped record sorts LAST here, as it does everywhere in htsjdk.
        cmp = match (left.reference_index, right.reference_index) {
            (-1, -1) => Ordering::Equal,
            (-1, _) => Ordering::Greater,
            (_, -1) => Ordering::Less,
            (a, b) => a.cmp(&b),
        };
    }
    if cmp == Ordering::Equal {
        cmp = read_coordinate(left).cmp(&read_coordinate(right));
    }
    if cmp == Ordering::Equal {
        let (a, b) = (paired_orientation(left), paired_orientation(right));
        cmp = if collapse_orientation {
            compare_orientation_collapsed(a, b)
        } else {
            a.cmp(&b)
        };
    }
    if paired_and_both_mapped(left) && paired_and_both_mapped(right) {
        if cmp == Ordering::Equal {
            cmp = mate_reference_index(left).cmp(&mate_reference_index(right));
        }
        if cmp == Ordering::Equal {
            cmp = mate_coordinate(left).cmp(&mate_coordinate(right));
        }
    }
    if cmp == Ordering::Equal {
        cmp = (!has_mapped_end(left)).cmp(&!has_mapped_end(right));
    }
    if cmp == Ordering::Equal && consider_ends {
        cmp = if left.paired() == right.paired() {
            has_unmapped_end(left).cmp(&has_unmapped_end(right))
        } else if left.paired() {
            Ordering::Less
        } else {
            Ordering::Greater
        };
    }
    cmp
}

/// `duplicateSetCompare`: membership, which collapses the orientation and ignores the ends.
fn duplicate_set_compare(
    left: &Record,
    right: &Record,
    left_library: i32,
    right_library: i32,
) -> Ordering {
    file_order_compare(left, right, left_library, right_library, true, false)
}

/// `SAMRecordDuplicateComparator.compare`: order within a set, and so which record represents it.
///
/// It is also the comparator a writer uses for `SO:duplicate`, which is why it is public: a tool
/// that writes a file in that order sorts by exactly this.
pub fn compare(
    left: &Record,
    right: &Record,
    left_library: i32,
    right_library: i32,
    scoring: ScoringStrategy,
) -> Ordering {
    let mut cmp = file_order_compare(left, right, left_library, right_library, false, true);
    if cmp == Ordering::Equal {
        cmp = duplicate_score_compare(left, right, scoring, true);
    }
    if cmp == Ordering::Equal {
        cmp = left.name.cmp(&right.name);
    }
    if cmp == Ordering::Equal && left.paired() && right.paired() {
        cmp = (!left.first_of_pair()).cmp(&!right.first_of_pair());
    }
    cmp
}

/// Which records are duplicates, under htsjdk's duplicate sets.
///
/// A set is closed when the next record is no longer comparable to the representative, or when the
/// representative itself is unmapped or secondary -- such a record is a set of its own. Inside a
/// closed set, every record whose read NAME differs from the representative's is a duplicate, and
/// the first record after sorting never is: the marking is by TEMPLATE, so both ends of the
/// representative's pair survive.
/// One set's records in the order `DuplicateSet.getRecords` returns them, which is the FULL
/// comparator's and not the file's.
fn sorted_set(
    set: &[usize],
    _representative: usize,
    records: &[Record],
    library_of: &[i32],
    options: &Options,
) -> Vec<usize> {
    let mut sorted = set.to_vec();
    sorted.sort_by(|a, b| {
        compare(
            &records[*a],
            &records[*b],
            library_of[*a],
            library_of[*b],
            options.scoring,
        )
    });
    sorted
}

/// `SAMRecordDuplicateComparator`'s library ids: numbered in the SORTED order of the library
/// names (a `TreeSet`, with `Unknown Library` among them), not in the order records name them. A
/// set is a run of equal keys, so the numbering cannot move a record between sets, but it is the
/// major sort key and decides the order the sets come out in, which a tool that walks them
/// (`CollectIndependentReplicateMetrics`) sees.
pub(crate) fn library_ids(records: &[Record]) -> Vec<i32> {
    // The records of one library mostly share its name.
    let first = records.first().map(|r| &r.library);
    if records.iter().all(|r| {
        Some(&r.library)
            .zip(first)
            .is_some_and(|(a, b)| Arc::ptr_eq(a, b))
    }) {
        return vec![0; records.len()];
    }
    let mut names: Vec<&str> = records.iter().map(|r| &*r.library).collect();
    names.sort_unstable();
    names.dedup();
    records
        .iter()
        .map(|r| names.binary_search(&&*r.library).unwrap_or(0) as i32)
        .collect()
}

/// The duplicate sets themselves, as indices into `records`, in the order the iterator yields
/// them and with each set's records in the order it returns them.
///
/// `mark_duplicate_sets` is the same walk with a verdict written at the end of each set; a tool
/// that reads the SETS -- `CollectUmiPrevalenceMetrics` counts the distinct barcodes in one --
/// needs the grouping and not the flags.
pub fn duplicate_sets(records: &[Record], options: &Options) -> Vec<Vec<usize>> {
    let library_of = library_ids(records);
    walk(records, options, &library_of)
        .into_iter()
        .map(|(set, _)| set)
        .collect()
}

/// A mapped primary record reduced to what the sets are cut on. Sorted as bytes, records come in
/// [`compare`]'s order as far as the duplicate score, which moves no record between sets, so a tool
/// that only counts in the sets can sort these outside memory and needs no more of the records.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct SetKey(pub [u8; SetKey::LENGTH]);

impl SetKey {
    pub const LENGTH: usize = PLACE + 11;

    pub fn of(record: &Record, library: u32) -> SetKey {
        // An `i32`'s bytes in its own order.
        let ordered = |value: i32| (value as u32 ^ 1 << 31).to_be_bytes();
        let mut key = [0; SetKey::LENGTH];
        key[..4].copy_from_slice(&library.to_be_bytes());
        key[4..8].copy_from_slice(&ordered(record.reference_index));
        key[8..PLACE].copy_from_slice(&ordered(read_coordinate(record)));
        key[PLACE] = paired_orientation(record);
        key[PLACE + 1..PLACE + 5].copy_from_slice(&ordered(mate_reference_index(record)));
        key[PLACE + 5..PLACE + 9].copy_from_slice(&ordered(mate_coordinate(record)));
        key[PLACE + 9] = u8::from(!record.paired());
        key[PLACE + 10] = u8::from(has_unmapped_end(record));
        SetKey(key)
    }
}

/// How much of a [`SetKey`] is the library and the place, which all of a set share.
pub const PLACE: usize = 12;

/// Cuts sorted [`SetKey`]s, each with whatever follows it, into their sets.
pub fn cut_sets<T: AsRef<[u8]>>(sorted: &[T]) -> impl Iterator<Item = &[T]> {
    let mut rest = sorted;
    std::iter::from_fn(move || {
        let head = rest.first()?.as_ref();
        let fragment = |key: &[u8]| matches!(key[PLACE], F | R);
        let same = |key: &[u8]| {
            key[..PLACE] == head[..PLACE]
                && compare_orientation_collapsed(head[PLACE], key[PLACE]).is_eq()
                && (fragment(head)
                    || fragment(key)
                    || key[PLACE + 1..PLACE + 9] == head[PLACE + 1..PLACE + 9])
        };
        let end = rest.iter().position(|key| !same(key.as_ref()));
        let (set, after) = rest.split_at(end.unwrap_or(rest.len()));
        rest = after;
        Some(set)
    })
}

/// The records of a file with what the caller keeps of each, spilled by the place their duplicate
/// sets are cut at: [`compare`] orders by library, reference and [`read_coordinate`] first and
/// no set spans two of those, so [`duplicate_sets`] of one [`Place`] after another are the file's.
pub struct PlaceSpool {
    spool: LineSpool,
    /// Every library a record may be in, sorted.
    libraries: Vec<Arc<str>>,
    line: Vec<u8>,
}

/// The records at one place, in the file's order.
#[derive(Default)]
pub struct Place {
    /// The records as [`PlaceSpool::add`] was given them but for `read_length` and `existing_dt`,
    /// which no comparison reads.
    pub records: Vec<Record>,
    pub indices: Vec<usize>,
    pub kept: Vec<Box<[u8]>>,
}

/// More records than this in RAM only cost it; the order does not depend on it.
const PLACES_IN_RAM: usize = 1 << 17;

impl PlaceSpool {
    pub fn new(mut libraries: Vec<Arc<str>>, args: &[String]) -> Result<Self, String> {
        libraries.sort();
        libraries.dedup();
        let (max_records_in_ram, tmp_dir) = crate::sort_sam::sorting_args(args)?;
        Ok(PlaceSpool {
            spool: LineSpool::new(true, max_records_in_ram.min(PLACES_IN_RAM), tmp_dir),
            libraries,
            line: Vec::new(),
        })
    }

    /// The `index`th record of the file, and what to keep with it.
    pub fn add(&mut self, index: usize, record: &Record, keep: &[u8]) -> io::Result<()> {
        let library = (self.libraries.binary_search(&record.library))
            .map_err(|_| io::Error::other("a library that was not announced"))?;
        let mate = record.mate_span;
        let line = &mut self.line;
        line.clear();
        line.extend_from_slice(&(index as u64).to_le_bytes());
        for value in [
            library as i32,
            i32::from(record.flags),
            record.reference_index,
            record.alignment_start,
            i32::from(record.base_quality_score),
            record.mate_reference_index,
            record.read_group,
            record.mate_alignment_start,
            i32::from(mate.is_some()),
        ]
        .into_iter()
        .chain(span_values(record.span))
        .chain(span_values(mate.unwrap_or_default()))
        {
            line.extend_from_slice(&value.to_le_bytes());
        }
        let strings = [
            Some(record.name.as_str()),
            record.read_group_id.as_deref(),
            record.barcode.as_deref(),
        ];
        for string in strings {
            let length = string.map_or(0, |s| s.len() as u32 + 1);
            line.extend_from_slice(&length.to_le_bytes());
            line.extend_from_slice(string.unwrap_or_default().as_bytes());
        }
        line.extend_from_slice(keep);
        // An unmapped record's reference sorts last.
        let reference = match record.reference_index {
            -1 => i32::MAX,
            reference => reference,
        };
        let place = (i64::from(reference) << 32) + i64::from(read_coordinate(record));
        self.spool.add(library as u32, place, &[line])
    }

    /// The places in the order the iterator's sort has them.
    pub fn places(self) -> io::Result<impl Iterator<Item = io::Result<Place>>> {
        let mut lines = self.spool.into_lines()?;
        let libraries = self.libraries;
        let mut next: Option<(usize, Record, Box<[u8]>)> = None;
        let mut last_group: Option<Arc<str>> = None;
        Ok(std::iter::from_fn(move || {
            let mut place = Place::default();
            loop {
                if let Some((index, record, kept)) = next.take() {
                    place.records.push(record);
                    place.indices.push(index);
                    place.kept.push(kept);
                }
                let line = match lines.next_line() {
                    Ok(Some(line)) => line,
                    Ok(None) => return (!place.records.is_empty()).then_some(Ok(place)),
                    Err(e) => return Some(Err(e)),
                };
                let (index, record, kept) = read_back(line, &libraries, &mut last_group);
                let same = place.records.last().is_none_or(|last| {
                    *last.library == *record.library
                        && last.reference_index == record.reference_index
                        && read_coordinate(last) == read_coordinate(&record)
                });
                next = Some((index, record, kept));
                if !same {
                    return Some(Ok(place));
                }
            }
        }))
    }
}

fn span_values(span: Span) -> [i32; 3] {
    [
        span.reference_length as i32,
        span.leading_clip,
        span.trailing_clip,
    ]
}

/// What [`PlaceSpool::add`] wrote.
fn read_back(
    line: &[u8],
    libraries: &[Arc<str>],
    last_group: &mut Option<Arc<str>>,
) -> (usize, Record, Box<[u8]>) {
    let (index, line) = line.split_at(8);
    let (values, mut rest) = line.split_at(4 * 15);
    let value = |at: usize| i32::from_le_bytes(values[4 * at..4 * at + 4].try_into().unwrap());
    let span = |at: usize| Span {
        reference_length: value(at) as u32,
        leading_clip: value(at + 1),
        trailing_clip: value(at + 2),
    };
    let mut string = || {
        let (length, after) = rest.split_at(4);
        let length = u32::from_le_bytes(length.try_into().unwrap()).checked_sub(1);
        let (string, after) = after.split_at(length.unwrap_or(0) as usize);
        rest = after;
        length.map(|_| std::str::from_utf8(string).expect("written from a string"))
    };
    let name = string().unwrap_or_default().to_string();
    let read_group_id = string().map(|id| match last_group {
        Some(last) if **last == *id => last.clone(),
        _ => last_group.insert(id.into()).clone(),
    });
    let barcode = string().map(str::to_string);
    let record = Record {
        name,
        flags: value(1) as u16,
        reference_index: value(2),
        alignment_start: value(3),
        span: span(9),
        read_length: 0,
        base_quality_score: value(4) as i16,
        mate_reference_index: value(5),
        library: libraries[value(0) as usize].clone(),
        read_group: value(6),
        read_group_id,
        barcode,
        existing_dt: None,
        mate_span: (value(8) != 0).then(|| span(12)),
        mate_alignment_start: value(7),
    };
    let index = u64::from_le_bytes(index.try_into().unwrap());
    (index as usize, record, rest.into())
}

/// The walk both readers of the sets share, `DuplicateSetIterator` with `preSorted = false`: the
/// WHOLE file re-sorted by the full comparator before a single set is cut (that is not the file's
/// own order -- the comparator keys on the UNCLIPPED coordinate, so a soft-clipped read moves --
/// and cutting sets in file order marks a different file), then cut into runs of equal
/// duplicate-set keys behind a mapped primary head. Each set comes back sorted, with its
/// representative.
fn walk(records: &[Record], options: &Options, library_of: &[i32]) -> Vec<(Vec<usize>, usize)> {
    let mut order: Vec<usize> = (0..records.len()).collect();
    order.sort_by(|a, b| {
        compare(
            &records[*a],
            &records[*b],
            library_of[*a],
            library_of[*b],
            options.scoring,
        )
    });

    let mut out = Vec::new();
    let mut set: Vec<usize> = Vec::new();
    let mut representative: usize = 0;
    for index in order {
        let record = &records[index];
        if set.is_empty() {
            set.push(index);
            representative = index;
            continue;
        }
        let head = &records[representative];
        let same = !head.unmapped()
            && !head.secondary_or_supplementary()
            && duplicate_set_compare(head, record, library_of[representative], library_of[index])
                == Ordering::Equal;
        if same {
            if compare(
                head,
                record,
                library_of[representative],
                library_of[index],
                options.scoring,
            ) == Ordering::Greater
            {
                representative = index;
            }
            set.push(index);
        } else {
            let sorted = sorted_set(&set, representative, records, library_of, options);
            out.push((sorted, representative));
            set.clear();
            set.push(index);
            representative = index;
        }
    }
    if !set.is_empty() {
        let sorted = sorted_set(&set, representative, records, library_of, options);
        out.push((sorted, representative));
    }
    out
}

/// What `SimpleMarkDuplicatesWithMateCigar` decided: the duplicate flags, the records counted as
/// optical duplicates (both ends of the pair, as the metrics halve them), and the set-size
/// histograms `trackDuplicateCounts` filled.
#[derive(Default)]
pub struct SetMarking {
    pub duplicate: Vec<bool>,
    pub optical: Vec<bool>,
    pub all_sets: Vec<(f64, f64)>,
    pub optical_sets: Vec<(f64, f64)>,
    pub non_optical_sets: Vec<(f64, f64)>,
    /// `opticalDuplicatesByLibraryId`: each set's optical count, credited to its first end's
    /// library, which is what the metrics report rather than the flagged records.
    pub optical_pairs: Vec<(String, i64)>,
}

pub fn mark_duplicate_sets(records: &[Record], options: &Options) -> Vec<bool> {
    mark_duplicate_sets_tracked(records, options).duplicate
}

/// The optical tracking of one closed set, as `doWork` runs it: only when the read name regex is
/// on and the representative is the first end of a mapped pair, over the first record seen of
/// each mapped pair, the keeper being the first of them, and only for a set of more than one.
pub(crate) fn track_set(
    sorted: &[usize],
    representative: usize,
    records: &[Record],
    options: &Options,
    mates: &std::collections::HashMap<&str, Vec<usize>>,
    marking: &mut SetMarking,
) {
    use crate::mark_duplicates::{build_read_ends, increment, optical_flags, orientation_byte};
    let head = &records[representative];
    if !options.parse_read_names || !paired_and_both_mapped(head) || !head.first_of_pair() {
        return;
    }
    let mut seen: std::collections::HashSet<&str> = std::collections::HashSet::new();
    let mut ends = Vec::new();
    let mut indices = Vec::new();
    for &index in sorted {
        let record = &records[index];
        if record.secondary_or_supplementary()
            || !paired_and_both_mapped(record)
            || seen.contains(&record.name.as_str())
        {
            continue;
        }
        let mut end = build_read_ends(record, index, options);
        end.orientation_for_optical_duplicates = if record.first_of_pair() {
            orientation_byte(record.reverse_strand(), record.mate_reverse_strand())
        } else {
            orientation_byte(record.mate_reverse_strand(), record.reverse_strand())
        };
        // This end's read group is never set, so every end shares the default one.
        end.read_group = -1;
        ends.push(end);
        indices.push(index);
        seen.insert(record.name.as_str());
    }
    if ends.len() < 2 {
        return;
    }
    let flags = optical_flags(&ends, Some(0), options);
    let optical_count = flags.iter().filter(|flag| **flag).count();
    for (position, flag) in flags.iter().enumerate() {
        if !flag {
            continue;
        }
        let index = indices[position];
        marking.optical[index] = true;
        // The pair's other record, so that the halving in the metrics leaves one per pair.
        if let Some(mate) = mates.get(records[index].name.as_str()).and_then(|all| {
            all.iter()
                .copied()
                .find(|other| *other != index && !records[*other].secondary_or_supplementary())
        }) {
            marking.optical[mate] = true;
        }
    }
    // The first end's library id is set only when its name parsed and its read group is in the
    // header; otherwise it is 0, which names no library, and the count is lost.
    if optical_count > 0 && ends[0].location.known && records[indices[0]].read_group >= 0 {
        let library = &*records[indices[0]].library;
        match marking.optical_pairs.iter_mut().find(|(l, _)| l == library) {
            Some((_, count)) => *count += optical_count as i64,
            None => marking
                .optical_pairs
                .push((library.to_string(), optical_count as i64)),
        }
    }
    increment(&mut marking.all_sets, ends.len() as f64, 1.0);
    if ends.len() > optical_count {
        increment(
            &mut marking.non_optical_sets,
            (ends.len() - optical_count) as f64,
            1.0,
        );
    }
    if optical_count > 0 {
        increment(&mut marking.optical_sets, optical_count as f64 + 1.0, 1.0);
    }
}

/// The same tracking over sets another iterator has already cut, such as the UMI-aware one: each
/// set's records in the order it returns them, its representative first.
pub fn track_sets(sets: &[Vec<usize>], records: &[Record], options: &Options) -> SetMarking {
    let mut marking = SetMarking {
        duplicate: vec![false; records.len()],
        optical: vec![false; records.len()],
        ..SetMarking::default()
    };
    let mut mates: std::collections::HashMap<&str, Vec<usize>> = std::collections::HashMap::new();
    for (index, record) in records.iter().enumerate() {
        mates.entry(record.name.as_str()).or_default().push(index);
    }
    for set in sets.iter().filter(|set| !set.is_empty()) {
        track_set(set, set[0], records, options, &mates, &mut marking);
    }
    marking
}

pub fn mark_duplicate_sets_tracked(records: &[Record], options: &Options) -> SetMarking {
    let mut mates: std::collections::HashMap<&str, Vec<usize>> = std::collections::HashMap::new();
    for (index, record) in records.iter().enumerate() {
        mates.entry(record.name.as_str()).or_default().push(index);
    }
    let mut marking = SetMarking::default();
    mark_place(records, options, &mates, &mut marking);
    marking
}

/// [`mark_duplicate_sets_tracked`] with the records' places one after another. `marked` is told of
/// each duplicate; the records flagged optical are not kept, as `mates` would need the whole file.
pub fn mark_places(
    spool: PlaceSpool,
    options: &Options,
    mut marked: impl FnMut(usize),
) -> io::Result<SetMarking> {
    let mut marking = SetMarking::default();
    for place in spool.places()? {
        let place = place?;
        // The first record of a set is never marked, and a set of one is not tracked.
        if place.records.len() == 1 {
            continue;
        }
        mark_place(
            &place.records,
            options,
            &std::collections::HashMap::new(),
            &mut marking,
        );
        for (index, duplicate) in place.indices.iter().zip(&marking.duplicate) {
            if *duplicate {
                marked(*index);
            }
        }
    }
    Ok(marking)
}

/// Marks the sets of `records`, whose flags replace those `marking` held, and adds their tracking
/// to the rest of it.
fn mark_place(
    records: &[Record],
    options: &Options,
    mates: &std::collections::HashMap<&str, Vec<usize>>,
    marking: &mut SetMarking,
) {
    // `DuplicateSet.sort` only ever SETS the flag, and clears it on the set's first record, so
    // every other record keeps the flag it was read with: a read named as the representative
    // is not marked, and not unmarked either.
    marking.duplicate = records.iter().map(|r| r.flags & 0x400 != 0).collect();
    marking.optical = vec![false; records.len()];
    let library_of = library_ids(records);
    for (sorted, representative) in walk(records, options, &library_of) {
        let name = &records[representative].name;
        for index in &sorted {
            let record = &records[*index];
            if !record.unmapped() && !record.secondary_or_supplementary() && record.name != *name {
                marking.duplicate[*index] = true;
            }
        }
        // `records.get(0).setDuplicateReadFlag(false)`, after the sort.
        marking.duplicate[sorted[0]] = false;
        track_set(&sorted, representative, records, options, mates, marking);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn some_records() -> Vec<Record> {
        let mut state = 7u32;
        let mut any = |of: u32| {
            state = state.wrapping_mul(1_103_515_245).wrapping_add(12_345);
            (state >> 16) % of
        };
        (0..4_000)
            .map(|n| Record {
                name: format!("read{n}"),
                flags: [0, 1, 1, 1, 9][any(5) as usize]
                    | [0, 0x10][any(2) as usize]
                    | [0, 0x20][any(2) as usize]
                    | [0x40, 0x80][any(2) as usize],
                reference_index: any(2) as i32,
                alignment_start: 10 + any(12) as i32,
                span: Span {
                    reference_length: 5,
                    leading_clip: any(3) as i32,
                    trailing_clip: any(3) as i32,
                },
                mate_reference_index: any(2) as i32,
                mate_alignment_start: 10 + any(3) as i32,
                mate_span: (any(4) != 0).then(|| Span {
                    reference_length: 5 + any(2),
                    ..Span::default()
                }),
                library: ["a", "b"][any(2) as usize].into(),
                base_quality_score: any(50) as i16,
                ..Record::default()
            })
            .collect()
    }

    /// The records place by place, spilled, are marked and counted as the file is.
    #[test]
    fn places_are_marked_as_the_file_is() {
        let mut records = some_records();
        for (n, record) in records.iter_mut().enumerate() {
            // Mates share a name, and some records are not mapped or came in marked.
            record.name = format!("x:1:{}:{}:{}", n % 2, n / 2 % 90, n / 4 % 50);
            record.flags |= [0, 0, 0, 4, 0x100, 0x400][n % 6];
            record.read_group = (n % 3) as i32 - 1;
            record.read_group_id = (n % 3 != 0).then(|| format!("g{}", n % 3).into());
            if n % 60 == 3 {
                record.reference_index = -1;
            }
        }
        let options = Options {
            assume_mate_cigar: true,
            ..Options::default()
        };
        let whole = mark_duplicate_sets_tracked(&records, &options);
        let args = ["MAX_RECORDS_IN_RAM=700".to_string()];
        let libraries = ["b", "a", "c"].map(Arc::from).to_vec();
        let mut spool = PlaceSpool::new(libraries, &args).unwrap();
        for (index, record) in records.iter().enumerate() {
            spool.add(index, record, b"").unwrap();
        }
        let mut duplicate = vec![false; records.len()];
        let marking = mark_places(spool, &options, |index| duplicate[index] = true).unwrap();
        assert_eq!(duplicate, whole.duplicate);
        assert!(duplicate.contains(&true));
        assert_eq!(marking.optical_pairs, whole.optical_pairs);
        assert!(!marking.optical_pairs.is_empty());
        assert_eq!(marking.all_sets, whole.all_sets);
        assert_eq!(marking.optical_sets, whole.optical_sets);
        assert_eq!(marking.non_optical_sets, whole.non_optical_sets);
    }

    /// The keys alone cut the sets the records do.
    #[test]
    fn sorted_keys_cut_the_same_sets() {
        let records = some_records();

        let library = |record: &Record| u32::from(&*record.library == "b");
        let mut keys: Vec<Vec<u8>> = (0u32..)
            .zip(&records)
            .map(|(n, record)| {
                let key = SetKey::of(record, library(record)).0;
                [&key[..], &n.to_be_bytes()].concat()
            })
            .collect();
        keys.sort_unstable();
        let index =
            |key: &Vec<u8>| u32::from_be_bytes(key[SetKey::LENGTH..].try_into().unwrap()) as usize;
        let cut: Vec<Vec<usize>> = cut_sets(&keys)
            .map(|set| set.iter().map(index).collect())
            .collect();
        let mut sets = duplicate_sets(&records, &Options::default());
        sets.iter_mut().for_each(|set| set.sort_unstable());
        let cut: Vec<Vec<usize>> = cut
            .into_iter()
            .map(|mut set| {
                set.sort_unstable();
                set
            })
            .collect();
        assert_eq!(cut, sets);
        assert!(cut.len() < 3_000, "sets of more than one: {}", cut.len());
    }
}
