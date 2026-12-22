//! `EstimateLibraryComplexity`: which pairs a group calls duplicates, and what the histogram gives.
//!
//! Reading the file and sorting the pairs are not ported. What is ported is the quality check that
//! admits a pair, the rule that calls two pairs duplicates, the floor that keeps a bin out of the
//! metrics, and the way the estimate is asked for.
//!
//! Ported from `picard.sam.markduplicates.EstimateLibraryComplexity`,
//! `picard.sam.markduplicates.ElcIdenticalBasesDuplicatesFinder` and
//! `picard.sam.DuplicationMetrics` in Picard 3.4.0.

use std::collections::BTreeMap;
use std::io;
use std::path::PathBuf;
use std::sync::{Mutex, MutexGuard, PoisonError};

use htsjdk_bam::tag::Tag;

use crate::bam_stream::{AsRead, Records};
use crate::java_hash_map::{string_hash_code, JavaHashMap};
use crate::jumping_library::estimate_library_size;
use crate::mark_duplicates::{
    location_with, optical_duplicates, Location, ReadEnds, ReadNameRegex,
};
use crate::mates::Mates;
use crate::sort_sam::runs::{Part, Sorted, SortingCollection};
use crate::sort_sam::SortOrder;

/// `MIN_IDENTICAL_BASES`: the prefix of BOTH ends that a group agrees on.
pub const DEFAULT_MIN_IDENTICAL_BASES: usize = 5;
/// `MAX_DIFF_RATE`: how far the rest may differ.
pub const DEFAULT_MAX_DIFF_RATE: f64 = 0.03;
/// `MIN_MEAN_QUALITY`: the floor a pair'send must clear.
pub const DEFAULT_MIN_MEAN_QUALITY: i32 = 20;
/// `MIN_GROUP_COUNT`: how many groups a bin needs before the METRICS count it.
pub const DEFAULT_MIN_GROUP_COUNT: i64 = 2;

/// `passesQualityCheck`.
///
/// The mean is an INTEGER division over the read's length, so qualities averaging nineteen and a
/// half are dropped at twenty. A read shorter than the seed fails outright, and an `N` anywhere in
/// the seed fails whatever the qualities say.
pub fn passes_quality_check(
    bases: &[u8],
    qualities: &[u8],
    seed_length: usize,
    minimum_quality: i32,
    max_read_length: usize,
) -> bool {
    if bases.len() < seed_length {
        return false;
    }
    if bases[..seed_length]
        .iter()
        .any(|base| base.eq_ignore_ascii_case(&b'N'))
    {
        return false;
    }
    let read_length = if max_read_length == 0 {
        bases.len()
    } else {
        bases.len().min(max_read_length)
    };
    let total: i32 = qualities[..read_length].iter().map(|q| i32::from(*q)).sum();
    total / read_length as i32 >= minimum_quality
}

/// Whether two pairs land in the same group: the first `seed_length` bases of BOTH ends agree.
pub fn same_group(left: (&[u8], &[u8]), right: (&[u8], &[u8]), seed_length: usize) -> bool {
    left.0.len() >= seed_length
        && right.0.len() >= seed_length
        && left.1.len() >= seed_length
        && right.1.len() >= seed_length
        && left.0[..seed_length] == right.0[..seed_length]
        && left.1[..seed_length] == right.1[..seed_length]
}

/// `ElcIdenticalBasesDuplicatesFinder.matches`.
///
/// The comparison starts AT the seed, because the grouping has already settled it, so a difference
/// inside the prefix is not an error: it is what put the two pairs in different groups. The
/// allowance is a rate over the two ends' compared lengths together, floored, and the ends are
/// compared over the SHORTER of the two.
pub fn matches(
    left: (&[u8], &[u8]),
    right: (&[u8], &[u8]),
    seed_length: usize,
    max_diff_rate: f64,
    max_read_length: usize,
) -> bool {
    let truncate = |length: usize| {
        if max_read_length == 0 {
            length
        } else {
            length.min(max_read_length)
        }
    };
    let read_one = truncate(left.0.len().min(right.0.len()));
    let read_two = truncate(left.1.len().min(right.1.len()));
    let max_errors = ((read_one + read_two) as f64 * max_diff_rate).floor() as i64;
    let mut errors = 0;
    for (a, b) in [
        (&left.0[..read_one], &right.0[..read_one]),
        (&left.1[..read_two], &right.1[..read_two]),
    ] {
        for index in seed_length..a.len() {
            if a[index] != b[index] {
                errors += 1;
                if errors > max_errors {
                    return false;
                }
            }
        }
    }
    true
}

/// The metrics one library's histogram gives.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct Metrics {
    pub read_pairs_examined: i64,
    pub read_pair_duplicates: i64,
    pub read_pair_optical_duplicates: i64,
    pub percent_duplication: f64,
    pub estimated_library_size: Option<i64>,
}

/// The metrics a library's duplicate-set histogram produces.
///
/// A bin holding fewer than `min_group_count` groups is dropped HERE and nowhere else: the
/// histogram file still carries it, which is why a single duplicate pair reports nothing examined
/// beside a histogram that says there were two.
///
/// `bins` maps a duplicate-set size to how many sets of that size a library has, and `optical` to
/// how many of those were optical duplicates.
pub fn metrics(bins: &[(i64, i64, i64)], min_group_count: i64) -> Metrics {
    let mut out = Metrics::default();
    for (size, groups, optical) in bins {
        if *groups >= min_group_count {
            out.read_pairs_examined += size * groups;
            out.read_pair_duplicates += (size - 1) * groups;
            out.read_pair_optical_duplicates += optical;
        }
    }
    out.percent_duplication = if out.read_pairs_examined == 0 {
        0.0
    } else {
        (out.read_pair_duplicates * 2) as f64 / (out.read_pairs_examined * 2) as f64
    };
    // `calculateDerivedFields` takes the OPTICAL duplicates off the pair count before it estimates,
    // so a library whose every duplicate is optical has nothing left to estimate from.
    out.estimated_library_size = estimate_library_size(
        out.read_pairs_examined - out.read_pair_optical_duplicates,
        out.read_pairs_examined - out.read_pair_duplicates,
    );
    out
}

/// `MAX_GROUP_RATIO`'s default, the multiple of the expected group size past which a group is
/// dropped with a warning rather than searched.
pub const DEFAULT_MAX_GROUP_RATIO: i64 = 500;

/// How many pairs there are in RAM, all threads' together, before they are spilled, when
/// `MAX_RECORDS_IN_RAM` is not given: Picard sizes it from the heap, and the order does not depend
/// on it. Two reads of 150 bases make this about 80 MB.
pub const DEFAULT_MAX_PAIRS_IN_RAM: usize = 200_000;

const READ_PAIRED: u16 = 0x1;
const READ_REVERSE: u16 = 0x10;
const FIRST_OF_PAIR: u16 = 0x40;
const SECOND_OF_PAIR: u16 = 0x80;
const SECONDARY: u16 = 0x100;
const SUPPLEMENTARY: u16 = 0x800;

/// The arguments that say which templates are compared, and how.
pub struct Options {
    /// `MIN_IDENTICAL_BASES`.
    pub seed: usize,
    pub min_mean_quality: i32,
    pub max_diff_rate: f64,
    /// 0 for no limit.
    pub max_read_length: usize,
    pub max_group_ratio: i64,
    pub optical: OpticalLimits,
    pub read_name_regex: ReadNameRegex,
    /// `BARCODE_TAG`, `READ_ONE_BARCODE_TAG` and `READ_TWO_BARCODE_TAG`.
    pub barcode_tags: [Option<String>; 3],
}

impl Options {
    pub fn use_barcodes(&self) -> bool {
        self.barcode_tags.iter().any(Option::is_some)
    }
}

/// One template as the tool holds it, a `PairedReadSequence`: both ends in READ order, and where the
/// cluster was.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct PairedRead<'a>(&'a [u8]);

impl<'a> PairedRead<'a> {
    /// What comes before the bases: which reading of an input the template is from, the length of
    /// read one, then the numbers.
    const HEAD: usize = 33;

    /// Appends the template of two ends, of which `template` is the first in the file.
    fn put(reading: u16, [read1, read2]: [&End; 2], template: &End, out: &mut Vec<u8>) {
        out.extend_from_slice(&reading.to_le_bytes());
        out.push(u8::from(template.location.known));
        out.extend_from_slice(&template.location.tile.to_le_bytes());
        let [barcode, read_one, _] = read1.barcodes;
        for number in [
            read1.bases.len() as i32,
            template.read_group,
            template.location.x,
            template.location.y,
            barcode,
            read_one,
            read2.barcodes[2],
        ] {
            out.extend_from_slice(&number.to_le_bytes());
        }
        out.extend_from_slice(&read1.bases);
        out.extend_from_slice(&read2.bases);
    }

    fn reading(&self) -> usize {
        usize::from(u16::from_le_bytes([self.0[0], self.0[1]]))
    }

    fn number(&self, at: usize) -> i32 {
        let at = 5 + 4 * at;
        i32::from_le_bytes(self.0[at..at + 4].try_into().expect("four bytes"))
    }

    /// The two ends' bases.
    pub fn reads(&self) -> (&'a [u8], &'a [u8]) {
        self.0[Self::HEAD..].split_at(self.number(0) as usize)
    }

    pub fn read_group(&self) -> i32 {
        self.number(1)
    }

    fn location(&self) -> Location {
        Location {
            tile: i16::from_le_bytes([self.0[3], self.0[4]]),
            x: self.number(2),
            y: self.number(3),
            known: self.0[2] != 0,
        }
    }

    /// `PairedReadSequenceWithBarcodes`: the three tags' `String.hashCode()`, or zero for a tag that
    /// was not asked for or not present. They are compared for equality and nothing else.
    fn barcodes(&self) -> &[u8] {
        &self.0[21..Self::HEAD]
    }
}

/// `PairedReadComparator`: the first `seed` bases of read one, then of read two.
///
/// The comparison is a BYTE SUBTRACTION in the reference, over `byte`, which is signed there. Every
/// base is ASCII, so the sign never shows; the ordering is the unsigned one either way.
fn seed_order(left: &PairedRead, right: &PairedRead, seed: usize) -> std::cmp::Ordering {
    let ((left1, left2), (right1, right2)) = (left.reads(), right.reads());
    let first = left1[..seed].cmp(&right1[..seed]);
    first.then_with(|| left2[..seed].cmp(&right2[..seed]))
}

/// How many of the bases [`seed_order`] compares go into each number of a [`place`].
const PLACED: usize = 7;

/// Where [`seed_order`] has a template by the first bases that it compares, in four bits each: the
/// letters a BAM holds are told apart, and any other goes with the one before it.
fn place([read1, read2]: [&[u8]; 2]) -> (i32, i32) {
    const CODES: [u8; 256] = {
        let mut codes = [0; 256];
        let (mut byte, mut code) = (0, 0);
        while byte < 256 {
            let letters = b"=ABCDGHKMNRSTVWY";
            if code < 15 && letters[code + 1] as usize == byte {
                code += 1;
            }
            codes[byte] = code as u8;
            byte += 1;
        }
        codes
    };
    let mut codes = read1
        .iter()
        .chain(read2)
        .map(|&base| CODES[usize::from(base)]);
    let mut number = || {
        (0..PLACED).fold(0, |number, _| {
            number << 4 | i32::from(codes.next().unwrap_or(0))
        })
    };
    (number(), number())
}

/// What is kept of an end of a template until the other one is met.
#[derive(Default)]
struct End {
    /// Which record of the input it is.
    number: u64,
    first_of_pair: bool,
    /// `passesQualityCheck`.
    passes: bool,
    /// As sequenced.
    bases: Vec<u8>,
    barcodes: [i32; 3],
    /// Of the first end in the file, whose the template's are.
    read_group: i32,
    location: Location,
}

impl End {
    /// Makes this the end that `read` is, in the space the last one took.
    fn set(&mut self, read: &AsRead, options: &Options) {
        let record = &*read.record;
        self.number = read.number;
        self.first_of_pair = record.flags & FIRST_OF_PAIR != 0;
        self.passes = passes_quality_check(
            &record.read_bases,
            &record.base_qualities,
            options.seed,
            options.min_mean_quality,
            options.max_read_length,
        );
        self.bases.clone_from(&record.read_bases);
        if record.flags & READ_REVERSE != 0 {
            crate::base_class::reverse_complement(&mut self.bases);
        }
        self.barcodes = options.barcode_tags.each_ref().map(|tag| {
            let tag = tag.as_ref().and_then(|tag| tag.as_bytes().try_into().ok());
            let Some(tag) = tag else {
                return 0;
            };
            let hash = |value: Option<&str>| value.map_or(0, string_hash_code);
            record.tags.with_str(Tag::new(tag), hash)
        });
    }
}

/// The templates of all the inputs, for [`Self::search`] in the order of `PairedReadComparator`,
/// those that are equal in it in the order that their second ends have in the files: a
/// `SortingCollection` of `PairedReadSequence`s is a stable sort.
pub struct Templates<'o> {
    options: &'o Options,
    like: SortingCollection,
    /// What each thread sorts, while none has it.
    sorts: Mutex<Vec<SortingCollection>>,
    /// Whether the templates that a reading of an input gave count. They do not where it turned out
    /// that its records are to be read in turn, which is another reading.
    readings: Vec<bool>,
    records_read: i64,
}

impl<'o> Templates<'o> {
    pub fn new(options: &'o Options, max_in_ram: usize, tmp_dir: PathBuf) -> Self {
        Templates {
            options,
            like: SortingCollection::new(SortOrder::Coordinate, max_in_ram, tmp_dir),
            sorts: Mutex::default(),
            readings: Vec::new(),
            records_read: 0,
        }
    }

    /// Takes the templates of an input. `group_of` is the place of a record's read group among those
    /// of all the inputs, -1 for none.
    pub fn read(
        &mut self,
        records: Records,
        group_of: impl Fn(&AsRead) -> i32 + Sync,
    ) -> io::Result<()> {
        self.readings.push(true);
        let shared = records.fold_in_turn(
            || self.stretch(),
            |own, read| {
                let record = &*read.record;
                // What fails for want of qualities does so in turn.
                record.base_qualities.len() >= record.read_bases.len()
                    && own.look(read, &group_of).is_ok()
            },
            Mates::default(),
            |own, waiting| own.settle(waiting),
            |own| own.put_met().is_ok(),
        );
        let read = shared.map(|(all, _)| all.iter().map(|own| own.records_read).sum::<i64>());
        let read = match read {
            Ok(read) => read,
            Err(records) => {
                *self.readings.last_mut().expect("this one") = false;
                self.readings.push(true);
                let (mut own, mut waiting) = (self.stretch(), Mates::default());
                let mut records = records.lend();
                while let Some(read) = records.next_encoded() {
                    own.look(&read, &group_of)?;
                    own.settle(&mut waiting);
                    own.put_met()?;
                }
                own.records_read
            }
        };
        self.records_read += read;
        Ok(())
    }

    fn stretch(&self) -> Stretch<'_> {
        let idle = lock(&self.sorts).pop();
        Stretch {
            options: self.options,
            reading: (self.readings.len() - 1) as u16,
            sorting: Some(idle.unwrap_or_else(|| self.like.share())),
            sorts: &self.sorts,
            waiting: Mates::default(),
            met: Vec::new(),
            spare: Vec::new(),
            name: Vec::new(),
            records_read: 0,
        }
    }

    /// `doWork`'s search of every group, a group being the templates with the same seeds. The
    /// libraries are numbered: each has its name in `names`, that of no read group the first, and
    /// `library_of_group` has that of each read group.
    pub fn search(self, names: &[&str], library_of_group: &[usize]) -> io::Result<Found> {
        // `meanGroupSize`, whose divisor is four to the power of twice the seed: a long seed makes
        // the expected group one and every real group suspicious.
        let seeds = 4i64.saturating_pow((self.options.seed as u32).saturating_mul(2));
        let mean_group_size = (self.records_read / 2 / seeds).max(1);
        let sorts = self.sorts.into_inner();
        let sorts = sorts.unwrap_or_else(PoisonError::into_inner);
        let sorted = Sorted::of(SortOrder::Coordinate, sorts)?;
        let search = Search {
            options: self.options,
            readings: self.readings,
            names,
            library_of_group,
            largest: mean_group_size * self.options.max_group_ratio,
        };
        let mut all = Found::new(names.len());
        for found in sorted.map_parts(true, |part| search.part(part))? {
            all.merge(found);
        }
        Ok(all)
    }
}

fn lock<T>(mutex: &Mutex<T>) -> MutexGuard<'_, T> {
    mutex.lock().unwrap_or_else(PoisonError::into_inner)
}

/// What a thread has of an input: the stretches it takes of its records, or all of them.
struct Stretch<'a> {
    options: &'a Options,
    reading: u16,
    /// Goes back to `sorts` in the end.
    sorting: Option<SortingCollection>,
    sorts: &'a Mutex<Vec<SortingCollection>>,
    /// `pendingByName`, which pairs the two ends however far apart they lie.
    waiting: Mates<End>,
    /// The two ends of the templates whose first one was before the stretch.
    met: Vec<(End, End)>,
    /// Done with, for the room of their bases.
    spare: Vec<End>,
    /// Reused.
    name: Vec<u8>,
    records_read: i64,
}

impl Stretch<'_> {
    fn look(&mut self, read: &AsRead, group_of: impl Fn(&AsRead) -> i32) -> io::Result<()> {
        let record = &*read.record;
        if record.flags & READ_PAIRED == 0
            || record.flags & (FIRST_OF_PAIR | SECOND_OF_PAIR) == 0
            || record.flags & (SECONDARY | SUPPLEMENTARY) != 0
        {
            return Ok(());
        }
        self.records_read += 1;
        let mut end = self.spare.pop().unwrap_or_default();
        end.set(read, self.options);
        let mut end = Some(end);
        // `pendingByName.remove`: the second end takes the template out of the table whether or not
        // the pair is kept, so a name met again starts a new one.
        let first = self.waiting.meet(&record.read_name, || {
            let mut first = end.take().expect("made just now");
            first.location = location_with(&record.read_name, &self.options.read_name_regex);
            // `addLocationInformation` returning false leaves the read group at -1, and the library
            // then falls back to "Unknown" however the record was tagged.
            first.read_group = match first.location.known {
                true => group_of(read),
                false => -1,
            };
            first
        });
        if let (Some(first), Some(second)) = (first, end) {
            self.put(first, second)?;
        }
        Ok(())
    }

    fn settle(&mut self, waiting: &mut Mates<End>) -> bool {
        let met = |_: &str, first, second| self.met.push((first, second));
        waiting.take(&mut self.waiting, met)
    }

    fn put_met(&mut self) -> io::Result<()> {
        while let Some((first, second)) = self.met.pop() {
            self.put(first, second)?;
        }
        Ok(())
    }

    /// Adds a template, if it is one to compare.
    fn put(&mut self, first: End, second: End) -> io::Result<()> {
        if first.first_of_pair != second.first_of_pair && first.passes && second.passes {
            let ends = match first.first_of_pair {
                true => [&first, &second],
                false => [&second, &first],
            };
            let seeds = ends.map(|end| &end.bases[..self.options.seed]);
            // What the place has not of the seeds, as far as a name goes.
            self.name.clear();
            if self.options.seed > PLACED {
                let bases = seeds.into_iter().flatten();
                self.name.extend(bases.take(usize::from(u8::MAX) - 1));
            }
            let number = u64::from(self.reading) << 48 | second.number;
            let sorting = self.sorting.as_mut().expect("held to the end");
            sorting.add_placed(place(seeds), &self.name, number, |out| {
                PairedRead::put(self.reading, ends, &first, out)
            })?;
        }
        self.spare.extend([first, second]);
        Ok(())
    }
}

impl Drop for Stretch<'_> {
    fn drop(&mut self) {
        lock(self.sorts).extend(self.sorting.take());
    }
}

/// What the search of the groups finds.
pub struct Found {
    /// The numbers of the libraries, in the order they are met.
    pub met: Vec<usize>,
    /// By number.
    pub libraries: Vec<LibraryHistograms>,
}

impl Found {
    fn new(libraries: usize) -> Found {
        Found {
            met: Vec::new(),
            libraries: vec![LibraryHistograms::default(); libraries],
        }
    }

    fn meet(&mut self, library: usize) -> &mut LibraryHistograms {
        if !self.met.contains(&library) {
            self.met.push(library);
        }
        &mut self.libraries[library]
    }

    /// Adds what was found in the groups that come next.
    fn merge(&mut self, next: Found) {
        for library in next.met {
            let (all, own) = (self.meet(library), &next.libraries[library]);
            let histograms = [
                (&mut all.duplication, &own.duplication),
                (&mut all.optical, &own.optical),
            ];
            for (all, own) in histograms {
                for (&size, &count) in own {
                    *all.entry(size).or_insert(0) += count;
                }
            }
        }
    }
}

struct Search<'a> {
    options: &'a Options,
    readings: Vec<bool>,
    names: &'a [&'a str],
    library_of_group: &'a [usize],
    /// How many templates a group that is searched has at most.
    largest: i64,
}

impl Search<'_> {
    fn part(&self, mut part: Part) -> io::Result<Found> {
        let mut found = Found::new(self.names.len());
        // The templates at one place, one after the other, and where each ends.
        let (mut place, mut name) = ((0, 0), Vec::new());
        let (mut stored, mut ends) = (Vec::new(), Vec::new());
        while let Some(next) = part.next_encoded()? {
            let template = PairedRead(next.after_name());
            if !self.readings[template.reading()] {
                continue;
            }
            let at = (next.reference_index(), next.alignment_start());
            if (at, next.read_name()) != (place, &name[..]) {
                self.place(&stored, &ends, &mut found);
                stored.clear();
                ends.clear();
                name.clear();
                name.extend_from_slice(next.read_name());
                place = at;
            }
            stored.extend_from_slice(template.0);
            ends.push(stored.len());
        }
        self.place(&stored, &ends, &mut found);
        Ok(found)
    }

    /// Searches the groups that are at one place, mostly a single one.
    fn place(&self, stored: &[u8], ends: &[usize], found: &mut Found) {
        let mut from = 0;
        let template = |&end: &usize| PairedRead(&stored[std::mem::replace(&mut from, end)..end]);
        let mut templates: Vec<PairedRead> = ends.iter().map(template).collect();
        let seed = self.options.seed;
        let same = |a: &PairedRead, b: &PairedRead| same_group(a.reads(), b.reads(), seed);
        if !templates.iter().all(|other| same(&templates[0], other)) {
            templates.sort_by(|a, b| seed_order(a, b, seed));
        }
        for group in templates.chunk_by(same) {
            // The reference warns and drops a larger group whole.
            if group.len() as i64 <= self.largest {
                self.group(group, found);
            }
        }
    }

    fn group(&self, group: &[PairedRead], found: &mut Found) {
        // `splitByLibrary`, whose map is a `HashMap`: the libraries of one group are searched in
        // that map's order, which is the order their names hash into.
        let mut by_library: Vec<(usize, Vec<PairedRead>)> = Vec::new();
        for pair in group {
            let library = usize::try_from(pair.read_group());
            let library = library.map_or(0, |group| self.library_of_group[group]);
            match by_library.iter_mut().find(|(number, _)| *number == library) {
                Some((_, members)) => members.push(*pair),
                None => by_library.push((library, vec![*pair])),
            }
        }
        if by_library.len() > 1 {
            let mut order: JavaHashMap<usize> = JavaHashMap::new();
            for (at, (library, _)) in by_library.iter().enumerate() {
                order.put(self.names[*library], at);
            }
            let mut members: Vec<_> = by_library.into_iter().map(Some).collect();
            by_library = order
                .iter()
                .filter_map(|(_, &at)| members[at].take())
                .collect();
        }
        for (library, sequences) in by_library {
            search_duplicates(&sequences, self.options, found.meet(library));
        }
    }
}

/// What one library's search produced: how many groups of each size, and how many of those groups'
/// members were optical duplicates.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct LibraryHistograms {
    pub duplication: BTreeMap<i64, i64>,
    pub optical: BTreeMap<i64, i64>,
}

/// `OPTICAL_DUPLICATE_PIXEL_DISTANCE` and `MAX_OPTICAL_DUPLICATE_SET_SIZE`: how close two reads
/// must be to be one cluster, and how large a set the finder looks at.
#[derive(Debug, Clone, Copy)]
pub struct OpticalLimits {
    pub distance: i32,
    pub max_set_size: i64,
}

/// `ElcIdenticalBasesDuplicatesFinder.searchDuplicates` and `fillHistogram`.
///
/// Each pair not already claimed takes every later pair that matches it, and the SIZE of what it
/// took -- itself included -- is the bin incremented. A pair that took nobody increments bin one,
/// and that bin is what `MIN_GROUP_COUNT` then decides about.
///
/// The optical count is per MEMBER and not per group: the flags come back one per member of the
/// set, and every flag set increments the same bin again. The keeper handed to the finder is the
/// pair that claimed the others, which sits LAST in the list the finder is given.
fn search_duplicates(group: &[PairedRead], options: &Options, histograms: &mut LibraryHistograms) {
    let (use_barcodes, optical) = (options.use_barcodes(), options.optical);
    let mut claimed = vec![false; group.len()];
    for left in 0..group.len() {
        if claimed[left] {
            continue;
        }
        let mut dupes: Vec<usize> = Vec::new();
        for right in (left + 1)..group.len() {
            if claimed[right] {
                continue;
            }
            let same_barcodes = !use_barcodes || group[left].barcodes() == group[right].barcodes();
            if same_barcodes
                && matches(
                    group[left].reads(),
                    group[right].reads(),
                    options.seed,
                    options.max_diff_rate,
                    options.max_read_length,
                )
            {
                dupes.push(right);
                claimed[right] = true;
            }
        }
        if dupes.is_empty() {
            *histograms.duplication.entry(1).or_insert(0) += 1;
            continue;
        }
        // `dupes.add(prs)`: the claiming pair is appended, so it is the LAST element and the
        // keeper at the same time.
        dupes.push(left);
        let size = dupes.len() as i64;
        *histograms.duplication.entry(size).or_insert(0) += 1;
        let ends: Vec<ReadEnds> = dupes
            .iter()
            .map(|index| ReadEnds {
                location: group[*index].location(),
                read_group: group[*index].read_group(),
                ..ReadEnds {
                    library: "".into(),
                    read1_reference_index: -1,
                    read1_coordinate: 0,
                    read2_reference_index: -1,
                    read2_coordinate: 0,
                    orientation: 0,
                    orientation_for_optical_duplicates: 0,
                    read1_index_in_file: 0,
                    read2_index_in_file: 0,
                    score: 0,
                    location: Location::default(),
                    read_group: -1,
                    barcode: None,
                    is_optical_duplicate: false,
                }
            })
            .collect();
        // `findOpticalDuplicates` returns nothing for a set longer than its maximum.
        let flags = if ends.len() as i64 > optical.max_set_size {
            vec![false; ends.len()]
        } else {
            optical_duplicates(&ends, Some(ends.len() - 1), optical.distance)
        };
        for flag in flags {
            if flag {
                *histograms.optical.entry(size).or_insert(0) += 1;
            }
        }
    }
}

#[cfg(test)]
mod sorter_tests {
    use super::*;

    #[test]
    fn spilled_runs_come_back_in_the_in_memory_order() {
        // Few distinct seeds, so most pairs tie and only stability orders them.
        let mut state = 7u64;
        let mut ends = || {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            let base = |s: u64| b"ACGT"[(s % 4) as usize];
            [
                [base(state >> 33), base(state >> 40), b'A', b'C'].repeat(3),
                [base(state >> 50), b'T', b'G', b'G'].repeat(3),
            ]
        };
        let pairs: Vec<[End; 2]> = (0..500)
            .map(|i| {
                let mut first_of_pair = false;
                ends().map(|bases| {
                    first_of_pair = !first_of_pair;
                    End {
                        number: i as u64,
                        first_of_pair,
                        passes: true,
                        bases,
                        barcodes: [i, i + 1, -i],
                        read_group: i % 5,
                        location: Location {
                            tile: (i % 7) as i16,
                            x: i,
                            y: -i,
                            known: i % 2 == 0,
                        },
                    }
                })
            })
            .collect();
        let stored: Vec<Vec<u8>> = (pairs.iter())
            .map(|[one, two]| {
                let mut stored = Vec::new();
                PairedRead::put(3, [one, two], one, &mut stored);
                stored
            })
            .collect();
        let seventh = PairedRead(&stored[7]);
        assert_eq!((seventh.reading(), seventh.reads().1.len()), (3, 12));
        assert_eq!(
            (seventh.read_group(), seventh.location()),
            (2, pairs[7][0].location)
        );
        assert_eq!(seventh.barcodes()[8..], (-7i32).to_le_bytes());
        for seed in [2, 7, 11] {
            let mut expected: Vec<PairedRead> =
                stored.iter().map(|pair| PairedRead(pair)).collect();
            expected.sort_by(|l, r| seed_order(l, r, seed));
            let options = Options {
                seed,
                min_mean_quality: DEFAULT_MIN_MEAN_QUALITY,
                max_diff_rate: DEFAULT_MAX_DIFF_RATE,
                max_read_length: 0,
                max_group_ratio: DEFAULT_MAX_GROUP_RATIO,
                optical: OpticalLimits {
                    distance: 100,
                    max_set_size: 300_000,
                },
                read_name_regex: ReadNameRegex::Default,
                barcode_tags: [None, None, None],
            };
            for max_in_ram in [1, 7, 499, 500, 10_000] {
                let mut templates = Templates::new(&options, max_in_ram, std::env::temp_dir());
                templates.readings = vec![false, false, false, true];
                // On three threads, whichever gets which.
                let mut threads = [(); 3].map(|()| templates.stretch());
                for (i, [one, two]) in pairs.iter().enumerate() {
                    let copy = |end: &End| End {
                        bases: end.bases.clone(),
                        ..*end
                    };
                    threads[i * 7 % 3].put(copy(one), copy(two)).unwrap();
                }
                drop(threads);
                let sorts = templates.sorts.into_inner().unwrap();
                let sorted = Sorted::of(SortOrder::Coordinate, sorts).unwrap();
                let parts = sorted.parts(true).unwrap();
                let mut got: Vec<Vec<u8>> = Vec::new();
                for at in 0..parts.len() {
                    let mut part = parts.part(at).unwrap();
                    while let Some(next) = part.next_encoded().unwrap() {
                        got.push(next.after_name().to_vec());
                    }
                }
                let expected = expected.iter().map(|pair| pair.0);
                assert!(expected.eq(&got), "seed {seed} max_in_ram {max_in_ram}");
            }
        }
    }

    #[test]
    fn a_place_orders_as_the_bases_it_has() {
        let seeds: &[&[u8]; 7] = &[
            b"AC", b"ACGTACG", b"ACGTTCG", b"NNNNNNN", b"T", b"TTTTTTT", b"Y",
        ];
        for (left1, left2, right1, right2) in seeds.iter().flat_map(|a| {
            seeds.iter().flat_map(move |b| {
                (seeds.iter()).flat_map(move |c| seeds.iter().map(move |d| (*a, *b, *c, *d)))
            })
        }) {
            if (left1.len(), left2.len()) == (right1.len(), right2.len()) {
                let places = place([left1, left2]).cmp(&place([right1, right2]));
                assert_eq!(places, (left1, left2).cmp(&(right1, right2)));
            }
        }
    }
}
