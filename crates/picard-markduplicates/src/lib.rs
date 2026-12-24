//! `MarkDuplicates`: which record of a duplicate set keeps `0x400` clear, and what the metrics say.
//!
//! The tool's answer is one bit per record and a metrics table. It reads the file twice: the first
//! pass builds a `ReadEndsForMarkDuplicates` per record and sorts them, the second walks the file
//! again setting the flag on every index the first pass called a duplicate. What is ported here is
//! both passes, over records in memory or one record at a time ([`ReadEndsBuilder`], [`Flags`],
//! [`Tally`]); the sorting collections that spill to disk are not: the first pass keeps its read
//! ends in memory, packed as small as Picard's.
//!
//! # What decides a duplicate
//!
//! Not the bases. A record's position for this purpose is its UNCLIPPED 5' coordinate, which is
//! the unclipped start of a forward read and the unclipped end of a reverse one, so a soft-clipped
//! read and an unclipped one can be duplicates of each other and two reads with different
//! sequences at one position are. A pair is keyed by both ends and its orientation, a fragment by
//! its one end, and the two lists are walked separately: a fragment that shares its key with a
//! PAIR is always marked, whatever it scores.
//!
//! One record of each set keeps the bit clear, and which one is the SCORE's answer. The default
//! sums the mapped reference length over the pair and `SUM_OF_BASE_QUALITIES` sums the qualities
//! at or above 15, and the comparison is `>` rather than `>=`, so the FIRST of an equal-scoring
//! set is the one kept.
//!
//! # What makes a duplicate optical
//!
//! The read NAME, and nothing in the alignment. The default parsing takes the last three
//! colon-separated fields as tile, x and y, and REFUSES a name that has neither five nor seven
//! fields rather than parsing what it can. Two records are optical when they share a read group
//! and a tile and lie within the pixel distance on both axes, which is why the same two pairs are
//! optical or not depending only on what they are called.
//!
//! # What is not ported
//!
//!  * **the graph path of `OpticalDuplicateFinder`**, which runs for a set of three or more without
//!    a keeper and four or more with one, and clusters transitive neighbours with union-find. The
//!    fast path below is what the golden's sets of two exercise, and [`optical_duplicates`] says so
//!    rather than pretending;
//!  * **`RANDOM` scoring**, which hashes the read name with Murmur3 and is in no golden;
//!  * **the barcode HASH**: the reference keys a barcode by `Objects.hash` of the tag's value, and
//!    what the port compares is the value itself. The two agree except on a collision, which no
//!    fixture has;
//!
//! Ported from `picard.sam.markduplicates.MarkDuplicates`,
//! `picard.sam.markduplicates.util.AbstractMarkDuplicatesCommandLineProgram`,
//! `picard.sam.markduplicates.util.OpticalDuplicateFinder`, `picard.sam.util.ReadNameParser`,
//! `picard.sam.DuplicationMetrics` and `htsjdk.samtools.DuplicateScoringStrategy` in Picard 3.4.0.

pub mod flow;
pub mod murmur3;

use foldhash::{HashMap, HashMapExt};
use std::fs::File;
use std::hash::BuildHasher;
use std::io;
use std::os::unix::fs::FileExt;
use std::path::PathBuf;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Mutex, MutexGuard, PoisonError};

use flow::{FlowArguments, FlowCounts, FlowEnds};
use htsjdk_bam::cigar::{Cigar, Op};

/// `DuplicateScoringStrategy.ScoringStrategy`, minus `RANDOM`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ScoringStrategy {
    SumOfBaseQualities,
    TotalMappedReferenceLength,
    /// `RANDOM`, which is not random: the read NAME is hashed with Murmur3 seeded at 1 and the low
    /// fourteen bits become the score, so both ends of a pair score alike and two runs over one
    /// file keep the same reads.
    Random,
}

/// `MarkDuplicates.DuplicateTaggingPolicy`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TaggingPolicy {
    DontTag,
    OpticalOnly,
    All,
}

/// `DuplicateType`, whose codes are what the `DT` tag carries.
pub const SEQUENCING_CODE: &str = "SQ";
pub const LIBRARY_CODE: &str = "LB";

/// The default pixel distance, `OpticalDuplicateFinder.DEFAULT_OPTICAL_DUPLICATE_DISTANCE`.
pub const DEFAULT_OPTICAL_DUPLICATE_DISTANCE: i32 = 100;

/// The arguments this port reads.
#[derive(Debug, Clone)]
pub struct Options {
    pub scoring: ScoringStrategy,
    pub remove_duplicates: bool,
    pub remove_sequencing_duplicates: bool,
    pub tagging_policy: TaggingPolicy,
    pub clear_dt: bool,
    pub optical_duplicate_pixel_distance: i32,
    /// `READ_NAME_REGEX`, of which only "the default" and "none" are ported: a custom regex is a
    /// `java.util.regex` pattern, and the port has no Java regex engine.
    pub parse_read_names: bool,
    /// `READ_NAME_REGEX`, which `parse_read_names` is false for when it is `null`.
    pub read_name_regex: ReadNameRegex,
    /// `MAX_OPTICAL_DUPLICATE_SET_SIZE`: a list handed to the optical finder that is longer than
    /// this gets no optical duplicates at all.
    pub max_optical_duplicate_set_size: i64,
    /// `BARCODE_TAG`, whose value splits one position into one set per barcode.
    pub barcode_tag: Option<String>,
    /// `READ_ONE_BARCODE_TAG` or `READ_TWO_BARCODE_TAG` is set: [`Record::barcode`] is then a
    /// [`barcode_key`], and a pair takes its read-one part from read one and its read-two part
    /// from read two.
    pub read_barcodes: bool,
    /// Not an argument of any tool: the two mate-cigar markers score a pair from ONE end, adding
    /// the mate's reference length off the `MC` tag (`DuplicateScoringStrategy.compare(..., true)`
    /// in `MarkQueue`), and `MarkDuplicates` scores each end alone. It decides which read of a set
    /// is kept, so the same file can come out marked differently under the two tools.
    pub assume_mate_cigar: bool,
}

impl Options {
    /// `useBarcodes`: any of the three barcode tags is set.
    pub fn uses_barcodes(&self) -> bool {
        self.barcode_tag.is_some() || self.read_barcodes
    }
}

/// What `areComparableForDuplicates` compares when a read barcode tag is set: the top-strand
/// normalized UMI, read one's barcode and read two's, as one string. The reference compares their
/// hashes, and `Objects.hash(null)` equals `Objects.hash("")` as `"".hashCode()` is the 0 of a
/// missing tag, so a missing value is the empty one here.
pub fn barcode_key(umi: Option<&str>, read_one: Option<&str>, read_two: Option<&str>) -> String {
    let [umi, read_one, read_two] = [umi, read_one, read_two].map(|part| part.unwrap_or(""));
    format!("{umi}\0{read_one}\0{read_two}")
}

impl Default for Options {
    /// The tool's own defaults: `TOTAL_MAPPED_REFERENCE_LENGTH`, no removal, no tagging, `CLEAR_DT`
    /// on and the default pixel distance.
    fn default() -> Self {
        Self {
            scoring: ScoringStrategy::TotalMappedReferenceLength,
            remove_duplicates: false,
            remove_sequencing_duplicates: false,
            tagging_policy: TaggingPolicy::DontTag,
            clear_dt: true,
            optical_duplicate_pixel_distance: DEFAULT_OPTICAL_DUPLICATE_DISTANCE,
            parse_read_names: true,
            read_name_regex: ReadNameRegex::Default,
            max_optical_duplicate_set_size: 300_000,
            barcode_tag: None,
            read_barcodes: false,
            assume_mate_cigar: false,
        }
    }
}

/// What the marking reads of a cigar: the reference length and the clips at either end, which
/// are all the unclipped coordinates and the reference-length score need. Twelve bytes in place of
/// the elements, because one is held per record of the file.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct Span {
    pub reference_length: u32,
    /// The soft and hard clips before the first element that is neither.
    pub leading_clip: i32,
    /// The soft and hard clips after the last element that is neither.
    pub trailing_clip: i32,
}

impl Span {
    pub fn of(cigar: &Cigar) -> Self {
        let clip = |elements: &mut dyn Iterator<Item = &htsjdk_bam::cigar::CigarElement>| -> i32 {
            let mut clipped = 0i32;
            for element in elements {
                match element.op {
                    Op::S | Op::H => clipped += element.length as i32,
                    _ => break,
                }
            }
            clipped
        };
        Self {
            reference_length: cigar.reference_length(),
            leading_clip: clip(&mut cigar.elements.iter()),
            trailing_clip: clip(&mut cigar.elements.iter().rev()),
        }
    }

    /// `getUnclippedStart`, for a record aligned at `alignment_start` (one-based).
    pub fn unclipped_start(&self, alignment_start: i32) -> i32 {
        alignment_start - self.leading_clip
    }

    /// `getUnclippedEnd`, for a record aligned at `alignment_start` (one-based).
    pub fn unclipped_end(&self, alignment_start: i32) -> i32 {
        alignment_start + self.reference_length as i32 - 1 + self.trailing_clip
    }
}

/// `SUM_OF_BASE_QUALITIES` before the vendor discount: the qualities at or above 15, capped at
/// `Short.MAX_VALUE / 2`. It is the only thing the score reads of the qualities, so a record keeps
/// this and not them.
pub fn base_quality_score(qualities: &[u8]) -> i16 {
    let sum: i64 = qualities
        .iter()
        .filter(|quality| **quality >= 15)
        .map(|quality| i64::from(*quality))
        .sum();
    sum.min(i64::from(i16::MAX / 2)) as i16
}

/// One record, reduced to what the two passes read. The cigar, the qualities and the mate cigar
/// are kept as what is read of them ([`Span`], [`base_quality_score`] and the read length), so a
/// file's worth of these holds no per-record allocation but the name.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Record {
    pub name: String,
    pub flags: u16,
    /// `-1` where the record is unmapped.
    pub reference_index: i32,
    /// One-based, as the SAM field is.
    pub alignment_start: i32,
    /// The record's own cigar, as [`Span::of`] reads it.
    pub span: Span,
    /// The number of BASES, which is `SAMRecord.getReadLength` and what `toString` prints. Not the
    /// number of qualities: a read whose `QUAL` is `*` has none and still has its length.
    pub read_length: u32,
    /// [`base_quality_score`] of the record's qualities.
    pub base_quality_score: i16,
    pub mate_reference_index: i32,
    /// Shared between the records of one library, which is most of them.
    pub library: Arc<str>,
    /// The nth read group of the header, which is what `closeEnough` compares.
    pub read_group: i32,
    /// The record's own `RG` value, which `SAMUtils.getCanonicalRecordName` prefixes the name with
    /// to break a duplicate-score tie.
    pub read_group_id: Option<Arc<str>>,
    /// The value of `BARCODE_TAG`, where the record carries one; with
    /// [`Options::read_barcodes`], a [`barcode_key`].
    pub barcode: Option<String>,
    /// An incoming `DT`, which `CLEAR_DT` decides the fate of.
    pub existing_dt: Option<String>,
    /// The `MC` tag as [`Span::of`] reads it, which is what the mate-cigar markers read instead of
    /// waiting for the mate. `MarkDuplicates` itself does not look at it.
    pub mate_span: Option<Span>,
    /// The mate's alignment start, one-based, which the molecular identifier of a forward read is
    /// built from. `MarkDuplicates` reads the mate's position off the mate's own record instead.
    pub mate_alignment_start: i32,
}

impl Record {
    pub fn unmapped(&self) -> bool {
        self.flags & 0x4 != 0
    }
    pub fn paired(&self) -> bool {
        self.flags & 0x1 != 0
    }
    pub fn mate_unmapped(&self) -> bool {
        self.flags & 0x8 != 0
    }
    pub fn reverse_strand(&self) -> bool {
        self.flags & 0x10 != 0
    }
    /// `SAMRecord.getMateNegativeStrandFlag`, which the mate-cigar path needs to orient a pair
    /// from one end.
    pub fn mate_reverse_strand(&self) -> bool {
        self.flags & 0x20 != 0
    }
    pub fn first_of_pair(&self) -> bool {
        self.flags & 0x40 != 0
    }
    pub fn secondary_or_supplementary(&self) -> bool {
        self.flags & 0x100 != 0 || self.flags & 0x800 != 0
    }
    pub fn fails_vendor_quality(&self) -> bool {
        self.flags & 0x200 != 0
    }

    /// `SAMRecord.getUnclippedStart`: the alignment start walked back over the leading clips.
    pub fn unclipped_start(&self) -> i32 {
        self.span.unclipped_start(self.alignment_start)
    }

    /// `SAMRecord.getUnclippedEnd`: the alignment end walked forward over the trailing clips.
    /// An unmapped read's alignment end is `NO_ALIGNMENT_START` (0), whatever its position.
    pub fn unclipped_end(&self) -> i32 {
        if self.unmapped() {
            return self.span.trailing_clip;
        }
        self.span.unclipped_end(self.alignment_start)
    }

    /// `SAMUtils.getMateUnclippedStart`, off the `MC` tag, where the record carries one.
    pub fn mate_unclipped_start(&self) -> Option<i32> {
        Some(self.mate_span?.unclipped_start(self.mate_alignment_start))
    }

    /// `SAMUtils.getMateUnclippedEnd`, off the `MC` tag, where the record carries one.
    pub fn mate_unclipped_end(&self) -> Option<i32> {
        Some(self.mate_span?.unclipped_end(self.mate_alignment_start))
    }

    /// `buildReadEnds`: the 5' coordinate, which is the end the strand points away from.
    pub fn five_prime_coordinate(&self) -> i32 {
        if self.reverse_strand() {
            self.unclipped_end()
        } else {
            self.unclipped_start()
        }
    }
}

/// `DuplicateScoringStrategy.computeDuplicateScore`, for the two strategies that are measured.
///
/// The cap is `Short.MAX_VALUE / 2` on each half, so two long high-quality reads cannot overflow
/// the pair's sum, and a record that fails the vendor check is discounted by `Short.MIN_VALUE / 2`
/// AFTER the cap rather than before it.
pub fn duplicate_score(record: &Record, strategy: ScoringStrategy) -> i16 {
    duplicate_score_with(record, strategy, false)
}

/// `DuplicateScoringStrategy.computeDuplicateScore(record, strategy, assumeMateCigar)`.
///
/// `assume_mate_cigar` is what the two mate-cigar markers pass: under
/// `TOTAL_MAPPED_REFERENCE_LENGTH` a paired read with a mapped mate scores its OWN reference
/// length plus its MATE's, read off the `MC` tag, so a pair is scored as a pair from one end.
/// `MarkDuplicates` passes false and scores each end alone, which is why the same file can pick a
/// different read to keep under the two tools.
pub fn duplicate_score_with(
    record: &Record,
    strategy: ScoringStrategy,
    assume_mate_cigar: bool,
) -> i16 {
    let capped = |value: i64| -> i16 { value.min(i64::from(i16::MAX / 2)) as i16 };
    let mut score: i16 = match strategy {
        ScoringStrategy::SumOfBaseQualities => record.base_quality_score,
        ScoringStrategy::TotalMappedReferenceLength => {
            let own = if record.unmapped() {
                0
            } else {
                capped(i64::from(record.span.reference_length))
            };
            match (
                assume_mate_cigar,
                record.paired() && !record.mate_unmapped(),
            ) {
                (true, true) => own.wrapping_add(match &record.mate_span {
                    Some(span) => capped(i64::from(span.reference_length)),
                    // `SAMUtils.getMateCigar` returns null and the addition is of nothing; the
                    // caller has already refused a pair with no `MC` or dropped it.
                    None => 0,
                }),
                _ => own,
            }
        }
        // `score += hash & 0b11_1111_1111_1111; score -= Short.MIN_VALUE / 4;` -- the shift moves
        // the value off zero so that a vendor-failed read can be discounted twice, once per mate,
        // without underflowing.
        ScoringStrategy::Random => {
            let hashed = (crate::murmur3::hash_unencoded_chars(&record.name, 1)
                & 0b11_1111_1111_1111) as i16;
            hashed.wrapping_sub(i16::MIN / 4)
        }
    };
    if record.fails_vendor_quality() {
        score = score.wrapping_add(i16::MIN / 2);
    }
    score
}

/// A record's `RG` value, for [`Record::read_group_id`]: the shared copy from `known` (the
/// header's ids) where there is one, so a file of records holds one string per read group.
pub fn read_group_id(
    record: &htsjdk_bam::record::BamRecord,
    known: &[Arc<str>],
) -> Option<Arc<str>> {
    // `with_str` reads the block as it is, where `get` would decode every tag of the record.
    record
        .tags
        .with_str(htsjdk_bam::tag::Tag::new(b"RG"), |id| {
            shared_read_group_id(id, known)
        })
}

/// [`read_group_id`] of an `RG` value already read.
pub fn shared_read_group_id(id: Option<&str>, known: &[Arc<str>]) -> Option<Arc<str>> {
    let id = id?;
    Some(
        known
            .iter()
            .find(|k| ***k == *id)
            .cloned()
            .unwrap_or_else(|| Arc::from(id)),
    )
}

/// `SAMUtils.getCanonicalRecordName`: `RG:name`, or the name where there is no `RG`.
pub fn canonical_name(record: &Record) -> impl Iterator<Item = u8> + '_ {
    let rg = record.read_group_id.as_deref().map(str::as_bytes);
    rg.into_iter()
        .flat_map(|rg| rg.iter().chain(b":"))
        .chain(record.name.as_bytes())
        .copied()
}

/// `DuplicateScoringStrategy.compare(rec1, rec2, strategy, assumeMateCigar)`: paired first, the
/// HIGHER score first, then `getCanonicalRecordName` (`RG:name`, or the name with no `RG`).
pub fn duplicate_score_compare(
    left: &Record,
    right: &Record,
    strategy: ScoringStrategy,
    assume_mate_cigar: bool,
) -> std::cmp::Ordering {
    right
        .paired()
        .cmp(&left.paired())
        .then_with(|| {
            duplicate_score_with(right, strategy, assume_mate_cigar).cmp(&duplicate_score_with(
                left,
                strategy,
                assume_mate_cigar,
            ))
        })
        .then_with(|| canonical_name(left).cmp(canonical_name(right)))
}

/// `ReadEnds.getOrientationByte`, whose four values order a pair's two strands.
pub const F: u8 = 0;
pub const R: u8 = 1;
pub const FF: u8 = 2;
pub const FR: u8 = 3;
pub const RR: u8 = 4;
pub const RF: u8 = 5;

pub fn orientation_byte(read1_negative: bool, read2_negative: bool) -> u8 {
    if read1_negative {
        if read2_negative {
            RR
        } else {
            RF
        }
    } else if read2_negative {
        FR
    } else {
        FF
    }
}

/// A tile coordinate read off a read name, which is the whole of a record's physical location.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct Location {
    pub tile: i16,
    pub x: i32,
    pub y: i32,
    pub known: bool,
}

/// `ReadNameParser.rapidParseInt`: digits until the first thing that is not one.
///
/// It is not `Integer.parseInt`: a field of digits followed by letters parses to the digits, and a
/// field with no digits at all is a `NumberFormatException`, which the caller turns into "no
/// location" rather than into a failure.
pub fn rapid_parse_int(text: &str) -> Option<i32> {
    let bytes = text.as_bytes();
    let mut index = 0;
    let negative = bytes.first() == Some(&b'-');
    if negative {
        index = 1;
    }
    let mut value: i32 = 0;
    let mut digits = false;
    while index < bytes.len() {
        let byte = bytes[index];
        if byte.is_ascii_digit() {
            value = value.wrapping_mul(10).wrapping_add(i32::from(byte - b'0'));
            digits = true;
            index += 1;
        } else {
            break;
        }
    }
    if !digits {
        return None;
    }
    Some(if negative { -value } else { value })
}

/// `ReadNameParser.readLocationInformation` with the default regex.
///
/// The last three colon-separated fields are tile, x and y, and the name is REFUSED unless it has
/// exactly five or seven fields: a name with six is not half-parsed, it has no location at all.
pub fn location(name: &str) -> Location {
    let mut from_the_end = name.rsplitn(4, ':');
    let mut parsed = [0i32; 3];
    for slot in parsed.iter_mut().rev() {
        match from_the_end.next().and_then(rapid_parse_int) {
            Some(value) => *slot = value,
            None => return Location::default(),
        }
    }
    // Two fields before those three, or four.
    let before = from_the_end.next().map(|rest| rest.matches(':').count());
    if !matches!(before, Some(1 | 3)) {
        return Location::default();
    }
    Location {
        tile: parsed[0] as i16,
        x: parsed[1],
        y: parsed[2],
        known: true,
    }
}

/// `READ_NAME_REGEX`: the optimised default, `null` (no locations at all), or a pattern.
#[derive(Debug, Clone, Default)]
pub enum ReadNameRegex {
    #[default]
    Default,
    Off,
    /// The pattern, anchored at both ends because `Matcher.matches` is.
    Pattern(regex::Regex),
}

impl ReadNameRegex {
    /// The argument as given: absent or the default's own text is the default, `null` is off.
    pub fn from_arg(value: Option<&str>) -> Result<Self, String> {
        match value {
            None
            | Some("<optimized capture of last three ':' separated fields as numeric values>") => {
                Ok(ReadNameRegex::Default)
            }
            Some("null") => Ok(ReadNameRegex::Off),
            Some(pattern) => regex::Regex::new(&format!("^(?:{pattern})$"))
                .map(ReadNameRegex::Pattern)
                .map_err(|e| format!("java.util.regex.PatternSyntaxException: {e}")),
        }
    }

    pub fn is_off(&self) -> bool {
        matches!(self, ReadNameRegex::Off)
    }
}

/// `Integer.parseInt`: an optional sign and decimal digits, nothing else, within `int`.
fn java_parse_int(text: &str) -> Option<i32> {
    let digits = text.strip_prefix(['+', '-']).unwrap_or(text);
    if digits.is_empty() || !digits.bytes().all(|b| b.is_ascii_digit()) {
        return None;
    }
    text.parse::<i32>().ok()
}

/// `ReadNameParser.readLocationInformation` under any `READ_NAME_REGEX`: groups one to three of
/// a whole-name match are the tile (cast to `short`), x and y.
pub fn location_with(name: &str, regex: &ReadNameRegex) -> Location {
    match regex {
        ReadNameRegex::Default => location(name),
        ReadNameRegex::Off => Location::default(),
        ReadNameRegex::Pattern(pattern) => {
            let Some(groups) = pattern.captures(name) else {
                return Location::default();
            };
            let field = |i: usize| groups.get(i).and_then(|m| java_parse_int(m.as_str()));
            match (field(1), field(2), field(3)) {
                (Some(tile), Some(x), Some(y)) => Location {
                    tile: tile as i16,
                    x,
                    y,
                    known: true,
                },
                _ => Location::default(),
            }
        }
    }
}

/// `ReadEndsForMarkDuplicates`: one record's, or one pair's, position and score.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ReadEnds {
    pub library: Arc<str>,
    pub read1_reference_index: i32,
    pub read1_coordinate: i32,
    pub read2_reference_index: i32,
    pub read2_coordinate: i32,
    pub orientation: u8,
    pub orientation_for_optical_duplicates: u8,
    pub read1_index_in_file: usize,
    pub read2_index_in_file: usize,
    pub score: i16,
    pub location: Location,
    pub read_group: i32,
    pub barcode: Option<String>,
    pub is_optical_duplicate: bool,
}

impl ReadEnds {
    /// `ReadEnds.isPaired`, which is a mate reference index and not the paired FLAG: a read whose
    /// mate is unmapped is a fragment here.
    pub fn is_paired(&self) -> bool {
        self.read2_reference_index != -1
    }
}

/// `MarkDuplicates.buildReadEnds`, over one record.
pub fn build_read_ends(record: &Record, index: usize, options: &Options) -> ReadEnds {
    let barcode = record.barcode.clone().filter(|_| options.uses_barcodes());
    Packed::of(record, index, options, 0, 0).unpacked(record.library.clone(), barcode)
}

/// `OpticalDuplicateFinder.closeEnough`: the same read group, the same tile, and within the
/// distance on both axes. Two ends at one index are never compared, which is object identity in
/// the reference and an index here.
fn close_enough(left: &ReadEnds, right: &ReadEnds, distance: i32) -> bool {
    left.location.known
        && right.location.known
        && left.read_group == right.read_group
        && left.location.tile == right.location.tile
        && (left.location.x - right.location.x).abs() <= distance
        && (left.location.y - right.location.y).abs() <= distance
}

/// `OpticalDuplicateFinder.findOpticalDuplicates`: the fast path for a small set, the graph for a
/// larger one.
///
/// The threshold is read off the keeper the CALLER passed, not off the one that survives the
/// location check: a keeper without a location still puts a set of three on the fast path.
///
/// On the fast path the keeper is compared to everyone first, and then every other pair is
/// compared once, with the one already flagged left alone so a chain of two does not flag both.
pub fn optical_duplicates(list: &[ReadEnds], keeper: Option<usize>, distance: i32) -> Vec<bool> {
    let mut flags = vec![false; list.len()];
    if list.len() < 2 {
        return flags;
    }
    let threshold = if keeper.is_none() { 3 } else { 4 };
    // `keeperOrNull`: a keeper with no location is no keeper.
    let keeper = keeper.filter(|index| list[*index].location.known);
    if list.len() >= threshold {
        return optical_duplicates_with_graph(list, keeper, distance);
    }
    if let Some(keeper) = keeper {
        for (index, other) in list.iter().enumerate() {
            flags[index] = index != keeper && close_enough(&list[keeper], other, distance);
        }
    }
    for left in 0..list.len() {
        if Some(left) == keeper {
            continue;
        }
        for right in (left + 1)..list.len() {
            if Some(right) == keeper {
                continue;
            }
            if flags[left] && flags[right] {
                continue;
            }
            if close_enough(&list[left], &list[right], distance) {
                let index = if flags[right] { left } else { right };
                flags[index] = true;
            }
        }
    }
    flags
}

/// `getOpticalDuplicatesFlagWithGraph`: cluster the ends that lie within the distance of each
/// other, then keep one read per cluster and flag the rest.
///
/// The clustering is what the fast path cannot do. Three ends in a row, each within the distance
/// of the next but the outer two further apart than that, are ONE optical cluster here and two
/// unrelated pairs there, so the count differs by one on exactly the shape a pairwise test gets
/// wrong.
///
/// Three details decide the answer.
///
/// The edges are only ever drawn inside a bucket of `(read group, tile)`, and the bucket key is
/// `(read group << 16) + tile` -- an integer, so two different pairs sharing that value share a
/// bucket. Inside one, the comparison drops the read-group and tile tests it no longer needs and
/// compares the two coordinates alone.
///
/// An end with no location joins no bucket and is a cluster of its own, which is why it is never
/// flagged.
///
/// The read kept in a cluster is the one with the SMALLEST x, ties broken by the smallest y --
/// except in the keeper's own cluster, where the keeper is kept whatever its coordinates are. The
/// walk over the ends is in index order, so a smaller read met later displaces the one already
/// held and flags it.
fn optical_duplicates_with_graph(
    list: &[ReadEnds],
    keeper: Option<usize>,
    distance: i32,
) -> Vec<bool> {
    let mut flags = vec![false; list.len()];

    // The graph's clusters, as a union-find over the ends' indices.
    let mut parent: Vec<usize> = (0..list.len()).collect();
    fn find(parent: &mut [usize], index: usize) -> usize {
        let mut root = index;
        while parent[root] != root {
            root = parent[root];
        }
        let mut walk = index;
        while parent[walk] != root {
            let next = parent[walk];
            parent[walk] = root;
            walk = next;
        }
        root
    }

    let mut buckets: Vec<(i32, Vec<usize>)> = Vec::new();
    for (index, end) in list.iter().enumerate() {
        if !end.location.known {
            continue;
        }
        let key = (end.read_group << 16) + i32::from(end.location.tile);
        match buckets.iter_mut().find(|(existing, _)| *existing == key) {
            Some((_, members)) => members.push(index),
            None => buckets.push((key, vec![index])),
        }
    }
    for (_, members) in &buckets {
        for (position, left) in members.iter().enumerate() {
            for right in &members[position + 1..] {
                // `closeEnoughShort`: the bucket has already settled the read group and the tile.
                if (list[*left].location.x - list[*right].location.x).abs() <= distance
                    && (list[*left].location.y - list[*right].location.y).abs() <= distance
                {
                    let a = find(&mut parent, *left);
                    let b = find(&mut parent, *right);
                    if a != b {
                        parent[a] = b;
                    }
                }
            }
        }
    }
    let cluster: Vec<usize> = (0..list.len())
        .map(|index| find(&mut parent, index))
        .collect();

    // `clusterToRepresentativeRead`, walked in index order. The reference's map is keyed on the
    // end's index, and every key is smaller than the table it lives in, so its iteration is that
    // order too.
    let mut representative: Vec<Option<usize>> = vec![None; list.len()];
    if let Some(keeper) = keeper {
        representative[cluster[keeper]] = Some(keeper);
    }
    let keeper_cluster = keeper.map(|index| cluster[index]);
    for index in 0..list.len() {
        let group = cluster[index];
        match representative[group] {
            Some(held) if Some(index) != keeper => {
                let smaller = list[index].location.x < list[held].location.x
                    || (list[index].location.x == list[held].location.x
                        && list[index].location.y < list[held].location.y);
                if keeper_cluster != Some(group) && smaller {
                    flags[held] = true;
                    representative[group] = Some(index);
                } else {
                    flags[index] = true;
                }
            }
            Some(_) => {}
            None => representative[group] = Some(index),
        }
    }
    flags
}

/// `DuplicationMetrics`, the row one library gets.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Metrics {
    pub library: String,
    pub unpaired_reads_examined: i64,
    pub read_pairs_examined: i64,
    pub secondary_or_supplementary: i64,
    pub unmapped_reads: i64,
    pub unpaired_read_duplicates: i64,
    pub read_pair_duplicates: i64,
    pub read_pair_optical_duplicates: i64,
    pub percent_duplication: f64,
    pub estimated_library_size: Option<i64>,
    /// Set in the flow mode, whose row is a `FlowBasedDuplicationMetrics`.
    pub flow: Option<FlowCounts>,
}

/// `DuplicationMetrics.f`, the function the bisection finds a root of.
fn f(x: f64, c: f64, n: f64) -> f64 {
    c / x - 1.0 + jmath::strict_math::exp(-n / x)
}

/// `DuplicationMetrics.estimateLibrarySize`: forty bisections, and `None` where there is nothing
/// to estimate from.
pub fn estimate_library_size(read_pairs: i64, unique_read_pairs: i64) -> Option<i64> {
    let duplicates = read_pairs - unique_read_pairs;
    if read_pairs <= 0 || duplicates <= 0 {
        return None;
    }
    let unique = unique_read_pairs as f64;
    let pairs = read_pairs as f64;
    let mut m = 1.0;
    let mut big = 100.0;
    if unique_read_pairs >= read_pairs || f(m * unique, unique, pairs) < 0.0 {
        // `IllegalStateException` in the reference, which no caller of it recovers from.
        return None;
    }
    while f(big * unique, unique, pairs) > 0.0 {
        big *= 10.0;
    }
    for _ in 0..40 {
        let r = (m + big) / 2.0;
        let u = f(r * unique, unique, pairs);
        if u == 0.0 {
            break;
        } else if u > 0.0 {
            m = r;
        } else {
            big = r;
        }
    }
    Some((unique * (m + big) / 2.0) as i64)
}

/// `DuplicationMetrics.estimateRoi`.
pub fn estimate_roi(estimated_library_size: i64, x: f64, pairs: i64, unique_pairs: i64) -> f64 {
    let size = estimated_library_size as f64;
    size * (1.0 - jmath::strict_math::exp(-(x * pairs as f64) / size)) / unique_pairs as f64
}

/// `DuplicationMetrics.calculateRoiHistogram`: one hundred bins, `x` from 1 to 100.
pub fn roi_histogram(metrics: &Metrics) -> Option<Vec<(f64, f64)>> {
    let size = metrics.estimated_library_size?;
    let unique = metrics.read_pairs_examined - metrics.read_pair_duplicates;
    let mut bins = Vec::with_capacity(100);
    for step in 1..=100 {
        let x = f64::from(step);
        bins.push((
            x,
            estimate_roi(size, x, metrics.read_pairs_examined, unique),
        ));
    }
    Some(bins)
}

/// What one run decided, one entry per input record.
#[derive(Debug, Clone, PartialEq)]
pub struct Marking {
    /// `setDuplicateReadFlag`.
    pub duplicate: Vec<bool>,
    /// Whether the record's index was in the optical collection, which is what the `DT` tag and
    /// `REMOVE_SEQUENCING_DUPLICATES` both read.
    pub optical: Vec<bool>,
    /// The `DT` tag the record ends up with, which is `CLEAR_DT`'s answer and then the policy's.
    pub duplicate_type: Vec<Option<String>>,
    /// Whether the record is written at all.
    pub written: Vec<bool>,
    /// One row per library, in the order the libraries were first seen.
    pub metrics: Vec<Metrics>,
    /// `duplicateCountHist`, `opticalDuplicateCountHist` and `nonOpticalDuplicateCountHist`: how
    /// many duplicate SETS there were of each size, which the metrics file prints beside the ROI.
    pub all_sets: Vec<(f64, f64)>,
    pub optical_sets: Vec<(f64, f64)>,
    pub non_optical_sets: Vec<(f64, f64)>,
    /// `TAG_DUPLICATE_SET_MEMBERS`: for each record in a duplicate set of pairs, the index in the
    /// file of the set's representative read (its best end's first read) and the set's size,
    /// which the `DI` and `DS` tags carry.
    pub duplicate_set: Vec<Option<(usize, usize)>>,
}

/// `Histogram.increment`, which adds to the bin or creates it.
pub fn increment(histogram: &mut Vec<(f64, f64)>, bin: f64, by: f64) {
    match histogram.iter_mut().find(|(id, _)| *id == bin) {
        Some((_, count)) => *count += by,
        None => histogram.push((bin, by)),
    }
}

/// The key a chunk is cut on: `areComparableForDuplicates`. It borrows its strings, because
/// there is one per read end.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
struct Key<'a> {
    library: &'a str,
    barcode: Option<&'a str>,
    read1_reference_index: i32,
    read1_coordinate: i32,
    orientation: u8,
    read2: Option<(i32, i32)>,
}

/// The key of `ends`, with the strings borrowed from somewhere that outlives it.
fn key_with<'a>(
    library: &'a str,
    barcode: Option<&'a str>,
    ends: &ReadEnds,
    compare_read2: bool,
) -> Key<'a> {
    Key {
        library,
        barcode,
        read1_reference_index: ends.read1_reference_index,
        read1_coordinate: ends.read1_coordinate,
        orientation: ends.orientation,
        read2: compare_read2.then_some((ends.read2_reference_index, ends.read2_coordinate)),
    }
}

/// The best of a set: the FIRST with the highest score, because the comparison is `>`.
fn best(set: &[Packed]) -> usize {
    let mut best_index = 0;
    let mut max = 0i16;
    for (index, ends) in set.iter().enumerate() {
        if ends.score > max || index == 0 {
            max = ends.score;
            best_index = index;
        }
    }
    best_index
}

/// Both passes: which indexes are duplicates, which of those are optical, and the metrics.
///
/// The records are taken in the file's own order, which for a coordinate-sorted file is the order
/// the writing pass walks. The reference sorts its read ends and cuts chunks on equal keys; the
/// port groups by the same key, which is the same partition without the spill to disk.
pub fn mark(records: &[Record], options: &Options) -> Marking {
    mark_sorted(records, options, false)
}

/// [`mark`], with the header's sort order. Under `queryname` every read end takes the index of the
/// FIRST record of its run of one read name rather than its own, and the second pass flags the
/// whole run (see [`Flags`]).
///
/// The pieces are public for a caller that streams the file twice instead of holding it:
/// [`ReadEndsBuilder`] over the first pass, [`Flags`] and [`Tally`] over the second.
pub fn mark_sorted(records: &[Record], options: &Options, queryname: bool) -> Marking {
    let mut ends = ReadEndsBuilder::new(Gathering::new(options), queryname);
    // Nothing spills without `spilling`, and only a spill does I/O.
    for record in records {
        ends.push(record).expect("an in-memory pass does no I/O");
    }
    let mut decisions = ends.decide().expect("an in-memory pass does no I/O");
    let optical_pairs = std::mem::take(&mut decisions.optical_pairs);
    let (all_sets, optical_sets, non_optical_sets) = (
        std::mem::take(&mut decisions.all_sets),
        std::mem::take(&mut decisions.optical_sets),
        std::mem::take(&mut decisions.non_optical_sets),
    );
    let mut flags = Flags::new(decisions, queryname);
    let mut duplicate = Vec::with_capacity(records.len());
    let mut optical = Vec::with_capacity(records.len());
    let mut duplicate_set = Vec::with_capacity(records.len());
    for record in records {
        let (d, o, set) = flags.next(
            &record.name,
            record.secondary_or_supplementary() || record.unmapped(),
        );
        duplicate.push(d);
        optical.push(o);
        duplicate_set.push(set);
    }
    let mut marking = write(
        Tally::default(),
        records,
        options,
        &duplicate,
        &optical,
        Some(&optical_pairs),
    );
    marking.all_sets = all_sets;
    marking.optical_sets = optical_sets;
    marking.non_optical_sets = non_optical_sets;
    marking.duplicate_set = duplicate_set;
    marking
}

/// A [`ReadEnds`] as the first pass keeps it, in 64 bytes as Picard's own are: the strings are
/// numbers into the pass's [`Strings`], and nothing is allocated per end.
#[derive(Debug, Clone, Copy)]
struct Packed {
    read1_index_in_file: usize,
    read2_index_in_file: usize,
    read1_reference_index: i32,
    read1_coordinate: i32,
    read2_reference_index: i32,
    read2_coordinate: i32,
    read_group: i32,
    library: u32,
    /// `u32::MAX` for none.
    barcode: u32,
    location: Location,
    score: i16,
    orientation: u8,
    orientation_for_optical_duplicates: u8,
}

const _: () = assert!(std::mem::size_of::<Packed>() == 64);

/// [`Packed::order`]: the chunk's key, then the order inside a chunk.
type Order = (Place, u8, i32, i32, (i32, i32, i32), usize, usize);

/// What [`Packed::order`] begins with, which no chunk has two of: library, barcode, read1.
type Place = (u32, u32, i32, i32);

impl Packed {
    /// `buildReadEnds`, with the numbers of the record's library and barcode.
    fn of(record: &Record, index: usize, options: &Options, library: u32, barcode: u32) -> Packed {
        Packed {
            read1_index_in_file: index,
            read2_index_in_file: index,
            read1_reference_index: record.reference_index,
            read1_coordinate: record.five_prime_coordinate(),
            read2_reference_index: if record.paired() && !record.mate_unmapped() {
                record.mate_reference_index
            } else {
                -1
            },
            read2_coordinate: -1,
            read_group: record.read_group,
            library,
            barcode,
            location: if options.parse_read_names {
                location_with(&record.name, &options.read_name_regex)
            } else {
                Location::default()
            },
            score: duplicate_score_with(record, options.scoring, options.assume_mate_cigar),
            orientation: if record.reverse_strand() { R } else { F },
            orientation_for_optical_duplicates: 0,
        }
    }

    fn unpacked(&self, library: Arc<str>, barcode: Option<String>) -> ReadEnds {
        ReadEnds {
            library,
            read1_reference_index: self.read1_reference_index,
            read1_coordinate: self.read1_coordinate,
            read2_reference_index: self.read2_reference_index,
            read2_coordinate: self.read2_coordinate,
            orientation: self.orientation,
            orientation_for_optical_duplicates: self.orientation_for_optical_duplicates,
            read1_index_in_file: self.read1_index_in_file,
            read2_index_in_file: self.read2_index_in_file,
            score: self.score,
            location: self.location,
            read_group: self.read_group,
            barcode,
            is_optical_duplicate: false,
        }
    }

    fn place(&self) -> Place {
        (
            self.library,
            self.barcode,
            self.read1_reference_index,
            self.read1_coordinate,
        )
    }

    /// Whether `areComparableForDuplicates` has the two in one chunk: of pairs, or of whatever is
    /// at one place.
    fn is_with(&self, other: &Packed, compare_read2: bool) -> bool {
        let read2 = |ends: &Packed| (ends.read2_reference_index, ends.read2_coordinate);
        self.place() == other.place()
            && self.orientation == other.orientation
            && (!compare_read2 || read2(self) == read2(other))
    }

    /// `ReadEndsMDComparator`: library, barcode, read1, orientation, read2, the physical location
    /// (-1 where none was parsed) and the indexes in the file. The ends of a chunk are next to one
    /// another; the libraries and barcodes go by their numbers, which only changes the order the
    /// chunks come in. Within one file the location rarely ties apart from the index; two merged
    /// files with different name styles do.
    fn order(&self) -> Order {
        let l = self.location;
        let location = if l.known {
            (i32::from(l.tile), l.x, l.y)
        } else {
            (-1, -1, -1)
        };
        (
            self.place(),
            self.orientation,
            self.read2_reference_index,
            self.read2_coordinate,
            location,
            self.read1_index_in_file,
            self.read2_index_in_file,
        )
    }

    /// The bytes of one end in a spilled run.
    const BYTES: usize = 59;

    fn write_to(&self, out: &mut Vec<u8>) {
        let mut bytes = [0u8; Self::BYTES];
        let mut at = 0;
        let mut put = |field: &[u8]| {
            bytes[at..at + field.len()].copy_from_slice(field);
            at += field.len();
        };
        put(&(self.read1_index_in_file as u64).to_le_bytes());
        put(&(self.read2_index_in_file as u64).to_le_bytes());
        put(&self.read1_reference_index.to_le_bytes());
        put(&self.read1_coordinate.to_le_bytes());
        put(&self.read2_reference_index.to_le_bytes());
        put(&self.read2_coordinate.to_le_bytes());
        put(&self.read_group.to_le_bytes());
        put(&self.library.to_le_bytes());
        put(&self.barcode.to_le_bytes());
        put(&self.location.tile.to_le_bytes());
        put(&self.location.x.to_le_bytes());
        put(&self.location.y.to_le_bytes());
        put(&[u8::from(self.location.known)]);
        put(&self.score.to_le_bytes());
        put(&[self.orientation, self.orientation_for_optical_duplicates]);
        out.extend_from_slice(&bytes);
    }

    fn read_from(bytes: &[u8; Self::BYTES]) -> Packed {
        let mut at = 0;
        let mut take = |n: usize| {
            at += n;
            &bytes[at - n..at]
        };
        let u64_at = |b: &[u8]| u64::from_le_bytes(b.try_into().expect("8 bytes")) as usize;
        let i32_at = |b: &[u8]| i32::from_le_bytes(b.try_into().expect("4 bytes"));
        let read1_index_in_file = u64_at(take(8));
        let read2_index_in_file = u64_at(take(8));
        let read1_reference_index = i32_at(take(4));
        let read1_coordinate = i32_at(take(4));
        let read2_reference_index = i32_at(take(4));
        let read2_coordinate = i32_at(take(4));
        let read_group = i32_at(take(4));
        let library = i32_at(take(4)) as u32;
        let barcode = i32_at(take(4)) as u32;
        let tile = i16::from_le_bytes(take(2).try_into().expect("2 bytes"));
        let x = i32_at(take(4));
        let y = i32_at(take(4));
        let known = take(1)[0] != 0;
        let score = i16::from_le_bytes(take(2).try_into().expect("2 bytes"));
        let orientations = take(2);
        Packed {
            read1_index_in_file,
            read2_index_in_file,
            read1_reference_index,
            read1_coordinate,
            read2_reference_index,
            read2_coordinate,
            read_group,
            library,
            barcode,
            location: Location { tile, x, y, known },
            score,
            orientation: orientations[0],
            orientation_for_optical_duplicates: orientations[1],
        }
    }
}

/// Where the read ends go once RAM holds `max_in_ram` of a list: Picard's `SortingCollection`
/// of `ReadEndsForMarkDuplicates`, whose `maxInMemory` the caller works out.
#[derive(Debug, Clone)]
pub struct Spill {
    pub max_in_ram: usize,
    pub tmp_dir: PathBuf,
}

/// The one file for what is spilled, and how many bytes of it are taken. It has no name from the
/// first, so that nothing is left behind.
struct Disk {
    spill: Spill,
    file: Mutex<Option<(Arc<File>, u64)>>,
}

impl Disk {
    /// Room for `length` bytes, and where it is.
    fn room(&self, length: u64) -> io::Result<(Arc<File>, u64)> {
        static NEXT: AtomicUsize = AtomicUsize::new(0);
        let mut held = lock(&self.file);
        if held.is_none() {
            let n = NEXT.fetch_add(1, Ordering::Relaxed);
            let name = format!("readends.{}.{n}.tmp", std::process::id());
            let path = self.spill.tmp_dir.join(name);
            let mut options = File::options();
            let file = options
                .read(true)
                .write(true)
                .create_new(true)
                .open(&path)?;
            // shortcut: unlinking an open file keeps it readable on Unix only; Windows is not a
            // target.
            std::fs::remove_file(&path)?;
            *held = Some((Arc::new(file), 0));
        }
        let (file, taken) = held.as_mut().expect("just made");
        *taken += length;
        Ok((file.clone(), *taken - length))
    }
}

/// What a thread that panicked had locked: the panic is passed on where the thread is joined.
fn lock<T>(held: &Mutex<T>) -> MutexGuard<'_, T> {
    held.lock().unwrap_or_else(PoisonError::into_inner)
}

/// Sorted ends on disk.
#[derive(Default)]
struct Run {
    at: u64,
    length: usize,
    /// The place of every [`Run::STEP`]th.
    marks: Vec<Place>,
}

impl Run {
    const STEP: usize = 64;

    /// The ends sorted and written. Stable, so that ends that tie keep the order they came in.
    fn write(disk: &Disk, mut ends: Vec<Packed>) -> io::Result<Run> {
        ends.sort_by_key(Packed::order);
        let (file, at) = disk.room((ends.len() * Packed::BYTES) as u64)?;
        let mut bytes = Vec::new();
        let mut to = at;
        for some in ends.chunks(1024) {
            bytes.clear();
            some.iter().for_each(|ends| ends.write_to(&mut bytes));
            file.write_all_at(&bytes, to)?;
            to += bytes.len() as u64;
        }
        Ok(Run {
            at,
            length: ends.len(),
            marks: ends.iter().step_by(Run::STEP).map(Packed::place).collect(),
        })
    }

    /// Adds to `ends` those from one place on and before the other, where there is one.
    fn read(
        &self,
        file: &File,
        (from, to): (Place, Option<Place>),
        bytes: &mut Vec<u8>,
        ends: &mut Vec<Packed>,
    ) -> io::Result<()> {
        // The first may be after the last mark before it.
        let first = self.marks.partition_point(|mark| *mark < from);
        let first = first.saturating_sub(1) * Run::STEP;
        let last = to.map_or(self.length, |to| {
            let last = self.marks.partition_point(|mark| *mark < to);
            (last * Run::STEP).min(self.length)
        });
        bytes.resize(last.saturating_sub(first) * Packed::BYTES, 0);
        file.read_exact_at(bytes, self.at + (first * Packed::BYTES) as u64)?;
        let (whole, _) = bytes.as_chunks();
        let within = |ends: &Packed| from <= ends.place() && to.is_none_or(|to| ends.place() < to);
        ends.extend(whole.iter().map(Packed::read_from).filter(within));
        Ok(())
    }
}

/// One list of read ends, the pairs or the fragments: in RAM, and in sorted runs on disk.
#[derive(Default)]
struct EndList(Mutex<(Vec<Packed>, Vec<Run>)>);

impl EndList {
    /// Takes all of `ends`, and has the calling thread write a run once RAM holds enough.
    fn add(&self, ends: &mut Vec<Packed>, disk: Option<&Disk>) -> io::Result<()> {
        let mut held = lock(&self.0);
        let (ram, runs) = &mut *held;
        ram.append(ends);
        let Some(disk) = disk.filter(|disk| ram.len() >= disk.spill.max_in_ram.max(1)) else {
            return Ok(());
        };
        let room = Vec::with_capacity(ram.len());
        let full = std::mem::replace(ram, room);
        let number = runs.len();
        runs.push(Run::default());
        drop(held);
        let run = Run::write(disk, full)?;
        lock(&self.0).1[number] = run;
        Ok(())
    }

    /// What `decide` makes of the whole list in its order, cut between places into parts for as
    /// many threads.
    fn decide(
        self,
        disk: Option<&Disk>,
        threads: usize,
        decide: impl Fn(&[Packed]) -> Decisions + Sync,
    ) -> io::Result<Decisions> {
        let (mut ram, mut runs) = self.0.into_inner().unwrap_or_else(PoisonError::into_inner);
        let Some(disk) = disk.filter(|_| !runs.is_empty()) else {
            ram.sort_by_key(Packed::order);
            return Ok(decide(&ram));
        };
        if !ram.is_empty() {
            runs.push(Run::write(disk, ram)?);
        }
        let (file, _) = disk.room(0)?;
        // Long enough that a run has more for a part than the two ends of a step cut off it.
        let size = disk.spill.max_in_ram.min(1 << 16);
        let size = size.max(runs.len() * Run::STEP).div_ceil(Run::STEP);
        let mut marks: Vec<Place> = runs.iter().flat_map(|run| &run.marks).copied().collect();
        marks.sort_unstable();
        let mut cuts: Vec<Place> = marks.into_iter().step_by(size).collect();
        cuts.dedup();
        let next = AtomicUsize::new(0);
        let work = || -> io::Result<Vec<(usize, Decisions)>> {
            let (mut decided, mut ends, mut bytes) = (Vec::new(), Vec::new(), Vec::new());
            loop {
                let part = next.fetch_add(1, Ordering::Relaxed);
                let Some(&from) = cuts.get(part) else {
                    return Ok(decided);
                };
                ends.clear();
                for run in &runs {
                    let within = (from, cuts.get(part + 1).copied());
                    run.read(&file, within, &mut bytes, &mut ends)?;
                }
                // The runs are in the order they were taken in, and each is sorted already.
                ends.sort_by_key(Packed::order);
                decided.push((part, decide(&ends)));
            }
        };
        let decided: io::Result<Vec<_>> = std::thread::scope(|scope| {
            let threads = threads.min(cuts.len());
            let others: Vec<_> = (1..threads).map(|_| scope.spawn(work)).collect();
            let own = work();
            let others = others.into_iter().map(|other| {
                let joined = other.join();
                joined.unwrap_or_else(|panic| std::panic::resume_unwind(panic))
            });
            std::iter::once(own).chain(others).collect()
        });
        let mut parts: Vec<_> = decided?.into_iter().flatten().collect();
        parts.sort_unstable_by_key(|(part, _)| *part);
        let mut whole = Decisions::default();
        for (_, part) in parts {
            whole.add(part);
        }
        Ok(whole)
    }
}

/// The libraries and barcodes the packed ends point at, each held once.
#[derive(Debug, Default)]
struct Strings {
    libraries: Vec<Arc<str>>,
    barcodes: Vec<String>,
    barcode_numbers: HashMap<String, u32>,
}

impl Strings {
    fn library_number(&mut self, library: &Arc<str>) -> u32 {
        let known = self.libraries.iter().position(|known| known == library);
        known.unwrap_or_else(|| {
            self.libraries.push(library.clone());
            self.libraries.len() - 1
        }) as u32
    }

    fn barcode_number(&mut self, barcode: &str) -> u32 {
        match self.barcode_numbers.get(barcode) {
            Some(&number) => number,
            None => {
                let number = self.barcodes.len() as u32;
                self.barcodes.push(barcode.to_string());
                self.barcode_numbers.insert(barcode.to_string(), number);
                number
            }
        }
    }

    /// The pair's [`barcode_key`]: the first end's, with the part the second end's record sets
    /// (read one's for a first of pair, read two's otherwise) taken from the second end's.
    fn pair_barcode(&mut self, first: u32, second: u32, second_first_of_pair: bool) -> u32 {
        let parts = |number: u32| -> Vec<String> {
            let key = self
                .barcodes
                .get(number as usize)
                .map_or("", String::as_str);
            let mut parts: Vec<String> = key.split('\0').map(str::to_string).collect();
            parts.resize(3, String::new());
            parts
        };
        let mut pair = parts(first);
        let slot = if second_first_of_pair { 1 } else { 2 };
        pair[slot] = std::mem::take(&mut parts(second)[slot]);
        self.barcode_number(&pair.join("\0"))
    }

    fn unpack(&self, packed: &Packed) -> ReadEnds {
        packed.unpacked(
            self.libraries[packed.library as usize].clone(),
            self.barcodes.get(packed.barcode as usize).cloned(),
        )
    }
}

/// What is kept of a read until its mate comes.
struct First {
    index: usize,
    reference_index: i32,
    coordinate: i32,
    library: u32,
    barcode: u32,
    location: Location,
    score: i16,
    orientation: u8,
}

/// The reads whose mate has not come, by read group and name: one name in two groups is two
/// templates. A read is in it at most once, as the second of a name takes the first out.
#[derive(Default)]
pub struct Waiting(hashbrown::HashTable<(i32, Box<str>, First)>);

/// A read with a mapped mate: which of the [`Batch::fragments`] is its end, and which of
/// [`Batch::names`] its name.
struct Mate {
    hash: u64,
    end: usize,
    name: std::ops::Range<usize>,
    first_of_pair: bool,
}

/// Into how many the reads that wait for their mate are shared out, by their name.
pub const SHARDS: usize = 16;

/// What a thread has gathered since it last put it with the rest.
#[derive(Default)]
pub struct Batch {
    pairs: Vec<Packed>,
    fragments: Vec<Packed>,
    mates: [Vec<Mate>; SHARDS],
    names: String,
    /// The numbers of the libraries met.
    libraries: Vec<(Arc<str>, u32)>,
}

/// The first pass: the read ends of the fragments and of the pairs, which is all that it keeps of a
/// record. Threads can gather them together, each with a [`Batch`] of its own: the reads in any
/// order, but for the search of their mates.
pub struct Gathering<'o> {
    options: &'o Options,
    pairs: EndList,
    fragments: EndList,
    strings: Mutex<Strings>,
    names: foldhash::fast::RandomState,
    disk: Option<Disk>,
    /// Whether [`Decisions::representatives`] is asked for.
    set_members: bool,
    threads: usize,
    flow: Option<&'o FlowArguments>,
}

impl<'o> Gathering<'o> {
    pub fn new(options: &'o Options) -> Self {
        Gathering {
            options,
            pairs: EndList::default(),
            fragments: EndList::default(),
            strings: Mutex::default(),
            names: Default::default(),
            disk: None,
            set_members: true,
            threads: 1,
            flow: None,
        }
    }

    /// Cut the sets as `FLOW_MODE` does; every record then comes through [`Self::push_flow`].
    pub fn flowing(mut self, flow: &'o FlowArguments) -> Self {
        self.flow = Some(flow);
        self
    }

    /// Spill each list to `spill.tmp_dir` once `spill.max_in_ram` of its ends are in RAM.
    pub fn spilling(mut self, spill: Spill) -> Self {
        let file = Mutex::default();
        self.disk = Some(Disk { spill, file });
        self
    }

    /// Leave [`Decisions::representatives`] empty, for a run that tags no `DI` nor `DS`.
    pub fn without_set_members(mut self) -> Self {
        self.set_members = false;
        self
    }

    /// How many threads [`Self::decide`] may use for what was spilled.
    pub fn on(mut self, threads: usize) -> Self {
        self.threads = threads;
        self
    }

    /// Takes a record into a batch, `index` being its `indexForRead`.
    pub fn push(&self, batch: &mut Batch, record: &Record, index: usize) {
        if record.unmapped() || record.secondary_or_supplementary() {
            return;
        }
        let same = |held: &Arc<str>| Arc::ptr_eq(held, &record.library) || *held == record.library;
        let library = match batch.libraries.iter().find(|(held, _)| same(held)) {
            Some((_, number)) => *number,
            None => {
                let number = lock(&self.strings).library_number(&record.library);
                batch.libraries.push((record.library.clone(), number));
                number
            }
        };
        let barcode = record.barcode.as_deref();
        let barcode = barcode.filter(|_| self.options.uses_barcodes());
        let barcode = barcode.map_or(u32::MAX, |barcode| {
            lock(&self.strings).barcode_number(barcode)
        });
        if record.paired() && !record.mate_unmapped() {
            let hash = self.hash(record.read_group, &record.name);
            let from = batch.names.len();
            batch.names.push_str(&record.name);
            batch.mates[hash as usize % SHARDS].push(Mate {
                hash,
                end: batch.fragments.len(),
                name: from..batch.names.len(),
                first_of_pair: record.first_of_pair(),
            });
        }
        let ends = Packed::of(record, index, self.options, library, barcode);
        batch.fragments.push(ends);
    }

    fn hash(&self, read_group: i32, name: &str) -> u64 {
        self.names.hash_one((read_group, name))
    }

    /// Finds the mates of the batch's reads in one shard, where every read before them in the file
    /// must have been looked for already.
    pub fn pair(&self, batch: &mut Batch, shard: usize, waiting: &mut Waiting) {
        use hashbrown::hash_table::Entry;
        for mate in batch.mates[shard].drain(..) {
            let ends = &batch.fragments[mate.end];
            let name = &batch.names[mate.name];
            let entry = waiting.0.entry(
                mate.hash,
                |(read_group, held, _)| *read_group == ends.read_group && **held == *name,
                |(read_group, held, _)| self.hash(*read_group, held),
            );
            match entry {
                Entry::Vacant(entry) => {
                    let first = First {
                        index: ends.read1_index_in_file,
                        reference_index: ends.read1_reference_index,
                        coordinate: ends.read1_coordinate,
                        library: ends.library,
                        barcode: ends.barcode,
                        location: ends.location,
                        score: ends.score,
                        orientation: ends.orientation,
                    };
                    entry.insert((ends.read_group, name.into(), first));
                }
                Entry::Occupied(entry) => {
                    let ((_, _, first), _) = entry.remove();
                    let mut pair = first.with(ends, mate.first_of_pair);
                    if self.options.read_barcodes {
                        pair.barcode = lock(&self.strings).pair_barcode(
                            first.barcode,
                            ends.barcode,
                            mate.first_of_pair,
                        );
                    }
                    batch.pairs.push(pair);
                }
            }
        }
    }

    /// Puts a batch with the rest, once its reads' mates have been looked for. Only a spill to disk
    /// can fail.
    pub fn put(&self, batch: &mut Batch) -> io::Result<()> {
        batch.names.clear();
        self.pairs.add(&mut batch.pairs, self.disk.as_ref())?;
        self.fragments.add(&mut batch.fragments, self.disk.as_ref())
    }

    /// `generateDuplicateIndexes`: the sets, cut from the ends the pass gathered. Only what is on
    /// disk can fail.
    pub fn decide(self) -> io::Result<Decisions> {
        let strings = self.strings.into_inner();
        let strings = strings.unwrap_or_else(PoisonError::into_inner);
        let (disk, threads) = (self.disk.as_ref(), self.threads);
        if let Some(flow) = self.flow {
            // A set can reach from one place to the next, so one thread goes through them in order.
            let sets = Mutex::new(flow.sets());
            self.fragments.decide(disk, 1, |ends| {
                let mut sets = lock(&sets);
                ends.iter().for_each(|ends| sets.push(*ends));
                Decisions::default()
            })?;
            return Ok(Decisions {
                duplicate_indexes: sets.into_inner().expect("one thread").finish(),
                ..Decisions::default()
            });
        }
        let mut decisions = self.pairs.decide(disk, threads, |ends| {
            decide_pairs(ends, &strings, self.options, self.set_members)
        })?;
        decisions.add(self.fragments.decide(disk, threads, decide_fragments)?);
        Ok(decisions)
    }
}

impl First {
    /// The pair this read makes with its mate, which comes after it in the file.
    fn with(&self, mate: &Packed, mate_is_first_of_pair: bool) -> Packed {
        // The optical orientation goes by the FIRST end of the pair whatever order the file put
        // them in.
        let (own, others) = (self.orientation == R, mate.orientation == R);
        let orientation_for_optical_duplicates = if mate_is_first_of_pair {
            orientation_byte(others, own)
        } else {
            orientation_byte(own, others)
        };
        let mut pair = Packed {
            read1_index_in_file: self.index,
            read2_index_in_file: mate.read1_index_in_file,
            read1_reference_index: self.reference_index,
            read1_coordinate: self.coordinate,
            read2_reference_index: mate.read1_reference_index,
            read2_coordinate: mate.read1_coordinate,
            read_group: mate.read_group,
            library: self.library,
            barcode: self.barcode,
            location: self.location,
            score: self.score.wrapping_add(mate.score),
            orientation: orientation_byte(own, others),
            orientation_for_optical_duplicates,
        };
        let read1 = (pair.read1_reference_index, pair.read1_coordinate);
        let read2 = (pair.read2_reference_index, pair.read2_coordinate);
        if read2 < read1 {
            (pair.read1_reference_index, pair.read1_coordinate) = read2;
            (pair.read2_reference_index, pair.read2_coordinate) = read1;
            pair.read1_index_in_file = mate.read1_index_in_file;
            pair.read2_index_in_file = self.index;
            pair.orientation = orientation_byte(others, own);
        } else if read1 == read2 && pair.orientation == RF {
            // Two ends at one position pointing at each other have an orientation that would
            // otherwise depend on the file's order, so it is fixed to FR.
            pair.orientation = FR;
        }
        pair
    }
}

/// The first pass, one record at a time.
pub struct ReadEndsBuilder<'o> {
    ends: Gathering<'o>,
    batch: Batch,
    waiting: Waiting,
    /// How many ends to put with the rest at a time.
    batched: usize,
    queryname: bool,
    // The name of the current run, and `duplicateIndex`, the index of its first record.
    run_name: String,
    run_start: usize,
    records: usize,
}

impl<'o> ReadEndsBuilder<'o> {
    pub fn new(ends: Gathering<'o>, queryname: bool) -> Self {
        let in_ram = ends.disk.as_ref().map(|disk| disk.spill.max_in_ram);
        ReadEndsBuilder {
            ends,
            batch: Batch::default(),
            waiting: Waiting::default(),
            batched: in_ram.unwrap_or(usize::MAX).min(1024),
            queryname,
            run_name: String::new(),
            run_start: 0,
            records: 0,
        }
    }

    /// The next record of the file. Only a spill to disk can fail.
    pub fn push(&mut self, record: &Record) -> io::Result<()> {
        self.push_with(record, None)
    }

    /// [`Self::push`] of a mapped primary record, with the ends the flow mode reads of it.
    pub fn push_flow(&mut self, record: &Record, ends: FlowEnds) -> io::Result<()> {
        self.push_with(record, Some(ends))
    }

    fn push_with(&mut self, record: &Record, flow: Option<FlowEnds>) -> io::Result<()> {
        let record_index = self.records;
        self.records += 1;
        if self.queryname && (record_index == 0 || record.name != self.run_name) {
            self.run_start = record_index;
            self.run_name.clear();
            self.run_name.push_str(&record.name);
        }
        // `indexForRead`.
        let index = if self.queryname {
            self.run_start
        } else {
            record_index
        };
        self.ends.push(&mut self.batch, record, index);
        if let (Some(flow), Some(ends)) = (flow, self.batch.fragments.last_mut()) {
            ends.read1_coordinate = flow.read1_coordinate;
            ends.read2_coordinate = flow.read2_coordinate;
            ends.score = flow.score;
        }
        if self.batch.fragments.len() >= self.batched {
            self.put()?;
        }
        Ok(())
    }

    fn put(&mut self) -> io::Result<()> {
        for shard in 0..SHARDS {
            (self.ends).pair(&mut self.batch, shard, &mut self.waiting);
        }
        self.ends.put(&mut self.batch)
    }

    /// [`Gathering::decide`].
    pub fn decide(mut self) -> io::Result<Decisions> {
        self.put()?;
        drop(self.waiting);
        self.ends.decide()
    }
}

/// The sets among pairs in their order.
fn decide_pairs(
    pairs: &[Packed],
    strings: &Strings,
    options: &Options,
    set_members: bool,
) -> Decisions {
    let mut decisions = Decisions::default();
    let Decisions {
        duplicate_indexes,
        optical_indexes,
        representatives,
        optical_pairs,
        all_sets,
        optical_sets,
        non_optical_sets,
    } = &mut decisions;
    for set in pairs.chunk_by(|left, right| left.is_with(right, true)) {
        if set.len() == 1 {
            // `addSingletonToCount`: a pair nobody duplicated is a set of one in two of the
            // three histograms and in neither counter.
            increment(all_sets, 1.0, 1.0);
            increment(non_optical_sets, 1.0, 1.0);
            continue;
        }
        let keeper = best(set);
        // `addRepresentativeReadIndex`, whose best is chosen by the same rule as the keeper.
        let representative = set[keeper].read1_index_in_file;
        for ends in set.iter().filter(|_| set_members) {
            representatives.push((ends.read1_index_in_file, representative, set.len()));
            if ends.read2_index_in_file != ends.read1_index_in_file {
                representatives.push((ends.read2_index_in_file, representative, set.len()));
            }
        }
        let flags = if options.parse_read_names {
            let set: Vec<ReadEnds> = set.iter().map(|ends| strings.unpack(ends)).collect();
            optical_flags(&set, Some(keeper), options)
        } else {
            vec![false; set.len()]
        };
        for (position, ends) in set.iter().enumerate() {
            if position == keeper {
                continue;
            }
            duplicate_indexes.push(ends.read1_index_in_file);
            if ends.read2_index_in_file != ends.read1_index_in_file {
                duplicate_indexes.push(ends.read2_index_in_file);
            }
            if flags[position] {
                optical_indexes.push(ends.read1_index_in_file);
                if ends.read2_index_in_file != ends.read1_index_in_file {
                    optical_indexes.push(ends.read2_index_in_file);
                }
            }
        }
        let optical_ends = flags.iter().filter(|flag| **flag).count() as i64;
        if optical_ends > 0 {
            let library = &strings.libraries[set[0].library as usize];
            add_pairs(optical_pairs, library, optical_ends);
        }
        // `trackDuplicateCounts`, which is reached THROUGH `trackOpticalDuplicates` and so does
        // not run at all when the read name regex is off: the set-size histograms are empty on
        // a run that found no locations, rather than counting sets nobody looked at.
        if !options.parse_read_names {
            continue;
        }
        // The set's size, and the two halves of it. The optical bin is the optical COUNT PLUS
        // ONE, because the record they are duplicates of is in the set too.
        let optical_count = optical_ends as f64;
        increment(all_sets, set.len() as f64, 1.0);
        if set.len() as f64 - optical_count > 0.0 {
            increment(non_optical_sets, set.len() as f64 - optical_count, 1.0);
        }
        if optical_count > 0.0 {
            increment(optical_sets, optical_count + 1.0, 1.0);
        }
    }
    decisions
}

/// The duplicates among fragments in their order, whose chunk is cut on read1 alone. A chunk that
/// holds a pair marks every fragment in it, and one that holds none keeps its best.
fn decide_fragments(fragments: &[Packed]) -> Decisions {
    let mut duplicate_indexes = Vec::new();
    for set in fragments.chunk_by(|left, right| left.is_with(right, false)) {
        // A singleton marks nothing.
        if set.len() < 2 {
            continue;
        }
        let is_paired = |ends: &&Packed| ends.read2_reference_index != -1;
        let keeper = match set.iter().any(|ends| is_paired(&ends)) {
            true => None,
            false => Some(best(set)),
        };
        for (position, ends) in set.iter().enumerate() {
            if !is_paired(&ends) && Some(position) != keeper {
                duplicate_indexes.push(ends.read1_index_in_file);
            }
        }
    }
    Decisions {
        duplicate_indexes,
        ..Decisions::default()
    }
}

/// Adds to the count of a library.
fn add_pairs(pairs: &mut Vec<(String, i64)>, library: &str, more: i64) {
    match pairs.iter_mut().find(|(held, _)| held == library) {
        Some((_, count)) => *count += more,
        None => pairs.push((library.to_string(), more)),
    }
}

/// What the first pass decided: the indexes of the duplicates, of the optical ones and of the
/// members of each set of pairs, and the counts the metrics file prints beside them.
#[derive(Debug, Default)]
pub struct Decisions {
    /// `duplicateIndexes`, `opticalDuplicateIndexes` and `representativeReadIndicesForDuplicates`
    /// (index, representative, set size): under queryname both ends of a pair share an index,
    /// which then goes in once, and two runs can still put one index in twice.
    pub duplicate_indexes: Vec<usize>,
    pub optical_indexes: Vec<usize>,
    pub representatives: Vec<(usize, usize, usize)>,
    /// `opticalDuplicatesByLibraryId`, counted per end in a set, not per record written.
    pub optical_pairs: Vec<(String, i64)>,
    pub all_sets: Vec<(f64, f64)>,
    pub optical_sets: Vec<(f64, f64)>,
    pub non_optical_sets: Vec<(f64, f64)>,
}

impl Decisions {
    /// Adds those of the sets that follow.
    fn add(&mut self, more: Decisions) {
        self.duplicate_indexes.extend(more.duplicate_indexes);
        self.optical_indexes.extend(more.optical_indexes);
        self.representatives.extend(more.representatives);
        for (library, count) in more.optical_pairs {
            add_pairs(&mut self.optical_pairs, &library, count);
        }
        let sets = [
            (&mut self.all_sets, more.all_sets),
            (&mut self.optical_sets, more.optical_sets),
            (&mut self.non_optical_sets, more.non_optical_sets),
        ];
        for (held, more) in sets {
            more.iter().for_each(|&(bin, by)| increment(held, bin, by));
        }
    }
}

/// `NO_SUCH_INDEX`.
const NONE: i64 = i64::MAX;

/// The second pass's walk over the sorted index collections, one record at a time: duplicate,
/// optical, and the `DI`/`DS` pair.
///
/// Under queryname it walks them the way the reference does: the next index is drawn only once
/// the record is past it AND its name differs from the last one marked, and a record past the
/// index with that same name is marked too. So the secondary, supplementary and unmapped records
/// of a duplicate's run are flagged, and a run of one name that a merge put beside another run of
/// it is flagged with it.
#[derive(Clone)]
pub struct Flags {
    queryname: bool,
    index: i64,
    duplicates: Cursor<usize>,
    opticals: Cursor<usize>,
    sets: Cursor<(usize, usize, usize)>,
    next_duplicate: i64,
    next_optical: i64,
    next_in_set: i64,
    representative: usize,
    size: usize,
    duplicate_name: Option<String>,
    representative_name: Option<String>,
}

/// A place in a list that several walks go through, each at its own pace.
#[derive(Clone)]
struct Cursor<T> {
    list: std::sync::Arc<Vec<T>>,
    at: usize,
}

impl<T: Copy> Cursor<T> {
    fn new(list: Vec<T>) -> Cursor<T> {
        Cursor {
            list: std::sync::Arc::new(list),
            at: 0,
        }
    }

    fn next(&mut self) -> Option<T> {
        let next = self.list.get(self.at).copied();
        self.at += 1;
        next
    }

    /// Moves to the first of a sorted list whose index is `index` or more.
    fn go_to(&mut self, index: usize, of: impl Fn(T) -> usize) {
        self.at = self.list.partition_point(|&item| of(item) < index);
    }
}

impl Flags {
    /// Moves to the record that is at `index` in the file. Not under queryname, where the records
    /// before it count too.
    pub fn go_to(&mut self, index: u64) {
        if self.index == index as i64 {
            return;
        }
        assert!(!self.queryname, "read from first to last");
        self.index = index as i64;
        self.duplicates.go_to(index as usize, |i| i);
        self.opticals.go_to(index as usize, |i| i);
        self.sets.go_to(index as usize, |(i, _, _)| i);
        self.next_duplicate = self.duplicates.next().map_or(NONE, |i| i as i64);
        self.next_optical = self.opticals.next().map_or(NONE, |i| i as i64);
        (self.next_in_set, self.representative, self.size) = self
            .sets
            .next()
            .map_or((NONE, 0, 0), |(i, r, s)| (i as i64, r, s));
    }

    pub fn new(decisions: Decisions, queryname: bool) -> Flags {
        let Decisions {
            mut duplicate_indexes,
            mut optical_indexes,
            mut representatives,
            ..
        } = decisions;
        duplicate_indexes.sort_unstable();
        optical_indexes.sort_unstable();
        // A stable sort, as the in-memory `SortingCollection` is, on the read's index alone.
        representatives.sort_by_key(|&(index, _, _)| index);
        let mut duplicates = Cursor::new(duplicate_indexes);
        let mut opticals = Cursor::new(optical_indexes);
        let mut sets = Cursor::new(representatives);
        let next_duplicate = duplicates.next().map_or(NONE, |i| i as i64);
        let next_optical = opticals.next().map_or(NONE, |i| i as i64);
        // An empty collection leaves the set index at -1 under queryname, which no record equals.
        let empty = if queryname { -1 } else { NONE };
        let (next_in_set, representative, size) = sets
            .next()
            .map_or((empty, 0, 0), |(i, r, s)| (i as i64, r, s));
        Flags {
            queryname,
            index: 0,
            duplicates,
            opticals,
            sets,
            next_duplicate,
            next_optical,
            next_in_set,
            representative,
            size,
            duplicate_name: None,
            representative_name: None,
        }
    }

    /// The next record's flags. `skipped` is a secondary, supplementary or unmapped record, which
    /// never carries `DI`/`DS`.
    pub fn next(&mut self, name: &str, skipped: bool) -> (bool, bool, Option<(usize, usize)>) {
        let i = self.index;
        self.index += 1;
        if !self.queryname {
            while self.next_duplicate < i {
                self.next_duplicate = self.duplicates.next().map_or(NONE, |i| i as i64);
            }
            while self.next_optical < i {
                self.next_optical = self.opticals.next().map_or(NONE, |i| i as i64);
            }
            // The last entry for an index wins, as the array it was written into kept it.
            let mut set = None;
            while self.next_in_set <= i {
                if self.next_in_set == i {
                    set = Some((self.representative, self.size));
                }
                (self.next_in_set, self.representative, self.size) = self
                    .sets
                    .next()
                    .map_or((NONE, 0, 0), |(i, r, s)| (i as i64, r, s));
            }
            return (self.next_duplicate == i, self.next_optical == i, set);
        }
        let same_as_duplicate = self.duplicate_name.as_deref() == Some(name);
        // `nextIndexIfNeeded`.
        if i > self.next_duplicate && !same_as_duplicate {
            self.next_duplicate = self.duplicates.next().map_or(NONE, |i| i as i64);
        }
        let duplicate = i == self.next_duplicate || (i > self.next_duplicate && same_as_duplicate);
        if i > self.next_optical && !same_as_duplicate {
            self.next_optical = self.opticals.next().map_or(NONE, |i| i as i64);
        }
        let optical = i == self.next_optical || (i > self.next_optical && same_as_duplicate);
        let same_as_representative = self.representative_name.as_deref() == Some(name);
        if i > self.next_in_set && !same_as_representative {
            if let Some((next, r, s)) = self.sets.next() {
                (self.next_in_set, self.representative, self.size) = (next as i64, r, s);
            }
        }
        let in_set = i == self.next_in_set || (i > self.next_in_set && same_as_representative);
        let mut set = None;
        if in_set && !skipped {
            set = Some((self.representative, self.size));
            if !same_as_representative {
                self.representative_name = Some(name.to_string());
            }
        }
        // Moved only after both flags, as the reference does.
        if duplicate && !same_as_duplicate {
            self.duplicate_name = Some(name.to_string());
        }
        (duplicate, optical, set)
    }
}

/// The records at one position, grouped the way a set is cut: by library, barcode, reference,
/// 5' coordinate and orientation, over the FRAGMENT list, which is one entry per record.
///
/// `MarkDuplicates` itself never needs this list; `UmiAwareMarkDuplicatesWithMateCigar` does,
/// because it splits each set by UMI before anything is marked.
pub fn sets_by_position(records: &[Record], options: &Options) -> Vec<Vec<usize>> {
    let mut keys: HashMap<Key, usize> = HashMap::with_capacity(records.len());
    let mut groups: Vec<Vec<usize>> = Vec::new();
    for (index, record) in records.iter().enumerate() {
        if record.unmapped() || record.secondary_or_supplementary() {
            continue;
        }
        let ends = build_read_ends(record, index, options);
        let next = groups.len();
        // The strings `build_read_ends` copied, borrowed from the record instead.
        let barcode = record
            .barcode
            .as_deref()
            .filter(|_| options.uses_barcodes());
        let position = *keys
            .entry(key_with(&record.library, barcode, &ends, false))
            .or_insert(next);
        if position == next {
            groups.push(Vec::new());
        }
        groups[position].push(index);
    }
    groups
}

/// `trackOpticalDuplicates`, which splits a set that mixes FR and RF before it looks at anything.
///
/// The split is the point: in PCR duplicate detection a set can hold both orientations once the
/// ends are ordered by position, and in OPTICAL duplicate detection two reads whose first ends
/// point opposite ways are not duplicates of one another.
pub fn optical_flags(chunk: &[ReadEnds], keeper: Option<usize>, options: &Options) -> Vec<bool> {
    let has_fr = chunk
        .iter()
        .any(|ends| ends.orientation_for_optical_duplicates == FR);
    let has_rf = chunk
        .iter()
        .any(|ends| ends.orientation_for_optical_duplicates == RF);
    let limited = |list: &[ReadEnds], keeper: Option<usize>| -> Vec<bool> {
        if list.len() as i64 > options.max_optical_duplicate_set_size {
            vec![false; list.len()]
        } else {
            optical_duplicates(list, keeper, options.optical_duplicate_pixel_distance)
        }
    };
    if !(has_fr && has_rf) {
        return limited(chunk, keeper);
    }
    let mut flags = vec![false; chunk.len()];
    for orientation in [FR, RF] {
        let positions: Vec<usize> = (0..chunk.len())
            .filter(|index| chunk[*index].orientation_for_optical_duplicates == orientation)
            .collect();
        let list: Vec<ReadEnds> = positions
            .iter()
            .map(|index| chunk[*index].clone())
            .collect();
        let inner_keeper =
            keeper.and_then(|keeper| positions.iter().position(|index| *index == keeper));
        let inner = limited(&list, inner_keeper);
        for (position, flag) in positions.iter().zip(inner) {
            flags[*position] = flag;
        }
    }
    flags
}

/// The second pass: the flag, the tag, the removal and the metrics, in the reference's order.
/// The writing pass over decisions someone else made: the flags, the `DT` tags, what is written
/// at all, and the metrics. `MarkDuplicates` reaches it through [`mark`]; the mate-cigar iterator
/// reaches it with its own decisions, and with its own optical count per library when it keeps one.
pub fn marking_from(
    records: &[Record],
    options: &Options,
    duplicate: &[bool],
    optical: &[bool],
    optical_pairs: Option<&[(String, i64)]>,
) -> Marking {
    write(
        Tally::default(),
        records,
        options,
        duplicate,
        optical,
        optical_pairs,
    )
}

/// [`marking_from`] counted as `SimpleMarkDuplicatesWithMateCigar.doWork` counts, which its UMI
/// subclass inherits: a secondary record is counted as one before it is looked at as unmapped,
/// and the duplicate flag is counted on every primary record, an unmapped one included.
pub fn simple_marking_from(
    records: &[Record],
    options: &Options,
    duplicate: &[bool],
    optical: &[bool],
    optical_pairs: &[(String, i64)],
) -> Marking {
    let tally = Tally {
        simple: true,
        ..Tally::default()
    };
    write(
        tally,
        records,
        options,
        duplicate,
        optical,
        Some(optical_pairs),
    )
}

/// `optical_pairs` is `MarkDuplicates`' own optical count per library, in pairs; without it the
/// count is the records flagged optical, halved.
fn write(
    mut tally: Tally,
    records: &[Record],
    options: &Options,
    duplicate: &[bool],
    optical: &[bool],
    optical_pairs: Option<&[(String, i64)]>,
) -> Marking {
    let mut duplicate_type: Vec<Option<String>> = Vec::with_capacity(records.len());
    let mut written = Vec::with_capacity(records.len());
    for (index, record) in records.iter().enumerate() {
        let (tag, kept) = tally.add(record, options, duplicate[index], optical[index]);
        duplicate_type.push(tag);
        written.push(kept);
    }
    Marking {
        duplicate: duplicate.to_vec(),
        optical: optical.to_vec(),
        duplicate_type,
        written,
        metrics: tally.finish(optical_pairs),
        all_sets: Vec::new(),
        optical_sets: Vec::new(),
        non_optical_sets: Vec::new(),
        duplicate_set: vec![None; records.len()],
    }
}

/// The writing pass's per-record part: the library's counters, the `DT` tag and whether the
/// record is written at all.
#[derive(Clone, Debug, Default)]
pub struct Tally {
    /// One row per library.
    metrics: Vec<Metrics>,
    /// See [`simple_marking_from`].
    simple: bool,
    /// The rows are `FlowBasedDuplicationMetrics`.
    flow: bool,
}

impl Tally {
    /// The tally [`simple_marking_from`] counts with.
    pub fn simple() -> Tally {
        Tally {
            simple: true,
            ..Tally::default()
        }
    }

    /// The flow mode's, with a row for each of the header's `libraries`: one that has no record left
    /// is a row of that class too.
    pub fn flow(libraries: &[String]) -> Tally {
        let mut tally = Tally {
            flow: true,
            ..Tally::default()
        };
        for library in libraries {
            tally.row(library);
        }
        tally
    }

    /// The row of `library`, made when it is the first asked for.
    fn row(&mut self, library: &str) -> &mut Metrics {
        let at = self.metrics.iter().position(|row| row.library == library);
        let at = at.unwrap_or_else(|| {
            self.metrics.push(Metrics {
                library: library.to_string(),
                flow: self.flow.then(FlowCounts::default),
                ..Metrics::default()
            });
            self.metrics.len() - 1
        });
        &mut self.metrics[at]
    }

    /// What `FlowBasedDuplicationMetrics` counts of a record beside what [`Self::add`] does: `known`
    /// is [`flow::is_known_fragment`] of it.
    pub fn add_flow(&mut self, record: &Record, known: bool, duplicate: bool) {
        let duplicate = duplicate
            && !record.unmapped()
            && !record.secondary_or_supplementary()
            && (!record.paired() || record.mate_unmapped());
        let counts = self
            .row(&record.library)
            .flow
            .get_or_insert_with(FlowCounts::default);
        counts.unpaired_with_tlen += i64::from(known);
        counts.unpaired_dups_with_tlen += i64::from(known && duplicate);
        counts.unpaired_dups_without_tlen += i64::from(!known && duplicate);
    }

    /// Counts `record`, and returns the `DT` tag it ends up with and whether it is written.
    pub fn add(
        &mut self,
        record: &Record,
        options: &Options,
        duplicate: bool,
        optical: bool,
    ) -> (Option<String>, bool) {
        let simple = self.simple;
        let row = self.row(&record.library);
        // `addReadToLibraryMetrics`, whose four cases are exclusive and in this order.
        if record.unmapped() && !(simple && record.secondary_or_supplementary()) {
            row.unmapped_reads += 1;
        } else if record.secondary_or_supplementary() {
            row.secondary_or_supplementary += 1;
        } else if !record.paired() || record.mate_unmapped() {
            row.unpaired_reads_examined += 1;
        } else {
            row.read_pairs_examined += 1;
        }

        if duplicate && !record.secondary_or_supplementary() && (simple || !record.unmapped()) {
            if !record.paired() || record.mate_unmapped() {
                row.unpaired_read_duplicates += 1;
            } else {
                row.read_pair_duplicates += 1;
            }
        }
        if optical {
            row.read_pair_optical_duplicates += 1;
        }

        // `CLEAR_DT` runs before the policy, so an incoming tag survives only when it is off and
        // the record is not given a new one.
        let mut tag = if options.clear_dt {
            None
        } else {
            record.existing_dt.clone()
        };
        if options.tagging_policy != TaggingPolicy::DontTag && duplicate {
            if optical {
                tag = Some(SEQUENCING_CODE.to_string());
            } else if options.tagging_policy == TaggingPolicy::All {
                tag = Some(LIBRARY_CODE.to_string());
            }
        }

        let removed = (options.remove_duplicates && duplicate)
            || (options.remove_sequencing_duplicates && optical);
        (tag, !removed)
    }

    /// Adds what `other` counted of other records of the file.
    pub fn merge(&mut self, other: Tally) {
        for more in other.metrics {
            let mut rows = self.metrics.iter_mut();
            let Some(row) = rows.find(|row| row.library == more.library) else {
                self.metrics.push(more);
                continue;
            };
            row.unpaired_reads_examined += more.unpaired_reads_examined;
            row.read_pairs_examined += more.read_pairs_examined;
            row.secondary_or_supplementary += more.secondary_or_supplementary;
            row.unmapped_reads += more.unmapped_reads;
            row.unpaired_read_duplicates += more.unpaired_read_duplicates;
            row.read_pair_duplicates += more.read_pair_duplicates;
            row.read_pair_optical_duplicates += more.read_pair_optical_duplicates;
            if let (Some(counts), Some(more)) = (&mut row.flow, more.flow) {
                counts.unpaired_with_tlen += more.unpaired_with_tlen;
                counts.unpaired_dups_without_tlen += more.unpaired_dups_without_tlen;
                counts.unpaired_dups_with_tlen += more.unpaired_dups_with_tlen;
            }
        }
    }

    /// The rows, once every record is counted.
    pub fn finish(mut self, optical_pairs: Option<&[(String, i64)]>) -> Vec<Metrics> {
        for row in &mut self.metrics {
            // Both counters counted a pair twice, once per end.
            row.read_pairs_examined /= 2;
            row.read_pair_duplicates /= 2;
            row.read_pair_optical_duplicates = match optical_pairs {
                Some(pairs) => pairs
                    .iter()
                    .find(|(library, _)| *library == row.library)
                    .map_or(0, |(_, count)| *count),
                None => row.read_pair_optical_duplicates / 2,
            };
            row.estimated_library_size = estimate_library_size(
                row.read_pairs_examined - row.read_pair_optical_duplicates,
                row.read_pairs_examined - row.read_pair_duplicates,
            );
            let examined = row.unpaired_reads_examined + row.read_pairs_examined;
            row.percent_duplication = if examined == 0 {
                0.0
            } else {
                (row.unpaired_read_duplicates + row.read_pair_duplicates * 2) as f64
                    / (row.unpaired_reads_examined + row.read_pairs_examined * 2) as f64
            };
        }
        self.metrics
    }
}

/// One `DuplicationMetrics` row, in its fields' declaration order.
struct DuplicationRow<'a>(&'a Metrics);

/// `FlowBasedDuplicationMetrics`' own fields, which reflection gives before those it inherits.
const FLOW_COLUMNS: usize = 5;
const COLUMNS: [&str; 15] = [
    "UNPAIRED_WITH_TLEN",
    "UNPAIRED_DUPS_WITHOUT_TLEN",
    "UNPAIRED_DUPS_WITH_TLEN",
    "UNPAIRED_DUP_RATE_WITHOUT_TLEN",
    "UNPAIRED_DUP_RATE_WITH_TLEN",
    "LIBRARY",
    "UNPAIRED_READS_EXAMINED",
    "READ_PAIRS_EXAMINED",
    "SECONDARY_OR_SUPPLEMENTARY_RDS",
    "UNMAPPED_READS",
    "UNPAIRED_READ_DUPLICATES",
    "READ_PAIR_DUPLICATES",
    "READ_PAIR_OPTICAL_DUPLICATES",
    "PERCENT_DUPLICATION",
    "ESTIMATED_LIBRARY_SIZE",
];

impl htsjdk_metrics::file::MetricBean for DuplicationRow<'_> {
    fn class_name(&self) -> &str {
        match self.0.flow {
            Some(_) => "picard.sam.FlowBasedDuplicationMetrics",
            None => "picard.sam.DuplicationMetrics",
        }
    }
    fn columns(&self) -> &[&'static str] {
        match self.0.flow {
            Some(_) => &COLUMNS,
            None => &COLUMNS[FLOW_COLUMNS..],
        }
    }
    fn values(&self) -> Vec<htsjdk_metrics::file::Value> {
        use htsjdk_metrics::file::Value;
        let m = self.0;
        let mut values = Vec::with_capacity(COLUMNS.len());
        if let Some(flow) = m.flow {
            // `MathUtil.divide`.
            let rate = |duplicates: i64, reads: i64| match reads {
                0 => 0.0,
                reads => duplicates as f64 / reads as f64,
            };
            let without = m.unpaired_reads_examined - flow.unpaired_with_tlen;
            values.extend([
                Value::Long(flow.unpaired_with_tlen),
                Value::Long(flow.unpaired_dups_without_tlen),
                Value::Long(flow.unpaired_dups_with_tlen),
                Value::Double(rate(flow.unpaired_dups_without_tlen, without)),
                Value::Double(rate(flow.unpaired_dups_with_tlen, flow.unpaired_with_tlen)),
            ]);
        }
        values.extend([
            Value::Str(m.library.clone()),
            Value::Long(m.unpaired_reads_examined),
            Value::Long(m.read_pairs_examined),
            Value::Long(m.secondary_or_supplementary),
            Value::Long(m.unmapped_reads),
            Value::Long(m.unpaired_read_duplicates),
            Value::Long(m.read_pair_duplicates),
            Value::Long(m.read_pair_optical_duplicates),
            Value::Double(m.percent_duplication),
            m.estimated_library_size.map_or(Value::Null, Value::Long),
        ]);
        values
    }
}

/// `finalizeAndWriteMetrics`: a row per library, the return-on-investment histogram when there is
/// one library, and the three set-size histograms beside it (an empty one is not printed).
/// `headers` are the file's `StringHeader`s, which the caller's command line decides: Picard's
/// `NAME=value` one, or the `--NAME value` one `gatk MarkDuplicates` records.
pub fn duplication_metrics_text(
    headers: &[String],
    metrics: &[Metrics],
    header_libraries: &[String],
    all_sets: &[(f64, f64)],
    optical_sets: &[(f64, f64)],
    non_optical_sets: &[(f64, f64)],
) -> String {
    use htsjdk_metrics::file::{Histogram, MetricsFile};
    // `Histogram<Double>` prints its keys with `Double.toString`.
    let key = |k: f64| {
        if k.fract() == 0.0 && k.abs() < 1e7 {
            format!("{k:.1}")
        } else {
            format!("{k}")
        }
    };
    let histogram = |value_label: &str, bin_label: &str, bins: &[(f64, f64)]| Histogram {
        bin_label: bin_label.to_string(),
        value_label: value_label.to_string(),
        key_class: "java.lang.Double".to_string(),
        bins: bins.iter().map(|&(k, v)| (key(k), v)).collect(),
    };
    let mut file = MetricsFile::new();
    for header in headers {
        file.add_header(header);
    }
    // `new LibraryIdGenerator(header)` makes a row for every library the header's read groups
    // name, so a library with no record left is a row of zeroes.
    let mut all: Vec<Metrics> = metrics.to_vec();
    for library in header_libraries {
        if !all.iter().any(|m| &m.library == library) {
            all.push(Metrics {
                library: library.clone(),
                ..Metrics::default()
            });
        }
    }
    let metrics = &all[..];
    // `LibraryIdGenerator` keeps its metrics in a `TreeMap`: the rows come out by library name.
    let mut sorted_metrics: Vec<&Metrics> = metrics.iter().collect();
    sorted_metrics.sort_by(|a, b| a.library.cmp(&b.library));
    for m in sorted_metrics {
        file.add_metric(&DuplicationRow(m));
    }
    if metrics.len() == 1 {
        if let Some(roi) = roi_histogram(&metrics[0]) {
            file.histograms.push(histogram("CoverageMult", "BIN", &roi));
        }
    }
    let sorted = |bins: &[(f64, f64)]| {
        let mut bins = bins.to_vec();
        bins.sort_by(|a, b| a.0.total_cmp(&b.0));
        bins
    };
    let (all, optical, non_optical) = (
        sorted(all_sets),
        sorted(optical_sets),
        sorted(non_optical_sets),
    );
    file.histograms
        .push(histogram("all_sets", "set_size", &all));
    file.histograms
        .push(histogram("optical_sets", "set_size", &optical));
    file.histograms
        .push(histogram("non_optical_sets", "set_size", &non_optical));
    file.write()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A pair's barcode key: the UMI of the end seen first, read one's barcode from read one and
    /// read two's from read two, whichever came first; a missing value is the empty one, as
    /// `Objects.hash(null)` is `Objects.hash("")`.
    #[test]
    fn a_pair_takes_each_read_barcode_from_its_own_read() {
        let mut strings = Strings::default();
        let first = strings.barcode_number(&barcode_key(Some("AC"), None, Some("R2")));
        let second = strings.barcode_number(&barcode_key(Some("GG"), Some("R1"), None));
        let pair = strings.pair_barcode(first, second, true);
        assert_eq!(
            strings.barcodes[pair as usize],
            barcode_key(Some("AC"), Some("R1"), Some("R2"))
        );
        assert_eq!(
            barcode_key(None, None, None),
            barcode_key(Some(""), Some(""), None)
        );
    }

    fn named(name: &str, flags: u16) -> Record {
        Record {
            name: name.to_string(),
            flags,
            reference_index: 0,
            alignment_start: 1,
            span: Span::of(&Default::default()),
            read_length: 0,
            base_quality_score: 0,
            mate_reference_index: -1,
            library: Arc::from(""),
            read_group: 0,
            barcode: None,
            existing_dt: None,
            read_group_id: None,
            mate_span: None,
            mate_alignment_start: 0,
        }
    }

    /// Per record: duplicate, optical, and the `DI`/`DS` pair.
    type Walked = (Vec<bool>, Vec<bool>, Vec<Option<(usize, usize)>>);

    /// The queryname walk over records in memory, as [`mark_sorted`] drives [`Flags`].
    fn queryname_pass(
        records: &[Record],
        duplicate_indexes: Vec<usize>,
        optical_indexes: Vec<usize>,
        representatives: Vec<(usize, usize, usize)>,
    ) -> Walked {
        let mut flags = Flags::new(
            Decisions {
                duplicate_indexes,
                optical_indexes,
                representatives,
                ..Decisions::default()
            },
            true,
        );
        let mut out = (Vec::new(), Vec::new(), Vec::new());
        for record in records {
            let (d, o, set) = flags.next(
                &record.name,
                record.secondary_or_supplementary() || record.unmapped(),
            );
            out.0.push(d);
            out.1.push(o);
            out.2.push(set);
        }
        out
    }

    /// Pairs and fragments piled on a few positions, in two libraries, with parsed locations.
    fn crowded(queryname: bool, templates: usize, positions: u64) -> Vec<Record> {
        let mut seed = 7u64;
        let mut next = |n: u64| {
            seed = seed
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (seed >> 33) % n
        };
        let mut records = Vec::new();
        let mut name = String::new();
        for template in 0..templates {
            // Some names hold two pairs, so under queryname one index is in two sets.
            if template % 7 != 3 {
                name = format!("A:1:FC:1:{}:{}:{}", 1101 + next(2), next(40), next(40));
            }
            let library: Arc<str> = Arc::from(["lib1", "lib2"][next(2) as usize]);
            let read_group = i32::from(library.as_ref() == "lib2");
            let read = |flags: u16, start: i32, mate_start: i32, quality: u64| Record {
                alignment_start: start,
                mate_alignment_start: mate_start,
                mate_reference_index: if flags & 0x1 != 0 { 0 } else { -1 },
                base_quality_score: quality as i16,
                library: library.clone(),
                read_group,
                ..named(&name, flags)
            };
            let mut position = || 1 + next(positions) as i32;
            let (start, mate_start) = (position(), position());
            if template % 5 == 0 {
                let strand = if next(2) == 0 { 0 } else { 0x10 };
                records.push(read(strand, start, 0, next(30)));
            } else {
                let strands = if next(2) == 0 {
                    (0x20, 0x10)
                } else {
                    (0x10, 0x20)
                };
                records.push(read(0x1 | 0x40 | strands.0, start, mate_start, next(30)));
                records.push(read(0x1 | 0x80 | strands.1, mate_start, start, next(30)));
            }
        }
        if queryname {
            records.sort_by(|a, b| a.name.cmp(&b.name));
        } else {
            records.sort_by_key(|record| record.alignment_start);
        }
        records
    }

    /// What `decide` answers, in an order the spill cannot change.
    fn decided(records: &[Record], queryname: bool, spill: Option<Spill>) -> Decisions {
        let options = Options::default();
        let mut ends = Gathering::new(&options).on(3);
        if let Some(spill) = spill {
            ends = ends.spilling(spill);
        }
        let mut ends = ReadEndsBuilder::new(ends, queryname);
        for record in records {
            ends.push(record).unwrap();
        }
        let mut decisions = ends.decide().unwrap();
        decisions.duplicate_indexes.sort_unstable();
        decisions.optical_indexes.sort_unstable();
        // Stable, on the index alone, as `Flags` reads them: the order of one index's entries is
        // the order of the sets, which is what decides its `DI`/`DS`.
        decisions
            .representatives
            .sort_by_key(|&(index, _, _)| index);
        decisions.optical_pairs.sort();
        for histogram in [
            &mut decisions.all_sets,
            &mut decisions.optical_sets,
            &mut decisions.non_optical_sets,
        ] {
            histogram.sort_by(|a, b| a.partial_cmp(b).unwrap());
        }
        decisions
    }

    #[test]
    fn spilled_read_ends_decide_what_read_ends_in_ram_decide() {
        // The most of them make several parts, each of what several runs have in it.
        let few = [1, 2, 7, 64].map(|max_in_ram| (150, 6, max_in_ram));
        let cases = few.into_iter().chain([(4000, 500, 1000)]);
        for (templates, positions, max_in_ram) in cases {
            for queryname in [false, true] {
                let records = crowded(queryname, templates, positions);
                let whole = decided(&records, queryname, None);
                assert!(!whole.duplicate_indexes.is_empty() && !whole.optical_indexes.is_empty());
                let spill = Spill {
                    max_in_ram,
                    tmp_dir: std::env::temp_dir(),
                };
                let spilled = decided(&records, queryname, Some(spill));
                assert_eq!(
                    format!("{spilled:?}"),
                    format!("{whole:?}"),
                    "queryname={queryname} max_in_ram={max_in_ram}"
                );
            }
        }
    }

    #[test]
    fn queryname_pass_flags_the_run_and_lags_on_a_repeated_index() {
        // A secondary of a duplicate's run is flagged and a later run of the same name is not,
        // but the set tag, whose collection has run dry, still matches that later run by name.
        let records = [
            named("a", 0),
            named("a", 0x100),
            named("b", 0),
            named("a", 0),
        ];
        let (duplicate, _, set) = queryname_pass(&records, vec![0], vec![], vec![(0, 0, 2)]);
        assert_eq!(duplicate, [true, true, false, false]);
        assert_eq!(set, [Some((0, 2)), None, None, Some((0, 2))]);

        // One index in twice holds the walk back a record, so the reference misses index 1.
        let records = [named("a", 0), named("b", 0), named("c", 0)];
        let (duplicate, optical, _) = queryname_pass(&records, vec![1, 0, 0], vec![0], vec![]);
        assert_eq!(duplicate, [true, false, false]);
        assert_eq!(optical, [true, false, false]);
    }
}
