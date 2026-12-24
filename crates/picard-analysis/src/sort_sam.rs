//! `SortSam`.
//!
//! Ports `picard.sam.SortSam.doWork` at tag 3.4.0: read a SAM/BAM, set the header's sort order, and
//! rewrite the records in that order. A record transform whose byte-identity is the whole output
//! file.
//!
//! `doWork` keeps the **input header unchanged except for the `SO` field**, and adds no `@PG` and no
//! timestamp, so the output is comparable raw. The records are then sorted by the chosen order's
//! comparator: `SAMRecordCoordinateComparator` for `coordinate`, `SAMRecordQueryNameComparator` for
//! `queryname`. Both comparators treat records that agree on every field as equal, so the sort must
//! be **stable** to be byte-identical (decision 0021); Rust's `sort_by` is. Where the queryname
//! comparator is not an order at all, [`sort_records`] refuses (decision 0016).
//!
//! This ports the `coordinate` and `queryname` orders, and the precondition the `duplicate` order
//! is refused on. A duplicate sort compares records by, among other things, their MATE's unclipped
//! coordinate, which it reads out of the `MC` tag; a file whose records do not carry one cannot be
//! sorted that way at all, and the reference says so before it writes a single record. The
//! ordering itself is a separate surface, and unreachable from a corpus without mate cigars.
//!
//! The sort itself is htsjdk's `SortingCollection`, which `SAMFileWriterImpl` sorts through: it
//! holds `MAX_RECORDS_IN_RAM` records, spills each full batch to `TMP_DIR` as a sorted run, and
//! merges the runs. Measured in the oracle container (3,050 records, coordinate and queryname, SAM
//! and BAM out): Picard's output with `MAX_RECORDS_IN_RAM=37` is byte-identical to its in-memory
//! sort, because the sort is stable and the merge breaks ties by run, so where the runs end
//! changes nothing that is written. `SortSam` sorts through [`encoded`], the same collection
//! holding encoded records, and so do the other tools for a BAM: [`Sorting`].

use std::cmp::Ordering;
use std::collections::BinaryHeap;
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Read, Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};

use htsjdk_bam::record::BamRecord;
use htsjdk_bam::sam_file::{read_sam, write_sam};
use htsjdk_bam::text_parse::ParseError;
use htsjdk_bam::writer::WriteError;
use htsjdk_bam::{coordinate, query_name};

use crate::bam_edit::TagEdit;
use crate::bam_pieces::numbered;
use crate::bam_stream::{AsRead, Kept, Records};
use crate::rewrite::Put;
use crate::stream_output::Output;

/// The `SORT_ORDER` values this port handles.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SortOrder {
    Coordinate,
    Queryname,
}

/// What `--SORT_ORDER` may name.
///
/// Two of the three are sorts this port performs. The third is the duplicate order, which is
/// refused on any file whose paired records carry no mate cigar, and that is every file this
/// corpus has.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RequestedOrder {
    Coordinate,
    Queryname,
    Duplicate,
}

impl RequestedOrder {
    pub fn parse(name: &str) -> Option<RequestedOrder> {
        match name {
            "coordinate" => Some(RequestedOrder::Coordinate),
            "queryname" => Some(RequestedOrder::Queryname),
            "duplicate" => Some(RequestedOrder::Duplicate),
            _ => None,
        }
    }

    /// The `@HD SO` the output header carries.
    pub fn name(self) -> &'static str {
        match self {
            RequestedOrder::Coordinate => "coordinate",
            RequestedOrder::Queryname => "queryname",
            RequestedOrder::Duplicate => "duplicate",
        }
    }

    /// The sort this port performs for it, where it performs one.
    pub fn sort_order(self) -> Option<SortOrder> {
        match self {
            RequestedOrder::Coordinate => Some(SortOrder::Coordinate),
            RequestedOrder::Queryname => Some(SortOrder::Queryname),
            RequestedOrder::Duplicate => None,
        }
    }
}

/// One record, as much of it as the mate-cigar precondition looks at.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct MateCigarCheck {
    pub read_name: String,
    pub paired: bool,
    pub first_of_pair: bool,
    pub unmapped: bool,
    pub mate_unmapped: bool,
    pub read_length: usize,
    pub reference: Option<String>,
    pub start: i32,
    pub end: i32,
    pub mate_cigar: Option<String>,
    /// [`crate::view_sam::sam_string`] of the record.
    pub sam_string: String,
}

/// The reference bases a CIGAR covers.
pub fn reference_span(cigar: &htsjdk_bam::cigar::Cigar) -> i32 {
    cigar
        .elements
        .iter()
        .filter(|element| element.op.consumes_reference_bases())
        .map(|element| element.length as i32)
        .sum()
}

/// What the mate-cigar precondition reads off `record`.
pub fn mate_cigar_check(
    record: &BamRecord,
    header: &htsjdk_bam::header::SamHeader,
) -> MateCigarCheck {
    let reference = if record.reference_index >= 0 {
        header
            .sequences
            .get(record.reference_index as usize)
            .map(|sequence| sequence.name.clone())
    } else {
        None
    };
    MateCigarCheck {
        read_name: record.read_name.clone(),
        paired: record.flags & 0x1 != 0,
        first_of_pair: record.flags & 0x40 != 0,
        unmapped: record.flags & 0x4 != 0,
        mate_unmapped: record.flags & 0x8 != 0,
        read_length: record.read_bases.len(),
        reference,
        start: record.alignment_start,
        end: record.alignment_start + reference_span(&record.cigar) - 1,
        mate_cigar: match record
            .tags
            .find(htsjdk_bam::tag::Tag::new(b"MC"))
            .as_deref()
        {
            Some(htsjdk_bam::tag::TagValue::Str(text)) => Some(text.to_string()),
            _ => None,
        },
        sam_string: crate::view_sam::sam_string(header, record),
    }
}

impl MateCigarCheck {
    /// `SAMRecord.toString()`, which is what the refusal names the record with: the whole SAM
    /// line under htsjdk 5.0.0.
    pub fn description(&self) -> String {
        self.sam_string.clone()
    }

    /// Whether sorting by duplicate order would ask this record for its mate's coordinate.
    pub fn needs_mate_cigar(&self) -> bool {
        self.paired && !self.unmapped && !self.mate_unmapped
    }
}

/// The order the comparator touches the records in, which is what decides WHICH record a refusal
/// names.
///
/// The sort compares the second record against the first before anything else, so the second is
/// the first one asked for its mate's coordinate; after that each record is touched as it is
/// inserted, in file order.
pub fn touch_order(count: usize) -> Vec<usize> {
    match count {
        0 => Vec::new(),
        1 => vec![0],
        _ => {
            let mut order = vec![1, 0];
            order.extend(2..count);
            order
        }
    }
}

/// The refusal a duplicate sort answers a file with no mate cigars with.
///
/// `SAMUtils.getMateUnclippedStart` throws on the first record that needs a mate cigar and has
/// none, and the message carries the record as `SAMRecord.toString()` writes it. The space after
/// the colon is the unclipped-coordinate methods'; the mate-alignment-end method next to them
/// writes the same sentence WITHOUT it, which is a difference a reader would not invent.
pub fn mate_cigar_refusal(records: &[MateCigarCheck]) -> Option<String> {
    mate_cigar_refusal_in_order(records, &touch_order(records.len()))
}

/// The same refusal, for a caller that knows its own touch order.
///
/// `SortSam`'s order is the `SortingCollection`'s, which compares the second record against the
/// first and so names the second. `MergeSamFiles` reaches the same throw through
/// `MergingSamRecordIterator`, which touches each stream's records in file order and therefore
/// names the first. The message is identical; which record it names is not, and only running both
/// against the reference says which is which.
pub fn mate_cigar_refusal_in_order(records: &[MateCigarCheck], order: &[usize]) -> Option<String> {
    for &index in order {
        let record = &records[index];
        if record.needs_mate_cigar() && record.mate_cigar.is_none() {
            return Some(format!(
                "Mate CIGAR (Tag MC) not found: {}",
                record.description()
            ));
        }
    }
    None
}

impl SortOrder {
    /// `SAMFileHeader.SortOrder.getSortOrder()`: the string written into the `@HD SO` field.
    pub fn name(self) -> &'static str {
        match self {
            SortOrder::Coordinate => "coordinate",
            SortOrder::Queryname => "queryname",
        }
    }

    pub fn comparator(self) -> fn(&BamRecord, &BamRecord) -> std::cmp::Ordering {
        match self {
            SortOrder::Coordinate => coordinate::compare,
            SortOrder::Queryname => query_name::compare,
        }
    }
}

/// `SortSam.doWork` for SAM input and output: set the sort order on the input header, sort the
/// records, and write. The header is otherwise the input header, byte for byte.
pub fn sort_sam(input_sam: &str, order: SortOrder) -> Result<String, ParseError> {
    let (mut header, mut records) = read_sam(input_sam)?;
    header.set_sort_order(order.name());
    // A stable sort so equal records keep input order (decision 0021).
    sort_records(&mut records, order.comparator())
        .expect("the conformance inputs are ordered by the comparator");
    Ok(write_sam(&header, &records).expect("records that parsed re-encode as SAM text"))
}

/// `SortSam.doWork` for SAM input and **BAM** output: the same sort, written as a BAM through
/// htsjdk-rs's byte-identical `BamWriter`. The returned bytes are the whole BAM file. Byte-identical
/// to Picard run with `USE_JDK_DEFLATER=true` (the BGZF blocks come from the port's zlib writer);
/// Picard's default GKL deflater is a separate surface.
pub fn sort_sam_to_bam(input_sam: &str, order: SortOrder) -> Result<Vec<u8>, ParseError> {
    let (mut header, mut records) = read_sam(input_sam)?;
    header.set_sort_order(order.name());
    sort_records(&mut records, order.comparator())
        .expect("the conformance inputs are ordered by the comparator");

    let mut writer =
        crate::output::bam_writer(Vec::new(), &header).expect("in-memory BAM writer never fails");
    for rec in &records {
        writer
            .write(rec)
            .expect("records that parsed re-encode as BAM");
    }
    Ok(writer
        .finish()
        .expect("in-memory BAM writer never fails to finish"))
}

use encoded::Encoded;

pub mod encoded;
pub mod runs;

/// `SortingCollection`'s default `maxRecordsInRam`, which is `MAX_RECORDS_IN_RAM`'s.
pub const DEFAULT_MAX_RECORDS_IN_RAM: usize = 500_000;

/// How many runs are merged at once. htsjdk opens every run together and fails on a file-descriptor
/// limit a whole genome reaches; merging consecutive runs into one first writes the same records
/// in the same order, since the merge is stable and breaks ties by run. Up to this many runs less
/// one stay open per level: 255 below 256 runs, 510 below 65,536, 765 below 16.7 million.
const MAX_OPEN_RUNS: usize = 256;

/// Merges the last [`MAX_OPEN_RUNS`] runs into one a level up whenever they are all of one level,
/// as a counter carries: each record is rewritten once per level (log base 256 of the runs), not
/// once per 256 runs, and the runs stay in input order.
fn carry<R>(
    runs: &mut Vec<(u32, R)>,
    mut merge: impl FnMut(Vec<R>) -> io::Result<R>,
) -> io::Result<()> {
    while let Some(tail) = runs.len().checked_sub(MAX_OPEN_RUNS) {
        let level = runs[tail].0;
        // Levels never rise along the runs, so the oldest of the tail decides.
        if runs[runs.len() - 1].0 != level {
            break;
        }
        let merged = merge(runs.drain(tail..).map(|(_, run)| run).collect())?;
        runs.push((level + 1, merged));
    }
    Ok(())
}

type Compare = fn(&BamRecord, &BamRecord) -> Ordering;

/// Whether a record with these flags can make `SAMRecordQueryNameComparator` intransitive: paired,
/// and flagged both first and second of pair or neither.
pub fn orders_loosely(flags: u16) -> bool {
    const PAIRED: u16 = 0x1;
    const FIRST: u16 = 0x40;
    const SECOND: u16 = 0x80;
    flags & PAIRED != 0 && (flags & FIRST != 0) == (flags & SECOND != 0)
}

/// The refusal for records the comparator cannot order. Picard sorts them, in an order that is its
/// sort algorithm's and not a specification's, or throws; that order is not ported (decision 0016).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct UnorderableRecords;

impl std::fmt::Display for UnorderableRecords {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(
            "picard-rs does not sort paired records flagged both or neither first and second of \
             pair under the queryname comparator, which cannot order them; Picard's order for them \
             depends on its sort algorithm and is not ported (decision 0016)",
        )
    }
}

impl std::error::Error for UnorderableRecords {}

impl From<UnorderableRecords> for std::io::Error {
    fn from(refused: UnorderableRecords) -> Self {
        std::io::Error::other(refused)
    }
}

/// `Arrays.parallelSort`, which is all a `SortingCollection` does to the records in RAM: any stable
/// sort while the comparator orders the records, and a refusal once it cannot.
pub fn sort_records(records: &mut [BamRecord], compare: Compare) -> Result<(), UnorderableRecords> {
    if let Some(loose) = records.iter().find(|record| orders_loosely(record.flags)) {
        if !orders_consistently(loose, compare) {
            return Err(UnorderableRecords);
        }
    }
    records.sort_by(compare);
    Ok(())
}

/// Whether `compare` orders `record` consistently against itself and against copies of it flagged
/// only first and only second of pair. The coordinate comparator does. The queryname comparator puts
/// a record flagged both before itself, and finds one flagged neither equal to both copies while
/// the copies differ.
fn orders_consistently(record: &BamRecord, compare: Compare) -> bool {
    let (mut first, mut second) = (record.clone(), record.clone());
    first.flags = (record.flags & !0xc0) | 0x40;
    second.flags = (record.flags & !0xc0) | 0x80;
    let reflexive = compare(record, record) == Ordering::Equal;
    let equal_through_record =
        compare(&first, record) == Ordering::Equal && compare(record, &second) == Ordering::Equal;
    reflexive && !(equal_through_record && compare(&first, &second) != Ordering::Equal)
}

/// htsjdk's `SortingCollection` of records, spilling to disk as `BAMRecordCodec` encodes them.
pub struct SortingCollection {
    compare: Compare,
    max_records_in_ram: usize,
    tmp_dir: PathBuf,
    ram: Vec<BamRecord>,
    /// The runs on disk, in input order, each with how many merges it has been through.
    runs: Vec<(u32, File)>,
}

/// `MAX_RECORDS_IN_RAM` and `TMP_DIR` as the command line has them.
pub fn sorting_args(args: &[String]) -> Result<(usize, PathBuf), String> {
    let max_records_in_ram = match crate::args::arg(args, "MAX_RECORDS_IN_RAM=") {
        Some(value) => value
            .parse()
            .map_err(|_| format!("MAX_RECORDS_IN_RAM is not an integer: {value}"))?,
        None => DEFAULT_MAX_RECORDS_IN_RAM,
    };
    Ok((max_records_in_ram, tmp_dir(args)))
}

/// `TMP_DIR`, or the system's.
// shortcut: the first TMP_DIR only, where htsjdk picks the one with the most free space.
pub fn tmp_dir(args: &[String]) -> PathBuf {
    crate::args::arg(args, "TMP_DIR=").map_or_else(std::env::temp_dir, PathBuf::from)
}

impl SortingCollection {
    pub fn new(compare: Compare, max_records_in_ram: usize, tmp_dir: PathBuf) -> Self {
        SortingCollection {
            compare,
            max_records_in_ram: max_records_in_ram.max(1),
            tmp_dir,
            ram: Vec::new(),
            runs: Vec::new(),
        }
    }

    /// `add`: spill first when the buffer is already full, as htsjdk does.
    pub fn add(&mut self, record: BamRecord) -> io::Result<()> {
        if self.ram.len() == self.max_records_in_ram {
            self.spill()?;
        }
        self.ram.push(record);
        Ok(())
    }

    /// How many runs have gone to disk.
    pub fn spills(&self) -> usize {
        self.runs.len()
    }

    fn spill(&mut self) -> io::Result<()> {
        // Stable, so equal records keep input order within a run (decision 0021).
        sort_records(&mut self.ram, self.compare)?;
        let run = write_run(&self.tmp_dir, self.ram.drain(..).map(Ok))?;
        self.runs.push((0, run));
        let (compare, tmp_dir) = (self.compare, &self.tmp_dir);
        carry(&mut self.runs, |runs| {
            write_run(tmp_dir, Merge::new(compare, runs)?)
        })
    }

    /// `doneAdding` and `iterator`: the records in order, from RAM when nothing spilled.
    pub fn into_sorted(mut self) -> io::Result<Sorted> {
        if self.runs.is_empty() {
            sort_records(&mut self.ram, self.compare)?;
            return Ok(Sorted::Ram(self.ram.into_iter()));
        }
        if !self.ram.is_empty() {
            self.spill()?;
        }
        let runs = self.runs.into_iter().map(|(_, file)| file).collect();
        Ok(Sorted::Merge(Merge::new(self.compare, runs)?))
    }
}

/// Writes records to a fresh file in `dir`, unlinked at once so nothing is left behind, and
/// rewound for reading.
fn write_run(dir: &Path, records: impl Iterator<Item = io::Result<BamRecord>>) -> io::Result<File> {
    static NEXT: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
    let n = NEXT.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    let path = dir.join(format!("sortingcollection.{}.{n}.tmp", std::process::id()));
    let file = File::options()
        .read(true)
        .write(true)
        .create_new(true)
        .open(&path)?;
    // shortcut: unlinking an open file keeps it readable on Unix only; Windows is not a target.
    std::fs::remove_file(&path)?;
    let mut out = BufWriter::new(file);
    let mut bytes = Vec::new();
    for record in records {
        bytes.clear();
        record?
            .encode_into(&mut bytes)
            .map_err(|e| io::Error::other(format!("{e:?}")))?;
        out.write_all(&bytes)?;
    }
    let mut file = out.into_inner().map_err(|e| e.into_error())?;
    file.seek(SeekFrom::Start(0))?;
    Ok(file)
}

/// One spilled run, read back record by record.
struct Run {
    reader: BufReader<File>,
    bytes: Vec<u8>,
}

impl Iterator for Run {
    type Item = io::Result<BamRecord>;

    fn next(&mut self) -> Option<io::Result<BamRecord>> {
        match self.reader.fill_buf() {
            Ok([]) => return None,
            Ok(_) => {}
            Err(e) => return Some(Err(e)),
        }
        let read = (|| {
            let mut size = [0u8; 4];
            self.reader.read_exact(&mut size)?;
            self.bytes.clear();
            self.bytes.extend_from_slice(&size);
            let size = i32::from_le_bytes(size) as usize;
            self.bytes.resize(4 + size, 0);
            self.reader.read_exact(&mut self.bytes[4..])?;
            decoded(&self.bytes)
        })();
        Some(read)
    }
}

/// The next record of one run, ordered so the heap's top is the least record, and of equal
/// records the one from the earliest run: `MergingIterator`'s tie-break.
struct Head {
    record: BamRecord,
    run: usize,
    compare: Compare,
}

impl Ord for Head {
    fn cmp(&self, other: &Self) -> Ordering {
        (self.compare)(&other.record, &self.record).then(other.run.cmp(&self.run))
    }
}

impl PartialOrd for Head {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl PartialEq for Head {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == Ordering::Equal
    }
}

impl Eq for Head {}

/// A k-way merge of sorted runs.
pub struct Merge {
    compare: Compare,
    runs: Vec<Run>,
    heap: BinaryHeap<Head>,
}

impl Merge {
    fn new(compare: Compare, files: Vec<File>) -> io::Result<Merge> {
        let mut merge = Merge {
            compare,
            runs: files
                .into_iter()
                .map(|file| Run {
                    reader: BufReader::new(file),
                    bytes: Vec::new(),
                })
                .collect(),
            heap: BinaryHeap::new(),
        };
        for run in 0..merge.runs.len() {
            merge.refill(run)?;
        }
        Ok(merge)
    }

    fn refill(&mut self, run: usize) -> io::Result<()> {
        if let Some(record) = self.runs[run].next() {
            self.heap.push(Head {
                record: record?,
                run,
                compare: self.compare,
            });
        }
        Ok(())
    }
}

impl Iterator for Merge {
    type Item = io::Result<BamRecord>;

    fn next(&mut self) -> Option<io::Result<BamRecord>> {
        let head = self.heap.pop()?;
        Some(self.refill(head.run).map(|()| head.record))
    }
}

/// The records of a [`SortingCollection`], in order.
pub enum Sorted {
    Ram(std::vec::IntoIter<BamRecord>),
    Merge(Merge),
}

impl Iterator for Sorted {
    type Item = io::Result<BamRecord>;

    fn next(&mut self) -> Option<io::Result<BamRecord>> {
        match self {
            Sorted::Ram(records) => records.next().map(Ok),
            Sorted::Merge(merge) => merge.next(),
        }
    }
}

/// The `SortingCollection` of a tool whose writer sorts what it is handed (`presorted=false`), or
/// that groups its records by name before it writes them.
pub enum Sorting {
    /// For a BAM, the records as it holds them, and its references' lengths.
    Encoded(runs::SortingCollection, Vec<i32>),
    /// For SAM text or a CRAM: BAM does not hold every record they do.
    Decoded(SortingCollection),
}

impl Sorting {
    /// For records to be written to `output` under `header`.
    pub fn new(
        order: SortOrder,
        output: &str,
        header: &htsjdk_bam::header::SamHeader,
        (max_records_in_ram, tmp_dir): (usize, PathBuf),
    ) -> Sorting {
        if output.ends_with(".sam") || crate::cram_output::is_cram(output) {
            let compare = order.comparator();
            return Sorting::Decoded(SortingCollection::new(compare, max_records_in_ram, tmp_dir));
        }
        Sorting::Encoded(
            runs::SortingCollection::new(order, max_records_in_ram, tmp_dir),
            header.sequences.iter().map(|s| s.length).collect(),
        )
    }

    pub fn add(&mut self, record: BamRecord) -> io::Result<()> {
        self.add_giving_back(record).map(drop)
    }

    /// [`Self::add`], and `record` again where the collection holds it in another form.
    pub fn add_giving_back(&mut self, record: BamRecord) -> io::Result<Option<BamRecord>> {
        match self {
            Sorting::Encoded(sorting, lengths) => {
                add_encoded(sorting, lengths, &record).map(|()| Some(record))
            }
            Sorting::Decoded(sorting) => sorting.add(record).map(|()| None),
        }
    }

    /// [`crate::stream_output::Output::takes_encoded`], of the output these are for.
    pub fn takes_encoded(&self) -> bool {
        match self {
            Sorting::Encoded(_, lengths) => {
                !lengths.iter().copied().any(encoded::too_long_for_a_bin)
            }
            Sorting::Decoded(_) => false,
        }
    }

    /// [`Self::add`] of the record [`crate::stream_output::Output::write_edited`] writes. `HI` is
    /// one of the tags to keep for it: the order by name reads it.
    pub fn add_edited(&mut self, read: &mut AsRead, edits: &[TagEdit]) -> io::Result<()> {
        if let (Some(bytes), true) = (read.bytes, self.takes_encoded()) {
            let Sorting::Encoded(sorting, _) = self else {
                unreachable!("it takes encoded records");
            };
            if sorting.add_edited(bytes, read.record, edits)? {
                return Ok(());
            }
        }
        let mut whole = read.take_whole();
        crate::bam_edit::edit(&mut whole, edits);
        self.add(whole)
    }

    /// Hands every one of `records` to `edit`, which adds it in some form, or does not, and what
    /// else there is to know of it into a state that was `new`; it adds one record for each at most.
    /// The records in order are the same whether they are all handed to one state in turn, or shared
    /// out among threads, each with a state of its own, where they are all plain. Nothing is to be
    /// added before.
    pub fn pour<S: Clone + Send + Sync>(
        mut self,
        records: Records,
        new: S,
        edit: impl Fn(&mut S, &mut AsRead, &mut dyn Put) -> Result<(), Box<dyn std::error::Error>>
            + Sync,
    ) -> Result<(SortedRecords, Vec<S>), Box<dyn std::error::Error>> {
        let mut state = new.clone();
        let records = match self.pour_shared(records, new, &edit) {
            Ok(poured) => return Ok(poured?),
            Err(records) => records,
        };
        let mut records = records.lend_encoded(self.takes_encoded());
        while let Some(mut read) = records.next_encoded() {
            edit(&mut state, &mut read, &mut self)?;
        }
        Ok((self.into_sorted()?, vec![state]))
    }

    /// [`Self::pour`] where the records can be shared out, or all of them back.
    pub fn pour_shared<S: Clone + Send + Sync>(
        &self,
        records: Records,
        new: S,
        edit: impl Fn(&mut S, &mut AsRead, &mut dyn Put) -> Result<(), Box<dyn std::error::Error>>
            + Sync,
    ) -> Result<io::Result<(SortedRecords, Vec<S>)>, Records> {
        let Sorting::Encoded(sorting, lengths) = self else {
            return Err(records);
        };
        let poured = sorting.pour(records, lengths, new, edit)?;
        Ok(poured.map(|(sorted, states)| (SortedRecords::Encoded(sorted), states)))
    }

    /// [`Self::pour`] of several inputs, the records of each after those of the ones before it:
    /// `open` gives those of an input, more than once maybe, and `edit` is told which it is.
    pub fn pour_all<S: Clone + Send + Sync>(
        mut self,
        inputs: usize,
        open: impl Fn(usize) -> Result<Records, Box<dyn std::error::Error>>,
        new: S,
        edit: impl Fn(usize, &mut S, &mut AsRead, &mut dyn Put) -> Result<(), Box<dyn std::error::Error>>
            + Sync,
    ) -> Result<SortedRecords, Box<dyn std::error::Error>> {
        if let Sorting::Encoded(sorting, lengths) = &self {
            if let Some(sorted) = sorting.pour_all(inputs, &open, lengths, new.clone(), &edit)? {
                return Ok(SortedRecords::Encoded(sorted));
            }
        }
        let mut state = new;
        for input in 0..inputs {
            let mut records = open(input)?.lend_encoded(self.takes_encoded());
            while let Some(mut read) = records.next_encoded() {
                edit(input, &mut state, &mut read, &mut self)?;
            }
        }
        Ok(self.into_sorted()?)
    }

    /// The records that `put` adds for each of the pieces that `next` gives with their numbers, from
    /// zero on, until it has no more, on several threads; equal ones are in the order of the pieces.
    /// `None` where any of that fails, or this takes no encoded record.
    pub fn fill<P: Default>(
        &self,
        next: impl Fn(&mut P) -> Option<Option<u64>> + Sync,
        put: impl Fn(&mut P, u64, &mut dyn Put) -> Option<()> + Sync,
    ) -> Option<io::Result<SortedRecords>> {
        let Sorting::Encoded(sorting, lengths) = self else {
            return None;
        };
        if !self.takes_encoded() {
            return None;
        }
        let filled = runs::fill(sorting, lengths, next, put)?;
        Some(filled.map(SortedRecords::Encoded))
    }

    pub fn into_sorted(self) -> io::Result<SortedRecords> {
        Ok(match self {
            Sorting::Encoded(sorting, _) => SortedRecords::Encoded(sorting.into_sorted()?),
            Sorting::Decoded(sorting) => SortedRecords::Decoded(sorting.into_sorted()?),
        })
    }
}

fn add_encoded(
    sorting: &mut runs::SortingCollection,
    lengths: &[i32],
    record: &BamRecord,
) -> io::Result<()> {
    let bin_zero = encoded::bin_zero(lengths, record.reference_index);
    sorting.add(record, bin_zero).map_err(|e| match e {
        WriteError::Io(e) => e,
        e => io::Error::other(format!("{e:?}")),
    })
}

impl Put for Sorting {
    fn put(&mut self, record: &BamRecord) -> Result<(), Box<dyn std::error::Error>> {
        match self {
            Sorting::Encoded(sorting, lengths) => add_encoded(sorting, lengths, record)?,
            Sorting::Decoded(sorting) => sorting.add(record.clone())?,
        }
        Ok(())
    }

    fn put_edited(
        &mut self,
        read: &mut AsRead,
        edits: &[TagEdit],
    ) -> Result<(), Box<dyn std::error::Error>> {
        Ok(self.add_edited(read, edits)?)
    }
}

/// The records of a [`Sorting`], in order.
pub enum SortedRecords {
    Encoded(runs::Sorted),
    Decoded(Sorted),
}

/// Changes made to records on their way: the next one is read over the one it is given.
pub trait EditSorted:
    Fn(&mut dyn FnMut(&mut Kept) -> io::Result<bool>, &mut dyn Put) -> Edited<()> + Sync
{
}

impl<F> EditSorted for F where
    F: Fn(&mut dyn FnMut(&mut Kept) -> io::Result<bool>, &mut dyn Put) -> Edited<()> + Sync
{
}

type Edited<T> = Result<T, Box<dyn std::error::Error>>;

/// `record` over `kept`, as [`SortedRecords::next_over`] has it, and whether there is one.
fn over(record: Option<Encoded>, kept: &mut Kept) -> io::Result<bool> {
    let Some(record) = record else {
        return Ok(false);
    };
    if !kept.read_outline(record.bytes) {
        *kept = record.decoded()?.into();
    }
    Ok(true)
}

impl SortedRecords {
    /// The next record, over `kept`: with its bytes, and its fixed fields, name and CIGAR alone, or
    /// whole. `false` at the end.
    pub fn next_over(&mut self, kept: &mut Kept) -> io::Result<bool> {
        match self {
            SortedRecords::Encoded(sorted) => over(sorted.next_encoded()?, kept),
            SortedRecords::Decoded(sorted) => {
                let record = sorted.next().transpose()?;
                Ok(record.map(|record| *kept = record.into()).is_some())
            }
        }
    }

    /// Hands `edit` the records to be put in `out` after the changes it makes; it is given the next
    /// one over the last with each call of its first argument, `false` at the end. It may be given a
    /// part of them, where they are sorted by name one that no name is only partly in, on one of
    /// several threads, and once more, all of them in turn, where one of those answers with an error.
    pub fn edit_into(mut self, out: &mut Output, edit: impl EditSorted) -> Edited<()> {
        if let (SortedRecords::Encoded(sorted), true) = (&self, out.takes_encoded()) {
            let parts = sorted.parts(sorted.order == SortOrder::Queryname)?;
            let edited = out.fill(numbered(parts.len()), |_, at, out| {
                let mut part = parts.part(at as usize).ok()?;
                edit(&mut |kept| over(part.next_encoded()?, kept), out).ok()
            });
            if edited? {
                return Ok(());
            }
        }
        edit(&mut |kept| self.next_over(kept), out)
    }

    /// [`Self::edit_into`] another order.
    pub fn edit_into_order(mut self, mut to: Sorting, edit: impl EditSorted) -> Edited<Self> {
        if let SortedRecords::Encoded(sorted) = &self {
            let parts = sorted.parts(sorted.order == SortOrder::Queryname)?;
            let edited = to.fill(numbered(parts.len()), |_, at, to| {
                let mut part = parts.part(at as usize).ok()?;
                edit(&mut |kept| over(part.next_encoded()?, kept), to).ok()
            });
            if let Some(sorted) = edited {
                return Ok(sorted?);
            }
        }
        edit(&mut |kept| self.next_over(kept), &mut to)?;
        Ok(to.into_sorted()?)
    }

    /// Writes the records to the output they were sorted for.
    pub fn write_to(
        self,
        out: &mut crate::stream_output::Output,
    ) -> Result<(), Box<dyn std::error::Error>> {
        match self {
            SortedRecords::Encoded(sorted) => out.write_sorted(sorted)?,
            SortedRecords::Decoded(sorted) => {
                for record in sorted {
                    out.write(&record?)?;
                }
            }
        }
        Ok(())
    }
}

impl Iterator for SortedRecords {
    type Item = io::Result<BamRecord>;

    fn next(&mut self) -> Option<io::Result<BamRecord>> {
        match self {
            SortedRecords::Encoded(sorted) => {
                let encoded = sorted.next_encoded().transpose()?;
                Some(encoded.and_then(|encoded| decoded(encoded.bytes)))
            }
            SortedRecords::Decoded(sorted) => sorted.next(),
        }
    }
}

/// A record out of the bytes a collection keeps it in.
fn decoded(bytes: &[u8]) -> io::Result<BamRecord> {
    match BamRecord::decode(bytes) {
        Ok(Some((record, _))) => Ok(record),
        other => Err(io::Error::other(format!("spilled record: {other:?}"))),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Sorts through a collection holding `max` records at most.
    fn sorted_names(sam: &str, order: SortOrder, max: usize) -> (Vec<Vec<u8>>, usize) {
        let (_, records) = read_sam(sam).unwrap();
        let mut sorting = SortingCollection::new(order.comparator(), max, std::env::temp_dir());
        for record in records {
            sorting.add(record).unwrap();
        }
        let spills = sorting.spills();
        let out = sorting
            .into_sorted()
            .unwrap()
            .map(|r| r.unwrap().encode().unwrap())
            .collect();
        (out, spills)
    }

    #[test]
    fn a_spilled_sort_writes_what_the_in_memory_sort_writes() {
        // Equal under both comparators except for the tag, so only stability orders them.
        let mut sam = String::from("@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:1000\n");
        for i in 0..300 {
            let name = ["b", "a", "c"][i % 3];
            let pos = [500, 100, 300, 100][i % 4];
            sam.push_str(&format!(
                "{name}\t0\tchr1\t{pos}\t60\t4M\t*\t0\t0\tACGT\tIIII\tXI:i:{i}\n"
            ));
        }
        for order in [SortOrder::Coordinate, SortOrder::Queryname] {
            let (whole, none) = sorted_names(&sam, order, DEFAULT_MAX_RECORDS_IN_RAM);
            assert_eq!(none, 0);
            for max in [2, 7, 299, 300] {
                let (spilled, spills) = sorted_names(&sam, order, max);
                assert_eq!(spills, 300usize.div_ceil(max) - 1, "max {max}");
                assert_eq!(spilled, whole, "{order:?} with MAX_RECORDS_IN_RAM={max}");
            }
        }
    }

    #[test]
    fn runs_carry_a_level_up_in_input_order() {
        // Each run is the input positions it holds; a merge of consecutive runs concatenates them.
        let n = MAX_OPEN_RUNS * MAX_OPEN_RUNS * 2 + 7;
        let (mut runs, mut rewritten, mut most) = (Vec::new(), 0, 0);
        for i in 0..n {
            runs.push((0, vec![i]));
            carry(&mut runs, |group: Vec<Vec<usize>>| {
                assert_eq!(group.len(), MAX_OPEN_RUNS);
                let merged: Vec<usize> = group.concat();
                rewritten += merged.len();
                Ok(merged)
            })
            .unwrap();
            most = most.max(runs.len());
        }
        let levels: Vec<u32> = runs.iter().map(|(level, _)| *level).collect();
        assert!(levels.windows(2).all(|w| w[0] >= w[1]), "{levels:?}");
        assert_eq!(levels.iter().filter(|&&l| l == 2).count(), 2);
        assert_eq!(
            runs.into_iter()
                .flat_map(|(_, run)| run)
                .collect::<Vec<_>>(),
            (0..n).collect::<Vec<_>>()
        );
        // Every record rewritten once per level it climbed, never once per 256 runs.
        assert_eq!(rewritten, 2 * MAX_OPEN_RUNS * MAX_OPEN_RUNS * 2);
        assert!(most <= MAX_OPEN_RUNS * 2, "{most}");
    }

    #[test]
    fn more_runs_than_can_be_open_merge_in_order() {
        let mut sam = String::from("@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:1000\n");
        for i in 0..(MAX_OPEN_RUNS * 2 + 5) {
            let pos = 1 + (i * 37) % 11;
            sam.push_str(&format!(
                "r\t0\tchr1\t{pos}\t60\t4M\t*\t0\t0\tACGT\tIIII\tXI:i:{i}\n"
            ));
        }
        let (whole, _) = sorted_names(&sam, SortOrder::Coordinate, DEFAULT_MAX_RECORDS_IN_RAM);
        let (spilled, _) = sorted_names(&sam, SortOrder::Coordinate, 1);
        assert_eq!(spilled, whole);
    }

    const INPUT: &str = "@HD\tVN:1.6\tSO:unsorted\n\
        @SQ\tSN:chr1\tLN:1000\n\
        @SQ\tSN:chr2\tLN:1000\n\
        r3\t0\tchr1\t500\t60\t4M\t*\t0\t0\tACGT\tIIII\n\
        r1\t0\tchr2\t100\t60\t4M\t*\t0\t0\tACGT\tIIII\n\
        r2\t0\tchr1\t100\t60\t4M\t*\t0\t0\tACGT\tIIII\n";

    fn body(sam: &str) -> Vec<String> {
        sam.lines()
            .filter(|l| !l.starts_with('@'))
            .map(|l| l.split('\t').next().unwrap().to_string())
            .collect()
    }

    #[test]
    fn coordinate_sorts_by_reference_then_position() {
        let out = sort_sam(INPUT, SortOrder::Coordinate).unwrap();
        assert!(out.contains("@HD\tVN:1.6\tSO:coordinate"));
        // chr1:100 (r2), chr1:500 (r3), then chr2:100 (r1).
        assert_eq!(body(&out), ["r2", "r3", "r1"]);
    }

    #[test]
    fn queryname_sorts_by_name() {
        let out = sort_sam(INPUT, SortOrder::Queryname).unwrap();
        assert!(out.contains("@HD\tVN:1.6\tSO:queryname"));
        assert_eq!(body(&out), ["r1", "r2", "r3"]);
    }

    #[test]
    fn only_the_sort_order_field_of_the_header_changes() {
        let out = sort_sam(INPUT, SortOrder::Coordinate).unwrap();
        // The sequence dictionary is preserved verbatim and in order.
        assert!(out.contains("@SQ\tSN:chr1\tLN:1000\n@SQ\tSN:chr2\tLN:1000"));
    }
}
