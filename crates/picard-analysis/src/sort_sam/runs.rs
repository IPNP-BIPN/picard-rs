//! The records of a sort as [`super::encoded`] holds them, in RAM and in the runs on disk.
//!
//! Whoever adds records, one thread or all of them, fills a batch of its own, sorts it and writes it
//! to a run: the records go there, and from there to the output, as they are, each after the little
//! that its bytes do not say ([`BEFORE`]). The runs are merged a part at a time, a part being what
//! falls between two records of the sort, so that every thread merges and each gives a stretch of
//! the output.
//!
//! Records that compare equal keep the order they were added in (decision 0021), which the number
//! each goes with says, whatever batch and run it was in.

use std::cmp::Ordering;
use std::fs::File;
use std::io;
use std::os::unix::fs::FileExt;
use std::path::{Path, PathBuf};
use std::sync::atomic::{self, AtomicUsize};
use std::sync::{Arc, Mutex, PoisonError};

use htsjdk_bam::header::SamHeader;
use htsjdk_bam::record::{BamRecord, EncodeError};
use htsjdk_bam::tag::{Tag, TagValue};
use htsjdk_bam::writer::WriteError;
use rayon::prelude::*;

use super::encoded::{too_long_for_a_bin, Encoded, NAME_AT, NAME_LENGTH_AT};
use super::SortOrder;
use crate::bam_edit::{edit, Editor, TagEdit};
use crate::bam_pieces::{numbered, on_threads, Work};
use crate::bam_stream::{cores, AsRead, Input, Records};
use crate::rewrite::Put;

/// How many bytes of records one batch takes before it is written, if `MAX_RECORDS_IN_RAM` has not
/// had it written before: where the runs end changes nothing that is written, and a batch that a
/// core's caches nearly hold sorts faster than one they do not. All the threads' batches together
/// take [`ALL_BATCHES`].
const BATCH: usize = 32 << 20;
const ALL_BATCHES: usize = 192 << 20;

/// The most that stays in RAM of a sort whose batches were never full.
const IN_RAM: usize = 64 << 20;

/// How many runs there are at most of each level, all threads' together, before they are merged into
/// one of the next: each record is then written once more a level.
const RUNS: usize = 1024;

/// How far apart the records are that a run can be read from, in a run that no merge made. They are
/// four times as far for each merge it has been through.
const MARK: u64 = 16 << 10;

/// How much of a run is read at a time, and how much is merged at once: these many bytes for each
/// thread, or what reading that little of every run takes.
const READ: usize = 8 << 10;
const PART: usize = if cfg!(test) { 64 << 10 } else { 4 << 20 };

/// What there is before each record: whether it has an `HI`, that, the alignment end, and its place
/// among the records added.
const BEFORE: usize = 21;

/// Appends a record's [`BEFORE`] to `out`, and returns where.
fn push_before(record: &BamRecord, number: u64, out: &mut Vec<u8>) -> usize {
    let at = out.len();
    let hit = match record.tags.find(Tag::new(b"HI")).as_deref() {
        Some(TagValue::Int(hit)) => Some(*hit),
        _ => None,
    };
    out.push(u8::from(hit.is_some()));
    out.extend_from_slice(&hit.unwrap_or(0).to_le_bytes());
    out.extend_from_slice(&record.alignment_end().to_le_bytes());
    out.extend_from_slice(&number.to_le_bytes());
    at
}

/// How long the first record of `stored` is with what is before it, where enough of it is there.
fn length(stored: &[u8]) -> Option<usize> {
    let size = stored.get(BEFORE..BEFORE + 4)?;
    let size = i32::from_le_bytes(size.try_into().expect("four bytes"));
    Some(BEFORE + 4 + size as usize)
}

/// One record of those stored, or as much of it as the comparators look at.
fn view(stored: &[u8]) -> Encoded<'_> {
    let (before, bytes) = stored.split_at(BEFORE);
    let hit = i64::from_le_bytes(before[1..9].try_into().expect("eight bytes"));
    Encoded {
        bytes,
        hit: (before[0] != 0).then_some(hit),
        end: i32::from_le_bytes(before[9..13].try_into().expect("four bytes")),
    }
}

fn compare(order: SortOrder, a: &[u8], b: &[u8]) -> Ordering {
    let number = |stored: &[u8]| {
        let number = stored[13..BEFORE].try_into().expect("eight bytes");
        u64::from_le_bytes(number)
    };
    let records = order.compare_encoded(&view(a), &view(b));
    records.then_with(|| number(a).cmp(&number(b)))
}

/// Where a record of the batch starts, and its [`SortOrder::key`] once the batch is sorted.
struct Entry {
    key: u64,
    at: u32,
}

/// The records that one thread holds in RAM.
#[derive(Default)]
struct Batch {
    stored: Vec<u8>,
    entries: Vec<Entry>,
}

impl Batch {
    fn record(&self, entry: &Entry) -> &[u8] {
        let from = &self.stored[entry.at as usize..];
        &from[..length(from).expect("a whole record")]
    }

    /// Enters the record put at `at`, the last one.
    fn enter(&mut self, at: usize) {
        let at = u32::try_from(at).expect("a batch is written long before");
        self.entries.push(Entry { key: 0, at });
    }

    /// Sorts the entries, and says what every name begins with if they went by name.
    fn sort(&mut self, order: SortOrder) -> io::Result<Vec<u8>> {
        let mut entries = std::mem::take(&mut self.entries);
        let mut names = Vec::new();
        if order == SortOrder::Queryname {
            if let Some(first) = entries.first() {
                names.extend_from_slice(view(self.record(first)).read_name());
            }
            for entry in &entries {
                let record = view(self.record(entry));
                // The queryname comparator cannot order these records (decision 0016).
                if super::orders_loosely(record.flags()) {
                    return Err(super::UnorderableRecords.into());
                }
                names.truncate(shared_prefix(&names, record.read_name()));
            }
        }
        for entry in &mut entries {
            entry.key = order.key(&view(self.record(entry)), names.len());
        }
        // No two are equal.
        entries.sort_unstable_by(|a, b| {
            (a.key.cmp(&b.key)).then_with(|| compare(order, self.record(a), self.record(b)))
        });
        self.entries = entries;
        Ok(names)
    }

    /// Moves the records to `out`, in order.
    fn write(&mut self, order: SortOrder, mut out: RunWriter) -> io::Result<Run> {
        let names = self.sort(order)?;
        for entry in &self.entries {
            out.push(self.record(entry))?;
        }
        self.stored.clear();
        self.entries.clear();
        out.finish(names)
    }
}

/// Where the records of runs are.
#[derive(Clone)]
enum Store {
    File(Arc<File>),
    Ram(Arc<Vec<u8>>),
}

impl Store {
    fn read(&self, out: &mut [u8], at: u64) -> io::Result<()> {
        match self {
            Store::File(file) => file.read_exact_at(out, at),
            Store::Ram(stored) => {
                out.copy_from_slice(&stored[at as usize..][..out.len()]);
                Ok(())
            }
        }
    }
}

/// Records in order, one after the other.
struct Run {
    store: Store,
    from: u64,
    to: u64,
    /// Where some of its records are, the first being one, `every` so many bytes.
    marks: Vec<u64>,
    every: u64,
    /// What all of its names begin with.
    names: Vec<u8>,
}

impl Run {
    /// As much as the comparators look at of the record at `at`.
    fn head(&self, at: u64) -> io::Result<Box<[u8]>> {
        const NAME: usize = BEFORE + NAME_AT;
        let mut head = [0; NAME + u8::MAX as usize];
        let length = head.len().min((self.to - at) as usize);
        self.store.read(&mut head[..length], at)?;
        let length = NAME + usize::from(head[BEFORE + NAME_LENGTH_AT]);
        Ok(Box::from(&head[..length]))
    }
}

/// How much of a run is written at a time.
const WRITE: usize = 1 << 20;

/// A run being written, to a file or to RAM.
struct RunWriter {
    file: Option<Arc<File>>,
    from: u64,
    /// Where what is in the buffer goes.
    at: u64,
    buffer: Vec<u8>,
    marks: Vec<u64>,
    every: u64,
}

impl RunWriter {
    fn new(file: Option<Arc<File>>, from: u64, every: u64) -> RunWriter {
        RunWriter {
            buffer: Vec::with_capacity(file.as_ref().map_or(0, |_| WRITE + WRITE / 8)),
            file,
            from,
            at: from,
            marks: Vec::new(),
            every,
        }
    }

    fn push(&mut self, stored: &[u8]) -> io::Result<()> {
        let at = self.at + self.buffer.len() as u64;
        if self.marks.last().is_none_or(|last| at - last >= self.every) {
            self.marks.push(at);
        }
        self.buffer.extend_from_slice(stored);
        if self.buffer.len() >= WRITE {
            if let Some(file) = &self.file {
                file.write_all_at(&self.buffer, self.at)?;
                self.at += self.buffer.len() as u64;
                self.buffer.clear();
            }
        }
        Ok(())
    }

    fn finish(self, names: Vec<u8>) -> io::Result<Run> {
        let to = self.at + self.buffer.len() as u64;
        let store = match self.file {
            Some(file) => {
                file.write_all_at(&self.buffer, self.at)?;
                Store::File(file)
            }
            None => Store::Ram(Arc::new(self.buffer)),
        };
        Ok(Run {
            store,
            from: self.from,
            to,
            marks: self.marks,
            every: self.every,
            names,
        })
    }
}

/// A fresh file in `dir`, unlinked at once so nothing is left behind.
fn temporary(dir: &Path) -> io::Result<File> {
    static NEXT: AtomicUsize = AtomicUsize::new(0);
    let n = NEXT.fetch_add(1, atomic::Ordering::Relaxed);
    // Not the decoded collection's name: each counts its own runs, and both run in one test process.
    let name = format!("sortingcollection.encoded.{}.{n}.tmp", std::process::id());
    let path = dir.join(name);
    let file = File::options()
        .read(true)
        .write(true)
        .create_new(true)
        .open(&path)?;
    // shortcut: unlinking an open file keeps it readable on Unix only; Windows is not a target.
    std::fs::remove_file(&path)?;
    Ok(file)
}

/// The runs that one thread has written.
struct Spilled {
    order: SortOrder,
    dir: PathBuf,
    /// How many runs of a level are merged into one of the next.
    most: usize,
    levels: Vec<Level>,
}

/// Runs that have been through as many merges, one after the other in one file.
#[derive(Default)]
struct Level {
    file: Option<Arc<File>>,
    end: u64,
    runs: Vec<Run>,
}

impl Spilled {
    fn write(
        &mut self,
        level: usize,
        fill: impl FnOnce(RunWriter) -> io::Result<Run>,
    ) -> io::Result<()> {
        if self.levels.len() == level {
            self.levels.push(Level::default());
        }
        let Level { file, end, runs } = &mut self.levels[level];
        let file = match file {
            Some(file) => file,
            None => file.insert(Arc::new(temporary(&self.dir)?)),
        };
        let every = MARK << (2 * level);
        let run = fill(RunWriter::new(Some(Arc::clone(file)), *end, every))?;
        *end = run.to;
        runs.push(run);
        Ok(())
    }

    /// Writes the records of `batch`, which it empties, to a run.
    fn spill(&mut self, batch: &mut Batch) -> io::Result<()> {
        let order = self.order;
        self.write(0, |out| batch.write(order, out))?;
        let mut level = 0;
        while self.levels[level].runs.len() == self.most {
            // Their file goes with the last of them.
            let full = std::mem::take(&mut self.levels[level]).runs;
            level += 1;
            self.write(level, |mut out| {
                let mut merge = Merge::of(order, &full)?;
                while let Some((_, record)) = merge.next()? {
                    out.push(record)?;
                }
                out.finish(shared_names(&full))
            })?;
        }
        Ok(())
    }
}

/// htsjdk's `SortingCollection` of records, holding each as `BAMRecordCodec` encodes it rather
/// than decoded: the bytes are written to the runs and to the output as they are, so a record is
/// encoded once.
pub struct SortingCollection {
    order: SortOrder,
    max_records: usize,
    max_bytes: usize,
    /// The place of the next record among those added.
    number: u64,
    batch: Batch,
    /// What was written, and an empty batch to fill while the full one is; not while a thread has
    /// them. Once that has failed, why: a tool that then reads its input in turn asks once more.
    idle: Result<(Spilled, Batch), String>,
    writing: Option<Writing>,
    /// Whether it is one of several that threads fill, each of which writes its own runs.
    shared: bool,
    editor: Editor,
}

type Writing = std::thread::JoinHandle<io::Result<(Spilled, Batch)>>;

impl SortingCollection {
    pub fn new(order: SortOrder, max_records_in_ram: usize, tmp_dir: PathBuf) -> Self {
        SortingCollection {
            order,
            max_records: max_records_in_ram.max(1),
            max_bytes: BATCH,
            number: 0,
            batch: Batch::default(),
            idle: Ok((
                Spilled {
                    order,
                    dir: tmp_dir,
                    most: RUNS,
                    levels: Vec::new(),
                },
                Batch::default(),
            )),
            writing: None,
            shared: false,
            editor: Editor::default(),
        }
    }

    /// An empty one for one of as many threads as there are cores, to be put together again by
    /// [`Sorted::of`].
    pub(crate) fn share(&self) -> SortingCollection {
        let threads = cores();
        let (spilled, _) = self.idle.as_ref().expect("nothing has been added");
        let dir = spilled.dir.clone();
        let mut share = SortingCollection::new(self.order, self.max_records / threads, dir);
        share.max_bytes = BATCH.min(ALL_BATCHES / threads);
        share.shared = true;
        if let Ok((spilled, _)) = &mut share.idle {
            spilled.most = (RUNS / threads).max(16);
        }
        share
    }

    /// `add`. The record is encoded as `BamWriter::write` encodes it, with a bin of 0 where
    /// `bin_zero` says its reference is too long for one.
    pub fn add(&mut self, record: &BamRecord, bin_zero: bool) -> Result<(), WriteError> {
        self.room().map_err(WriteError::Io)?;
        let stored = &mut self.batch.stored;
        let at = push_before(record, self.number, stored);
        let encoded: Result<(), EncodeError> = crate::bam_edit::encode(record, bin_zero, stored);
        if let Err(error) = encoded {
            stored.truncate(at);
            return Err(WriteError::Encode(error));
        }
        self.batch.enter(at);
        self.number += 1;
        Ok(())
    }

    /// The next record added is the one with this number: equal ones are in the order of theirs.
    pub(crate) fn numbered(&mut self, number: u64) -> &mut Self {
        self.number = number;
        self
    }

    /// [`Self::add`] of the record [`Editor::write`] writes, or `false` where it writes none.
    pub fn add_edited(
        &mut self,
        bytes: &[u8],
        record: &BamRecord,
        edits: &[TagEdit],
    ) -> io::Result<bool> {
        self.room()?;
        let stored = &mut self.batch.stored;
        let at = push_before(record, self.number, stored);
        if !self.editor.write(bytes, record, edits, stored) {
            stored.truncate(at);
            return Ok(false);
        }
        self.batch.enter(at);
        self.number += 1;
        Ok(true)
    }

    /// Adds what is no record: `put` appends its bytes, which come after those of a record's fixed
    /// fields and its name. The coordinate order puts it at `place`, whose first number is not below
    /// 0, then by its name, then by its `number`, which no other has.
    pub(crate) fn add_placed(
        &mut self,
        (reference, position): (i32, i32),
        name: &[u8],
        number: u64,
        put: impl FnOnce(&mut Vec<u8>),
    ) -> io::Result<()> {
        self.room()?;
        let stored = &mut self.batch.stored;
        let at = stored.len();
        // With neither a hit nor an end, and all but the place and the name 0.
        stored.resize(at + BEFORE + NAME_AT, 0);
        stored[at + 13..at + BEFORE].copy_from_slice(&number.to_le_bytes());
        let record = at + BEFORE;
        stored[record + 4..record + 8].copy_from_slice(&reference.to_le_bytes());
        stored[record + 8..record + 12].copy_from_slice(&position.to_le_bytes());
        let length = u8::try_from(name.len() + 1).expect("a name as long as a record's");
        stored[record + NAME_LENGTH_AT] = length;
        stored.extend_from_slice(name);
        stored.push(0);
        put(stored);
        let size = stored.len() - record - 4;
        let size = i32::try_from(size).map_err(io::Error::other)?;
        stored[record..record + 4].copy_from_slice(&size.to_le_bytes());
        self.batch.enter(at);
        Ok(())
    }

    /// Makes room for the next record: spills first when the batch is already full, as htsjdk does.
    fn room(&mut self) -> io::Result<()> {
        // More than all but a few records take.
        const LAST: usize = 64 << 10;
        let Batch { stored, entries } = &self.batch;
        if entries.len() == self.max_records || stored.len() + LAST > self.max_bytes {
            self.spill()?;
        }
        if self.batch.stored.capacity() == 0 {
            self.batch.stored.reserve(self.max_bytes);
        }
        Ok(())
    }

    /// Writes the batch to a run, on a thread of its own while the next one fills, or on this one
    /// where every thread has a batch.
    fn spill(&mut self) -> io::Result<()> {
        // shortcut: an error writing a run is answered at the next spill or at the end, after more
        // records are read.
        let (mut spilled, spare) = self.written()?;
        if self.shared {
            let done = spilled.spill(&mut self.batch);
            done.inspect_err(|e| self.idle = Err(e.to_string()))?;
            self.idle = Ok((spilled, spare));
            return Ok(());
        }
        let mut full = std::mem::replace(&mut self.batch, spare);
        self.writing = Some(std::thread::spawn(move || {
            spilled.spill(&mut full)?;
            Ok((spilled, full))
        }));
        Ok(())
    }

    /// What [`Self::idle`] has, once it is there.
    fn written(&mut self) -> io::Result<(Spilled, Batch)> {
        let idle = std::mem::replace(&mut self.idle, Err(String::new()));
        let written = match self.writing.take() {
            Some(writing) => writing.join().expect("the run writer does not panic"),
            None => idle.map_err(io::Error::other),
        };
        written.inspect_err(|e| self.idle = Err(e.to_string()))
    }

    /// Whether any run has gone to disk.
    fn has_spilled(&self) -> bool {
        let idle = self.idle.as_ref();
        self.writing.is_some() || idle.is_ok_and(|(spilled, _)| !spilled.levels.is_empty())
    }

    /// All the runs, the last one in RAM or not.
    fn into_runs(mut self, last_in_ram: bool) -> io::Result<Vec<Run>> {
        let (mut spilled, _) = self.written()?;
        let mut last = None;
        if !self.batch.entries.is_empty() {
            if last_in_ram {
                let mut out = RunWriter::new(None, 0, MARK);
                out.buffer.reserve_exact(self.batch.stored.len());
                last = Some(self.batch.write(self.order, out)?);
            } else {
                spilled.spill(&mut self.batch)?;
            }
        }
        let runs = spilled.levels.into_iter().flat_map(|level| level.runs);
        Ok(runs.chain(last).collect())
    }

    /// `doneAdding` and `iterator`: the records in order.
    pub fn into_sorted(self) -> io::Result<Sorted> {
        Sorted::of(self.order, vec![self])
    }

    /// Hands every one of `records` to `edit`, which puts it here in some form, or does not, and
    /// what else there is to know of it into a state that was `new`; it puts one record for each at
    /// most. They are shared out among threads, and sorted there. The records are given back where
    /// they are not all plain, for them to be added in turn: nothing else has happened then.
    pub(super) fn pour<S, E>(
        &self,
        records: Records,
        lengths: &[i32],
        new: S,
        edit: E,
    ) -> Result<io::Result<(Sorted, Vec<S>)>, Records>
    where
        S: Clone + Send + Sync,
        E: Fn(&mut S, &mut AsRead, &mut dyn Put) -> Result<(), Box<dyn std::error::Error>> + Sync,
    {
        let mut sorts = Vec::new();
        let states = self.pour_into(&mut sorts, 0, records, lengths, new, edit)?;
        Ok(Sorted::of(self.order, sorts).map(|sorted| (sorted, states)))
    }

    /// [`Self::pour`] of several inputs, the records of each after those of the ones before it:
    /// `open` gives those of an input, and `edit` is told which it is. `None` where they are not
    /// all plain.
    pub(super) fn pour_all<S, E>(
        &self,
        inputs: usize,
        open: impl Fn(usize) -> Result<Records, Box<dyn std::error::Error>>,
        lengths: &[i32],
        new: S,
        edit: E,
    ) -> Result<Option<Sorted>, Box<dyn std::error::Error>>
    where
        S: Clone + Send + Sync,
        E: Fn(usize, &mut S, &mut AsRead, &mut dyn Put) -> Result<(), Box<dyn std::error::Error>>
            + Sync,
    {
        let mut sorts = Vec::new();
        for input in 0..inputs {
            let edit = |state: &mut S, read: &mut AsRead, sorting: &mut dyn Put| {
                edit(input, state, read, sorting)
            };
            let (first, records) = ((input as u64) << 48, open(input)?);
            let poured = self.pour_into(&mut sorts, first, records, lengths, new.clone(), edit);
            if poured.is_err() {
                return Ok(None);
            }
        }
        Ok(Some(Sorted::of(self.order, sorts)?))
    }

    /// Shares `records` out among `sorts` and as many more as it takes, numbered from `first` on.
    fn pour_into<S, E>(
        &self,
        sorts: &mut Vec<SortingCollection>,
        first: u64,
        records: Records,
        lengths: &[i32],
        new: S,
        edit: E,
    ) -> Result<Vec<S>, Records>
    where
        S: Clone + Send + Sync,
        E: Fn(&mut S, &mut AsRead, &mut dyn Put) -> Result<(), Box<dyn std::error::Error>> + Sync,
    {
        // The bytes of a record go as they are, its bin with them.
        if lengths.iter().copied().any(too_long_for_a_bin) {
            return Err(records);
        }
        let pouring = Pouring {
            like: self,
            idle: Mutex::new(std::mem::take(sorts)),
            first,
            lengths,
            new,
            edit,
        };
        let parts = records.share(true, false, &pouring)?;
        let idle = pouring.idle.into_inner();
        *sorts = idle.unwrap_or_else(PoisonError::into_inner);
        let states = parts.into_iter().map(|(state, share)| {
            sorts.push(share.sorting);
            state
        });
        Ok(states.collect())
    }
}

/// The records that `put` adds for each of the pieces that `next` gives, with their numbers, until
/// it has no more, in the order that `like` says: they are shared out among threads, and equal ones
/// are in the order of the pieces. `None` where any of that fails.
pub(super) fn fill<P: Default>(
    like: &SortingCollection,
    lengths: &[i32],
    next: impl Fn(&mut P) -> Option<Option<u64>> + Sync,
    put: impl Fn(&mut P, u64, &mut dyn Put) -> Option<()> + Sync,
) -> Option<io::Result<Sorted>> {
    let sorts = on_threads(cores(), || {
        let mut piece = P::default();
        let mut share = Share {
            sorting: like.share(),
            lengths,
        };
        while let Some(number) = next(&mut piece)? {
            // More than a piece has records.
            share.sorting.number = number << 40;
            put(&mut piece, number, &mut share)?;
        }
        Some(share.sorting)
    })?;
    Some(Sorted::of(like.order, sorts))
}

/// [`SortingCollection::pour`]'s work.
struct Pouring<'a, S, E> {
    like: &'a SortingCollection,
    /// What has records already, for the threads to go on with.
    idle: Mutex<Vec<SortingCollection>>,
    /// The number of the first record.
    first: u64,
    lengths: &'a [i32],
    new: S,
    edit: E,
}

/// The records one thread adds.
struct Share<'a> {
    sorting: SortingCollection,
    lengths: &'a [i32],
}

impl Put for Share<'_> {
    fn put(&mut self, record: &BamRecord) -> Result<(), Box<dyn std::error::Error>> {
        Ok(super::add_encoded(&mut self.sorting, self.lengths, record)?)
    }

    fn put_edited(
        &mut self,
        read: &mut AsRead,
        edits: &[TagEdit],
    ) -> Result<(), Box<dyn std::error::Error>> {
        if let Some(bytes) = read.bytes {
            if self.sorting.add_edited(bytes, read.record, edits)? {
                return Ok(());
            }
        }
        let mut whole = read.take_whole();
        edit(&mut whole, edits);
        self.put(&whole)
    }
}

impl<'a, S, E> Work for Pouring<'a, S, E>
where
    S: Clone + Send + Sync,
    E: Fn(&mut S, &mut AsRead, &mut dyn Put) -> Result<(), Box<dyn std::error::Error>> + Sync,
{
    type Part = (S, Share<'a>);

    fn begin(&self) -> Self::Part {
        let idle = self.idle.lock().ok().and_then(|mut idle| idle.pop());
        let share = Share {
            sorting: idle.unwrap_or_else(|| self.like.share()),
            lengths: self.lengths,
        };
        (self.new.clone(), share)
    }

    fn accept(&self, (state, share): &mut Self::Part, read: &mut AsRead) -> bool {
        share.sorting.number = self.first + read.number;
        (self.edit)(state, read, share).is_ok()
    }
}

/// The header of the clean BAM at `input`, sort order set, and its records in that order, read and
/// sorted on every core. `None` where any record is one that a read in turn answers for: a stream
/// that does not end cleanly, or a record that does not decode or does not pass validation in
/// silence.
pub fn read_in_parallel(
    input: &str,
    order: SortOrder,
    max_records_in_ram: usize,
    tmp_dir: &Path,
) -> io::Result<Option<(SamHeader, Sorted)>> {
    let Some(input) = Input::open_to_fold(input).ok().filter(Input::streams) else {
        return Ok(None);
    };
    // The order by name reads `HI`.
    let (mut header, records) = input.keeping_tags(&[b"HI"]).into_parts();
    let lengths: Vec<i32> = header.sequences.iter().map(|s| s.length).collect();
    header.set_sort_order(order.name());
    let sorting = SortingCollection::new(order, max_records_in_ram, tmp_dir.into());
    let sorted = sorting.pour(records, &lengths, (), |_, read, sorting| {
        sorting.put_as_read(read)
    });
    let sorted = sorted.ok().transpose()?;
    Ok(sorted.map(|(sorted, _)| (header, sorted)))
}

/// What the names of all of `runs` begin with.
fn shared_names(runs: &[Run]) -> Vec<u8> {
    let mut names = runs.first().map_or_else(Vec::new, |run| run.names.clone());
    for run in runs {
        names.truncate(shared_prefix(&names, &run.names));
    }
    names
}

/// How many leading bytes `a` and `b` have in common, eight at a time: this is asked once a record.
fn shared_prefix(a: &[u8], b: &[u8]) -> usize {
    let mut shared = 0;
    for (x, y) in a.as_chunks::<8>().0.iter().zip(b.as_chunks::<8>().0) {
        let difference = u64::from_le_bytes(*x) ^ u64::from_le_bytes(*y);
        if difference != 0 {
            return shared + (difference.trailing_zeros() / 8) as usize;
        }
        shared += 8;
    }
    let tails = a[shared..].iter().zip(&b[shared..]);
    shared + tails.take_while(|(x, y)| x == y).count()
}

/// The records of a sort, in order.
pub struct Sorted {
    pub(super) order: SortOrder,
    runs: Vec<Run>,
    /// Once they are taken in turn.
    merge: Option<Merge>,
}

impl Sorted {
    /// The records of all of `sorts`.
    pub(crate) fn of(order: SortOrder, sorts: Vec<SortingCollection>) -> io::Result<Sorted> {
        let held: usize = sorts.iter().map(|sort| sort.batch.stored.len()).sum();
        let in_ram = held <= IN_RAM && !sorts.iter().any(SortingCollection::has_spilled);
        let runs = sorts.into_par_iter().map(|sort| sort.into_runs(in_ram));
        let runs = runs.collect::<io::Result<Vec<_>>>()?;
        Ok(Sorted {
            order,
            runs: runs.into_iter().flatten().collect(),
            merge: None,
        })
    }

    pub fn next_encoded(&mut self) -> io::Result<Option<Encoded<'_>>> {
        if self.merge.is_none() {
            self.merge = Some(Merge::of(self.order, &self.runs)?);
        }
        let merge = self.merge.as_mut().expect("just made");
        Ok(merge.next()?.map(|(_, stored)| view(stored)))
    }

    /// What `with` makes of each of [`Self::parts`] on several threads, in their order.
    pub(crate) fn map_parts<T: Send>(
        &self,
        whole_names: bool,
        with: impl Fn(Part) -> io::Result<T> + Sync,
    ) -> io::Result<Vec<T>> {
        let parts = self.parts(whole_names)?;
        let next = numbered(parts.len());
        let made = on_threads(cores().min(parts.len()), || {
            let mut made = Vec::new();
            while let Some(at) = next(&mut ())? {
                made.push((at, parts.part(at as usize).and_then(&with)));
            }
            Some(made)
        });
        let mut made: Vec<_> = made.into_iter().flatten().flatten().collect();
        made.sort_unstable_by_key(|(at, _)| *at);
        made.into_iter().map(|(_, made)| made).collect()
    }

    /// The records cut into parts that are merged each on its own. With `whole_names` no name is in
    /// two of them where the order is by name, nor any at one place where it is by coordinate.
    pub(crate) fn parts(&self, whole_names: bool) -> io::Result<Parts<'_>> {
        let names = shared_names(&self.runs).len();
        // The marks of every run, in the order of the records they are at.
        let mut marks = (self.runs.par_iter().enumerate())
            .flat_map_iter(|(at, run)| run.marks.iter().map(move |&mark| (at, mark)))
            .map(|(run, at)| {
                let head = self.runs[run].head(at)?;
                let key = self.order.key(&view(&head), names);
                Ok((Bound { key, head }, run, at))
            })
            .collect::<io::Result<Vec<_>>>()?;
        marks.par_sort_unstable_by(|(a, ..), (b, ..)| {
            (a.key.cmp(&b.key)).then_with(|| compare(self.order, &a.head, &b.head))
        });

        let size = PART.max(self.runs.len() * READ) as u64;
        let mut starts: Vec<u64> = self.runs.iter().map(|run| run.from).collect();
        let mut parts = vec![(None, starts.clone())];
        let (mut passed, mut last): (u64, (u64, &[u8])) = (0, (0, &[]));
        for (bound, run, at) in &marks {
            let name = (bound.key, view(&bound.head).read_name());
            if passed >= size * parts.len() as u64 && !(whole_names && name == last) {
                parts.push((Some(bound.clone()), starts.clone()));
            }
            last = name;
            passed += self.runs[*run].every;
            starts[*run] = *at;
        }
        Ok(Parts {
            sorted: self,
            names,
            parts,
            whole_names,
        })
    }
}

/// A record that a part begins or ends at: its [`SortOrder::key`] and its [`Run::head`].
#[derive(Clone)]
struct Bound {
    key: u64,
    head: Box<[u8]>,
}

/// The parts of a sort.
pub(crate) struct Parts<'a> {
    sorted: &'a Sorted,
    /// How long the beginning is that all names share.
    names: usize,
    /// What each begins at, but for the first one, and a place in every run that is not after it.
    parts: Vec<(Option<Bound>, Vec<u64>)>,
    whole_names: bool,
}

impl Parts<'_> {
    pub fn len(&self) -> usize {
        self.parts.len()
    }

    /// Whether the record that `stored` is, whose key is `key`, comes before `bound`.
    fn before(&self, key: u64, stored: &[u8], bound: &Bound) -> bool {
        let records = || match self.whole_names {
            true => (view(stored).read_name()).cmp(view(&bound.head).read_name()),
            false => compare(self.sorted.order, stored, &bound.head),
        };
        key.cmp(&bound.key).then_with(records).is_lt()
    }

    /// The part `at`, to be read.
    pub fn part(&self, at: usize) -> io::Result<Part<'_>> {
        let Sorted { order, runs, .. } = self.sorted;
        let (first, starts) = &self.parts[at];
        let much = (PART / runs.len().max(1)).clamp(READ, 8 * READ);
        let cursors = runs.iter().zip(starts).map(|(run, &start)| {
            let mut cursor = Cursor::new(run, start, much);
            cursor.advance()?;
            while let (Some(first), record @ [_, ..]) = (first, cursor.record()) {
                if !self.before(order.key(&view(record), self.names), record, first) {
                    break;
                }
                cursor.advance()?;
            }
            Ok(cursor)
        });
        let cursors = cursors.collect::<io::Result<_>>()?;
        Ok(Part {
            of: self,
            after: self.parts.get(at + 1).and_then(|(first, _)| first.as_ref()),
            merge: Merge::new(*order, self.names, cursors),
        })
    }
}

/// The records of one of the [`Parts`], in order.
pub(crate) struct Part<'a> {
    of: &'a Parts<'a>,
    /// What the next one begins at.
    after: Option<&'a Bound>,
    merge: Merge,
}

impl Part<'_> {
    pub fn next_encoded(&mut self) -> io::Result<Option<Encoded<'_>>> {
        let (of, after) = (self.of, self.after);
        let Some((key, stored)) = self.merge.next()? else {
            return Ok(None);
        };
        let ended = after.is_some_and(|after| !of.before(key, stored, after));
        Ok((!ended).then(|| view(stored)))
    }
}

/// A run read from some place on.
struct Cursor {
    store: Store,
    /// What of the run the buffer has not had yet.
    at: u64,
    to: u64,
    buffer: Vec<u8>,
    /// How much is read at a time.
    much: usize,
    /// Where the record is in the buffer.
    record: (usize, usize),
}

impl Cursor {
    fn new(run: &Run, at: u64, much: usize) -> Cursor {
        Cursor {
            store: run.store.clone(),
            at,
            to: run.to,
            buffer: Vec::with_capacity(much),
            much,
            record: (0, 0),
        }
    }

    /// The record with what is before it; empty at the end of the run, and before the first.
    fn record(&self) -> &[u8] {
        &self.buffer[self.record.0..self.record.1]
    }

    /// Goes to the next record.
    fn advance(&mut self) -> io::Result<()> {
        let (_, mut from) = self.record;
        loop {
            let held = self.buffer.len() - from;
            let whole = length(&self.buffer[from..]).filter(|&length| length <= held);
            if whole.is_some() || self.at == self.to {
                self.record = (from, from + whole.unwrap_or(0));
                return Ok(());
            }
            self.buffer.copy_within(from.., 0);
            from = 0;
            // The rest of the buffer, or as much again for a record longer than that.
            let more = self.much.saturating_sub(held).max(self.much / 2) as u64;
            let more = more.min(self.to - self.at);
            self.buffer.resize(held + more as usize, 0);
            self.store.read(&mut self.buffer[held..], self.at)?;
            self.at += more;
        }
    }
}

/// A merge of sorted runs: a tree of losers, each level of which is a comparison for a record.
struct Merge {
    order: SortOrder,
    /// How long the beginning is that all names share.
    names: usize,
    cursors: Vec<Cursor>,
    /// The [`SortOrder::key`] of the record of each, and the highest one for a run that has ended.
    keys: Vec<u64>,
    /// The first of all, then for each match the one that came after the other.
    tree: Vec<usize>,
    /// Whether the first record has been given out, so that the next one of its run is due.
    given: bool,
}

impl Merge {
    /// All that `runs` have.
    fn of(order: SortOrder, runs: &[Run]) -> io::Result<Merge> {
        let much = (BATCH / runs.len().max(1)).clamp(READ, WRITE);
        let cursors = runs.iter().map(|run| {
            let mut cursor = Cursor::new(run, run.from, much);
            cursor.advance().map(|()| cursor)
        });
        let names = shared_names(runs).len();
        Ok(Merge::new(
            order,
            names,
            cursors.collect::<io::Result<_>>()?,
        ))
    }

    fn new(order: SortOrder, names: usize, cursors: Vec<Cursor>) -> Merge {
        let mut merge = Merge {
            order,
            names,
            keys: vec![0; cursors.len()],
            tree: vec![0; cursors.len()],
            cursors,
            given: false,
        };
        let runs = merge.cursors.len();
        (0..runs).for_each(|run| merge.enter(run));
        // The one that goes on from each match, the runs themselves being the last ones.
        let mut first: Vec<usize> = (0..2 * runs).map(|at| at.saturating_sub(runs)).collect();
        for at in (1..runs).rev() {
            let (a, b) = (first[2 * at], first[2 * at + 1]);
            let (goes_on, stays) = if merge.before(a, b) { (a, b) } else { (b, a) };
            (first[at], merge.tree[at]) = (goes_on, stays);
        }
        if runs > 1 {
            merge.tree[0] = first[1];
        }
        merge
    }

    fn enter(&mut self, run: usize) {
        let record = self.cursors[run].record();
        self.keys[run] = match record {
            [] => u64::MAX,
            record => self.order.key(&view(record), self.names),
        };
    }

    fn before(&self, a: usize, b: usize) -> bool {
        let records = || match (self.cursors[a].record(), self.cursors[b].record()) {
            ([], _) => Ordering::Greater,
            (_, []) => Ordering::Less,
            (a, b) => compare(self.order, a, b),
        };
        (self.keys[a].cmp(&self.keys[b])).then_with(records).is_lt()
    }

    /// The next record in order with what is before it, and its [`SortOrder::key`].
    fn next(&mut self) -> io::Result<Option<(u64, &[u8])>> {
        if self.cursors.is_empty() {
            return Ok(None);
        }
        if std::mem::replace(&mut self.given, true) {
            let mut first = self.tree[0];
            self.cursors[first].advance()?;
            self.enter(first);
            let mut at = (self.cursors.len() + first) / 2;
            while at > 0 {
                if self.before(self.tree[at], first) {
                    std::mem::swap(&mut self.tree[at], &mut first);
                }
                at /= 2;
            }
            self.tree[0] = first;
        }
        let first = self.tree[0];
        let record = self.cursors[first].record();
        Ok((!record.is_empty()).then(|| (self.keys[first], record)))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::sort_sam::encoded::bin_zero;
    use crate::sort_sam::DEFAULT_MAX_RECORDS_IN_RAM;
    use htsjdk_bam::sam_file::read_sam;

    /// Sorts through a collection holding `max` records at most.
    fn sorted_names(sam: &str, order: SortOrder, max: usize) -> (Vec<Vec<u8>>, usize) {
        let (_, records) = read_sam(sam).unwrap();
        let mut sorting = SortingCollection::new(order, max, std::env::temp_dir());
        for record in &records {
            sorting.add(record, false).unwrap();
        }
        let (spilled, spare) = sorting.written().unwrap();
        let spills = spilled.levels.first().map_or(0, |level| level.runs.len());
        sorting.idle = Ok((spilled, spare));
        (emitted(sorting.into_sorted().unwrap()), spills)
    }

    /// The records sorted decoded, by htsjdk's comparator, as the collection used to hold them.
    fn sorted_decoded(sam: &str, order: SortOrder) -> Vec<Vec<u8>> {
        let (_, mut records) = read_sam(sam).unwrap();
        crate::sort_sam::sort_records(&mut records, order.comparator()).unwrap();
        records.iter().map(|r| r.encode().unwrap()).collect()
    }

    #[test]
    fn a_run_gives_back_what_it_was_given() {
        let mut sam = String::from("@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:1000\n");
        // Among them one longer than what is read at a time, and the unnamed read.
        for (i, length) in [4, 900, 1, 70, 5000, 3, 4].into_iter().enumerate() {
            let name = ["*", "A00123:456:HXXXXDSXY:1:1101:1000:1000"][i % 2];
            let (bases, qualities) = ("A".repeat(length), "I".repeat(length));
            sam.push_str(&format!(
                "{name}\t4\t*\t0\t0\t*\t*\t0\t0\t{bases}\t{qualities}\n"
            ));
        }
        let (_, records) = read_sam(&sam).unwrap();
        let file = Arc::new(temporary(&std::env::temp_dir()).unwrap());
        for file in [Some(file), None] {
            // Not from the beginning of the file.
            let mut run = RunWriter::new(file.clone(), file.map_or(0, |_| 100), 500);
            let mut stored = Vec::new();
            for (i, record) in records.iter().enumerate() {
                let mut one = Vec::new();
                push_before(record, i as u64, &mut one);
                one[0] = (i % 2) as u8;
                record.encode_into(&mut one).unwrap();
                run.push(&one).unwrap();
                stored.push(one);
            }
            let run = run.finish(Vec::new()).unwrap();
            let after = |from: u64| {
                let mut cursor = Cursor::new(&run, from, 64);
                std::iter::from_fn(move || {
                    cursor.advance().unwrap();
                    Some(cursor.record().to_vec()).filter(|record| !record.is_empty())
                })
            };
            assert!(after(run.from).eq(stored.iter().cloned()));
            assert_eq!(view(&stored[1]).hit, Some(0));
            assert_eq!(view(&stored[2]).hit, None);
            // Every mark is at one of them.
            assert_eq!(run.marks.len(), 3);
            for &mark in &run.marks {
                let rest: Vec<_> = after(mark).collect();
                assert!(stored.ends_with(&rest));
                assert!(rest[0].starts_with(&run.head(mark).unwrap()));
            }
        }
    }

    /// A tool that reads its input again in turn asks a second time.
    #[test]
    fn why_a_run_was_not_written_is_said_each_time() {
        let (_, records) = read_sam("r\t4\t*\t0\t0\t*\t*\t0\t0\tA\tI\n").unwrap();
        // No directory can be made there.
        let sorting = SortingCollection::new(SortOrder::Coordinate, 1, "/dev/null/x".into());
        for mut sorting in [sorting.share(), sorting] {
            let mut said = Vec::new();
            for _ in 0..10 {
                if let Err(e) = sorting.add(&records[0], false) {
                    said.push(format!("{e:?}"));
                }
            }
            assert!(said.len() > 1);
            assert!(
                said.iter().all(|s| s.contains("Not a directory")),
                "{said:?}"
            );
        }
    }

    #[test]
    fn the_shared_prefix_counts_what_comparing_bytes_counts() {
        let long = b"A00123:456:HXXXXDSXY:1:1101:1000:1000\0";
        for length in 0..=long.len() {
            for at in 0..length {
                let mut other = long[..length].to_vec();
                other[at] ^= 0x40;
                assert_eq!(shared_prefix(&long[..length], &other), at);
            }
            assert_eq!(shared_prefix(&long[..length], long), length);
            assert_eq!(shared_prefix(long, &long[..length]), length);
        }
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
            assert_eq!(whole, sorted_decoded(&sam, order), "{order:?}");
            for max in [2, 7, 299, 300] {
                let (spilled, spills) = sorted_names(&sam, order, max);
                assert_eq!(spills, 300usize.div_ceil(max) - 1, "max {max}");
                assert_eq!(spilled, whole, "{order:?} with MAX_RECORDS_IN_RAM={max}");
            }
        }
    }

    #[test]
    fn the_encoded_comparators_order_as_htsjdks_do() {
        let sam = every_field_varied(600);
        // Every pair, rather than one sorted result: the queryname comparator is not transitive
        // over these flags (a record flagged both first and second of pair is less and greater
        // than its mate), and what a sort makes of that depends on the size of what it moves.
        let (_, records) = read_sam(&sam).unwrap();
        for order in [SortOrder::Coordinate, SortOrder::Queryname] {
            let mut sorting =
                SortingCollection::new(order, DEFAULT_MAX_RECORDS_IN_RAM, std::env::temp_dir());
            for record in &records {
                sorting.add(record, false).unwrap();
            }
            let batch = &sorting.batch;
            let stored = batch.entries.iter().map(|e| view(batch.record(e)));
            let encoded: Vec<Encoded> = stored.collect();
            for (a, ea) in records.iter().zip(&encoded) {
                for (b, eb) in records.iter().zip(&encoded) {
                    let want = order.comparator()(a, b);
                    assert_eq!(order.compare_encoded(ea, eb), want, "{order:?}");
                    // Each name here begins with one of two letters.
                    let keys = order.key(ea, 0).cmp(&order.key(eb, 0));
                    assert!(keys.is_eq() || keys == want, "{order:?}");
                }
            }
        }
        // Coordinate only: these records include some the queryname comparator cannot order, which
        // both sorts refuse (decision 0016).
        let whole = sorted_names(&sam, SortOrder::Coordinate, DEFAULT_MAX_RECORDS_IN_RAM).0;
        assert_eq!(whole, sorted_decoded(&sam, SortOrder::Coordinate));
        let spilled = sorted_names(&sam, SortOrder::Coordinate, 13).0;
        assert_eq!(spilled, sorted_decoded(&sam, SortOrder::Coordinate));
    }

    /// FNV-1a over the records' `XI`s, in the order the queryname sort left them.
    fn queryname_order_of(n: usize) -> Result<u64, crate::sort_sam::UnorderableRecords> {
        let (_, mut records) = read_sam(&every_field_varied(n)).unwrap();
        crate::sort_sam::sort_records(&mut records, SortOrder::Queryname.comparator())?;
        Ok(records.iter().fold(0xcbf29ce484222325, |hash, record| {
            match record.tags.find(Tag::new(b"XI")).as_deref() {
                Some(TagValue::Int(xi)) => (hash ^ *xi as u64).wrapping_mul(0x100000001b3),
                _ => panic!("every record has an XI"),
            }
        }))
    }

    #[test]
    fn records_the_queryname_comparator_cannot_order_are_refused() {
        // `SortSam SORT_ORDER=queryname` in the Picard 3.5.0 oracle container, on these inputs,
        // gives the orders 0x86a4751ccb9c398d (600) and 0xedd22057bbe5cac1 (5000), and throws
        // "Comparison method violates its general contract!" (8000). Those orders are its sort
        // algorithm's, which is not ported (decision 0016).
        for n in [600, 5000, 8000] {
            assert_eq!(
                queryname_order_of(n),
                Err(crate::sort_sam::UnorderableRecords),
                "{n}"
            );
        }
        // Coordinate order is a total preorder over the same records and sorts as before.
        let (_, mut records) = read_sam(&every_field_varied(600)).unwrap();
        crate::sort_sam::sort_records(&mut records, SortOrder::Coordinate.comparator()).unwrap();
    }

    /// `n` records with every field either comparator reads varied, so that each decides some pairs.
    fn every_field_varied(n: usize) -> String {
        let mut sam = String::from(
            "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:1000\n@SQ\tSN:chr2\tLN:1000\n",
        );
        let flags = [
            0,
            1,
            65,
            129,
            83,
            163,
            16,
            256,
            2048,
            4,
            0x41 | 0x80,
            113,
            177,
        ];
        for i in 0..n {
            let name = ["q", "p", "q2", "p"][i % 4];
            let flag = flags[i % flags.len()];
            let (rname, pos) = match i % 5 {
                0 => ("*", 0),
                1 => ("chr2", 7 + i % 3),
                _ => ("chr1", 7 + i % 2),
            };
            let cigar = if rname == "*" { "*" } else { "4M" };
            let mref = match ["=", "chr2", "*"][i % 3] {
                "=" if rname == "*" => "*",
                mref => mref,
            };
            let mpos = if mref == "*" { 0 } else { 1 + i % 4 };
            // Consistent as the SAM parser wants: no reference is unmapped, no mate reference is a
            // mate unmapped.
            let flag = flag
                | if rname == "*" { 0x4 } else { 0 }
                | if mref == "*" && flag & 1 != 0 { 0x8 } else { 0 };
            let mq = if rname == "*" { 0 } else { [60, 0, 37][i % 3] };
            let tlen = [0, 50, -50][i % 3];
            let hi = match i % 7 {
                0 => String::new(),
                k => format!("\tHI:i:{}", k % 3),
            };
            sam.push_str(&format!(
                "{name}\t{flag}\t{rname}\t{pos}\t{mq}\t{cigar}\t{mref}\t{mpos}\t{tlen}\tACGT\tIIII\tXI:i:{i}{hi}\n"
            ));
        }
        sam
    }

    /// A BAM of `n` valid records, many of them equal under both comparators, written to a file
    /// of its own in the temporary directory.
    fn bam_of(n: usize, name: &str) -> std::path::PathBuf {
        let mut sam = String::from("@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:100000\n");
        let bases: String = (0..100)
            .map(|k| ['A', 'C', 'G', 'T'][(k * 7 + k / 3) % 4])
            .collect();
        let quals = "I".repeat(100);
        for i in 0..n {
            let name = format!("q{}", (i * 7919) % 97);
            let pos = 1 + (i * 104_729) % 5000;
            let hi = if i % 5 == 0 {
                format!("\tHI:i:{}", i % 3)
            } else {
                String::new()
            };
            let line = match i % 6 {
                0 => format!("{name}\t99\tchr1\t{pos}\t60\t100M\t=\t{}\t250", pos + 150),
                1 => format!("{name}\t147\tchr1\t{pos}\t60\t100M\t=\t{}\t-250", pos + 150),
                2 => format!("{name}\t16\tchr1\t{pos}\t{}\t100M\t*\t0\t0", i % 61),
                3 => format!("{name}\t4\t*\t0\t0\t*\t*\t0\t0"),
                4 => format!("{name}\t4\tchr1\t{pos}\t0\t*\t*\t0\t0"),
                _ => format!("{name}\t0\tchr1\t{pos}\t37\t60M40S\t*\t0\t0"),
            };
            sam.push_str(&format!("{line}\t{bases}\t{quals}\tXI:i:{i}{hi}\n"));
        }
        let (header, records) = read_sam(&sam).unwrap();
        let mut writer = crate::output::bam_writer(Vec::new(), &header).unwrap();
        for record in &records {
            writer.write(record).unwrap();
        }
        let path = std::env::temp_dir().join(format!("{name}.{}.bam", std::process::id()));
        std::fs::write(&path, writer.finish().unwrap()).unwrap();
        path
    }

    /// Every record's bytes, in order.
    fn emitted(mut sorted: Sorted) -> Vec<Vec<u8>> {
        let mut out = Vec::new();
        while let Some(record) = sorted.next_encoded().unwrap() {
            out.push(record.bytes.to_vec());
        }
        out
    }

    #[test]
    fn the_parallel_read_collects_what_adding_each_record_collects() {
        // Enough records for many batches, and so for spills that fall inside one.
        let path = bam_of(20_000, "parallel_read");
        let input = path.to_str().unwrap();
        for order in [SortOrder::Coordinate, SortOrder::Queryname] {
            for max in [DEFAULT_MAX_RECORDS_IN_RAM, 4096, 777] {
                let tmp = std::env::temp_dir();
                let read = crate::bam_stream::Input::open(input).unwrap();
                let (mut header, records) = read.into_parts();
                let lengths: Vec<i32> = header.sequences.iter().map(|s| s.length).collect();
                let mut serial = SortingCollection::new(order, max, tmp.clone());
                for record in records {
                    serial
                        .add(&record, bin_zero(&lengths, record.reference_index))
                        .unwrap();
                }
                header.set_sort_order(order.name());
                let (parallel_header, parallel) = read_in_parallel(input, order, max, &tmp)
                    .unwrap()
                    .expect("a clean BAM is read in parallel");
                assert_eq!(parallel_header, header);
                let serial = emitted(serial.into_sorted().unwrap());
                assert!(max > 5000 || parallel.runs.len() > 3);
                for whole_names in [false, order == SortOrder::Queryname] {
                    let parts = parallel.parts(whole_names).unwrap();
                    assert!(parts.len() > 1);
                    let (mut out, mut last) = (Vec::new(), Vec::new());
                    for at in 0..parts.len() {
                        let mut first = true;
                        let mut part = parts.part(at).unwrap();
                        while let Some(record) = part.next_encoded().unwrap() {
                            let name = record.read_name();
                            assert!(!(whole_names && first) || name != last || at == 0);
                            first = false;
                            last = name.to_vec();
                            out.push(record.bytes.to_vec());
                        }
                    }
                    assert!(out == serial, "{order:?} {max} {whole_names}");
                }
                assert!(emitted(parallel) == serial, "{order:?} {max}");
            }
        }
        std::fs::remove_file(path).unwrap();
    }

    #[test]
    fn a_damaged_bam_is_left_to_the_serial_read() {
        let path = bam_of(5_000, "damaged_read");
        let mut bytes = std::fs::read(&path).unwrap();
        // Inside the terminator block, then inside a block of records.
        for cut in [bytes.len() - 10, bytes.len() / 2] {
            bytes.truncate(cut);
            std::fs::write(&path, &bytes).unwrap();
            let tmp = std::env::temp_dir();
            let read = read_in_parallel(path.to_str().unwrap(), SortOrder::Coordinate, 1000, &tmp);
            assert!(read.unwrap().is_none(), "cut at {cut}");
        }
        std::fs::remove_file(path).unwrap();
    }

    #[test]
    fn more_runs_than_can_be_open_merge_in_order() {
        let mut sam = String::from("@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:1000\n");
        for i in 0..(RUNS * 2 + 5) {
            let pos = 1 + (i * 37) % 11;
            sam.push_str(&format!(
                "r\t0\tchr1\t{pos}\t60\t4M\t*\t0\t0\tACGT\tIIII\tXI:i:{i}\n"
            ));
        }
        let (spilled, _) = sorted_names(&sam, SortOrder::Coordinate, 1);
        assert_eq!(spilled, sorted_decoded(&sam, SortOrder::Coordinate));
    }
}
