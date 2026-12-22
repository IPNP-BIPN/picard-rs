//! A clean BAM written again on every core: each thread edits the records of its piece of the input
//! ([`crate::bam_pieces`]), cuts their bytes into the blocks one writer would have cut, deflates
//! them and writes them where they belong in the file.
//!
//! Three things go from piece to piece in their order, each for no longer than a copy of less than a
//! block takes: the beginning of a block that the records of a piece did not fill, the place of the
//! next block in the file, and with it the index. What is written is what [`Output`] writes of the
//! same records in turn, and anything it would refuse is left to it.

use std::fs::File;
use std::io::{self, Seek, SeekFrom, Write};
use std::os::unix::fs::FileExt;
use std::sync::{Arc, Mutex, PoisonError};

use htsjdk_bam::bin;
use htsjdk_bam::header::SamHeader;
use htsjdk_bam::index::{BamIndexer, Chunk};
use htsjdk_bam::record::BamRecord;
use htsjdk_bgzf::vfp::make_file_pointer;
use htsjdk_bgzf::{BgzfWriter, Deflater, DEFAULT_UNCOMPRESSED_BLOCK_SIZE};

use crate::bam_edit::{self, Editor, TagEdit};
use crate::bam_pieces::{on_threads, or_stop, Relay, Work};
use crate::bam_stream::{cores, AsRead};
use crate::sam_text::push_line;
use crate::sort_sam::encoded::{bin_zero, Encoded};
use crate::stream_output::{Checker, Key};

const BLOCK: usize = DEFAULT_UNCOMPRESSED_BLOCK_SIZE;
const UNMAPPED: u16 = 0x4;

/// Where a tool puts the records it has read: an [`crate::stream_output::Output`], or a thread's
/// share of one.
pub trait Put {
    /// [`crate::stream_output::Output::write`].
    fn put(&mut self, record: &BamRecord) -> Result<(), Box<dyn std::error::Error>>;

    /// [`crate::stream_output::Output::write_edited`].
    fn put_edited(
        &mut self,
        read: &mut AsRead,
        edits: &[TagEdit],
    ) -> Result<(), Box<dyn std::error::Error>>;

    /// [`crate::stream_output::Output::write_as_read`].
    fn put_as_read(&mut self, read: &mut AsRead) -> Result<(), Box<dyn std::error::Error>> {
        self.put_edited(read, &[])
    }
}

/// A Java throwable, class and message.
#[derive(Debug)]
pub struct Thrown(pub String);

impl std::fmt::Display for Thrown {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        f.write_str(&self.0)
    }
}

impl std::error::Error for Thrown {}

impl Thrown {
    /// Ends the run as the uncaught throwable does, where that is what `result` has.
    pub fn uncaught<T>(
        result: Result<T, Box<dyn std::error::Error>>,
    ) -> Result<T, Box<dyn std::error::Error>> {
        if let Some(Thrown(message)) = result.as_ref().err().and_then(|e| e.downcast_ref()) {
            crate::metrics_cli::thrown(message);
        }
        result
    }
}

/// What the threads write to. What there is of each contig is held once for them all.
pub(crate) struct Target<'h> {
    pub header: &'h Arc<SamHeader>,
    pub file: File,
    /// Whether it is SAM text, and not a BAM.
    pub text: bool,
    pub level: u32,
    pub deflater: Deflater,
    pub checker: Option<Checker>,
    pub reference_lengths: Arc<[i32]>,
}

/// [`Target`], and what its pieces hand on.
pub(crate) struct Rewriting<'h, S, F> {
    target: Target<'h>,
    new: S,
    edit: F,
    indexed: bool,
    joint: Relay<Joint>,
    place: Relay<Place>,
}

/// What a file has between the records written so far and the next ones.
pub(crate) struct Begun {
    /// The inflated bytes that no block holds yet, at first what a BAM has before its records.
    pub rest: Vec<u8>,
    /// Where the next block goes.
    pub at: u64,
    pub indexer: Option<BamIndexer>,
    /// The last record's place in the order of the header.
    pub last: Option<Key>,
}

impl Begun {
    /// Ends the BAM, and gives its index, where there is one.
    pub fn close(self, mut file: File) -> io::Result<Option<Vec<u8>>> {
        let (level, deflater) = crate::output::bam();
        file.seek(SeekFrom::Start(self.at))?;
        let mut blocks = BgzfWriter::with_deflater(file, level, deflater).parallel(false);
        blocks.write_all(&self.rest)?;
        blocks.finish()?;
        Ok(self.indexer.map(BamIndexer::finish))
    }
}

/// Between the records of one piece and those of the next.
struct Joint {
    /// The inflated bytes that no block holds yet.
    rest: Vec<u8>,
    /// The last record's place in the order of the header.
    last: Option<Key>,
}

/// Where the next block goes.
struct Place {
    at: u64,
    indexer: Option<BamIndexer>,
}

/// A thread's share.
pub(crate) struct Part<S> {
    state: S,
    pen: Pen,
}

/// The records of a piece as they are to be written.
pub struct Pen {
    /// After room for less than a block.
    bytes: Vec<u8>,
    editor: Editor,
    checker: Option<Checker>,
    /// The place of the first record in the order of the header, the last being the checker's.
    first: Option<Key>,
    text: Option<Arc<SamHeader>>,
    /// The bytes of a record to be written as text, reused.
    edited: Vec<u8>,
    reference_lengths: Arc<[i32]>,
    /// What the index is told of each record, where there is one.
    entries: Option<Vec<Entry>>,
    blocks: BgzfWriter<Shared>,
    deflated: Shared,
}

/// The bytes a [`BgzfWriter`] wrote, for its owner to look at.
#[derive(Clone, Default)]
struct Shared(Arc<Mutex<Vec<u8>>>);

impl Shared {
    fn take(&self) -> Vec<u8> {
        std::mem::take(&mut self.0.lock().unwrap_or_else(PoisonError::into_inner))
    }
}

impl Write for Shared {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        self.0
            .lock()
            .unwrap_or_else(PoisonError::into_inner)
            .write(bytes)
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

/// What [`BamIndexer::process`] takes of a record, and how far after the first one of its piece it
/// ends.
struct Entry {
    reference: i32,
    start: i32,
    end: i32,
    unmapped: bool,
    to: usize,
}

/// A record that is not to be written on several threads.
fn refused() -> Box<dyn std::error::Error> {
    "to be written in turn".into()
}

impl Pen {
    /// Forgets the records of the piece, for them to be put again.
    pub fn clear(&mut self) {
        self.bytes.truncate(BLOCK);
        self.entries.iter_mut().for_each(Vec::clear);
        self.first = None;
        self.checker.iter_mut().for_each(|c| c.previous = None);
    }

    /// Notes the record whose bytes are now the last ones.
    fn wrote(&mut self, record: &BamRecord) -> Result<(), Box<dyn std::error::Error>> {
        if let Some(checker) = &mut self.checker {
            if !checker.next(record) {
                return Err(refused());
            }
            if self.first.is_none() {
                self.first = checker.previous.clone();
            }
        }
        if self.entries.is_some() {
            let place = (record.reference_index, record.alignment_start);
            self.enter(place, record.alignment_end(), record.flags & UNMAPPED != 0)?;
        }
        Ok(())
    }

    /// Notes, for the index, where the record is whose bytes are now the last ones.
    fn enter(
        &mut self,
        (reference, start): (i32, i32),
        end: i32,
        unmapped: bool,
    ) -> Result<(), Box<dyn std::error::Error>> {
        let Some(entries) = &mut self.entries else {
            return Ok(());
        };
        if start != bin::NO_ALIGNMENT_START && bin::compute_indexing_bin(start, end).is_err() {
            return Err(refused());
        }
        entries.push(Entry {
            reference,
            start,
            end,
            unmapped,
            to: self.bytes.len() - BLOCK,
        });
        Ok(())
    }

    /// Puts the next record of a sort into the order of the header.
    pub(crate) fn put_sorted(&mut self, record: Encoded) -> Result<(), Box<dyn std::error::Error>> {
        if let Some(header) = &self.text {
            let line =
                crate::bam_stream::sam_line(header, &record.decoded()?).ok_or_else(refused)?;
            self.bytes.extend_from_slice(line.as_bytes());
            self.bytes.push(b'\n');
            return Ok(());
        }
        self.bytes.extend_from_slice(record.bytes);
        let place = (record.reference_index(), record.alignment_start());
        self.enter(place, record.end, record.has(UNMAPPED))
    }
}

impl Put for Pen {
    fn put(&mut self, record: &BamRecord) -> Result<(), Box<dyn std::error::Error>> {
        match &self.text {
            Some(header) => {
                let line = crate::bam_stream::sam_line(header, record).ok_or_else(refused)?;
                self.bytes.extend_from_slice(line.as_bytes());
                self.bytes.push(b'\n');
            }
            None => {
                let zero = bin_zero(&self.reference_lengths, record.reference_index);
                bam_edit::encode(record, zero, &mut self.bytes).map_err(|_| refused())?;
            }
        }
        self.wrote(record)
    }

    fn put_edited(
        &mut self,
        read: &mut AsRead,
        edits: &[TagEdit],
    ) -> Result<(), Box<dyn std::error::Error>> {
        let written = match (&self.text, read.bytes) {
            (_, None) => false,
            (None, Some(bytes)) => self
                .editor
                .write(bytes, read.record, edits, &mut self.bytes),
            (Some(header), Some(bytes)) => {
                self.edited.clear();
                let edited = self
                    .editor
                    .write(bytes, read.record, edits, &mut self.edited);
                if edited {
                    let mut read = AsRead {
                        record: &mut *read.record,
                        bytes: Some(&self.edited),
                        group: None,
                        number: read.number,
                    };
                    if !push_line(&mut self.bytes, header, &mut read) {
                        return Err(refused());
                    }
                }
                edited
            }
        };
        if written {
            return self.wrote(read.record);
        }
        let mut whole = read.take_whole();
        bam_edit::edit(&mut whole, edits);
        self.put(&whole)
    }
}

impl<'h, S, F> Rewriting<'h, S, F> {
    pub fn new(target: Target<'h>, begun: Begun, new: S, edit: F) -> Self {
        let threads = cores();
        let Begun {
            rest,
            at,
            indexer,
            last,
        } = begun;
        Rewriting {
            target,
            new,
            edit,
            indexed: indexer.is_some(),
            joint: Relay::new(threads, Joint { rest, last }),
            place: Relay::new(threads, Place { at, indexer }),
        }
    }

    /// The file, for a tool whose records are to be written in turn after all.
    pub fn into_file(self) -> File {
        self.target.file
    }

    /// Writes the pieces that `next` gives with their numbers, from zero on, until it has no more,
    /// `put` putting the records of each in the pen. `None` where any of that fails.
    pub fn fill<P: Default>(
        &self,
        next: impl Fn(&mut P) -> Option<Option<u64>> + Sync,
        put: impl Fn(&mut P, u64, &mut Pen) -> Option<()> + Sync,
    ) -> Option<Vec<Part<S>>>
    where
        Self: Work<Part = Part<S>>,
        S: Send,
    {
        on_threads(cores(), || {
            let (mut part, mut piece) = (self.begin(), P::default());
            let run = || {
                while let Some(number) = next(&mut piece)? {
                    put(&mut piece, number, &mut part.pen)?;
                    self.write(&mut part.pen, number)?;
                }
                Some(())
            };
            or_stop(|| self.stop(), run)?;
            Some(part)
        })
    }

    /// The file after its last piece, and what the tool made of the records.
    pub fn finish(self, parts: Vec<Part<S>>) -> io::Result<(File, Begun, Vec<S>)> {
        let stopped = || io::Error::other("a thread ended early");
        let (_, Joint { rest, last }) = self.joint.into_inner().ok_or_else(stopped)?;
        let (_, Place { at, indexer }) = self.place.into_inner().ok_or_else(stopped)?;
        let begun = Begun {
            rest,
            at,
            indexer,
            last,
        };
        let states = parts.into_iter().map(|part| part.state).collect();
        Ok((self.target.file, begun, states))
    }

    /// Writes the piece `number`, whose records `pen` has. `None` where that fails, or where its
    /// first record does not come after the last one of the piece before it.
    fn write(&self, pen: &mut Pen, number: u64) -> Option<()> {
        let text = self.target.text;
        let first = pen.first.take();
        let last = (pen.checker.as_mut()).and_then(|checker| checker.previous.take());
        // Where the first record begins.
        let mut from = BLOCK;
        let bytes = &mut pen.bytes;
        let (start, end) = self.joint.pass(number, |joint| {
            if let (Some(before), Some(first)) = (&joint.last, &first) {
                if Checker::after(before, first) {
                    return None;
                }
            }
            if last.is_some() {
                joint.last = last;
            }
            if text {
                return Some((BLOCK, bytes.len()));
            }
            // Only a header is longer than a block.
            if let Some(longer) = joint.rest.len().checked_sub(BLOCK) {
                bytes.splice(..0, std::iter::repeat_n(0, longer));
                from += longer;
            }
            let start = from - joint.rest.len();
            bytes[start..from].copy_from_slice(&joint.rest);
            let end = start + (bytes.len() - start) / BLOCK * BLOCK;
            joint.rest.clear();
            joint.rest.extend_from_slice(&bytes[end..]);
            Some((start, end))
        })??;

        let mut deflated = Vec::new();
        if !text {
            pen.blocks.write_all(&pen.bytes[start..end]).ok()?;
            deflated = pen.deflated.take();
        }
        let out = if text {
            &pen.bytes[start..end]
        } else {
            &deflated
        };
        let entries = pen.entries.as_deref().unwrap_or_default();
        let at = self.place.pass(number, |place| {
            let at = place.at;
            place.at += out.len() as u64;
            if let Some(indexer) = &mut place.indexer {
                index(indexer, entries, at, out, (start, from))?;
            }
            Some(at)
        })??;
        self.target.file.write_all_at(out, at).ok()?;

        // The room of both serves the next piece.
        deflated.clear();
        *pen.deflated.0.lock().ok()? = deflated;
        pen.bytes.truncate(BLOCK);
        pen.entries.iter_mut().for_each(Vec::clear);
        Some(())
    }
}

/// Tells `indexer` of the records of a piece. `blocks` are its deflated ones, which are at `at` in
/// the file; inflated, the first of them begins at `start` and the first record at `from`.
fn index(
    indexer: &mut BamIndexer,
    entries: &[Entry],
    at: u64,
    blocks: &[u8],
    (start, from): (usize, usize),
) -> Option<()> {
    let mut addresses = vec![at];
    let mut rest = blocks;
    while !rest.is_empty() {
        let length = usize::from(u16::from_le_bytes([rest[16], rest[17]])) + 1;
        addresses.push(addresses[addresses.len() - 1] + length as u64);
        rest = &rest[length..];
    }
    let pointer = |place: usize| {
        let place = place - start;
        make_file_pointer(addresses[place / BLOCK], (place % BLOCK) as u32).ok()
    };
    let mut before = pointer(from)?;
    for entry in entries {
        let after = pointer(from + entry.to)?;
        let chunk = Chunk {
            start: before,
            end: after,
        };
        let Entry {
            reference,
            start,
            end: last,
            unmapped,
            ..
        } = *entry;
        indexer
            .process(reference, start, last, unmapped, chunk)
            .ok()?;
        before = after;
    }
    Some(())
}

impl<S, F> Work for Rewriting<'_, S, F>
where
    S: Clone + Send + Sync,
    F: Fn(&mut S, &mut AsRead, &mut dyn Put) -> Result<(), Box<dyn std::error::Error>> + Sync,
{
    type Part = Part<S>;

    fn begin(&self) -> Part<S> {
        let deflated = Shared::default();
        let (level, deflater) = (self.target.level, self.target.deflater);
        Part {
            state: self.new.clone(),
            pen: Pen {
                bytes: vec![0; BLOCK],
                editor: Editor::default(),
                checker: self.target.checker.clone(),
                first: None,
                text: self.target.text.then(|| self.target.header.clone()),
                edited: Vec::new(),
                reference_lengths: self.target.reference_lengths.clone(),
                entries: self.indexed.then(Vec::new),
                blocks: BgzfWriter::with_deflater(deflated.clone(), level, deflater)
                    .parallel(false),
                deflated,
            },
        }
    }

    fn accept(&self, part: &mut Part<S>, read: &mut AsRead) -> bool {
        (self.edit)(&mut part.state, read, &mut part.pen).is_ok()
    }

    fn end(&self, part: &mut Part<S>, number: u64) -> bool {
        self.write(&mut part.pen, number).is_some()
    }

    fn stop(&self) {
        self.joint.stop();
        self.place.stop();
    }
}
