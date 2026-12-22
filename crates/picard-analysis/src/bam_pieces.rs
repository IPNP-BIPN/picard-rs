//! A clean BAM read on every core: a thread takes the next few blocks of the file, inflates them,
//! learns from the thread that has the blocks before them where the first record begins, and decodes
//! the records ([`Pieces`]), for an accumulator of its own ([`share`]) or what else a tool makes.
//!
//! What the records of a [`crate::bam_stream::Lent`] cost beside their inflating and their use, the
//! copies from thread to thread and the waking of each, is not there, and the tool's own work is no
//! longer on one thread. It is for a tool to which the order of the records is nothing. Whatever a
//! clean file does not have ends the read with no answer: the reader that goes through the records in
//! order gives it, as before.

use std::fs::File;
use std::io::{self, Read};
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
use std::sync::{Condvar, Mutex};

use htsjdk_bam::index::Chunk;
use htsjdk_bam::record::BamRecord;

use crate::bam_stream::{
    block_length, cores, decode_next, inflate_block, read_outline, AsRead, Decoding, FIXED, HEADER,
    MAX_BLOCK,
};

/// How many compressed bytes a thread reads at a time. They inflate to about a megabyte, long enough
/// that taking them in turn is a hundredth of the work on them.
const PIECE: usize = 192 * 1024;

/// How many inflated bytes end a piece before that, as where a million reads are of one amplicon:
/// each thread holds what its piece inflates to, and as much of what is made of it.
const INFLATED: usize = 2 << 20;

/// What no piece ends in the middle of.
#[derive(Clone, Copy, Default, PartialEq)]
pub(crate) enum Whole {
    #[default]
    Records,
    /// Adjacent records of one name.
    Names,
    /// Adjacent records at one place, those of none being each on its own.
    Places,
}

/// What lends one record after the other.
pub trait Lending {
    fn next_encoded(&mut self) -> Option<AsRead<'_>>;
}

/// What goes along the pieces of a file in their order, from the thread that has one to the thread
/// that has the next. No thread may have more than one piece, nor there be more than `threads`.
pub struct Relay<T> {
    turn: Mutex<(u64, T)>,
    /// One for each piece in flight, so that a turn wakes the thread it is for and no other.
    moved: Vec<Condvar>,
    stopped: AtomicBool,
}

impl<T> Relay<T> {
    pub fn new(threads: usize, value: T) -> Relay<T> {
        Relay {
            turn: Mutex::new((0, value)),
            moved: (0..threads).map(|_| Condvar::new()).collect(),
            stopped: AtomicBool::new(false),
        }
    }

    fn slot(&self, piece: u64) -> &Condvar {
        &self.moved[(piece % self.moved.len() as u64) as usize]
    }

    /// What `with` makes of the value when it is the turn of `piece`; `None` once it is stopped.
    pub fn pass<R>(&self, piece: u64, with: impl FnOnce(&mut T) -> R) -> Option<R> {
        let mut turn = self.turn.lock().ok()?;
        while turn.0 != piece {
            if self.stopped.load(Ordering::Relaxed) {
                return None;
            }
            turn = self.slot(piece).wait(turn).ok()?;
        }
        let made = with(&mut turn.1);
        turn.0 += 1;
        self.slot(turn.0).notify_one();
        Some(made)
    }

    /// Has every [`Self::pass`] that waits, or will, answer `None`.
    pub fn stop(&self) {
        // Under the lock, so that none is between looking at the flag and going to sleep.
        let _turn = self.turn.lock();
        self.stopped.store(true, Ordering::Relaxed);
        self.moved.iter().for_each(Condvar::notify_all);
    }

    /// The value the last piece left.
    pub fn last(&mut self) -> Option<T>
    where
        T: Clone,
    {
        Some(self.turn.get_mut().ok()?.1.clone())
    }

    pub fn into_inner(self) -> Option<(u64, T)> {
        self.turn.into_inner().ok()
    }
}

/// The compressed file, from which the threads take pieces of whole blocks.
struct Blocks {
    file: File,
    /// What has been read after the last piece.
    begun: Vec<u8>,
    /// Where that is in the file.
    at: u64,
    pieces: u64,
}

impl Blocks {
    /// The next blocks into `piece`, its number and where it is in the file: `Ok(None)` at the end of
    /// a file whose blocks were all whole, and an error where one is not what htsjdk's reader takes.
    fn take(&mut self, piece: &mut Vec<u8>) -> io::Result<Option<(u64, u64)>> {
        piece.clear();
        piece.append(&mut self.begun);
        let more = PIECE - piece.len();
        let read = (&mut self.file).take(more as u64).read_to_end(piece)?;
        let (mut whole, mut inflated) = (0, 0);
        while let Some(head) = piece.get(whole..whole + HEADER) {
            let length = block_length(head).ok_or(io::ErrorKind::InvalidData)?;
            if piece.len() - whole < length || inflated >= INFLATED {
                break;
            }
            whole += length;
            inflated += declared(&piece[whole - length..whole]);
        }
        // A piece is longer than any block, so only the file's end leaves none.
        if whole == 0 {
            return match read == 0 && piece.is_empty() {
                true => Ok(None),
                false => Err(io::ErrorKind::UnexpectedEof.into()),
            };
        }
        self.begun.extend_from_slice(&piece[whole..]);
        piece.truncate(whole);
        self.pieces += 1;
        self.at += whole as u64;
        Ok(Some((self.pieces - 1, self.at - whole as u64)))
    }
}

/// Where the blocks of a piece are in the file, each with how many of the piece's inflated bytes
/// there are from its first one on. The last is the next piece's first, with none.
#[derive(Default)]
struct Places(Vec<(usize, u64)>);

impl Places {
    fn read(&mut self, piece: &[u8], mut address: u64) {
        let mut left = blocks(piece).map(declared).sum();
        self.0.clear();
        for block in blocks(piece) {
            self.0.push((left, address));
            left -= declared(block);
            address += block.len() as u64;
        }
        self.0.push((0, address));
    }

    /// `BlockCompressedInputStream.getFilePointer` with `left` of the bytes still to be read, the
    /// block that `at` tells being no later than theirs, and made theirs.
    fn pointer(&self, at: &mut usize, left: usize) -> u64 {
        // That of an exhausted block is the next one's.
        while self.0[*at].0 > left && self.0[*at + 1].0 >= left {
            *at += 1;
        }
        let (from, address) = self.0[*at];
        address << 16 | (from - left) as u64
    }
}

/// What a piece leaves to the next one.
struct Begun {
    /// How many inflated bytes there are to the first record.
    header: usize,
    /// The beginning of the record the piece ended in.
    record: Vec<u8>,
    /// The reference the last record is on, that of an unplaced one being the highest.
    reference: u32,
    /// How many records there have been.
    records: u64,
    /// The file pointer where the next record begins, of [`Pieces::placed`].
    pointer: u64,
}

/// Room before a piece's bytes for the beginning of its first record.
const ROOM: usize = MAX_BLOCK;

/// How many bytes the adjacent records of one name may have.
const LONGEST: usize = 64 << 20;

/// What is done with the records of a file, on several threads.
pub(crate) trait Work: Sync {
    /// What a thread has of its own.
    type Part: Send;

    fn begin(&self) -> Self::Part;

    /// Takes the next record of the thread's piece. `false` ends the read with no answer.
    fn accept(&self, part: &mut Self::Part, read: &mut AsRead) -> bool;

    /// The piece called `number`, from zero on along the file, has no more records.
    fn end(&self, _: &mut Self::Part, _number: u64) -> bool {
        true
    }

    /// Nothing that follows the pieces taken matters any more.
    fn done(&self) -> bool {
        false
    }

    /// A thread has given up: none is to wait for another any more.
    fn stop(&self) {}
}

/// The records of a file, for threads that each take a piece of them at a time.
pub struct Pieces {
    how: Decoding,
    /// Whether a record is to pass validation in silence.
    validated: bool,
    /// Whether no record may go back to an earlier reference, nor to any after an unplaced one.
    in_order: bool,
    whole: Whole,
    /// Whether [`Piece::chunk`] is asked for.
    placed: bool,
    length: u64,
    blocks: Mutex<Blocks>,
    relay: Relay<Begun>,
}

/// A piece of a file, and what a thread needs to read the next one.
pub struct Piece {
    decompressor: libdeflater::Decompressor,
    deflated: Vec<u8>,
    inflated: Vec<u8>,
    places: Places,
    /// Where its next record is in `inflated`, and where its last one ends.
    at: usize,
    end: usize,
    /// How many records of the file there are before the next one.
    records: u64,
    /// `at` and `records` at its first one.
    first: (usize, u64),
    scratch: Vec<u8>,
    record: BamRecord,
    block: usize,
    chunk: Chunk,
}

impl Default for Piece {
    fn default() -> Piece {
        Piece {
            decompressor: libdeflater::Decompressor::new(),
            deflated: Vec::new(),
            inflated: Vec::new(),
            places: Places::default(),
            at: 0,
            end: 0,
            records: 0,
            first: (0, 0),
            scratch: Vec::new(),
            record: BamRecord::default(),
            block: 0,
            chunk: Chunk { start: 0, end: 0 },
        }
    }
}

impl Piece {
    /// The file pointers around the record last read, of [`Pieces::placed`].
    pub fn chunk(&self) -> Chunk {
        self.chunk
    }

    /// Goes back to the first record, and answers how many have been read.
    pub fn rewind(&mut self) -> u64 {
        let read = self.records;
        (self.at, self.records) = self.first;
        read - self.records
    }

    /// The next record, which has been read before, with its bytes.
    fn outline(&mut self) -> Option<Option<AsRead<'_>>> {
        let bytes = &self.inflated[self.at..self.end];
        let Some(length) = bytes.first_chunk() else {
            return Some(None);
        };
        let bytes = &bytes[..4 + u32::from_le_bytes(*length) as usize];
        read_outline(&mut self.record, bytes)?;
        self.at += bytes.len();
        self.records += 1;
        Some(Some(AsRead {
            record: &mut self.record,
            bytes: Some(bytes),
            group: None,
            number: self.records - 1,
        }))
    }
}

/// The records of a piece.
pub struct Reading<'a> {
    pieces: &'a Pieces,
    piece: &'a mut Piece,
    again: bool,
    clean: bool,
    encoded: bool,
}

impl Reading<'_> {
    /// Whether what ended them was the piece's end.
    pub fn clean(&self) -> bool {
        self.clean
    }

    /// Whether every one was lent with its bytes.
    pub fn encoded(&self) -> bool {
        self.encoded
    }
}

impl Lending for Reading<'_> {
    fn next_encoded(&mut self) -> Option<AsRead<'_>> {
        let read = match self.again {
            true => self.piece.outline(),
            false => self.pieces.read(self.piece),
        };
        self.clean &= read.is_some();
        let read = read?;
        self.encoded &= read.as_ref().is_none_or(|read| read.bytes.is_some());
        read
    }
}

impl Pieces {
    /// Those of the file at `path`, whose header is `header` inflated bytes long. `None` where it is
    /// not a file.
    pub(crate) fn new(
        path: &str,
        header: usize,
        how: Decoding,
        validated: bool,
        in_order: bool,
        whole: Whole,
    ) -> Option<Pieces> {
        let file = File::open(path).ok()?;
        let length = file.metadata().ok().filter(|m| m.is_file())?.len();
        let begun = Begun {
            header,
            record: Vec::new(),
            reference: 0,
            records: 0,
            pointer: 0,
        };
        Some(Pieces {
            how,
            validated,
            in_order,
            whole,
            placed: false,
            length,
            blocks: Mutex::new(Blocks {
                file,
                begun: Vec::new(),
                at: 0,
                pieces: 0,
            }),
            relay: Relay::new(cores(), begun),
        })
    }

    /// Has [`Piece::chunk`] say where each record is in the file.
    pub fn placed(mut self) -> Pieces {
        self.placed = true;
        self
    }

    /// Reads the next piece into `piece`, and answers which it is, from zero on along the file:
    /// `Some(None)` where there is none left, and `None` where the file is not clean.
    pub fn next(&self, piece: &mut Piece) -> Option<Option<u64>> {
        or_stop(|| self.relay.stop(), || self.take(piece))
    }

    fn take(&self, piece: &mut Piece) -> Option<Option<u64>> {
        let taken = self.blocks.lock().ok()?.take(&mut piece.deflated).ok()?;
        let Some((number, address)) = taken else {
            return Some(None);
        };
        inflate(
            &mut piece.decompressor,
            &piece.deflated,
            &mut piece.inflated,
        )?;
        if self.placed {
            piece.places.read(&piece.deflated, address);
        }
        let last = address + piece.deflated.len() as u64 == self.length;
        let whole = if last { Whole::Records } else { self.whole };
        let (inflated, places) = (&mut piece.inflated, &piece.places);
        let (start, end, first, from) = self.relay.pass(number, |begun| {
            let headed = begun.header > 0;
            let (start, end, first) = cut(inflated, begun, self.in_order, whole)?;
            let mut from = begun.pointer;
            if self.placed {
                let pointer = |at: usize| places.pointer(&mut 0, inflated.len() - at);
                if headed {
                    from = pointer(start);
                }
                // One in which no record ends has nothing but more of the one begun before it.
                if headed || start < end {
                    begun.pointer = pointer(end);
                }
            }
            Some((start, end, first, from))
        })??;
        (piece.first, piece.end) = ((start, first), end);
        piece.rewind();
        (piece.block, piece.chunk.end) = (0, from);
        Some(Some(number))
    }

    /// What lends the records of `piece` that are left.
    pub fn lend<'a>(&'a self, piece: &'a mut Piece) -> Reading<'a> {
        Reading {
            pieces: self,
            piece,
            again: false,
            clean: true,
            encoded: true,
        }
    }

    /// [`Self::lend`] of records that were all lent with their bytes before: with these, and of
    /// their fields the fixed ones, the name and the CIGAR.
    pub fn lend_again<'a>(&'a self, piece: &'a mut Piece) -> Reading<'a> {
        Reading {
            again: true,
            ..self.lend(piece)
        }
    }

    /// How many pieces have been taken.
    pub(crate) fn taken(&self) -> Option<u64> {
        Some(self.blocks.lock().ok()?.pieces)
    }

    /// The next record of `piece`: `Some(None)` after its last one, and `None` where the file is not
    /// clean or the record would not pass validation in silence.
    pub fn read<'a>(&self, piece: &'a mut Piece) -> Option<Option<AsRead<'a>>> {
        if piece.at == piece.end {
            return Some(None);
        }
        let (at, bytes) = (piece.at, &mut piece.inflated[..piece.end]);
        let next = decode_next(bytes, at, &self.how, &mut piece.scratch, &mut piece.record)?;
        if self.validated && !next.passes {
            return None;
        }
        piece.at += next.used;
        piece.records += 1;
        if self.placed {
            let left = piece.inflated.len() - piece.at;
            let end = piece.places.pointer(&mut piece.block, left);
            piece.chunk = Chunk {
                start: piece.chunk.end,
                end,
            };
        }
        Some(Some(AsRead {
            record: &mut piece.record,
            bytes: next.with_bytes.then_some(&piece.inflated[at..piece.at]),
            group: next.group,
            number: piece.records - 1,
        }))
    }

    /// Whether, once there are no more pieces, the last record was a whole one.
    pub fn ended(&self) -> bool {
        let turn = self.relay.turn.lock();
        turn.is_ok_and(|turn| turn.1.header == 0 && turn.1.record.is_empty())
    }
}

/// The records of `pieces` shared out among threads, and what each made of its own. `None` where the
/// file is not clean, a record would not pass validation in silence (when that is asked of it), or
/// `work` ends it: nothing is known then but that the file is to be read in order.
pub(crate) fn share<W: Work>(pieces: &Pieces, work: &W) -> Option<Vec<W::Part>> {
    let threads = cores().min(pieces.length as usize / PIECE + 1);
    let parts = on_threads(threads, || {
        let (mut part, mut piece) = (work.begin(), Piece::default());
        let run = || {
            while !work.done() {
                let Some(number) = pieces.next(&mut piece)? else {
                    break;
                };
                while let Some(mut read) = pieces.read(&mut piece)? {
                    if !work.accept(&mut part, &mut read) {
                        return None;
                    }
                }
                if !work.end(&mut part, number) {
                    return None;
                }
            }
            Some(())
        };
        or_stop(|| work.stop(), run)?;
        Some(part)
    });
    parts.filter(|_| work.done() || pieces.ended())
}

/// What `run` answers on each of `threads` threads, this one among them, or `None` where one did.
pub fn on_threads<T: Send>(threads: usize, run: impl Fn() -> Option<T> + Sync) -> Option<Vec<T>> {
    std::thread::scope(|scope| {
        let others: Vec<_> = (1..threads).map(|_| scope.spawn(&run)).collect();
        let own = run();
        let joined = others.into_iter().map(|other| {
            let joined = other.join();
            joined.unwrap_or_else(|panic| std::panic::resume_unwind(panic))
        });
        // All are joined before any answer is looked at.
        let others: Vec<_> = joined.collect();
        std::iter::once(own).chain(others).collect()
    })
}

/// Pieces that are taken by their numbers, as many as `pieces`.
pub(crate) fn numbered(pieces: usize) -> impl Fn(&mut ()) -> Option<Option<u64>> + Sync {
    let next = AtomicU64::new(0);
    move |()| {
        let piece = next.fetch_add(1, Ordering::Relaxed);
        Some((piece < pieces as u64).then_some(piece))
    }
}

/// What `run` answers. Where that is nothing, or it panics, `stop` is there for the threads that
/// would wait for this one.
pub fn or_stop<T>(stop: impl Fn(), run: impl FnOnce() -> Option<T>) -> Option<T> {
    struct OnDrop<F: Fn()>(F);

    impl<F: Fn()> Drop for OnDrop<F> {
        fn drop(&mut self) {
            (self.0)();
        }
    }

    let stop = OnDrop(stop);
    let made = run()?;
    std::mem::forget(stop);
    Some(made)
}

fn blocks(piece: &[u8]) -> impl Iterator<Item = &[u8]> {
    let mut rest = piece;
    std::iter::from_fn(move || {
        let (block, after) = rest.split_at(block_length(rest.get(..HEADER)?)?);
        rest = after;
        Some(block)
    })
}

/// How long a block says that it is inflated.
fn declared(block: &[u8]) -> usize {
    let size = block.last_chunk().expect("a footer");
    u32::from_le_bytes(*size) as usize
}

/// The blocks of `piece` into `out`, after [`ROOM`].
fn inflate(
    decompressor: &mut libdeflater::Decompressor,
    piece: &[u8],
    out: &mut Vec<u8>,
) -> Option<()> {
    // Written over whole, so zeroed only where it grows.
    out.resize(ROOM + blocks(piece).map(declared).sum::<usize>(), 0);
    let mut at = ROOM;
    for block in blocks(piece) {
        inflate_block(decompressor, block, &mut out[at..]).ok()?;
        at += declared(block);
    }
    Some(())
}

/// Where the whole records of `inflated` are, and how many came before them, once what was `begun`
/// of the first is in front of the rest of it, and leaves what is begun of the next. `None` for a
/// length no record has, or a record on an earlier reference than the one before it, where they are
/// to be `in_order`. The records that are to be with the ones that may follow are left too.
fn cut(
    inflated: &mut Vec<u8>,
    begun: &mut Begun,
    in_order: bool,
    whole: Whole,
) -> Option<(usize, usize, u64)> {
    let mut start = ROOM;
    let header = begun.header.min(inflated.len() - ROOM);
    begun.header -= header;
    start += header;
    if begun.record.len() <= start {
        start -= begun.record.len();
        inflated[start..start + begun.record.len()].copy_from_slice(&begun.record);
    } else {
        inflated.splice(..start, begun.record.iter().copied());
        start = 0;
    }
    let first = begun.records;
    let mut end = start;
    // Where the records of the last name, or at the last place, begin, how many come before them, and
    // what they have in common.
    let mut last = (start, first, &[][..]);
    while let Some(head) = inflated.get(end..end + 8) {
        let int = |at: usize| i32::from_le_bytes(head[at..at + 4].try_into().expect("four bytes"));
        let length = usize::try_from(int(0)).ok()?;
        if inflated.len() - end - 4 < length {
            break;
        }
        let reference = int(4) as u32;
        if in_order && reference < begun.reference {
            return None;
        }
        let common: &[u8] = match whole {
            Whole::Records => &[],
            Whole::Names => {
                let length = usize::from(*inflated.get(end + 12)?);
                inflated.get(end + FIXED..end + FIXED + length)?
            }
            Whole::Places => inflated.get(end + 4..end + 12)?,
        };
        if common != last.2 || whole == Whole::Places && reference == u32::MAX {
            last = (end, begun.records, common);
        }
        begun.reference = reference;
        begun.records += 1;
        end += 4 + length;
    }
    if whole != Whole::Records {
        (end, begun.records) = (last.0, last.1);
        // Copied from piece to piece, more would take longer than the read in turn.
        if inflated.len() - end > LONGEST {
            return None;
        }
    }
    begun.record.clear();
    begun.record.extend_from_slice(&inflated[end..]);
    Some((start, end, first))
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use crate::stream_output::Output;
    use std::io::Write;

    /// What deflates well is cut into short pieces too, one after the other the whole file.
    #[test]
    fn no_piece_inflates_to_much() {
        let path = std::env::temp_dir().join(format!("pieces.{}.gz", std::process::id()));
        let mut out = htsjdk_bgzf::BgzfWriter::new(Vec::new());
        out.write_all(&vec![7; 20 << 20]).unwrap();
        let whole = out.into_inner().unwrap();
        std::fs::write(&path, &whole).unwrap();
        let mut file = Blocks {
            file: File::open(&path).unwrap(),
            begun: Vec::new(),
            at: 0,
            pieces: 0,
        };
        let (mut piece, mut taken) = (Vec::new(), Vec::new());
        while let Some((_, at)) = file.take(&mut piece).unwrap() {
            assert_eq!(at, taken.len() as u64);
            assert!(blocks(&piece).map(declared).sum::<usize>() < INFLATED + MAX_BLOCK);
            taken.append(&mut piece);
        }
        std::fs::remove_file(&path).unwrap();
        assert!(taken == whole);
    }

    /// Writes a BAM of the lines that `line` makes of each number, bases and qualities, the last two
    /// being such that there are several pieces of them. Its text is `head` and these.
    pub fn write_bam(path: &str, head: &str, line: impl Fn(usize, &str, &str) -> String) -> String {
        let mut seed = 1u32;
        let mut one_of = |of: &[u8]| {
            seed = seed.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
            char::from(of[(seed >> 16) as usize % of.len()])
        };
        let mut text = head.to_string();
        for i in 0..30_000 {
            let length = 60 + i % 41;
            let bases: String = (0..length).map(|_| one_of(b"ACGT")).collect();
            let qualities: String = (0..length).map(|_| one_of(b"#+5:?DGI")).collect();
            text += &line(i, &bases, &qualities);
        }
        let (header, records) = htsjdk_bam::sam_file::read_sam(&text).unwrap();
        let mut out = Output::create(path, &header, false).unwrap();
        records.iter().for_each(|record| out.write(record).unwrap());
        out.finish(false, false).unwrap();
        assert!(std::fs::metadata(path).unwrap().len() > 4 * super::PIECE as u64);
        text
    }
}
