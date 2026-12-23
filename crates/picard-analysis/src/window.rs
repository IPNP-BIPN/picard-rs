//! A clean BAM written again on every core by a tool that knows what becomes of a record only once
//! it has read some of those after it, as one that marks the duplicates of a sorted file.
//!
//! A thread takes a piece of the file ([`crate::bam_pieces`]) and makes of its records what they are
//! judged by. The pieces have their turns in the order of the file: each takes over what the ones
//! before it left open and no later record can change, and leaves open what one can. What a thread
//! has taken over it judges beside the others, and a piece all of whose records are judged is
//! written by whichever thread comes by ([`crate::rewrite`]).

use std::collections::{BTreeMap, VecDeque};
use std::io;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Condvar, Mutex, PoisonError};

use crate::bam_pieces::{or_stop, Piece, Pieces, Reading, Relay};
use crate::bam_stream::{cores, Records};
use crate::rewrite::Pen;
use crate::stream_output::Output;

/// A record by the number of its piece, and its own in that.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct At {
    pub piece: u64,
    pub record: u32,
}

/// What a tool does with the records. `None` from any of it ends the run with nothing written.
pub trait Judge: Sync {
    /// What a thread has of its own.
    type Part: Send;
    /// What a piece leaves open.
    type Open: Send;
    /// What becomes of a record.
    type Verdict: Send;

    fn begin(&self) -> Self::Part;

    /// Reads the records of the piece `number`.
    fn read(&self, part: &mut Self::Part, number: u64, records: &mut Reading) -> Option<()>;

    /// The turn of the piece that was read, or, with `last`, that of the end of the file.
    fn turn(&self, part: &mut Self::Part, open: &mut Self::Open, last: bool) -> Option<()>;

    /// Judges what this thread has taken over: every record of the file is judged once.
    fn judge(&self, part: &mut Self::Part, verdicts: &mut Vec<(At, Self::Verdict)>) -> Option<()>;

    /// Puts the records of a piece, lent again, each of which has its verdict.
    fn put(
        &self,
        part: &mut Self::Part,
        records: &mut Reading,
        verdicts: Vec<Self::Verdict>,
        out: &mut Pen,
    ) -> Option<()>;
}

/// Has `judge` judge the records of `pieces`, the first of which finds `open`, and writes them to
/// `out`. What the threads had of their own in the end, or `None` where the records are to be read in
/// turn.
pub fn write<J: Judge>(
    pieces: &Pieces,
    out: &mut Output,
    judge: &J,
    open: J::Open,
) -> io::Result<Option<Vec<J::Part>>> {
    if !out.takes_encoded() {
        return Ok(None);
    }
    let threads = cores();
    let window = Window {
        pieces,
        judge,
        open: Relay::new(threads, open),
        queue: Mutex::new(Queue {
            first: 0,
            held: VecDeque::new(),
            most: 2 * threads,
            judging: 0,
            ended: false,
            stopped: false,
        }),
        moved: Condvar::new(),
        spare: Mutex::default(),
        parts: Mutex::default(),
    };
    let next = |own: &mut Own<J>| or_stop(|| window.stop(), || window.next(own));
    let written = out.fill_pens(next, |own, _, pen| window.put(own, pen))?;
    let parts = (window.parts.into_inner()).unwrap_or_else(PoisonError::into_inner);
    Ok(written.then_some(parts))
}

/// How far before the start of a record its unclipped 5' end may be, for the records of a sorted file
/// to be judged as it is read: what all short reads have, and what most long ones have, of which
/// more of the file is held.
const REACHES: [i32; 2] = [1_000, 1 << 17];

/// [`write`] of the records of a file sorted by coordinate, with what `judge` makes for a reach of
/// [`Placed`]. All of them back, and nothing written, where they are to be read in turn.
pub fn write_sorted<J: Judge>(
    mut records: Records,
    out: &mut Output,
    judge: impl Fn(i32) -> J,
) -> io::Result<Result<Vec<J::Part>, Records>>
where
    J::Open: Default,
{
    for reach in REACHES {
        let judge = judge(reach);
        let write = |pieces: Pieces| write(&pieces, out, &judge, J::Open::default());
        match records.in_pieces(true, true, write)? {
            Ok(parts) => return Ok(Ok(parts)),
            Err(again) => records = again,
        }
    }
    Ok(Err(records))
}

struct Window<'a, J: Judge> {
    pieces: &'a Pieces,
    judge: &'a J,
    open: Relay<J::Open>,
    queue: Mutex<Queue<J::Verdict>>,
    /// The queue is not as it was.
    moved: Condvar,
    /// Pieces that are written, to be read over.
    spare: Mutex<Vec<Piece>>,
    /// Of the threads that are done.
    parts: Mutex<Vec<J::Part>>,
}

struct Queue<V> {
    /// The number of the first piece that is held.
    first: u64,
    held: VecDeque<Arc<Held<V>>>,
    /// Past this many, no more are read while there is one that a thread may be about to judge.
    most: usize,
    /// How many threads are on their way from taking a piece to having judged.
    judging: usize,
    /// Whether all pieces are taken.
    ended: bool,
    stopped: bool,
}

/// A piece not all of whose records are judged, or that is not written yet.
struct Held<V> {
    piece: Mutex<Option<Piece>>,
    verdicts: Mutex<Vec<Option<V>>>,
    /// How many are still to come.
    missing: AtomicUsize,
}

struct Own<J: Judge> {
    part: Option<J::Part>,
    /// The piece to be written.
    judged: Option<Arc<Held<J::Verdict>>>,
    verdicts: Vec<(At, J::Verdict)>,
}

impl<J: Judge> Default for Own<J> {
    fn default() -> Self {
        Own {
            part: None,
            judged: None,
            verdicts: Vec::new(),
        }
    }
}

impl<J: Judge> Window<'_, J> {
    /// The number of the piece that `own` has to write next, after it has read and judged as many
    /// more as that takes; `Some(None)` after the last one.
    fn next(&self, own: &mut Own<J>) -> Option<Option<u64>> {
        loop {
            let mut queue = self.queue.lock().ok()?;
            loop {
                if queue.stopped {
                    return None;
                }
                let first = queue.held.front();
                let missing = first.map(|held| held.missing.load(Ordering::Acquire));
                if missing == Some(0) {
                    own.judged = queue.held.pop_front();
                    queue.first += 1;
                    self.moved.notify_all();
                    return Some(Some(queue.first - 1));
                }
                if queue.ended && queue.judging == 0 {
                    // None is to come for what is still held.
                    return missing.is_none().then(|| {
                        let mut parts = self.parts.lock().ok()?;
                        parts.extend(own.part.take());
                        None
                    });
                }
                if !queue.ended && (queue.judging == 0 || queue.held.len() < queue.most) {
                    break;
                }
                queue = self.moved.wait(queue).ok()?;
            }
            queue.judging += 1;
            drop(queue);
            self.read(own)?;
            self.queue.lock().ok()?.judging -= 1;
            self.moved.notify_all();
        }
    }

    /// Reads a piece, or ends the file after the last one, and judges what that takes over.
    fn read(&self, own: &mut Own<J>) -> Option<()> {
        let part = own.part.get_or_insert_with(|| self.judge.begin());
        let mut piece = self.spare.lock().ok()?.pop().unwrap_or_default();
        if let Some(number) = self.pieces.next(&mut piece)? {
            let mut records = self.pieces.lend(&mut piece);
            self.judge.read(part, number, &mut records)?;
            (records.clean() && records.encoded()).then_some(())?;
            let count = piece.rewind() as usize;
            let held = Arc::new(Held {
                piece: Mutex::new(Some(piece)),
                verdicts: Mutex::new((0..count).map(|_| None).collect()),
                missing: AtomicUsize::new(count),
            });
            self.open.pass(number, |open| {
                self.queue.lock().ok()?.held.push_back(held);
                self.judge.turn(part, open, false)
            })??;
        } else {
            self.spare.lock().ok()?.push(piece);
            if std::mem::replace(&mut self.queue.lock().ok()?.ended, true) {
                return Some(());
            }
            self.open.pass(self.pieces.taken()?, |open| {
                self.pieces.ended().then_some(())?;
                self.judge.turn(part, open, true)
            })??;
        }
        self.judge.judge(part, &mut own.verdicts)?;
        let mut verdicts = own.verdicts.drain(..).peekable();
        while let Some(&(At { piece, .. }, _)) = verdicts.peek() {
            let queue = self.queue.lock().ok()?;
            let place = piece.checked_sub(queue.first)? as usize;
            let held = queue.held.get(place)?.clone();
            drop(queue);
            let mut given = 0;
            let mut into = held.verdicts.lock().ok()?;
            while let Some((at, verdict)) = verdicts.next_if(|(at, _)| at.piece == piece) {
                into[at.record as usize] = Some(verdict);
                given += 1;
            }
            drop(into);
            held.missing.fetch_sub(given, Ordering::Release);
        }
        Some(())
    }

    fn put(&self, own: &mut Own<J>, pen: &mut Pen) -> Option<()> {
        let held = own.judged.take()?;
        let part = own.part.get_or_insert_with(|| self.judge.begin());
        let mut piece = held.piece.lock().ok()?.take()?;
        let verdicts = std::mem::take(&mut *held.verdicts.lock().ok()?);
        let verdicts = verdicts.into_iter().collect::<Option<_>>()?;
        let mut records = self.pieces.lend_again(&mut piece);
        self.judge.put(part, &mut records, verdicts, pen)?;
        self.spare.lock().ok()?.push(piece);
        Some(())
    }

    /// No thread is to wait for one that has given up.
    fn stop(&self) {
        self.open.stop();
        if let Ok(mut queue) = self.queue.lock() {
            queue.stopped = true;
        }
        self.moved.notify_all();
    }
}

/// Where a record is judged with others: its reference, none being the last one, and the coordinate
/// of its unclipped 5' end.
type Place = (u32, i32);

/// The records of a sorted file that one after them may still be judged with, by their places.
pub struct Open<I> {
    places: BTreeMap<Place, Vec<(At, I)>>,
    /// Where the last record starts.
    last: Place,
}

impl<I> Default for Open<I> {
    fn default() -> Self {
        Open {
            places: BTreeMap::new(),
            last: (0, i32::MIN),
        }
    }
}

/// What a thread makes of the records of a sorted file, each of which is judged with all those at its
/// place.
pub struct Placed<I> {
    /// How far before its start the place of a record may be.
    reach: i32,
    /// The number of the piece, and where its first record starts and its last one.
    piece: u64,
    starts: Option<(Place, Place)>,
    /// By the numbers of the records in it.
    items: Vec<Option<I>>,
    /// Those that are judged with others.
    order: Vec<(Place, u32)>,
    alone: Vec<u32>,
    /// What was open at the places taken over.
    carried: BTreeMap<Place, Vec<(At, I)>>,
    /// Those at one place, reused.
    ats: Vec<At>,
    group: Vec<I>,
    /// To make the next ones over, for what they have allocated.
    spare: Vec<I>,
}

impl<I: Default> Placed<I> {
    pub fn new(reach: i32) -> Self {
        Placed {
            reach,
            piece: 0,
            starts: None,
            items: Vec::new(),
            order: Vec::new(),
            alone: Vec::new(),
            carried: BTreeMap::new(),
            ats: Vec::new(),
            group: Vec::new(),
            spare: Vec::new(),
        }
    }

    /// Begins the piece `number`.
    pub fn begin(&mut self, number: u64) {
        self.piece = number;
        self.items.clear();
    }

    /// The item of the next record of the piece, to be made over what another had. `None` where the
    /// record starts before the last one.
    pub fn next(&mut self, (reference, start): (i32, i32)) -> Option<&mut I> {
        let start = (reference as u32, start);
        let (_, last) = self.starts.get_or_insert((start, start));
        (*last <= start).then_some(())?;
        *last = start;
        self.items.push(Some(self.spare.pop().unwrap_or_default()));
        self.items.last_mut()?.as_mut()
    }

    /// Has the record be judged with those that have their unclipped 5' ends at `coordinate`, or
    /// alone. `None` where that is too far before its start.
    pub fn place(&mut self, coordinate: Option<i32>) -> Option<()> {
        let record = self.items.len() as u32 - 1;
        let (_, (reference, start)) = self.starts?;
        let Some(coordinate) = coordinate else {
            self.alone.push(record);
            return Some(());
        };
        (coordinate >= start.saturating_sub(self.reach)).then_some(())?;
        self.order.push(((reference, coordinate), record));
        Some(())
    }

    /// To be called once the piece is read.
    pub fn sort(&mut self) {
        self.order.sort_unstable();
    }

    /// Takes over the places that no later record can be at, or, with `last`, all of them.
    pub fn turn(&mut self, open: &mut Open<I>, last: bool) -> Option<()> {
        if let Some((first, end)) = self.starts.take() {
            (open.last <= first).then_some(())?;
            open.last = end;
        }
        let (reference, start) = open.last;
        let limit = (reference, start.saturating_sub(self.reach));
        let rest = match last {
            true => BTreeMap::new(),
            false => open.places.split_off(&limit),
        };
        self.carried = std::mem::replace(&mut open.places, rest);
        let closed = (self.order).partition_point(|(place, _)| last || *place < limit);
        for (place, record) in self.order.drain(closed..) {
            let at = At {
                piece: self.piece,
                record,
            };
            let item = self.items[record as usize].take().expect("taken once");
            open.places.entry(place).or_default().push((at, item));
        }
        Some(())
    }

    /// Hands `judge` what was taken over, place by place, the records of each in the file's order.
    pub fn each(&mut self, mut judge: impl FnMut(&[At], &mut Vec<I>) -> Option<()>) -> Option<()> {
        let piece = self.piece;
        let items = &mut self.items;
        let mut own = |record: u32| {
            let item = items[record as usize].take().expect("taken once");
            (At { piece, record }, item)
        };
        let (ats, group) = (&mut self.ats, &mut self.group);
        let mut judged = |ats: &mut Vec<At>, group: &mut Vec<I>| {
            judge(ats, group)?;
            ats.clear();
            self.spare.append(group);
            Some(())
        };
        for (at, item) in self.alone.drain(..).map(&mut own) {
            ats.push(at);
            group.push(item);
            judged(ats, group)?;
        }
        let mut carried = std::mem::take(&mut self.carried).into_iter().peekable();
        let mut order = self.order.chunk_by(|a, b| a.0 == b.0).peekable();
        loop {
            let place = match (carried.peek(), order.peek()) {
                (Some((carried, _)), Some(own)) => (*carried).min(own[0].0),
                (Some((carried, _)), None) => *carried,
                (None, Some(own)) => own[0].0,
                (None, None) => break,
            };
            let before = carried.next_if(|(carried, _)| *carried == place);
            let after = order.next_if(|own| own[0].0 == place).unwrap_or_default();
            let after = after.iter().map(|&(_, record)| own(record));
            for (at, item) in before.into_iter().flat_map(|(_, open)| open).chain(after) {
                ats.push(at);
                group.push(item);
            }
            judged(ats, group)?;
        }
        self.order.clear();
        Some(())
    }
}
