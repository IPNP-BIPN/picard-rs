//! What `LiftoverVcf` shares with other tools: htsjdk's `VCFEncoder.formatVCFDouble`, and the
//! `SortingCollection` the tool writes its output through. The tool itself is
//! `bin/LiftoverVcf.rs`.

use std::fs::File;
use std::io::{BufReader, BufWriter, Seek};
use std::os::unix::fs::FileExt;
use std::sync::{Arc, Mutex};

/// `VCFEncoder.formatVCFDouble`, which is how a computed number reaches the file.
pub fn format_vcf_double(value: f64) -> String {
    if value < 1.0 {
        if value < 0.01 {
            if value.abs() >= 1e-20 {
                return format!("{value:.3e}");
            }
            return "0.00".to_string();
        }
        return format!("{value:.3}");
    }
    format!("{value:.2}")
}

/// `SortingCollection` over encoded lines: each held as its target contig index, its start and
/// its bytes, a full buffer of `max_records_in_ram` sorted (stably) and spilled to an unlinked
/// file in `tmp_dir`, the runs merged back with ties going to the earlier run. Unsorted, every
/// key is equal and the lines come back in the order they were added.
pub struct LineSpool {
    sort: bool,
    max_records_in_ram: usize,
    tmp_dir: std::path::PathBuf,
    ram: Lines,
    runs: Vec<Stretch>,
}

/// A sorted run in the file that those of a spool are in, one after the other: what is still to be
/// read of it.
struct Stretch {
    file: Arc<File>,
    at: u64,
    end: u64,
}

impl std::io::Read for Stretch {
    fn read(&mut self, buffer: &mut [u8]) -> std::io::Result<usize> {
        let length = buffer.len().min((self.end - self.at) as usize);
        let read = self.file.read_at(&mut buffer[..length], self.at)?;
        self.at += read as u64;
        Ok(read)
    }
}

/// Where a line is to go: its contig and its start.
type Place = (u32, i64);

/// Lines one after the other in blocks of memory, which cost a line nothing of its own.
#[derive(Default)]
pub struct Lines {
    keys: Vec<LineKey>,
    blocks: Vec<Vec<u8>>,
    /// The block the next line goes to.
    filling: usize,
}

struct LineKey {
    contig: u32,
    start: i64,
    block: u32,
    at: u32,
    length: u32,
}

impl Lines {
    const BLOCK: usize = 1 << 20;

    fn add(&mut self, (contig, start): Place, parts: &[&[u8]]) {
        let length = parts.iter().map(|part| part.len()).sum();
        if let Some(block) = self.blocks.get(self.filling) {
            if block.capacity() - block.len() < length {
                self.filling += 1;
            }
        }
        if self.filling == self.blocks.len() {
            self.blocks.push(Vec::with_capacity(Self::BLOCK));
        }
        let block = &mut self.blocks[self.filling];
        self.keys.push(LineKey {
            contig,
            start,
            block: self.filling as u32,
            at: block.len() as u32,
            length: length as u32,
        });
        for part in parts {
            block.extend_from_slice(part);
        }
    }

    fn sort(&mut self) {
        self.keys.sort_by_key(|key| (key.contig, key.start));
    }

    fn get(&self, index: usize) -> Option<(Place, &[u8])> {
        let key = self.keys.get(index)?;
        let line = &self.blocks[key.block as usize][key.at as usize..][..key.length as usize];
        Some(((key.contig, key.start), line))
    }

    /// Forgets the lines and keeps the memory they were in.
    fn clear(&mut self) {
        self.keys.clear();
        self.blocks.iter_mut().for_each(Vec::clear);
        self.filling = 0;
    }
}

impl LineSpool {
    pub fn new(sort: bool, max_records_in_ram: usize, tmp_dir: std::path::PathBuf) -> Self {
        LineSpool {
            sort,
            max_records_in_ram: max_records_in_ram.max(1),
            tmp_dir,
            ram: Lines::default(),
            runs: Vec::new(),
        }
    }

    /// One of `MAX_RECORDS_IN_RAM` and `TMP_DIR` as the command line has them.
    pub fn from_args(sort: bool, args: &[String]) -> Result<Self, String> {
        let (max_records_in_ram, tmp_dir) = crate::sort_sam::sorting_args(args)?;
        Ok(LineSpool::new(sort, max_records_in_ram, tmp_dir))
    }

    /// [`Self::from_args`], shared out among as many spools as there are threads.
    pub fn shards_from_args(args: &[String]) -> Result<Vec<Mutex<Self>>, String> {
        let (max_records_in_ram, tmp_dir) = crate::sort_sam::sorting_args(args)?;
        let threads = crate::bam_stream::cores();
        let new = || LineSpool::new(true, max_records_in_ram / threads, tmp_dir.clone());
        Ok((0..threads).map(|_| Mutex::new(new())).collect())
    }

    /// Holds a line in the one of `shards` that has all the lines of its place. Those of places near
    /// each other are in the same one, so that threads that are at different places seldom meet.
    pub fn add_to(
        shards: &[Mutex<Self>],
        contig: u32,
        start: i64,
        parts: &[&[u8]],
    ) -> std::io::Result<()> {
        let shard = &shards[((start >> 14) as usize).wrapping_add(contig as usize) % shards.len()];
        let mut shard = shard.lock().expect("no thread has failed");
        shard.add(contig, start, parts)
    }

    /// Holds the line `parts` make one after the other.
    pub fn add(&mut self, contig: u32, start: i64, parts: &[&[u8]]) -> std::io::Result<()> {
        if self.ram.keys.len() == self.max_records_in_ram {
            self.spill()?;
        }
        let place = if self.sort { (contig, start) } else { (0, 0) };
        self.ram.add(place, parts);
        Ok(())
    }

    fn spill(&mut self) -> std::io::Result<()> {
        self.ram.sort();
        let mut run = self.new_run()?;
        for index in 0..self.ram.keys.len() {
            let line = self.ram.get(index).expect("a line held");
            write_spilled(&mut run, line)?;
        }
        self.ram.clear();
        self.end_run(run)?;
        if self.runs.len() == MAX_OPEN_RUNS {
            let mut merged = SpoolLines::merge(std::mem::take(&mut self.runs))?;
            let mut run = self.new_run()?;
            while let Some(line) = merged.next_held()? {
                write_spilled(&mut run, line)?;
            }
            self.end_run(run)?;
        }
        Ok(())
    }

    /// What sorted lines are written to: the end of the file that the other runs are in.
    fn new_run(&self) -> std::io::Result<BufWriter<Arc<File>>> {
        let file = match self.runs.last() {
            Some(run) => Arc::clone(&run.file),
            None => Arc::new(unlinked_file(&self.tmp_dir)?),
        };
        Ok(BufWriter::with_capacity(1 << 17, file))
    }

    fn end_run(&mut self, run: BufWriter<Arc<File>>) -> std::io::Result<()> {
        let mut file = run.into_inner().map_err(|e| e.into_error())?;
        let at = self.runs.last().map_or(0, |run| run.end);
        let end = file.stream_position()?;
        self.runs.push(Stretch { file, at, end });
        Ok(())
    }

    /// `doneAdding` and `iterator`: the lines in order, from RAM when nothing spilled.
    pub fn into_lines(mut self) -> std::io::Result<SpoolLines> {
        if self.runs.is_empty() {
            self.ram.sort();
            return Ok(SpoolLines::Ram(self.ram, 0));
        }
        if !self.ram.keys.is_empty() {
            self.spill()?;
        }
        self.ram = Lines::default();
        SpoolLines::merge(self.runs)
    }
}

fn write_spilled(
    run: &mut impl std::io::Write,
    ((contig, start), line): (Place, &[u8]),
) -> std::io::Result<()> {
    let mut key = [0u8; 16];
    key[..4].copy_from_slice(&contig.to_le_bytes());
    key[4..12].copy_from_slice(&start.to_le_bytes());
    key[12..].copy_from_slice(&(line.len() as u32).to_le_bytes());
    run.write_all(&key)?;
    run.write_all(line)
}

/// A file in `tmp_dir` that is gone once it is closed.
pub fn unlinked_file(tmp_dir: &std::path::Path) -> std::io::Result<File> {
    static NEXT: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
    let n = NEXT.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    let path = tmp_dir.join(format!("picard-rs.{}.{n}.tmp", std::process::id()));
    let file = File::options()
        .read(true)
        .write(true)
        .create_new(true)
        .open(&path)?;
    // shortcut: unlinking an open file keeps it readable on Unix only; Windows is not a target.
    std::fs::remove_file(&path)?;
    Ok(file)
}

/// How many runs are read at once. Merging the runs so far into one gives the same order, since
/// they all come before the runs still to come.
const MAX_OPEN_RUNS: usize = 256;

/// A run on its way back, and the line it is at.
pub struct Run {
    file: BufReader<Stretch>,
    line: Vec<u8>,
}

impl Run {
    /// Reads the next line, and answers where it goes.
    fn next_line(&mut self) -> std::io::Result<Option<Place>> {
        use std::io::{BufRead, Read};
        if self.file.fill_buf()?.is_empty() {
            return Ok(None);
        }
        let mut key = [0u8; 16];
        self.file.read_exact(&mut key)?;
        let length = u32::from_le_bytes(key[12..].try_into().expect("four bytes"));
        self.line.resize(length as usize, 0);
        self.file.read_exact(&mut self.line)?;
        Ok(Some((
            u32::from_le_bytes(key[..4].try_into().expect("four bytes")),
            i64::from_le_bytes(key[4..12].try_into().expect("eight bytes")),
        )))
    }
}

/// A [`LineSpool`]'s lines in order.
pub enum SpoolLines {
    /// Those held, and how many were given.
    Ram(Lines, usize),
    Merge {
        runs: Vec<Run>,
        /// Where the line of each run goes and which run it is, so that the top is the least with
        /// ties going to the earlier run.
        heap: std::collections::BinaryHeap<std::cmp::Reverse<(Place, usize)>>,
        /// Whether the line at the top has been given.
        given: bool,
    },
}

impl SpoolLines {
    fn merge(runs: Vec<Stretch>) -> std::io::Result<SpoolLines> {
        let mut heap = std::collections::BinaryHeap::new();
        let mut open = Vec::new();
        for (index, run) in runs.into_iter().enumerate() {
            let mut run = Run {
                file: BufReader::with_capacity(1 << 15, run),
                line: Vec::new(),
            };
            if let Some(place) = run.next_line()? {
                heap.push(std::cmp::Reverse((place, index)));
            }
            open.push(run);
        }
        Ok(SpoolLines::Merge {
            runs: open,
            heap,
            given: false,
        })
    }

    /// The next line.
    pub fn next_line(&mut self) -> std::io::Result<Option<&[u8]>> {
        Ok(self.next_held()?.map(|(_, line)| line))
    }

    /// The next line and where it goes.
    fn next_held(&mut self) -> std::io::Result<Option<(Place, &[u8])>> {
        use std::collections::binary_heap::PeekMut;
        match self {
            SpoolLines::Ram(lines, next) => {
                *next += 1;
                Ok(lines.get(*next - 1))
            }
            SpoolLines::Merge { runs, heap, given } => {
                if std::mem::replace(given, true) {
                    if let Some(mut top) = heap.peek_mut() {
                        match runs[top.0 .1].next_line()? {
                            Some(place) => top.0 .0 = place,
                            None => drop(PeekMut::pop(top)),
                        }
                    }
                }
                let top = heap.peek();
                Ok(top.map(|top| (top.0 .0, &runs[top.0 .1].line[..])))
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::{Arc, LineSpool};

    fn drain(spool: LineSpool) -> Vec<String> {
        let mut lines = spool.into_lines().unwrap();
        let next = || Some(String::from_utf8(lines.next_line().unwrap()?.into()).unwrap());
        std::iter::from_fn(next).collect()
    }

    #[test]
    fn more_runs_than_may_be_open_sort_the_same() {
        let mut spool = LineSpool::new(true, 1, std::env::temp_dir());
        let key = |i: usize| (i % 3, i % 7);
        for i in 0..600 {
            let line = format!("{i}");
            let (contig, start) = key(i);
            spool
                .add(contig as u32, start as i64, &[line.as_bytes()])
                .unwrap();
        }
        // As many spools as there are cores would else run out of file handles.
        let one = &spool.runs[0].file;
        assert!(spool.runs.iter().all(|run| Arc::ptr_eq(&run.file, one)));
        let mut expected: Vec<usize> = (0..600).collect();
        expected.sort_by_key(|i| key(*i));
        let expected: Vec<String> = expected.iter().map(usize::to_string).collect();
        assert_eq!(drain(spool), expected);
    }

    /// Lines longer than a block of memory, and empty ones, on their own and spilled.
    #[test]
    fn a_line_may_be_of_any_length() {
        for max in [2, 100] {
            let mut spool = LineSpool::new(true, max, std::env::temp_dir());
            let lengths = [0, 3 << 20, 5, (1 << 20) - 5, 1, 0, 1 << 20];
            for (i, length) in lengths.into_iter().enumerate() {
                let line = vec![b'0' + i as u8; length];
                let (one, other) = line.split_at(length / 3);
                spool.add(0, -(i as i64), &[one, other]).unwrap();
            }
            let line = |i: usize| (b'0' + i as u8) as char;
            let expected = (0..lengths.len()).rev();
            let expected: Vec<String> = expected
                .map(|i| line(i).to_string().repeat(lengths[i]))
                .collect();
            assert!(drain(spool) == expected, "max {max}");
        }
    }

    #[test]
    fn a_spilled_sort_is_the_stable_sort() {
        let keys = [(1, 5), (0, 9), (1, 5), (0, 2), (2, 1), (0, 9), (1, 1)];
        for max in [1, 2, 3, 100] {
            let mut sorted = LineSpool::new(true, max, std::env::temp_dir());
            let mut unsorted = LineSpool::new(false, max, std::env::temp_dir());
            for (i, (contig, start)) in keys.iter().enumerate() {
                let line = format!("{contig}:{start}#{i}");
                sorted.add(*contig, *start, &[line.as_bytes()]).unwrap();
                unsorted.add(*contig, *start, &[line.as_bytes()]).unwrap();
            }
            let mut expected: Vec<_> = keys.iter().enumerate().collect();
            expected.sort_by_key(|(_, k)| **k);
            let expected: Vec<String> = expected
                .iter()
                .map(|(i, (c, s))| format!("{c}:{s}#{i}"))
                .collect();
            assert_eq!(drain(sorted), expected, "max {max}");
            let in_order: Vec<String> = keys
                .iter()
                .enumerate()
                .map(|(i, (c, s))| format!("{c}:{s}#{i}"))
                .collect();
            assert_eq!(drain(unsorted), in_order, "max {max}");
        }
    }
}
