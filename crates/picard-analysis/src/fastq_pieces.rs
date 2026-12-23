//! FASTQ files read on every core: a thread takes the text of the next few records, of both files
//! where there are two, and makes the records of it.
//!
//! Only text with nothing to refuse and no blank line is read so. Anything else ends the read with
//! no answer, for [`crate::fastq_to_sam::fastq_records`] to give in the order of the file.

use std::io::{BufRead, Read};
use std::sync::Mutex;

use htsjdk_bam::fastq::get_sam_read_name_from_fastq_header;
use htsjdk_bam::record::BamRecord;

use crate::fastq_to_sam::{open_fastq, pair_name, plain, FastqSource, FullOptions, Maker};
use crate::rewrite::Put;

/// How much text of a file is read at a time.
const PIECE: usize = 1 << 20;

/// The files, read on by one thread at a time.
struct Files {
    first: Lines,
    second: Option<Lines>,
    pieces: u64,
}

struct Lines {
    file: Box<dyn BufRead + Send>,
    /// The text read after the last whole record given.
    rest: Vec<u8>,
}

/// The text of whole records, and where each line of it ends.
#[derive(Default)]
struct Cut {
    text: Vec<u8>,
    ends: Vec<usize>,
}

/// The records a thread is on.
#[derive(Default)]
pub struct Piece {
    first: Cut,
    second: Option<Cut>,
    record: Option<BamRecord>,
}

/// Where `byte` is in `text` first, as the C library finds it: with what vectors the machine has.
fn position(byte: u8, text: &[u8]) -> Option<usize> {
    // SAFETY: it reads `text` and nothing past it.
    let at = unsafe { libc::memchr(text.as_ptr().cast(), i32::from(byte), text.len()) };
    (!at.is_null()).then(|| at as usize - text.as_ptr() as usize)
}

impl Lines {
    /// The next records into `cut`, and how many: `records` of them where it says, none at the end
    /// of the file. `None` where the file ends before them, or within one.
    fn cut(&mut self, cut: &mut Cut, records: Option<usize>) -> Option<usize> {
        let Cut { text, ends } = cut;
        text.clear();
        ends.clear();
        text.append(&mut self.rest);
        let lines = records.map_or(usize::MAX, |records| 4 * records);
        let (mut searched, mut ended) = (0, false);
        let whole = loop {
            while ends.len() < lines {
                let Some(at) = position(b'\n', &text[searched..]) else {
                    break;
                };
                searched += at + 1;
                ends.push(searched);
            }
            let whole = ends.len() / 4;
            if whole >= records.unwrap_or(1) {
                break records.unwrap_or(whole);
            }
            if ended {
                let none = records.is_none() && ends.is_empty();
                return none.then_some(0);
            }
            ended = (&mut self.file).take(PIECE as u64).read_to_end(text).ok()? == 0;
            // The last line may have no end.
            if ended && text.last().is_some_and(|&last| last != b'\n') {
                text.push(b'\n');
            }
        };
        ends.truncate(4 * whole);
        let end = ends[ends.len() - 1];
        self.rest.extend_from_slice(&text[end..]);
        text.truncate(end);
        Some(whole)
    }
}

/// The records of one FASTQ file, or of a pair, shared out among threads.
pub struct Shared<'a> {
    files: Mutex<Files>,
    maker: Maker<'a>,
}

impl<'a> Shared<'a> {
    /// `None` for what is not read from a file.
    pub fn open(
        first: &FastqSource,
        second: Option<&FastqSource>,
        opts: &'a FullOptions,
    ) -> Option<Shared<'a>> {
        let lines = |source: &FastqSource| match source {
            FastqSource::File(path) => Some(Lines {
                file: open_fastq(path).ok()?,
                rest: Vec::new(),
            }),
            FastqSource::Text(_) => None,
        };
        let files = Files {
            first: lines(first)?,
            second: match second {
                Some(second) => Some(lines(second)?),
                None => None,
            },
            pieces: 0,
        };
        Some(Shared {
            files: Mutex::new(files),
            maker: Maker::new(opts),
        })
    }

    /// The next records of the files, and their piece's number: `Some(None)` where both have ended.
    pub fn take(&self, piece: &mut Piece) -> Option<Option<u64>> {
        let mut files = self.files.lock().ok()?;
        let records = files.first.cut(&mut piece.first, None)?;
        if let Some(second) = &mut files.second {
            let wanted = (records > 0).then_some(records);
            let cut = piece.second.get_or_insert_default();
            if second.cut(cut, wanted)? != records {
                return None;
            }
        }
        if records == 0 {
            return Some(None);
        }
        files.pieces += 1;
        Some(Some(files.pieces - 1))
    }

    /// Puts the records of `piece` in `out`, as [`crate::fastq_to_sam::fastq_records`] has them.
    pub fn put(&self, piece: &mut Piece, out: &mut dyn Put) -> Option<()> {
        let Piece {
            first,
            second,
            record,
        } = piece;
        let record = record.get_or_insert_with(|| self.maker.blank());
        let first_text = std::str::from_utf8(&first.text).ok()?;
        let second = match second {
            Some(second) => Some((std::str::from_utf8(&second.text).ok()?, &second.ends)),
            None => None,
        };
        let read = |text, ends: &[usize], at: usize| {
            let from = at.checked_sub(1).map_or(0, |before| ends[4 * before + 3]);
            plain(
                text,
                from,
                ends[4 * at..][..4].try_into().expect("four lines"),
            )
        };
        for at in 0..first.ends.len() / 4 {
            let read1 = read(first_text, &first.ends, at)?;
            let name1 = get_sam_read_name_from_fastq_header(read1.name);
            let Some((text, ends)) = second else {
                let lines = (read1.bases, read1.qualities);
                self.maker.make(lines, &name1, 0x4, record).ok()?;
                out.put(record).ok()?;
                continue;
            };
            let read2 = read(text, ends, at)?;
            let name2 = get_sam_read_name_from_fastq_header(read2.name);
            let name = pair_name(&name1, &name2).ok()?;
            for (read, flags) in [(&read1, 0x40), (&read2, 0x80)] {
                let flags = 0x1 | 0x4 | 0x8 | flags;
                let lines = (read.bases, read.qualities);
                self.maker.make(lines, name, flags, record).ok()?;
                out.put(record).ok()?;
            }
        }
        Some(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fastq_to_sam::{fastq_records, full_header};
    use crate::sort_sam::{SortOrder, Sorting};
    use crate::stream_output::Output;

    /// Writes a FASTQ of `n` reads, the `which`th of their pairs, then `tail`.
    fn fastq(path: &str, n: usize, which: usize, tail: &str) -> FastqSource {
        let mut text = String::new();
        for i in 0..n {
            let length = 50 + (i * 7 + which) % 40;
            let base = |at: usize| char::from(b"ACGTacgt.N"[(at * at + i + which) % 10]);
            let bases: String = (0..length).map(base).collect();
            let quality = |at: usize| char::from(b'!' + ((at * i + which) % 60) as u8);
            let qualities: String = (0..length).map(quality).collect();
            let end = ["\n", "\r\n"][i % 2];
            let name = format!("r{}/{which} more", i * 7919 % n);
            text += &format!("@{name}{end}{bases}{end}+{end}{qualities}{end}");
        }
        std::fs::write(path, text + tail).unwrap();
        FastqSource::File(path.to_string())
    }

    #[test]
    fn the_records_are_the_same_in_pieces() {
        let dir = std::env::temp_dir().join(format!("fastq-pieces-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let at = |name: &str| dir.join(name).display().to_string();
        let mut options = crate::fastq_to_sam::tests::options();
        for (n, tail1, tail2, whole) in [
            (25_000, "", "", true),
            // The last line may lack its end; no other thing may lack.
            (9000, "@last\nAC\n+\nII", "@last\nA\n+\nI\n", true),
            (0, "", "", true),
            (9000, "@last\nAC\n+\nII", "@other\nA\n+\nI\n", false),
            (9000, "@last\nAC\n+\nII", "", false),
            (9000, "", "@last\nAC\n+\nII", false),
            (9000, "\n", "\n", false),
            (9000, "@last\nAC\n+\nI\u{1f}", "@last\nAC\n+\nII", false),
        ] {
            let first = fastq(&at("1.fq"), n, 1, tail1);
            let second = fastq(&at("2.fq"), n, 2, tail2);
            for (second, order) in [
                (Some(&second), "queryname"),
                (Some(&second), "unsorted"),
                (None, "unsorted"),
            ] {
                options.sort_order = order.to_string();
                let header = full_header(&options);
                let files = Shared::open(&first, second, &options).unwrap();
                let put = |piece: &mut Piece, _: u64, out: &mut dyn Put| files.put(piece, out);
                let mut ours = Output::create(&at("ours.bam"), &header, false).unwrap();
                let mut theirs = Output::create(&at("theirs.bam"), &header, false).unwrap();
                let records = fastq_records(&first, second, &options).unwrap();
                if order == "queryname" {
                    let spill = (500, dir.clone());
                    let sorting = Sorting::new(SortOrder::Queryname, "b.bam", &header, spill);
                    let sorted = sorting.fill(|piece| files.take(piece), put);
                    assert_eq!(sorted.is_some(), whole, "{tail1:?} {tail2:?}");
                    let Some(sorted) = sorted else { continue };
                    sorted.unwrap().write_to(&mut ours).unwrap();
                    let mut records = records.collect::<Result<Vec<_>, _>>().unwrap();
                    records.sort_by(SortOrder::Queryname.comparator());
                    records.iter().for_each(|r| theirs.write(r).unwrap());
                } else {
                    let written = ours.fill(|piece| files.take(piece), put).unwrap();
                    if second.is_some() {
                        assert_eq!(written, whole, "{tail1:?} {tail2:?}");
                    }
                    if !written {
                        continue;
                    }
                    records.for_each(|r| theirs.write(&r.unwrap()).unwrap());
                }
                ours.finish(false, false).unwrap();
                theirs.finish(false, false).unwrap();
                let bytes = |name: &str| std::fs::read(at(name)).unwrap();
                assert!(bytes("ours.bam") == bytes("theirs.bam"), "{n} {order}");
            }
        }
        std::fs::remove_dir_all(&dir).unwrap();
    }
}
