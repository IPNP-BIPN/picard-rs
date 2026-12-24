//! A FASTA read without holding it: `htsjdk_bam::fasta::read_fasta`'s parse a line at a time, for
//! tools that pass over the bases once, and [`Reference`], for tools that look up the bases under
//! their records.

use crate::extract_sequences::Contig;
use flate2::read::MultiGzDecoder;
use htsjdk_bam::fasta::FastaError;
use htsjdk_bam::fasta_index::FastaIndex;
use htsjdk_bam::record::BamRecord;
use std::collections::HashMap;
use std::fs::File;
use std::io::{self, BufRead, BufReader, Read, Seek};
use std::ops::Range;
use std::os::unix::fs::FileExt;

/// A line of a FASTA that says something: blank ones between and inside records are skipped, as
/// `read_fasta` skips them.
#[derive(Debug, PartialEq, Eq)]
pub enum Line<'a> {
    /// A record's name.
    Name(&'a str),
    /// Bases of the record last named, trailing whitespace trimmed, and where the first of them is.
    Bases(&'a [u8], u64),
}

/// Every line of `source` to `on`, in order; `truncate` cuts names at the first whitespace, as
/// `read_fasta` always does. Stops at the first error, which is the one `read_fasta` gives.
pub fn each_line<E: From<FastaError>>(
    source: impl Read,
    truncate: bool,
    mut on: impl FnMut(Line) -> Result<(), E>,
) -> Result<(), E> {
    let io = |e: io::Error| E::from(FastaError::Io(e));
    let mut named = false;
    let mut one = |raw: &[u8], at: u64| -> Result<(), E> {
        let line = std::str::from_utf8(raw).map_err(|_| {
            io(io::Error::new(
                io::ErrorKind::InvalidData,
                "stream did not contain valid UTF-8",
            ))
        })?;
        let line = line.strip_suffix('\r').unwrap_or(line);
        if line.trim().is_empty() {
            return Ok(());
        }
        if let Some(header) = line.strip_prefix('>') {
            let trimmed = header.trim();
            let name = match (truncate, trimmed.find(char::is_whitespace)) {
                (true, Some(i)) => &trimmed[..i],
                _ => trimmed,
            };
            if name.is_empty() {
                return Err(FastaError::MissingName.into());
            }
            named = true;
            on(Line::Name(name))
        } else if named {
            on(Line::Bases(line.trim_end().as_bytes(), at))
        } else {
            Err(FastaError::ExpectedHeader(line.as_bytes()[0]).into())
        }
    };
    let mut reader = BufReader::with_capacity(1 << 16, source);
    let mut raw = Vec::new();
    let mut at = 0u64;
    loop {
        raw.clear();
        let read = reader.read_until(b'\n', &mut raw).map_err(io)?;
        if read == 0 {
            return Ok(());
        }
        one(raw.strip_suffix(b"\n").unwrap_or(&raw), at)?;
        at += read as u64;
    }
}

/// The error a whole-file `read_to_string` of `path` gave, which came before any parse error:
/// read again only once the streamed parse has failed.
pub fn unreadable(path: &str) -> Option<std::io::Error> {
    let whole = crate::fastq_to_sam::open_fastq(path).and_then(io::read_to_string);
    whole.err()
}

/// The place of each of `names`, which may be a million: the first one of a name that is there twice.
pub fn places<'n, N: AsRef<str> + 'n>(
    names: impl IntoIterator<Item = &'n N>,
) -> HashMap<&'n str, usize> {
    let mut places = HashMap::new();
    for (place, name) in names.into_iter().enumerate() {
        places.entry(name.as_ref()).or_insert(place);
    }
    places
}

/// A FASTA whose bases are read as they are asked for.
pub struct Reference {
    path: String,
    file: File,
    names: Vec<String>,
    contigs: Vec<Contig>,
}

impl Reference {
    /// Where the `.fai` beside `path` says, which Picard's reader goes by too, or without one by
    /// reading the file through, which refuses what `read_fasta_file` refuses.
    pub fn open(path: &str) -> Result<Reference, FastaError> {
        let mut file = File::open(path)?;
        let (piped, mut head) = (!file.metadata()?.is_file(), [0; 2]);
        let deflated = !piped && file.read_at(&mut head, 0)? == 2 && head == [0x1f, 0x8b];
        if piped || deflated {
            // A pipe gives its bases once, in its own order, and the index beside a compressed file
            // says where they are once it is inflated: they are looked up in a copy.
            // shortcut: one of the whole file; go by the `.gzi` if genomes are given like that.
            let args = crate::sort_sam::sorting_args(&crate::args::process());
            let (_, tmp_dir) = args.map_err(io::Error::other)?;
            let mut copy = crate::liftover_vcf::unlinked_file(&tmp_dir)?;
            if deflated {
                io::copy(&mut MultiGzDecoder::new(file), &mut copy)?;
            } else {
                io::copy(&mut file, &mut copy)?;
            }
            copy.rewind()?;
            file = copy;
        }
        let mut reference = Reference {
            path: path.to_string(),
            file,
            names: Vec::new(),
            contigs: Vec::new(),
        };
        let index = std::fs::read_to_string(format!("{path}.fai")).ok();
        match index.and_then(|text| FastaIndex::parse(&text).ok()) {
            Some(index) if !index.entries.is_empty() => {
                for entry in index.entries {
                    reference.contigs.push(Contig::indexed(&entry));
                    reference.names.push(entry.name);
                }
            }
            _ => each_line(&reference.file, true, |line| {
                match line {
                    Line::Name(name) => {
                        reference.names.push(name.to_string());
                        reference.contigs.push(Contig::default());
                    }
                    Line::Bases(bases, at) => {
                        let contig = reference.contigs.last_mut().expect("a name first");
                        contig.push(at, bases.len() as u64);
                    }
                }
                Ok::<_, FastaError>(())
            })?,
        }
        Ok(reference)
    }

    pub fn names(&self) -> &[String] {
        &self.names
    }

    /// How many bases the contig at `index` has.
    pub fn length(&self, index: usize) -> usize {
        self.contigs[index].len as usize
    }

    /// The place here of each of `names`, the last one of a name the file has twice.
    pub fn places_of<'n>(&self, names: impl Iterator<Item = &'n str>) -> Vec<Option<usize>> {
        let places: HashMap<&str, usize> = self.names.iter().map(|n| &n[..]).zip(0..).collect();
        names.map(|name| places.get(name).copied()).collect()
    }

    /// The bases of the contig at `index`, as stored, the caller's to keep.
    pub fn read(&self, index: usize) -> Vec<u8> {
        const PIECE: usize = 1 << 20;
        let length = self.length(index);
        let mut bases = Vec::with_capacity(length);
        let (mut piece, mut span) = (Vec::new(), Vec::new());
        for start in (0..length).step_by(PIECE) {
            self.read_range(
                index,
                start..length.min(start + PIECE),
                &mut piece,
                &mut span,
            );
            bases.extend_from_slice(&piece);
        }
        bases
    }

    /// `bases` made those of `range`, 0-based, of the contig at `index`.
    fn read_range(
        &self,
        index: usize,
        range: Range<usize>,
        bases: &mut Vec<u8>,
        span: &mut Vec<u8>,
    ) {
        let (start, end) = (range.start as u64, range.end as u64);
        if let Err(e) = self.contigs[index].read(&self.file, start, end, bases, span) {
            crate::metrics_cli::fail(&format!("cannot read {}: {e}", self.path));
        }
    }

    /// A reader of a few bases here and there, in any order.
    pub fn spots(&self) -> Spots<'_> {
        Spots {
            reference: self,
            index: usize::MAX,
            start: 0,
            block: Vec::new(),
            span: Vec::new(),
        }
    }

    /// A reader of whole contigs, which holds the one it is on.
    pub fn walk(&self) -> Walk<'_> {
        Walk {
            reference: self,
            held: None,
        }
    }
}

/// A few bases of a [`Reference`] at a time, holding the block of a contig they were last in.
#[derive(Clone)]
pub struct Spots<'r> {
    reference: &'r Reference,
    index: usize,
    start: usize,
    block: Vec<u8>,
    /// The file's bytes the block was made from, kept for its room.
    span: Vec<u8>,
}

impl Spots<'_> {
    /// How many bases the contig at `index` has.
    pub fn length(&self, index: usize) -> usize {
        self.reference.length(index)
    }

    /// Where the first contig called `name` is.
    pub fn place_of(&self, name: &str) -> Option<usize> {
        self.reference.names.iter().position(|n| n == name)
    }

    /// How many contigs the reference has.
    pub fn contigs(&self) -> usize {
        self.reference.contigs.len()
    }

    /// The bases of `range`, 0-based, of the contig at `index`, as `bases.get(range)` has them.
    pub fn get(&mut self, index: usize, range: Range<usize>) -> Option<&[u8]> {
        const BLOCK: usize = 1 << 16;
        const BEHIND: usize = 1 << 10;
        if range.start > range.end || range.end > self.length(index) {
            return None;
        }
        let held = self.start..self.start + self.block.len();
        if self.index != index || range.start < held.start || range.end > held.end {
            // A reader that moves on through the contig is given a block ahead of it, and one that
            // jumps about little more than it asks for.
            let on = self.index == index && (held.start..held.end + BLOCK).contains(&range.start);
            let ahead = if on { BLOCK } else { BEHIND };
            let start = range.start.saturating_sub(BEHIND);
            let end = self.length(index).min(range.end + ahead);
            self.reference
                .read_range(index, start..end, &mut self.block, &mut self.span);
            (self.index, self.start) = (index, start);
        }
        self.block
            .get(range.start - self.start..range.end - self.start)
    }

    /// The bases under a record and `margin` either side, as far as the contig goes; `None` for a
    /// record on no contig of the reference.
    pub fn under(&mut self, record: &BamRecord, margin: usize) -> Option<Stretch<'_>> {
        let index = usize::try_from(record.reference_index).ok()?;
        (index < self.reference.contigs.len()).then(|| self.around(index, span(record), margin))
    }

    /// The bases of the contig at `index` in `range` and `margin` either side, as far as it goes.
    pub fn around(&mut self, index: usize, range: Range<usize>, margin: usize) -> Stretch<'_> {
        let length = self.length(index);
        let start = range.start.saturating_sub(margin).min(length);
        let end = (range.end + margin).clamp(start, length);
        Stretch {
            bases: self.get(index, start..end).expect("bases of the contig"),
            start,
            length,
        }
    }
}

/// The places a record is aligned to, 0-based.
pub fn span(record: &BamRecord) -> Range<usize> {
    let start = record.alignment_start.max(1) as usize - 1;
    start..start.max(record.alignment_end().max(0) as usize)
}

/// Part of a contig, its bases asked for by their place in the whole of it.
#[derive(Debug, Clone, Copy)]
pub struct Stretch<'a> {
    pub bases: &'a [u8],
    /// The place of the first of `bases` in the contig, 0-based.
    pub start: usize,
    /// How many bases the contig has.
    pub length: usize,
}

/// A [`Stretch`] with its own bases, for other threads.
pub struct Piece {
    bases: Vec<u8>,
    start: usize,
    length: usize,
}

impl From<Stretch<'_>> for Piece {
    fn from(stretch: Stretch) -> Self {
        Piece {
            bases: stretch.bases.to_vec(),
            start: stretch.start,
            length: stretch.length,
        }
    }
}

impl Piece {
    pub fn stretch(&self) -> Stretch<'_> {
        Stretch {
            bases: &self.bases,
            start: self.start,
            length: self.length,
        }
    }
}

impl<'a> From<&'a [u8]> for Stretch<'a> {
    /// The whole contig.
    fn from(bases: &'a [u8]) -> Self {
        Stretch {
            bases,
            start: 0,
            length: bases.len(),
        }
    }
}

impl<'a> Stretch<'a> {
    pub fn at(&self, index: usize) -> u8 {
        self.bases[index - self.start]
    }

    pub fn slice(&self, range: Range<usize>) -> &'a [u8] {
        &self.bases[range.start - self.start..range.end - self.start]
    }
}

/// A [`Reference`] a contig at a time, as Picard's `ReferenceSequenceFileWalker` goes through it.
#[derive(Clone)]
pub struct Walk<'r> {
    reference: &'r Reference,
    held: Option<(usize, Vec<u8>)>,
}

impl Walk<'_> {
    /// The bases of the contig at `index`, or `None` where the reference has no such contig.
    pub fn bases(&mut self, index: i32) -> Option<&[u8]> {
        let index = usize::try_from(index)
            .ok()
            .filter(|&i| i < self.reference.contigs.len())?;
        if self.held.as_ref().is_none_or(|(at, _)| *at != index) {
            // Let go of the last contig before the next is read, so only one is held.
            self.held = None;
            self.held = Some((index, self.reference.read(index)));
        }
        self.held.as_ref().map(|(_, bases)| bases.as_slice())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use htsjdk_bam::fasta::read_fasta;

    #[test]
    fn a_name_is_where_it_is_first() {
        let places = places(&["b", "a", "b"]);
        assert_eq!((places["a"], places["b"], places.len()), (1, 0, 2));
    }

    /// The sequences [`each_line`] adds up to, whatever the size of the reads it is given.
    fn sequences(text: &[u8], read: usize) -> Result<Vec<(String, Vec<u8>)>, String> {
        struct Short<'a>(&'a [u8], usize);
        impl Read for Short<'_> {
            fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
                let n = self.1.min(buf.len());
                self.0.read(&mut buf[..n])
            }
        }
        let mut out: Vec<(String, Vec<u8>)> = Vec::new();
        each_line(Short(text, read), true, |line| {
            match line {
                Line::Name(name) => out.push((name.to_string(), Vec::new())),
                Line::Bases(bases, at) => {
                    assert!(text[at as usize..].starts_with(bases));
                    out.last_mut().unwrap().1.extend_from_slice(bases);
                }
            }
            Ok::<_, FastaError>(())
        })
        .map_err(said)?;
        Ok(out)
    }

    const TEXTS: [&[u8]; 9] = [
        b">c1 desc\nACGT\n\nac\n>c2\n>c3\nNNNN\n",
        b">c1\r\nACGT  \r\nAC GT\r\n>c2\tx\r\nA",
        b"\n\n>c1\nA\n",
        b"",
        b"ACGT\n",
        b">c1\nA\n>\nC\n",
        b">c1\nA\n>  ",
        b">c1\nA\xff\n",
        b">c1\nA\r",
    ];

    /// What a tool prints of a refusal.
    fn said(error: FastaError) -> String {
        match error {
            FastaError::Io(e) => e.to_string(),
            e => format!("{e:?}"),
        }
    }

    #[test]
    fn reads_what_read_fasta_reads() {
        for text in TEXTS {
            let whole = read_fasta(text)
                .map(|all| all.into_iter().map(|s| (s.name, s.bases)).collect())
                .map_err(said);
            for read in [1, 3, 1000] {
                assert_eq!(sequences(text, read), whole);
            }
        }
        let mut names = Vec::new();
        each_line(TEXTS[0], false, |line| {
            if let Line::Name(name) = line {
                names.push(name.to_string());
            }
            Ok::<_, FastaError>(())
        })
        .unwrap();
        assert_eq!(names, ["c1 desc", "c2", "c3"]);
    }

    #[test]
    fn a_reference_gives_each_contig_in_any_order() {
        let path = std::env::temp_dir().join(format!("reference.{}.fasta", std::process::id()));
        for text in TEXTS {
            std::fs::write(&path, text).unwrap();
            let opened = Reference::open(path.to_str().unwrap());
            let whole = match read_fasta(text) {
                Ok(whole) => whole,
                Err(e) => {
                    assert_eq!(opened.err().map(said), Some(said(e)));
                    continue;
                }
            };
            let reference = opened.unwrap();
            assert_eq!(reference.names().len(), whole.len());
            let (mut walk, mut spots) = (reference.walk(), reference.spots());
            for contig in whole.iter().chain(whole.iter().rev()) {
                let (index, bases) = (contig.index as usize, &contig.bases[..]);
                assert_eq!(reference.names()[index], contig.name);
                assert_eq!(reference.length(index), bases.len());
                assert_eq!(walk.bases(contig.index), Some(bases));
                for at in 0..=bases.len() {
                    assert_eq!(spots.get(index, at..at + 1), bases.get(at..at + 1));
                }
            }
            assert_eq!(walk.bases(whole.len() as i32), None);
            assert_eq!(walk.bases(-1), None);
        }
        std::fs::remove_file(&path).unwrap();
    }

    #[test]
    fn a_reference_goes_by_the_index_beside_it() {
        let path = std::env::temp_dir().join(format!("indexed.{}.fasta", std::process::id()));
        let index = path.with_extension("fasta.fai");
        std::fs::write(&path, ">c1 desc\nACG\nTAC\nG\n>c2\r\nTT\r\nT\r\n").unwrap();
        std::fs::write(&index, "c1\t7\t9\t3\t4\nc2\t3\t24\t2\t4\n").unwrap();
        let reference = Reference::open(path.to_str().unwrap()).unwrap();
        let mut walk = reference.walk();
        assert_eq!(walk.bases(1), Some(&b"TTT"[..]));
        assert_eq!(walk.bases(0), Some(&b"ACGTACG"[..]));
        assert_eq!(walk.bases(2), None);
        assert_eq!((reference.length(1), &reference.names()[1][..]), (3, "c2"));
        std::fs::remove_file(&path).unwrap();
        std::fs::remove_file(&index).unwrap();
    }
}
