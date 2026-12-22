//! A sort's records, each as `BamWriter` would encode it rather than decoded, and the writer of a BAM
//! that takes them so.
//!
//! The comparators read the fixed fields and the name out of those bytes, and the bytes go to the
//! runs ([`super::runs`]) and to the output as they are, so a record is decoded once and encoded
//! once, where the decoded collection in the parent module encodes it again for every run it goes to
//! and for the output. The tools that sort a BAM's records come here through [`super::Sorting`]; for
//! a text output they keep that collection, as BAM does not hold every record that SAM does.

use std::cell::RefCell;
use std::cmp::Ordering;
use std::collections::VecDeque;
use std::io::{self, Write};
use std::rc::Rc;

use htsjdk_bam::bin;
use htsjdk_bam::header::SamHeader;
use htsjdk_bam::index::{BamIndexer, Chunk};
use htsjdk_bam::record::BamRecord;
use htsjdk_bam::writer::WriteError;
use htsjdk_bgzf::vfp::make_file_pointer;
use htsjdk_bgzf::{BgzfWriter, DEFAULT_UNCOMPRESSED_BLOCK_SIZE};

use super::SortOrder;

const READ_PAIRED: u16 = 0x1;
const READ_UNMAPPED: u16 = 0x4;
const READ_NEGATIVE_STRAND: u16 = 0x10;
const FIRST_OF_PAIR: u16 = 0x40;
const SECOND_OF_PAIR: u16 = 0x80;
const SECONDARY_ALIGNMENT: u16 = 0x100;
const SUPPLEMENTARY_ALIGNMENT: u16 = 0x800;

/// A record as `BAMRecordCodec` encodes it, read where the comparators and the index look, with
/// the two things its fixed fields do not carry: the `HI` tag and the alignment end.
#[derive(Clone, Copy)]
pub struct Encoded<'a> {
    /// The record's bytes, its length prefix included.
    pub bytes: &'a [u8],
    pub(super) hit: Option<i64>,
    pub(crate) end: i32,
}

/// Where a record's name starts in its bytes, and the byte giving its length, NUL included.
pub(super) const NAME_AT: usize = 36;
pub(super) const NAME_LENGTH_AT: usize = 12;

impl<'a> Encoded<'a> {
    pub(crate) fn decoded(&self) -> io::Result<BamRecord> {
        super::decoded(self.bytes)
    }

    fn int(&self, at: usize) -> i32 {
        i32::from_le_bytes(self.bytes[at..at + 4].try_into().unwrap())
    }
    pub(crate) fn reference_index(&self) -> i32 {
        self.int(4)
    }
    pub(crate) fn alignment_start(&self) -> i32 {
        self.int(8) + 1
    }
    fn mapping_quality(&self) -> u8 {
        self.bytes[13]
    }
    pub(super) fn flags(&self) -> u16 {
        u16::from_le_bytes([self.bytes[18], self.bytes[19]])
    }
    pub(crate) fn has(&self, bit: u16) -> bool {
        self.flags() & bit != 0
    }
    /// The name's bytes, which order as the decoded name does: a BAM name is read a byte to a
    /// character.
    // shortcut: a SAM name with a character above U+00FF encodes lossily and may sort differently
    // from the decoded name; read names are ASCII in practice.
    pub(crate) fn read_name(&self) -> &'a [u8] {
        &self.bytes[NAME_AT..NAME_AT + (self.bytes[NAME_LENGTH_AT] as usize).saturating_sub(1)]
    }
    /// What comes after the name and its NUL.
    pub(crate) fn after_name(&self) -> &'a [u8] {
        &self.bytes[NAME_AT + usize::from(self.bytes[NAME_LENGTH_AT])..]
    }
}

/// `SAMRecordCoordinateComparator`, as [`coordinate::compare`] ports it, on encoded records.
fn coordinate_compare(a: &Encoded, b: &Encoded) -> Ordering {
    // `fileOrderCompare`: no reference sorts after every reference, and two such are equal.
    let (r1, r2) = (a.reference_index(), b.reference_index());
    let cmp = match (r1 == -1, r2 == -1) {
        (true, true) => Ordering::Equal,
        (true, false) => Ordering::Greater,
        (false, true) => Ordering::Less,
        (false, false) => r1
            .cmp(&r2)
            .then_with(|| a.alignment_start().cmp(&b.alignment_start())),
    };
    if cmp != Ordering::Equal {
        return cmp;
    }
    let field = |r: &Encoded, at: usize| r.int(at);
    a.has(READ_NEGATIVE_STRAND)
        .cmp(&b.has(READ_NEGATIVE_STRAND))
        .then_with(|| a.read_name().cmp(b.read_name()))
        .then_with(|| a.flags().cmp(&b.flags()))
        .then_with(|| a.mapping_quality().cmp(&b.mapping_quality()))
        .then_with(|| field(a, 24).cmp(&field(b, 24)))
        .then_with(|| field(a, 28).cmp(&field(b, 28)))
        .then_with(|| field(a, 32).cmp(&field(b, 32)))
}

/// `SAMRecordQueryNameComparator`, as [`query_name::compare`] ports it, on encoded records.
fn queryname_compare(a: &Encoded, b: &Encoded) -> Ordering {
    let cmp = a.read_name().cmp(b.read_name());
    if cmp != Ordering::Equal {
        return cmp;
    }
    let (a_paired, b_paired) = (a.has(READ_PAIRED), b.has(READ_PAIRED));
    if a_paired || b_paired {
        if !a_paired {
            return Ordering::Greater;
        }
        if !b_paired {
            return Ordering::Less;
        }
        if a.has(FIRST_OF_PAIR) && b.has(SECOND_OF_PAIR) {
            return Ordering::Less;
        }
        if a.has(SECOND_OF_PAIR) && b.has(FIRST_OF_PAIR) {
            return Ordering::Greater;
        }
    }
    for bit in [
        READ_NEGATIVE_STRAND,
        SECONDARY_ALIGNMENT,
        SUPPLEMENTARY_ALIGNMENT,
    ] {
        let cmp = a.has(bit).cmp(&b.has(bit));
        if cmp != Ordering::Equal {
            return cmp;
        }
    }
    match (a.hit, b.hit) {
        (Some(h1), Some(h2)) => h1.cmp(&h2),
        (Some(_), None) => Ordering::Greater,
        (None, Some(_)) => Ordering::Less,
        (None, None) => Ordering::Equal,
    }
}

impl SortOrder {
    /// [`Self::comparator`] on records as a [`SortingCollection`] holds them.
    pub(super) fn compare_encoded(self, a: &Encoded, b: &Encoded) -> Ordering {
        match self {
            SortOrder::Coordinate => coordinate_compare(a, b),
            SortOrder::Queryname => queryname_compare(a, b),
        }
    }

    /// What [`Self::compare_encoded`] looks at first, as a number: the place, or the sixteen bytes
    /// of the name after the `shared` that every name compared begins with. Records whose keys
    /// differ compare as the keys do; most of a sort is settled on them, away from the records.
    pub(super) fn key(self, record: &Encoded, shared: usize) -> u64 {
        match self {
            SortOrder::Coordinate if record.reference_index() == -1 => u64::MAX,
            SortOrder::Coordinate => {
                let ordered = |value: i32| u64::from(value as u32 ^ 1 << 31);
                ordered(record.reference_index()) << 32 | ordered(record.alignment_start())
            }
            SortOrder::Queryname => name_key(&record.read_name()[shared..]),
        }
    }
}

/// Up to sixteen bytes of a name in as many half bytes, that order as the names do or are equal:
/// 1 to 11 for a digit or a `:`, which is what tells names apart, 0 for a `/` or the end of the
/// name. What is past another byte is not told, but whether it is below those or above.
fn name_key(name: &[u8]) -> u64 {
    const EACH: u64 = u64::from_le_bytes([1; 8]);
    const TOP: u64 = EACH << 7;
    let mut bytes = [b'/'; 16];
    let length = name.len().min(16);
    bytes[..length].copy_from_slice(&name[..length]);
    let halves = bytes.as_chunks::<8>().0.iter().map(|half| {
        let half = u64::from_be_bytes(*half);
        let below = !((half | TOP) - EACH * u64::from(b'/'));
        let above = (half & !TOP) + EACH * u64::from(0x7F - b':');
        if (half | below | above) & TOP != 0 {
            return None;
        }
        let codes = half - EACH * u64::from(b'/');
        let codes = (codes | codes >> 4) & 0x00FF_00FF_00FF_00FF;
        let codes = (codes | codes >> 8) & 0x0000_FFFF_0000_FFFF;
        Some((codes | codes >> 16) & 0xFFFF_FFFF)
    });
    let whole = halves.reduce(|high, low| Some(high? << 32 | low?));
    whole.flatten().unwrap_or_else(|| {
        let mut key = 0;
        for (at, &byte) in bytes.iter().enumerate() {
            let left = 4 * (16 - at);
            match byte {
                b'/'..=b':' => key |= u64::from(byte - b'/') << (left - 4),
                b';'.. => return key | u64::MAX >> (64 - left),
                _ => return key,
            }
        }
        key
    })
}

/// `BAMFileWriter` for records a [`super::runs::SortingCollection`] encoded: the header is what
/// [`crate::output::bam_writer`] writes, and each record's bytes and index entry are what its
/// `write` makes of the record they were encoded from.
pub struct EncodedBamWriter<W: Write> {
    bgzf: BgzfWriter<Logged<W>>,
    reference_lengths: Vec<i32>,
    /// For the record a refused index entry names.
    reference_names: Vec<String>,
    indexer: Option<BamIndexer>,
    /// Where each block reached the file, read off the stream under the writer.
    addresses: Rc<RefCell<Addresses>>,
    /// Inflated bytes written so far, header included.
    written: u64,
    /// Records written whose index entry waits for the address of a block still being deflated.
    pending: VecDeque<Pending>,
    /// The bytes of the record [`Self::write_record`] encodes, reused.
    scratch: Vec<u8>,
    /// The header, until something is written after it.
    head: Vec<u8>,
}

/// What [`BamIndexer::process`] takes for one record, its chunk as inflated positions.
struct Pending {
    reference: i32,
    alignment_start: i32,
    end: i32,
    unmapped: bool,
    from: u64,
    to: u64,
}

impl<W: Write> EncodedBamWriter<W> {
    pub fn new(inner: W, header: &SamHeader, index: bool) -> io::Result<Self> {
        // The header alone, through the writer every tool writes with, inflated back.
        let block = crate::output::bam_writer(Vec::new(), header)?.finish()?;
        let text =
            crate::bgzf::decompress_owned(block).map_err(|e| io::Error::other(format!("{e:?}")))?;
        let addresses = Rc::new(RefCell::new(Addresses::default()));
        let (level, deflater) = crate::output::bam();
        let logged = Logged {
            inner,
            // Only an index needs them.
            addresses: index.then(|| Rc::clone(&addresses)),
        };
        let bgzf = BgzfWriter::with_deflater(logged, level, deflater);
        let reference_lengths: Vec<i32> = header.sequences.iter().map(|s| s.length).collect();
        Ok(EncodedBamWriter {
            bgzf,
            indexer: index.then(|| BamIndexer::new(reference_lengths.clone())),
            reference_lengths,
            reference_names: header.sequences.iter().map(|s| s.name.clone()).collect(),
            addresses,
            written: text.len() as u64,
            pending: VecDeque::new(),
            scratch: Vec::new(),
            head: text,
        })
    }

    /// The writer taken apart before its first record: the stream, the inflated bytes that go before
    /// the record, and the index where one is built.
    pub fn into_unwritten(self) -> io::Result<(W, Vec<u8>, Option<BamIndexer>)> {
        let stream = self.bgzf.into_inner_without_terminator()?.inner;
        Ok((stream, self.head, self.indexer))
    }

    fn write_head(&mut self) -> io::Result<()> {
        if !self.head.is_empty() {
            self.bgzf.write_all(&std::mem::take(&mut self.head))?;
        }
        Ok(())
    }

    /// `BamWriter::write`, from the record's bytes.
    pub fn write(&mut self, record: Encoded) -> io::Result<()> {
        self.write_head()?;
        self.bgzf.write_all(record.bytes)?;
        let from = self.written;
        self.written += record.bytes.len() as u64;
        if self.indexer.is_none() {
            return Ok(());
        }
        let (reference, alignment_start) = (record.reference_index(), record.alignment_start());
        // `BamIndexer::process` refuses only a bin past `BIN_GENOMIC_SPAN`; it is asked here, as
        // the record is written, because the entry itself waits for its blocks.
        if alignment_start != bin::NO_ALIGNMENT_START
            && bin::compute_indexing_bin(alignment_start, record.end).is_err()
        {
            // `BAMFileWriter.writeAlignment`: the record is in the stream, the indexer is dropped.
            self.indexer = None;
            self.pending.clear();
            let line = BamRecord::decode(record.bytes)
                .ok()
                .flatten()
                .map(|(r, _)| htsjdk_bam::text::sam_string(&r, &self.reference_names))
                .unwrap_or_default();
            return Err(io::Error::other(format!(
                "Exception when processing alignment for BAM index {line}"
            )));
        }
        // `file_pointer` before and after the record would wait for every block in flight, so
        // the chunk is kept as inflated positions until the blocks they fall in are written.
        self.pending.push_back(Pending {
            reference,
            alignment_start,
            end: record.end,
            unmapped: record.has(READ_UNMAPPED),
            from,
            to: self.written,
        });
        self.replay();
        Ok(())
    }

    /// Hands the indexer, in order, every waiting record whose blocks have been written.
    fn replay(&mut self) {
        let Some(indexer) = &mut self.indexer else {
            return;
        };
        let mut addresses = self.addresses.borrow_mut();
        while let Some(next) = self.pending.front() {
            let (Some(start), Some(end)) =
                (addresses.pointer(next.from), addresses.pointer(next.to))
            else {
                break;
            };
            indexer
                .process(
                    next.reference,
                    next.alignment_start,
                    next.end,
                    next.unmapped,
                    Chunk { start, end },
                )
                .expect("its bin was checked as the record was written");
            self.pending.pop_front();
        }
        addresses.forget_before(self.pending.front().map_or(self.written, |p| p.from));
    }

    /// [`Self::write`] of the bytes [`crate::bam_edit::Editor`] wrote for `record`.
    pub fn write_edited(&mut self, bytes: &[u8], record: &BamRecord) -> io::Result<()> {
        self.write(Encoded {
            bytes,
            hit: None,
            // Only an index asks for it.
            end: self.indexer.as_ref().map_or(0, |_| record.alignment_end()),
        })
    }

    /// `BamWriter::write`, from the record: its bytes, its index entry and its error.
    pub fn write_record(&mut self, record: &BamRecord) -> Result<(), WriteError> {
        let mut bytes = std::mem::take(&mut self.scratch);
        bytes.clear();
        let zero = bin_zero(&self.reference_lengths, record.reference_index);
        let encoded = crate::bam_edit::encode(record, zero, &mut bytes);
        let written = encoded.map_err(WriteError::Encode).and_then(|()| {
            let encoded = Encoded {
                bytes: &bytes,
                hit: None,
                // Only an index asks for it.
                end: self.indexer.as_ref().map_or(0, |_| record.alignment_end()),
            };
            self.write(encoded).map_err(WriteError::Io)
        });
        self.scratch = bytes;
        written
    }

    /// Closes the stream with its terminator block, and the BAI when one was built.
    pub fn finish(mut self) -> io::Result<(W, Option<Vec<u8>>)> {
        self.write_head()?;
        self.bgzf.finish()?;
        self.replay();
        assert!(self.pending.is_empty(), "every block is written");
        let index = self.indexer.map(BamIndexer::finish);
        Ok((self.bgzf.into_inner()?.inner, index))
    }
}

/// The stream under a [`BgzfWriter`], noting where each block starts as its header goes by.
struct Logged<W> {
    inner: W,
    addresses: Option<Rc<RefCell<Addresses>>>,
}

impl<W: Write> Write for Logged<W> {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        let n = self.inner.write(bytes)?;
        if let Some(addresses) = &self.addresses {
            addresses.borrow_mut().saw(&bytes[..n]);
        }
        Ok(n)
    }

    fn flush(&mut self) -> io::Result<()> {
        self.inner.flush()
    }
}

/// The compressed address of each block from `first` on, read from the block headers: blocks
/// are cut every [`DEFAULT_UNCOMPRESSED_BLOCK_SIZE`] inflated bytes, nothing flushing between, so
/// an inflated position names its block, and the block's address is what `file_pointer` gives.
struct Addresses {
    /// The address of block `first + i`; the last is that of the block whose header is next.
    known: VecDeque<u64>,
    first: u64,
    /// Compressed bytes seen, where the block they are in starts, and its header so far.
    at: u64,
    block: u64,
    header: [u8; BGZF_HEADER],
}

/// A BGZF block header's length; the block's own length, less one, is in its last two bytes.
const BGZF_HEADER: usize = 18;

impl Default for Addresses {
    fn default() -> Self {
        Addresses {
            known: VecDeque::from([0]),
            first: 0,
            at: 0,
            block: 0,
            header: [0; BGZF_HEADER],
        }
    }
}

impl Addresses {
    fn saw(&mut self, mut bytes: &[u8]) {
        while !bytes.is_empty() {
            let into = (self.at - self.block) as usize;
            let n = if into < BGZF_HEADER {
                let n = (BGZF_HEADER - into).min(bytes.len());
                self.header[into..into + n].copy_from_slice(&bytes[..n]);
                if into + n == BGZF_HEADER {
                    let length = u16::from_le_bytes([self.header[16], self.header[17]]) as u64 + 1;
                    self.known.push_back(self.block + length);
                }
                n
            } else {
                let next = *self.known.back().expect("never empty");
                ((next - self.at) as usize).min(bytes.len())
            };
            self.at += n as u64;
            bytes = &bytes[n..];
            if Some(&self.at) == self.known.back() && self.at - self.block > BGZF_HEADER as u64 {
                self.block = self.at;
            }
        }
    }

    /// `file_pointer` at inflated position `at`, once the address of its block is known.
    fn pointer(&self, at: u64) -> Option<u64> {
        let block = at / DEFAULT_UNCOMPRESSED_BLOCK_SIZE as u64;
        let address = *self
            .known
            .get(usize::try_from(block.checked_sub(self.first)?).ok()?)?;
        let offset = (at % DEFAULT_UNCOMPRESSED_BLOCK_SIZE as u64) as u32;
        Some(make_file_pointer(address, offset).expect("a BAM's addresses fit"))
    }

    /// Drops the addresses of blocks before the one inflated position `at` falls in.
    fn forget_before(&mut self, at: u64) {
        let block = at / DEFAULT_UNCOMPRESSED_BLOCK_SIZE as u64;
        while self.first < block && self.known.len() > 1 {
            self.known.pop_front();
            self.first += 1;
        }
    }
}

/// Whether `BamWriter::write` writes a record on this reference with a bin of 0: one too long for
/// the BAI bin field.
pub fn bin_zero(reference_lengths: &[i32], reference_index: i32) -> bool {
    usize::try_from(reference_index)
        .ok()
        .and_then(|i| reference_lengths.get(i))
        .is_some_and(|&length| too_long_for_a_bin(length))
}

/// Whether the records of a reference of that length are written with a bin of 0.
pub fn too_long_for_a_bin(length: i32) -> bool {
    length > bin::BIN_GENOMIC_SPAN
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::sort_sam::runs::SortingCollection;
    use htsjdk_bam::sam_file::read_sam;

    #[test]
    fn a_name_key_orders_as_the_names_do() {
        let mut state = 5u32;
        let mut names = Vec::new();
        for _ in 0..600 {
            let mut any = |of: usize| {
                state = state.wrapping_mul(1_103_515_245).wrapping_add(12_345);
                (state >> 16) as usize % of
            };
            let length = any(20);
            names.push(
                (0..length)
                    .map(|_| b"0019::/A~"[any(9)])
                    .collect::<Vec<u8>>(),
            );
        }
        names.sort();
        let keys: Vec<u64> = names.iter().map(|name| name_key(name)).collect();
        assert!(keys.is_sorted());
        // By all of the sixteen, where those are all digits and such.
        let plain = names
            .iter()
            .filter(|name| name.iter().all(|b| b"019:".contains(b)));
        let plain: std::collections::BTreeSet<_> =
            plain.map(|name| &name[..name.len().min(16)]).collect();
        let told: std::collections::BTreeSet<_> = plain.iter().map(|name| name_key(name)).collect();
        assert!(plain.len() > 20 && told.len() == plain.len());
        assert_eq!(name_key(b"1:9"), 0x2BA0_0000_0000_0000);
    }

    #[test]
    fn a_read_past_the_bai_span_drops_the_index_as_bam_file_writer_does() {
        // Past 2^29 a BAI has no bin: `BAMFileWriter.writeAlignment` writes the record, drops the
        // indexer and throws, naming the record.
        let sam = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000000000\n\
                   r0\t0\tchr1\t600000000\t60\t4M\t*\t0\t0\tACGT\tIIII\n";
        let (header, records) = read_sam(sam).unwrap();
        let mut writer = EncodedBamWriter::new(Vec::new(), &header, true).unwrap();
        match writer.write_record(&records[0]) {
            Err(WriteError::Io(e)) => assert!(
                e.to_string().starts_with(
                    "Exception when processing alignment for BAM index r0\t0\tchr1\t600000000"
                ),
                "{e}"
            ),
            other => panic!("{other:?}"),
        }
        let (_, index) = writer.finish().unwrap();
        assert!(index.is_none());
    }

    #[test]
    fn the_index_is_the_one_a_pointer_per_record_gives() {
        let header_text = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:200000000\n";
        let (header, _) = read_sam(header_text).unwrap();
        let line = |i: usize, pad: usize| {
            format!(
                "r{i}\t0\tchr1\t{}\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\tZZ:Z:{}\n",
                // A linear-index window each, so every start reaches the index as it is.
                1 + i * 20_000,
                "x".repeat(pad)
            )
        };
        let size = |i: usize, pad: usize| {
            let (_, records) = read_sam(&format!("{header_text}{}", line(i, pad))).unwrap();
            records[0].encode().unwrap().len()
        };
        // The header's inflated bytes come first; then records, some of them sized to end exactly
        // where a block is cut, and the last ending mid-block.
        let block = crate::output::bam_writer(Vec::new(), &header)
            .unwrap()
            .finish()
            .unwrap();
        let mut at = crate::bgzf::decompress_owned(block).unwrap().len();
        let mut sam = String::from(header_text);
        let mut on_boundary = 0;
        for i in 0..6000 {
            let base = size(i, 0);
            let to_cut = DEFAULT_UNCOMPRESSED_BLOCK_SIZE - at % DEFAULT_UNCOMPRESSED_BLOCK_SIZE;
            let pad = if i % 3 == 0 && (base..base + 400).contains(&to_cut) {
                on_boundary += 1;
                to_cut - base
            } else {
                (i * 37) % 300
            };
            at += size(i, pad);
            sam.push_str(&line(i, pad));
        }
        assert!(on_boundary >= 5, "{on_boundary}");
        assert_ne!(at % DEFAULT_UNCOMPRESSED_BLOCK_SIZE, 0);
        assert!(at > 10 * DEFAULT_UNCOMPRESSED_BLOCK_SIZE, "several blocks");
        // Blocks in flight, which a pointer per record would have waited for.
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(4)
            .build()
            .unwrap();
        pool.install(|| {
            let (_, records) = read_sam(&sam).unwrap();
            let mut sorting =
                SortingCollection::new(SortOrder::Coordinate, 1 << 20, std::env::temp_dir());
            for record in &records {
                sorting.add(record, false).unwrap();
            }
            let mut ours = EncodedBamWriter::new(Vec::new(), &header, true).unwrap();
            let mut cut_after = 0;
            let mut sorted = sorting.into_sorted().unwrap();
            while let Some(encoded) = sorted.next_encoded().unwrap() {
                ours.write(encoded).unwrap();
                cut_after += (ours.written % DEFAULT_UNCOMPRESSED_BLOCK_SIZE as u64 == 0) as usize;
            }
            assert_eq!(cut_after, on_boundary);
            assert_eq!(ours.written as usize, at);
            let (bam, index) = ours.finish().unwrap();

            let mut theirs = crate::output::bam_writer(Vec::new(), &header)
                .unwrap()
                .with_index();
            for record in &records {
                theirs.write(record).unwrap();
            }
            let (their_bam, their_index) = theirs.finish_with_index().unwrap();
            assert_eq!(bam, their_bam);
            let index = index.unwrap();
            assert_eq!(index, their_index);

            // The same from decoded records, as `StreamOutput` writes them.
            let mut decoded = EncodedBamWriter::new(Vec::new(), &header, true).unwrap();
            for record in &records {
                decoded.write_record(record).unwrap();
            }
            let (decoded_bam, decoded_index) = decoded.finish().unwrap();
            assert_eq!(decoded_bam, bam);
            assert_eq!(decoded_index.unwrap(), index);
        });
    }
}
