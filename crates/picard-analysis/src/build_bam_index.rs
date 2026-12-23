//! `BuildBamIndex`.
//!
//! Ports `picard.sam.BuildBamIndex.doWork` at tag 3.4.0: read a coordinate-sorted BAM and write its
//! `.bai`. The tool opens the BAM with source-in-records and calls `BAMIndexer.createIndex`; that
//! index build is [`htsjdk_bam::build_bam_index`], proven byte-identical to htsjdk's read-side
//! `BAMIndexer` (distinct from the write-side `setCreateIndex` index). This tool is therefore a
//! pass-through, and byte-identity against Picard with `USE_JDK_DEFLATER=true` holds transitively;
//! unit tests only, no new Picard oracle. CRAM inputs and the sort-order assertion (the primitive
//! already produces the correct index for a coordinate-sorted BAM) are out of scope here.

use crate::bam_pieces::{on_threads, or_stop, Piece, Pieces, Relay};
use crate::bam_stream::{cores, Input};
use htsjdk_bam::bin::BinError;
use htsjdk_bam::build_index::BuildIndexError;
use htsjdk_bam::index::{BamIndexer, Chunk};
use htsjdk_bam::record::BamRecord;
use htsjdk_bam::writer::BAM_MAGIC;
use htsjdk_bgzf::BgzfReader;
use std::convert::Infallible;
use std::fs::File;
use std::io::{BufReader, Read};

/// `BuildBamIndex.doWork` for a BAM given as its raw bytes: the `.bai` index.
pub fn build_bam_index(bam: &[u8]) -> Result<Vec<u8>, BuildIndexError> {
    build_bam_index_from(bam)
}

/// [`htsjdk_bam::build_index::build_bam_index`] over a reader rather than the whole file in memory:
/// the same loop, the same virtual file pointers around each record's bytes, the same errors. The
/// record's bytes go through one buffer reused from record to record.
pub fn build_bam_index_from(bam: impl Read) -> Result<Vec<u8>, BuildIndexError> {
    let mut reader = BgzfReader::new(bam);
    let (reference_names, reference_lengths) = consume_header(&mut reader)?;
    let mut indexer = BamIndexer::new(reference_lengths);
    let mut full = Vec::new();
    loop {
        let start = reader.virtual_pos();
        let mut size_bytes = [0u8; 4];
        if !read_exact_or_eof(&mut reader, &mut size_bytes)? {
            break;
        }
        let block_size = i32::from_le_bytes(size_bytes);
        full.clear();
        full.extend_from_slice(&size_bytes);
        full.resize(4 + block_size as usize, 0);
        reader
            .read_exact(&mut full[4..])
            .map_err(|_| BuildIndexError::Truncated)?;
        let end = reader.virtual_pos();
        let (record, _) = BamRecord::decode(&full)?.ok_or(BuildIndexError::Truncated)?;
        let told = Entry::of(&record).tell(Chunk { start, end }, &mut indexer);
        // As htsjdk-rs's `build_bam_index` words it: `BAMIndexer` refuses a read past
        // `BIN_GENOMIC_SPAN`, and the message names the record.
        told.map_err(|_| {
            BuildIndexError::Index(format!(
                "Exception creating BAM index for record {}",
                htsjdk_bam::text::sam_string(&record, &reference_names)
            ))
        })?;
    }
    Ok(indexer.finish())
}

/// What the index is told of a record, beside where it is.
struct Entry {
    reference: i32,
    start: i32,
    end: i32,
    unmapped: bool,
}

impl Entry {
    fn of(record: &BamRecord) -> Entry {
        Entry {
            reference: record.reference_index,
            start: record.alignment_start,
            end: record.alignment_end(),
            unmapped: record.read_unmapped(),
        }
    }

    fn tell(self, chunk: Chunk, indexer: &mut BamIndexer) -> Result<(), BinError> {
        indexer.process(self.reference, self.start, self.end, self.unmapped, chunk)
    }
}

/// [`build_bam_index`] of the BAM at `path`, its records shared out among threads. `None` where they
/// are not all plain, for the read in turn to answer.
pub fn build_bam_index_shared(path: &str) -> Option<Vec<u8>> {
    let file = BufReader::new(File::open(path).ok()?);
    let (_, lengths) = consume_header(&mut BgzfReader::new(file)).ok()?;
    // `BAMIndexer` is told of records that are not validated.
    let input = Input::open_to_fold(path).ok()?.unvalidated();
    let records = input.keeping_tags(&[]).into_parts().1.without_sequences();
    let index = |pieces: Pieces| Ok::<_, Infallible>(index_pieces(pieces.placed(), lengths));
    let Ok(index) = records.in_pieces(false, false, index);
    index.ok()
}

fn index_pieces(pieces: Pieces, lengths: Vec<i32>) -> Option<Vec<u8>> {
    // It goes from thread to thread along the file.
    let indexer = Relay::new(cores(), BamIndexer::new(lengths));
    on_threads(cores(), || {
        let (mut piece, mut entries) = (Piece::default(), Vec::new());
        let run = || {
            while let Some(number) = pieces.next(&mut piece)? {
                while let Some(read) = pieces.read(&mut piece)? {
                    let entry = Entry::of(read.record);
                    entries.push((entry, piece.chunk()));
                }
                indexer.pass(number, |indexer| {
                    let mut entries = entries.drain(..);
                    entries.try_for_each(|(entry, chunk)| entry.tell(chunk, indexer).ok())
                })??;
            }
            Some(())
        };
        or_stop(|| indexer.stop(), run)
    })?;
    let (_, indexer) = indexer.into_inner().filter(|_| pieces.ended())?;
    Some(indexer.finish())
}

fn read_exact_or_eof<R: Read>(r: &mut R, buf: &mut [u8]) -> Result<bool, BuildIndexError> {
    let mut filled = 0;
    while filled < buf.len() {
        match r.read(&mut buf[filled..]) {
            Ok(0) if filled == 0 => return Ok(false),
            Ok(0) | Err(_) => return Err(BuildIndexError::Truncated),
            Ok(n) => filled += n,
        }
    }
    Ok(true)
}

fn read_i32<R: Read>(r: &mut R) -> Result<i32, BuildIndexError> {
    let mut b = [0u8; 4];
    r.read_exact(&mut b)
        .map_err(|_| BuildIndexError::Truncated)?;
    Ok(i32::from_le_bytes(b))
}

/// The header's binary part skipped, its reference names and lengths kept, as htsjdk-rs's
/// `consume_header`.
fn consume_header(reader: &mut impl Read) -> Result<(Vec<String>, Vec<i32>), BuildIndexError> {
    let mut magic = [0u8; 4];
    reader
        .read_exact(&mut magic)
        .map_err(|_| BuildIndexError::Truncated)?;
    if magic != BAM_MAGIC {
        return Err(BuildIndexError::NotABam);
    }
    let skip = |reader: &mut dyn Read, n: i32| {
        std::io::copy(&mut reader.take(n as u64), &mut std::io::sink())
            .map_err(|_| BuildIndexError::Truncated)
    };
    let l_text = read_i32(reader)?;
    skip(reader, l_text)?;
    let n_ref = read_i32(reader)?;
    let mut names = Vec::with_capacity(n_ref.max(0) as usize);
    let mut lengths = Vec::with_capacity(n_ref.max(0) as usize);
    for _ in 0..n_ref {
        let l_name = read_i32(reader)?;
        let mut name = Vec::new();
        reader
            .by_ref()
            .take(l_name as u64)
            .read_to_end(&mut name)
            .map_err(|_| BuildIndexError::Truncated)?;
        // `l_name` counts the NUL terminator.
        name.pop();
        names.push(String::from_utf8_lossy(&name).into_owned());
        lengths.push(read_i32(reader)?);
    }
    Ok((names, lengths))
}

#[cfg(test)]
mod tests {
    use super::*;
    use htsjdk_bam::header::{SamHeader, SequenceRecord};
    use htsjdk_bam::record::BamRecord;
    use htsjdk_bgzf::BgzfWriter;
    use std::io::Write;

    fn coord_bam() -> Vec<u8> {
        bam_of(&[("a".to_string(), 10), ("b".to_string(), 500)])
    }

    fn bam_of(reads: &[(String, i32)]) -> Vec<u8> {
        let mut h = SamHeader::new();
        h.set_sort_order("coordinate");
        h.sequences.push(SequenceRecord::new("chr1", 100_000));
        let mut w = crate::output::bam_writer(Vec::new(), &h).unwrap();
        for (name, start) in reads {
            let rec = BamRecord {
                read_name: name.to_string(),
                alignment_start: *start,
                reference_index: 0,
                mapping_quality: 60,
                cigar: htsjdk_bam::cigar::Cigar::new(vec![htsjdk_bam::cigar::CigarElement {
                    length: 10,
                    op: htsjdk_bam::cigar::Op::M,
                }]),
                ..BamRecord::default()
            };
            w.write(&rec).unwrap();
        }
        w.finish().unwrap()
    }

    #[test]
    fn writes_a_bai_for_a_coordinate_sorted_bam() {
        let bai = build_bam_index(&coord_bam()).unwrap();
        assert_eq!(&bai[..4], b"BAI\x01");
    }

    #[test]
    fn the_streamed_index_is_htsjdk_rs_own() {
        let bam = coord_bam();
        assert_eq!(
            build_bam_index(&bam).unwrap(),
            htsjdk_bam::build_index::build_bam_index(&bam).unwrap()
        );
    }

    /// Records across many pieces, some split by a block's end or a piece's, others that end with
    /// one, and one longer than a piece: the threads give the index the read in turn gives, chunk for
    /// chunk.
    #[test]
    fn the_index_shared_out_is_the_one_made_in_turn() {
        let dir = std::env::temp_dir();
        let path = dir.join(format!("index-shared-{}.bam", std::process::id()));
        let path = path.to_str().unwrap();
        let head = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c1\tLN:900000\n@SQ\tSN:c2\tLN:900000\n";
        // Nothing the deflater could make much shorter.
        let mut seed = 1u32;
        let long: String = std::iter::repeat_with(|| {
            seed = seed.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
            char::from(b"ACGT"[(seed >> 30) as usize])
        })
        .take(1_000_000)
        .collect();
        crate::bam_pieces::tests::write_bam(path, head, |i, bases, quals| {
            let (contig, at) = (1 + i / 15_000, 1 + i % 15_000 * 50);
            match i {
                100 => format!("l\t0\tc1\t{at}\t9\t10M999990S\t*\t0\t0\t{long}\t{long}\n"),
                29_000.. => format!("u{i}\t4\t*\t0\t0\t*\t*\t0\t0\t{bases}\t{quals}\n"),
                _ if i % 9 == 0 => {
                    format!("p{i}\t4\tc{contig}\t{at}\t0\t*\t*\t0\t0\t{bases}\t{quals}\n")
                }
                _ => format!(
                    "r{i}\t0\tc{contig}\t{at}\t9\t{}M\t*\t0\t0\t{bases}\t{quals}\n",
                    bases.len()
                ),
            }
        });
        let bam = std::fs::read(path).unwrap();
        // The same records in blocks that each end with one.
        let plain = crate::bgzf::decompress_owned(bam.clone()).unwrap();
        let terminator = BgzfWriter::new(Vec::new()).into_inner().unwrap();
        let block = |bytes: &[u8]| {
            let mut out = BgzfWriter::new(Vec::new());
            out.write_all(bytes).unwrap();
            out.into_inner_without_terminator().unwrap()
        };
        let mut rest = &plain[..];
        consume_header(&mut rest).unwrap();
        let mut from = plain.len() - rest.len();
        let (mut to, mut evenly) = (from, block(&plain[..from]));
        while let Some(size) = plain[to..].first_chunk() {
            to += 4 + i32::from_le_bytes(*size) as usize;
            if to - from > 30_000 || to == plain.len() {
                evenly.extend(block(&plain[from..to]));
                from = to;
            }
        }
        evenly.extend(&terminator);
        for bam in [bam, evenly] {
            std::fs::write(path, &bam).unwrap();
            assert!(build_bam_index_shared(path) == build_bam_index(&bam).ok());
        }
        std::fs::remove_file(path).unwrap();
    }

    #[test]
    fn a_non_bam_input_is_rejected() {
        assert!(build_bam_index(b"not a bam").is_err());
    }
}
