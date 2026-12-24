//! `SamToFastq.doWork` and `SamToFastqWithTags`, whole.
//!
//! Ports `picard.sam.SamToFastq` and `picard.sam.SamToFastqWithTags` at tag 3.4.0: the writers
//! `generateWriters` builds (one set for every read group, or one set per read group under
//! `OUTPUT_PER_RG`), `handleRecord`'s filters and mate matching, `writeRecord`'s clipping,
//! re-reversal, trimming, quality trimming and length cap, and the tag-group files the subclass
//! adds beside them. [`crate::sam_to_fastq`] keeps the default paths it started with; this is the
//! one the runnable binaries drive.
//!
//! A writer is a file the moment it is built, so a FASTQ the run never writes a read to is still
//! left behind, empty, exactly as the reference's is. The one writer built lazily is a read group's
//! second-of-pair file, which exists only once a pair reaches it.
//!
//! An `Err` is a Java throwable, class and message, as the reference's uncaught one prints it.

use crate::base_class::reverse_complement;
use htsjdk_bam::fastq::{phred_to_fastq, write_record, FastqRecord};
use htsjdk_bam::header::{ReadGroup, SamHeader};
use htsjdk_bam::record::BamRecord;
use htsjdk_bam::tag::{Tag, TagValue};
use htsjdk_bgzf::BgzfWriter;
use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::os::unix::fs::FileExt;

use crate::bam_pieces::{Relay, Work};
use crate::bam_stream::{cores, AsRead, Records};
use crate::cram_output::{write_digest, Digest};

const READ_PAIRED: u16 = 0x1;
const READ_NEGATIVE_STRAND: u16 = 0x10;
const FIRST_OF_PAIR: u16 = 0x40;
const SECOND_OF_PAIR: u16 = 0x80;
const SECONDARY_ALIGNMENT: u16 = 0x100;
const READ_FAILS_VENDOR_QUALITY: u16 = 0x200;
const SUPPLEMENTARY_ALIGNMENT: u16 = 0x800;

/// `SamToFastqWithTags`' arguments: one entry per `SEQUENCE_TAG_GROUP`.
#[derive(Debug, Clone, Default)]
pub struct TagGroups {
    pub sequence: Vec<String>,
    pub quality: Vec<String>,
    pub separator: Vec<String>,
    pub compress: bool,
}

/// Every `SamToFastq` argument that decides an output byte.
#[derive(Debug, Clone)]
pub struct Options {
    pub input: String,
    pub fastq: Option<String>,
    pub second_end_fastq: Option<String>,
    pub unpaired_fastq: Option<String>,
    pub output_per_rg: bool,
    pub compress_outputs_per_rg: bool,
    pub rg_tag: Option<String>,
    pub output_dir: Option<String>,
    pub re_reverse: bool,
    pub interleave: bool,
    pub include_non_pf_reads: bool,
    pub include_non_primary_alignments: bool,
    pub clipping_attribute: Option<String>,
    pub clipping_action: Option<String>,
    pub clipping_min_length: i32,
    pub read1_trim: i32,
    pub read1_max_bases_to_write: Option<i32>,
    pub read2_trim: i32,
    pub read2_max_bases_to_write: Option<i32>,
    pub quality: Option<i32>,
    /// `None` for `SamToFastq`, the subclass's groups for `SamToFastqWithTags`.
    pub tags: Option<TagGroups>,
}

impl Options {
    /// Picard's defaults, with the input named.
    pub fn new(input: &str) -> Self {
        Options {
            input: input.to_string(),
            fastq: None,
            second_end_fastq: None,
            unpaired_fastq: None,
            output_per_rg: false,
            compress_outputs_per_rg: false,
            rg_tag: Some("PU".to_string()),
            output_dir: None,
            re_reverse: true,
            interleave: false,
            include_non_pf_reads: false,
            include_non_primary_alignments: false,
            clipping_attribute: None,
            clipping_action: None,
            clipping_min_length: 0,
            read1_trim: 0,
            read1_max_bases_to_write: None,
            read2_trim: 0,
            read2_max_bases_to_write: None,
            quality: None,
            tags: None,
        }
    }

    /// `customCommandLineValidation`: the subclass's own failures when it has any, else the base
    /// tool's, every one of them, in the order the reference collects them.
    pub fn validate(&self) -> Vec<String> {
        if let Some(tags) = &self.tags {
            let mut errors = Vec::new();
            if !tags.quality.is_empty() && tags.sequence.len() != tags.quality.len() {
                errors.push(
                    "QUALITY_TAG_GROUP size must be equal to SEQUENCE_TAG_GROUP or not be specified at all."
                        .to_string(),
                );
            }
            if !tags.separator.is_empty() && tags.sequence.len() != tags.separator.len() {
                errors.push(
                    "TAG_GROUP_SEPERATOR size must be equal to SEQUENCE_TAG_GROUP or not be specified at all."
                        .to_string(),
                );
            }
            if !errors.is_empty() {
                return errors;
            }
        }
        let mut errors = Vec::new();
        if self.interleave && self.second_end_fastq.is_some() {
            errors.push("Cannot set INTERLEAVE to true and pass in a SECOND_END_FASTQ".to_string());
        }
        if self.unpaired_fastq.is_some() && self.second_end_fastq.is_none() {
            errors.push("UNPAIRED_FASTQ may only be set when also emitting read1 and read2 fastqs (so SECOND_END_FASTQ must also be set).".to_string());
        }
        if self.clipping_attribute.is_some() != self.clipping_action.is_some() {
            errors.push(
                "Both or neither of CLIPPING_ATTRIBUTE and CLIPPING_ACTION should be set."
                    .to_string(),
            );
        }
        if let Some(action) = &self.clipping_action {
            if action != "N" && action != "X" && action.parse::<i32>().is_err() {
                errors.push("CLIPPING ACTION must be one of: N, X, or an integer".to_string());
            }
        }
        if self.output_per_rg != self.output_dir.is_some() {
            errors.push("If OUTPUT_PER_RG is true, then OUTPUT_DIR should be set. If ".to_string());
        }
        if self.output_per_rg {
            match self.rg_tag.as_deref() {
                None => {
                    errors.push("If OUTPUT_PER_RG is true, then RG_TAG should be set.".to_string())
                }
                Some(tag) if tag.eq_ignore_ascii_case("PU") || tag.eq_ignore_ascii_case("ID") => {}
                Some(_) => errors.push("RG_TAG must be: PU or ID".to_string()),
            }
        }
        errors
    }
}

/// The files a run leaves, in the order their writers were built, each written as the run goes.
/// A file that could not be created or written keeps its error for [`Outputs::finish`].
#[derive(Default)]
pub struct Outputs {
    files: Vec<(String, Sink)>,
}

enum Sink {
    Text(BufWriter<File>),
    Gzip(Box<BgzfWriter<BufWriter<File>>>, Digest),
    Failed(io::Error),
}

impl Outputs {
    fn open(&mut self, path: String) -> usize {
        let sink = match File::create(&path) {
            Ok(file) => {
                crate::stream_output::track(&path);
                let file = BufWriter::with_capacity(1 << 18, file);
                if path.ends_with(".gz") {
                    Sink::Gzip(Box::new(crate::output::bgzf_writer(file)), Digest::asked())
                } else {
                    Sink::Text(file)
                }
            }
            Err(e) => Sink::Failed(e),
        };
        self.files.push((path, sink));
        self.files.len() - 1
    }

    fn write(&mut self, index: usize, text: &[u8]) {
        let sink = &mut self.files[index].1;
        let written = match sink {
            Sink::Text(out) => out.write_all(text),
            Sink::Gzip(out, digest) => {
                digest.update(text);
                out.write_all(text)
            }
            Sink::Failed(_) => Ok(()),
        };
        if let Err(e) = written {
            *sink = Sink::Failed(e);
        }
    }

    /// Leaves every file as the reference's unclosed writers leave it when the tool throws: a
    /// text FASTQ holds only the whole buffers its `BufferedOutputStream` flushed.
    /// shortcut: a gzip FASTQ is closed as it is; cut it at its deflater's flushes once a
    /// compressed output that throws matters.
    pub fn abandon_unclosed(self) {
        for (path, sink) in self.files {
            crate::stream_output::untrack(&path);
            if let Sink::Text(out) = sink {
                if let Ok(file) = out.into_inner() {
                    if let Ok(len) = file.metadata().map(|m| m.len()) {
                        let buffer = crate::java_writer::BUFFER_SIZE as u64;
                        let _ = file.set_len(len / buffer * buffer);
                    }
                }
            }
        }
    }

    /// Closes every file in the order they were built. The whole-file writer wrote them in that
    /// order and stopped at the first that failed, so that one is the error and the files after
    /// it are not left.
    pub fn finish(self) -> Result<(), String> {
        let mut failed = None;
        for (path, sink) in self.files {
            crate::stream_output::untrack(&path);
            if failed.is_some() {
                if !matches!(sink, Sink::Failed(_)) {
                    drop(sink);
                    let _ = std::fs::remove_file(&path);
                }
                continue;
            }
            let closed = match sink {
                Sink::Text(out) => out
                    .into_inner()
                    .map_err(|e| e.into_error())
                    .and_then(|_| write_digest(&path)),
                Sink::Gzip(out, digest) => out
                    .into_inner()
                    .and_then(|out| out.into_inner().map_err(|e| e.into_error()))
                    .and_then(|_| digest.write_beside(&path)),
                Sink::Failed(e) => Err(e),
            };
            if let Err(e) = closed {
                failed = Some(format!("{path}: {e}"));
            }
        }
        failed.map_or(Ok(()), Err)
    }
}

/// One read group's writers: `FastqWriters` in the reference.
#[derive(Debug, Clone, Copy)]
struct Writers {
    first: usize,
    /// `None` with no second-of-pair writer at all; `Some(None)` for a lazy one not yet built.
    second: Option<Option<usize>>,
    unpaired: usize,
}

/// `IOUtil.makeFileNameSafe`: trimmed, then every whitespace character and every one of
/// ``!"#$%&'()*/:;<=>?@[]\^`{|}~`` replaced by `_`, one for one.
fn file_name_safe(name: &str) -> String {
    name.trim()
        .chars()
        .map(|c| {
            if c.is_whitespace() || "!\"#$%&'()*/:;<=>?@[]\\^`{|}~".contains(c) {
                '_'
            } else {
                c
            }
        })
        .collect()
}

/// `new File(OUTPUT_DIR, name)` or `new File(name)`.
fn in_directory(dir: Option<&str>, name: &str) -> String {
    match dir {
        Some(dir) => format!("{}/{name}", dir.trim_end_matches('/')),
        None => name.to_string(),
    }
}

/// A two-character tag name as a key; any other length names no tag a record can carry.
fn tag_named(name: &str) -> Option<Tag> {
    match name.as_bytes() {
        [a, b] => Some(Tag::new(&[*a, *b])),
        _ => None,
    }
}

/// `SAMRecord.getReadGroup()`: the header's record for the read's `RG`, or `None`.
fn read_group_of(header: &SamHeader, rec: &BamRecord) -> Option<usize> {
    match rec.tags.find(Tag::new(b"RG")).as_deref() {
        Some(TagValue::Str(id)) => header.read_groups.iter().position(|g| g.id == *id),
        _ => None,
    }
}

/// `clip(src, point, replacement, posStrand)`, including the out-of-range substring the reference
/// throws on.
fn clip(
    src: &str,
    point: i32,
    replacement: Option<char>,
    pos_strand: bool,
) -> Result<String, String> {
    let len = src.chars().count() as i32;
    let chars: Vec<char> = src.chars().collect();
    let (begin, end) = if pos_strand {
        (0, point - 1)
    } else {
        (len - point + 1, len)
    };
    if begin < 0 || end > len || begin > end {
        return Err(format!(
            "java.lang.StringIndexOutOfBoundsException: begin {begin}, end {end}, length {len}"
        ));
    }
    let mut out: String = chars[begin as usize..end as usize].iter().collect();
    if let Some(r) = replacement {
        let count = (len - point + 1).max(0) as usize;
        let pad: String = std::iter::repeat_n(r, count).collect();
        out = if pos_strand { out + &pad } else { pad + &out };
    }
    Ok(out)
}

/// `String.substring(begin)` and `substring(0, end)`, with Java's exception for a bad bound.
fn substring(s: &str, begin: i32, end: Option<i32>) -> Result<String, String> {
    let len = s.chars().count() as i32;
    let end = end.unwrap_or(len);
    if begin < 0 || end > len || begin > end {
        return Err(format!(
            "java.lang.StringIndexOutOfBoundsException: begin {begin}, end {end}, length {len}"
        ));
    }
    Ok(s.chars()
        .skip(begin as usize)
        .take((end - begin) as usize)
        .collect())
}

/// `TrimmingUtil.findQualityTrimPoint`.
fn quality_trim_point(quals: &[i32], trim_qual: i32) -> i32 {
    let length = quals.len() as i32;
    if trim_qual < 1 || length == 0 {
        return 0;
    }
    let (mut score, mut max_score, mut trim_point) = (0, 0, length);
    for i in (0..quals.len()).rev() {
        score += trim_qual - quals[i];
        if score < 0 {
            break;
        }
        if score > max_score {
            max_score = score;
            trim_point = i as i32;
        }
    }
    trim_point
}

/// Appends one read's FASTQ block to `out`.
fn push_block(
    out: &mut Vec<u8>,
    rec: &BamRecord,
    mate: Option<u8>,
    opts: &Options,
    bases_to_trim: i32,
    max_bases: Option<i32>,
) -> Result<(), String> {
    // A read written as it is, or turned round, which is most runs.
    let as_it_is = opts.clipping_attribute.is_none()
        && opts.quality.is_none()
        && bases_to_trim <= 0
        && max_bases.is_none_or(|max| max as usize >= rec.read_bases.len().max(1))
        && !rec.read_bases.is_empty()
        && !rec.base_qualities.is_empty()
        && rec.read_bases.is_ascii()
        && !crate::base_class::any(&rec.base_qualities, |quality| quality > 93);
    if !as_it_is {
        let block = fastq_block(rec, mate, opts, bases_to_trim, max_bases)?;
        out.extend_from_slice(block.as_bytes());
        return Ok(());
    }
    push_name(out, rec, mate);
    let turned = opts.re_reverse && rec.flags & READ_NEGATIVE_STRAND != 0;
    let bases = out.len();
    out.extend_from_slice(&rec.read_bases);
    if turned {
        reverse_complement(&mut out[bases..]);
    }
    out.extend_from_slice(b"\n+\n");
    let qualities = out.len();
    out.extend(rec.base_qualities.iter().map(|&quality| quality + 33));
    if turned {
        out[qualities..].reverse();
    }
    out.push(b'\n');
    Ok(())
}

/// The first line of a block.
fn push_name(out: &mut Vec<u8>, rec: &BamRecord, mate: Option<u8>) {
    out.push(b'@');
    out.extend_from_slice(rec.read_name.as_bytes());
    if let Some(mate) = mate {
        out.extend_from_slice(&[b'/', b'0' + mate]);
    }
    out.push(b'\n');
}

/// `writeRecord`: one read's FASTQ block.
fn fastq_block(
    rec: &BamRecord,
    mate: Option<u8>,
    opts: &Options,
    bases_to_trim: i32,
    max_bases: Option<i32>,
) -> Result<String, String> {
    let header = match mate {
        None => rec.read_name.clone(),
        Some(n) => format!("{}/{n}", rec.read_name),
    };
    let mut read = if rec.read_bases.is_empty() {
        "*".to_string()
    } else {
        String::from_utf8_lossy(&rec.read_bases).into_owned()
    };
    let mut quals = if rec.base_qualities.is_empty() {
        "*".to_string()
    } else {
        phred_to_fastq(&rec.base_qualities)
    };
    let negative = rec.flags & READ_NEGATIVE_STRAND != 0;
    if let (Some(attribute), Some(action)) = (&opts.clipping_attribute, &opts.clipping_action) {
        let found = tag_named(attribute).and_then(|t| rec.tags.find(t));
        let point = match found.as_deref() {
            None => None,
            Some(TagValue::Int(v)) => Some(*v as i32),
            Some(_) => {
                return Err(format!(
                    "java.lang.ClassCastException: the {attribute} attribute is not an Integer"
                ))
            }
        };
        if let Some(mut point) = point {
            if point < opts.clipping_min_length {
                point = (read.chars().count() as i32).min(opts.clipping_min_length);
            }
            if action.eq_ignore_ascii_case("X") {
                read = clip(&read, point, None, !negative)?;
                quals = clip(&quals, point, None, !negative)?;
            } else if action.eq_ignore_ascii_case("N") {
                read = clip(&read, point, Some('N'), !negative)?;
            } else {
                let q = action.parse::<i32>().map_err(|e| format!("{e}"))?;
                let new_qual = phred_to_fastq(&[q as u8]).chars().next().unwrap_or('!');
                quals = clip(&quals, point, Some(new_qual), !negative)?;
            }
        }
    }
    if opts.re_reverse && negative {
        let mut bytes = read.into_bytes();
        reverse_complement(&mut bytes);
        read = String::from_utf8(bytes).expect("bases stay ASCII");
        quals = if quals.is_ascii() {
            let mut bytes = quals.into_bytes();
            bytes.reverse();
            String::from_utf8(bytes).expect("reversed ASCII is ASCII")
        } else {
            quals.chars().rev().collect()
        };
    }
    if bases_to_trim > 0 {
        read = substring(&read, bases_to_trim, None)?;
        quals = substring(&quals, bases_to_trim, None)?;
    }
    if let Some(quality) = opts.quality {
        let phred: Vec<i32> = quals.bytes().map(|b| b as i32 - 33).collect();
        let index = quality_trim_point(&phred, quality).max(1);
        if (index as usize) < phred.len() {
            read = substring(&read, 0, Some(index))?;
            quals = substring(&quals, 0, Some(index))?;
        }
    }
    if let Some(max) = max_bases {
        if (max as usize) < read.chars().count() {
            read = substring(&read, 0, Some(max))?;
            quals = substring(&quals, 0, Some(max))?;
        }
    }
    Ok(write_record(&FastqRecord {
        read_name: Some(header),
        read_string: Some(read),
        quality_header: Some(String::new()),
        quality_string: Some(quals),
    }))
}

/// `writeTagRecords`: appends a block per tag group to `out`, for the group's file, and where each
/// ends to `ends`.
fn push_tag_blocks(
    out: &mut Vec<u8>,
    ends: &mut Vec<usize>,
    rec: &BamRecord,
    mate: Option<u8>,
    tags: &TagGroups,
) -> Result<(), String> {
    // The values of a group, joined.
    let push_group = |out: &mut Vec<u8>, group: &str, separator: &str| {
        for (i, tag) in group.trim().split(',').enumerate() {
            if i != 0 {
                out.extend_from_slice(separator.as_bytes());
            }
            let text = |text: Option<&str>| text.map(|text| out.extend_from_slice(text.as_bytes()));
            let named = tag_named(tag);
            if named
                .and_then(|named| rec.tags.with_str(named, text))
                .is_some()
            {
                continue;
            }
            return Err(match named.and_then(|named| rec.tags.find(named)) {
                None => format!(
                    "picard.PicardException: Record: {} does have a value for tag: {tag}",
                    rec.read_name
                ),
                Some(_) => {
                    format!("java.lang.ClassCastException: the {tag} attribute is not a String")
                }
            });
        }
        Ok(())
    };
    for (i, group) in tags.sequence.iter().enumerate() {
        let separator = tags.separator.get(i).map(String::as_str).unwrap_or("");
        push_name(out, rec, mate);
        let sequence = out.len();
        push_group(out, group, separator)?;
        let count = |bytes: &[u8]| String::from_utf8_lossy(bytes).chars().count();
        let length = count(&out[sequence..]);
        out.extend_from_slice(b"\n+\n");
        if tags.quality.is_empty() {
            out.resize(out.len() + length, b'~');
        } else {
            let separator = "~".repeat(separator.chars().count());
            push_group(out, &tags.quality[i], &separator)?;
        }
        out.push(b'\n');
        ends.push(out.len());
    }
    Ok(())
}

/// The name of the file of a read group's first or second ends.
fn rg_file(group: &ReadGroup, opts: &Options, suffix: &str) -> Result<String, String> {
    let rg_tag = opts.rg_tag.as_deref().unwrap_or("null");
    let name = if rg_tag.eq_ignore_ascii_case("PU") {
        group.attributes.get("PU").map(str::to_string)
    } else if rg_tag.eq_ignore_ascii_case("ID") {
        Some(group.id.clone())
    } else {
        None
    };
    let name = name.ok_or_else(|| {
        format!(
            "picard.PicardException: The selected RG_TAG: {rg_tag} is not present in the header."
        )
    })?;
    let extension = if opts.compress_outputs_per_rg {
        ".fastq.gz"
    } else {
        ".fastq"
    };
    Ok(in_directory(
        opts.output_dir.as_deref(),
        &format!("{}{suffix}{extension}", file_name_safe(&name)),
    ))
}

/// Whether a read goes to no file.
fn left_out(rec: &BamRecord, opts: &Options) -> bool {
    (rec.flags & (SECONDARY_ALIGNMENT | SUPPLEMENTARY_ALIGNMENT) != 0
        && !opts.include_non_primary_alignments)
        || (rec.flags & READ_FAILS_VENDOR_QUALITY != 0 && !opts.include_non_pf_reads)
}

/// Which files the reads of each read group go to.
struct Layout<'a> {
    header: &'a SamHeader,
    opts: &'a Options,
    writers: Vec<(Option<usize>, Writers)>,
    tag_writers: Vec<(Option<usize>, Vec<usize>)>,
}

/// What takes the blocks for the files of a [`Layout`].
trait Files {
    fn write(&mut self, file: usize, blocks: &[u8]);

    /// The file for the second ends of the group at `slot`.
    fn second(&mut self, slot: usize) -> Result<usize, String>;
}

/// The files themselves.
struct Opened<'a> {
    layout: &'a Layout<'a>,
    /// [`Writers::second`] of each slot, once the lazy ones are built.
    seconds: Vec<Option<Option<usize>>>,
    out: &'a mut Outputs,
}

const NO_SECOND: &str =
    "picard.PicardException: Input contains paired reads but no SECOND_END_FASTQ specified.";

impl Files for Opened<'_> {
    fn write(&mut self, file: usize, blocks: &[u8]) {
        self.out.write(file, blocks);
    }

    fn second(&mut self, slot: usize) -> Result<usize, String> {
        match self.seconds[slot] {
            None => Err(NO_SECOND.to_string()),
            Some(Some(file)) => Ok(file),
            Some(None) => {
                let Layout { header, opts, .. } = self.layout;
                let group = self.layout.writers[slot].0.expect("per-group writers");
                let path = rg_file(&header.read_groups[group], opts, "_2")?;
                let file = self.out.open(path);
                self.seconds[slot] = Some(Some(file));
                Ok(file)
            }
        }
    }
}

/// Reused from read to read.
#[derive(Default)]
struct Room {
    block: Vec<u8>,
    ends: Vec<usize>,
}

impl Layout<'_> {
    /// Writes `rec`, with its `mate` where it has one, and their tags.
    fn put(
        &self,
        rec: &BamRecord,
        mate: Option<&BamRecord>,
        files: &mut impl Files,
        Room { block, ends }: &mut Room,
    ) -> Result<(), String> {
        let opts = self.opts;
        let group = read_group_of(self.header, rec);
        let slot = self.writers.iter().position(|(g, _)| *g == group);
        block.clear();
        let mut pair = None;
        if let Some(first) = mate {
            let mates = (first.flags & FIRST_OF_PAIR != 0 && rec.flags & SECOND_OF_PAIR != 0)
                || (rec.flags & FIRST_OF_PAIR != 0 && first.flags & SECOND_OF_PAIR != 0);
            if !mates {
                return Err(format!(
                    "picard.PicardException: Illegal mate state: {}",
                    first.read_name
                ));
            }
            let (r1, r2) = if rec.flags & FIRST_OF_PAIR != 0 {
                (rec, first)
            } else {
                (first, rec)
            };
            let Some(slot) = slot else {
                return Err("java.lang.NullPointerException: Cannot invoke \"picard.sam.SamToFastq$FastqWriters.getFirstOfPair()\" because \"fq\" is null".to_string());
            };
            let (trim, max_bases) = (opts.read1_trim, opts.read1_max_bases_to_write);
            push_block(block, r1, Some(1), opts, trim, max_bases)?;
            files.write(self.writers[slot].1.first, block);
            let second = files.second(slot)?;
            block.clear();
            let (trim, max_bases) = (opts.read2_trim, opts.read2_max_bases_to_write);
            push_block(block, r2, Some(2), opts, trim, max_bases)?;
            files.write(second, block);
            pair = Some([(r1, Some(1)), (r2, Some(2))]);
        } else {
            let Some(slot) = slot else {
                return Err("java.lang.NullPointerException: Cannot invoke \"picard.sam.SamToFastq$FastqWriters.getUnpaired()\" because \"fq\" is null".to_string());
            };
            let (trim, max_bases) = (opts.read1_trim, opts.read1_max_bases_to_write);
            push_block(block, rec, None, opts, trim, max_bases)?;
            files.write(self.writers[slot].1.unpaired, block);
        }
        // `handleAdditionalRecords`.
        if let Some(tags) = &opts.tags {
            let Some((_, tag_files)) = self.tag_writers.iter().find(|(g, _)| *g == group) else {
                return Ok(());
            };
            block.clear();
            ends.clear();
            for (rec, mate) in pair.as_ref().map_or(&[(rec, None)][..], |pair| &pair[..]) {
                push_tag_blocks(block, ends, rec, *mate, tags)?;
            }
            let mut from = 0;
            for (&end, &file) in ends.iter().zip(tag_files.iter().cycle()) {
                files.write(file, &block[from..end]);
                from = end;
            }
        }
        Ok(())
    }
}

/// Writes the files read by read, and gives how many were left without their mate.
fn write_in_turn(records: Records, layout: &Layout, out: &mut Outputs) -> Result<usize, String> {
    // The paired reads still waiting for their mate, the only records held, encoded unless the
    // record cannot be.
    let mut first_seen: foldhash::HashMap<String, Result<Box<[u8]>, BamRecord>> =
        foldhash::HashMap::default();
    // The last read held, kept as it was read: in a queryname-sorted input its mate is the next
    // record, so it is never encoded to wait. It counts as one of `first_seen`'s.
    let (mut last_held, mut holding) = (BamRecord::default(), false);
    let mut files = Opened {
        layout,
        seconds: layout.writers.iter().map(|(_, set)| set.second).collect(),
        out,
    };
    let mut room = Room::default();
    let mut records = records.lend();
    while records.advance() {
        let rec = records.current().record;
        if left_out(rec, layout.opts) {
            continue;
        }
        let waited;
        let mut mate = None;
        if rec.flags & READ_PAIRED != 0 {
            if holding && last_held.read_name == rec.read_name {
                holding = false;
                mate = Some(&last_held);
            } else if let Some(first) = first_seen.remove(rec.read_name.as_str()) {
                waited = match first {
                    Ok(encoded) => {
                        BamRecord::decode(&encoded)
                            .ok()
                            .flatten()
                            .expect("a record decodes from its own encoding")
                            .0
                    }
                    Err(record) => record,
                };
                mate = Some(&waited);
            } else {
                // Nothing is written for a read until its mate arrives, tags included.
                std::mem::swap(rec, &mut last_held);
                if std::mem::replace(&mut holding, true) {
                    // The record that was held.
                    let held = rec.encode().map(Vec::into_boxed_slice);
                    first_seen.insert(rec.read_name.clone(), held.map_err(|_| rec.clone()));
                }
                continue;
            }
        }
        layout.put(rec, mate, &mut files, &mut room)?;
    }
    Ok(first_seen.len() + usize::from(holding))
}

/// [`run`] on several threads, for a file each of whose pairs is one read after the other: each
/// thread writes the reads of its piece where they belong in the files.
struct InPieces<'a> {
    layout: &'a Layout<'a>,
    files: Vec<&'a File>,
    /// The last read of the pieces so far, where its mate is still to come.
    waiting: Relay<Option<BamRecord>>,
    /// How long each file is.
    lengths: Relay<Vec<u64>>,
}

/// What one thread has of a piece.
struct Piece<'a> {
    blocks: Blocks<'a>,
    room: Room,
    /// How many reads the piece had.
    seen: usize,
    /// Whether the last read held was the first of the piece.
    opening: bool,
    /// Its first read, once that is known not to have its mate in the piece.
    first: Option<BamRecord>,
    /// The last read whose mate has not come, if `holding`.
    held: BamRecord,
    holding: bool,
}

/// The blocks for each file.
struct Blocks<'a>(&'a Layout<'a>, Vec<Vec<u8>>);

impl Files for Blocks<'_> {
    fn write(&mut self, file: usize, blocks: &[u8]) {
        self.1[file].extend_from_slice(blocks);
    }

    fn second(&mut self, slot: usize) -> Result<usize, String> {
        let second = self.0.writers[slot].1.second.flatten();
        second.ok_or_else(|| NO_SECOND.to_string())
    }
}

impl<'a> InPieces<'a> {
    fn blocks(&self) -> Blocks<'a> {
        Blocks(self.layout, vec![Vec::new(); self.files.len()])
    }

    fn write(&self, piece: &mut Piece, number: u64) -> Option<()> {
        // The read the last piece left, and its mate.
        let pair = self.waiting.pass(number, |waiting| {
            let left = waiting.take();
            let held = std::mem::take(&mut piece.holding).then(|| std::mem::take(&mut piece.held));
            let opening = std::mem::take(&mut piece.opening);
            let (mate, held) = match (&left, piece.first.take()) {
                (Some(_), None) if opening => (held, None),
                (_, first) => (first, held),
            };
            match (left, mate) {
                (Some(left), Some(mate)) if left.read_name == mate.read_name => {
                    *waiting = held;
                    Some(Some((left, mate)))
                }
                (None, None) => {
                    *waiting = held;
                    Some(None)
                }
                (left, None) if piece.seen == 0 => {
                    *waiting = left;
                    Some(None)
                }
                _ => None,
            }
        })??;
        let mut ahead = self.blocks();
        if let Some((left, mate)) = pair {
            let put = (self.layout).put(&mate, Some(&left), &mut ahead, &mut piece.room);
            put.ok()?;
        }
        let blocks = &mut piece.blocks.1;
        let at = self.lengths.pass(number, |lengths| {
            let at = lengths.clone();
            for (file, length) in lengths.iter_mut().enumerate() {
                *length += (ahead.1[file].len() + blocks[file].len()) as u64;
            }
            at
        })?;
        for (file, at) in at.into_iter().enumerate() {
            let ahead = &ahead.1[file];
            self.files[file].write_all_at(ahead, at).ok()?;
            let at = at + ahead.len() as u64;
            self.files[file].write_all_at(&blocks[file], at).ok()?;
            blocks[file].clear();
        }
        piece.seen = 0;
        Some(())
    }
}

impl<'a> Work for InPieces<'a> {
    type Part = Piece<'a>;

    fn begin(&self) -> Piece<'a> {
        Piece {
            blocks: self.blocks(),
            room: Room::default(),
            seen: 0,
            opening: false,
            first: None,
            held: BamRecord::default(),
            holding: false,
        }
    }

    fn accept(&self, piece: &mut Piece<'a>, read: &mut AsRead) -> bool {
        let rec = &mut *read.record;
        if left_out(rec, self.layout.opts) {
            return true;
        }
        piece.seen += 1;
        let mut mate = None;
        if rec.flags & READ_PAIRED != 0 {
            let opening = std::mem::replace(&mut piece.opening, piece.seen == 1);
            if piece.holding && piece.held.read_name == rec.read_name {
                piece.holding = false;
                mate = Some(&piece.held);
            } else {
                if piece.holding {
                    if !opening {
                        return false;
                    }
                    piece.first = Some(std::mem::take(&mut piece.held));
                }
                std::mem::swap(rec, &mut piece.held);
                piece.holding = true;
                return true;
            }
        }
        let put = (self.layout).put(rec, mate, &mut piece.blocks, &mut piece.room);
        put.is_ok()
    }

    fn end(&self, piece: &mut Piece<'a>, number: u64) -> bool {
        self.write(piece, number).is_some()
    }

    fn stop(&self) {
        self.waiting.stop();
        self.lengths.stop();
    }
}

/// [`write_in_turn`] by [`InPieces`], or the records back, the files being as they were.
fn write_in_pieces(records: Records, layout: &Layout, out: &mut Outputs) -> Result<usize, Records> {
    let plain = |(path, sink): &'_ (String, Sink)| match sink {
        Sink::Text(_) if path.starts_with("/dev/") => false,
        Sink::Text(out) => out.get_ref().metadata().is_ok_and(|m| m.is_file()),
        _ => false,
    };
    if !out.files.iter().all(plain) {
        return Err(records);
    }
    let files = out.files.iter().filter_map(|(_, sink)| match sink {
        Sink::Text(out) => Some(out.get_ref()),
        _ => None,
    });
    let files: Vec<&File> = files.collect();
    let work = InPieces {
        layout,
        waiting: Relay::new(cores(), None),
        lengths: Relay::new(cores(), vec![0; files.len()]),
        files,
    };
    let shared = records.share(false, false, &work);
    shared
        .map(|_| match work.waiting.into_inner() {
            Some((_, waiting)) => usize::from(waiting.is_some()),
            None => unreachable!("no thread has failed"),
        })
        .inspect_err(|_| {
            // A length that cannot be set is one that cannot be written over, which the writes that
            // follow answer for.
            let _ = work.files.iter().try_for_each(|file| file.set_len(0));
        })
}

/// `doWork`, up to the closing of the writers: the reads left without their mate, or what is
/// thrown.
pub fn run(
    header: &SamHeader,
    records: Records,
    opts: &Options,
) -> (Outputs, Result<usize, String>) {
    let mut out = Outputs::default();
    let result = run_into(header, records, opts, &mut out);
    (out, result)
}

fn run_into(
    header: &SamHeader,
    records: Records,
    opts: &Options,
    out: &mut Outputs,
) -> Result<usize, String> {
    let groups = &header.read_groups;
    let rg_tag = opts.rg_tag.as_deref().unwrap_or("null");
    // `generateWriters`: the key `None` is the reads without a read group.
    let mut writers: Vec<(Option<usize>, Writers)> = Vec::new();
    if !opts.output_per_rg {
        // `IOUtil.assertFileIsWritable(FASTQ)`, whose null check is worded for reading.
        let Some(fastq) = opts.fastq.clone() else {
            return Err(
                "java.lang.IllegalArgumentException: Cannot check readability of null file."
                    .to_string(),
            );
        };
        let first = out.open(fastq);
        let second = if opts.interleave {
            Some(Some(first))
        } else {
            opts.second_end_fastq
                .clone()
                .map(|path| Some(out.open(path)))
        };
        let unpaired = match &opts.unpaired_fastq {
            Some(path) => out.open(path.clone()),
            None => first,
        };
        let set = Writers {
            first,
            second,
            unpaired,
        };
        writers.push((None, set));
        for index in 0..groups.len() {
            writers.push((Some(index), set));
        }
    } else {
        for (index, group) in groups.iter().enumerate() {
            let first = out.open(rg_file(group, opts, "_1")?);
            let second = if opts.interleave {
                Some(Some(first))
            } else {
                Some(None)
            };
            writers.push((
                Some(index),
                Writers {
                    first,
                    second,
                    unpaired: first,
                },
            ));
        }
    }
    // `generateAdditionalWriters`: the tag files, after the read files.
    let mut tag_writers: Vec<(Option<usize>, Vec<usize>)> = Vec::new();
    if let Some(tags) = &opts.tags {
        // `getParentFile()`: null for a bare file name, whose tag files go to the working directory.
        let parent = opts.fastq.as_deref().and_then(|f| {
            std::path::Path::new(f)
                .parent()
                .filter(|p| !p.as_os_str().is_empty())
                .map(|p| p.display().to_string())
        });
        let make = |prefix: &str, out: &mut Outputs| -> Vec<usize> {
            tags.sequence
                .iter()
                .map(|group| {
                    let mut name = file_name_safe(&format!("{prefix}{}", group.replace(',', "_")));
                    name += if tags.compress { ".fastq.gz" } else { ".fastq" };
                    let dir = opts.output_dir.as_deref().or(parent.as_deref());
                    out.open(in_directory(dir, &name))
                })
                .collect()
        };
        if !opts.output_per_rg {
            let set = make("", out);
            tag_writers.push((None, set.clone()));
            for index in 0..groups.len() {
                tag_writers.push((Some(index), set.clone()));
            }
        } else {
            for (index, group) in groups.iter().enumerate() {
                // `getPlatformUnit() + "_"`: a missing PU is the string "null".
                let prefix = if rg_tag.eq_ignore_ascii_case("PU") {
                    format!("{}_", group.attributes.get("PU").unwrap_or("null"))
                } else {
                    format!("{}_", group.id)
                };
                let set = make(&prefix, out);
                tag_writers.push((Some(index), set));
            }
        }
    }
    if writers.is_empty() {
        let base = format!("{} does not contain Read Groups", opts.input);
        return Err(format!(
            "picard.PicardException: {}",
            if opts.output_per_rg {
                format!("{base}, consider not using the OUTPUT_PER_RG option")
            } else {
                base
            }
        ));
    }

    // The tags read of a record: they name themselves once, for the whole run.
    let mut keep: Vec<&'static [u8; 2]> = vec![b"RG"];
    let groups_of_tags = opts
        .tags
        .iter()
        .flat_map(|t| t.sequence.iter().chain(&t.quality));
    let named = groups_of_tags.flat_map(|group| group.trim().split(','));
    for tag in named.chain(opts.clipping_attribute.as_deref()) {
        if let Ok(tag) = <[u8; 2]>::try_from(tag.as_bytes()) {
            keep.push(Box::leak(Box::new(tag)));
        }
    }
    let layout = Layout {
        header,
        opts,
        writers,
        tag_writers,
    };
    write_in_pieces(records.keeping_tags(keep.leak()), &layout, out)
        .or_else(|records| write_in_turn(records, &layout, out))
}

/// The runnable binary, for both tools: `NAME=value` arguments in, the files and the exit code
/// out. `with_tags` is `SamToFastqWithTags`.
pub fn main_with(with_tags: bool) -> ! {
    let args: Vec<String> = crate::args::process().into_iter().collect();
    let one = |key: &str| crate::args::arg(&args, &format!("{key}="));
    let all = |key: &str| crate::args::collection(&args, &[&format!("{key}=")]);
    let flag = |key: &str, default: bool| one(key).map_or(default, |v| crate::args::is_true(&v));
    let int = |key: &str| one(key).and_then(|v| v.parse::<i32>().ok());
    let Some(input) = one("INPUT").or_else(|| one("I")) else {
        eprintln!("INPUT= is required");
        std::process::exit(1);
    };
    let mut opts = Options::new(&input);
    opts.fastq = one("FASTQ").or_else(|| one("F"));
    opts.second_end_fastq = one("SECOND_END_FASTQ").or_else(|| one("F2"));
    opts.unpaired_fastq = one("UNPAIRED_FASTQ").or_else(|| one("FU"));
    opts.output_per_rg = flag("OUTPUT_PER_RG", false);
    opts.compress_outputs_per_rg = flag("COMPRESS_OUTPUTS_PER_RG", false);
    if args.iter().any(|word| word.starts_with("RG_TAG=")) {
        opts.rg_tag = one("RG_TAG");
    }
    opts.output_dir = one("OUTPUT_DIR");
    opts.re_reverse = flag("RE_REVERSE", true);
    opts.interleave = flag("INTERLEAVE", false);
    opts.include_non_pf_reads = flag("INCLUDE_NON_PF_READS", false);
    opts.include_non_primary_alignments = flag("INCLUDE_NON_PRIMARY_ALIGNMENTS", false);
    opts.clipping_attribute = one("CLIPPING_ATTRIBUTE");
    opts.clipping_action = one("CLIPPING_ACTION");
    opts.clipping_min_length = int("CLIPPING_MIN_LENGTH").unwrap_or(0);
    opts.read1_trim = int("READ1_TRIM").unwrap_or(0);
    opts.read1_max_bases_to_write = int("READ1_MAX_BASES_TO_WRITE");
    opts.read2_trim = int("READ2_TRIM").unwrap_or(0);
    opts.read2_max_bases_to_write = int("READ2_MAX_BASES_TO_WRITE");
    opts.quality = int("QUALITY");
    if with_tags {
        opts.tags = Some(TagGroups {
            sequence: all("SEQUENCE_TAG_GROUP"),
            quality: all("QUALITY_TAG_GROUP"),
            separator: all("TAG_GROUP_SEPERATOR"),
            compress: flag("COMPRESS_OUTPUTS_PER_TAG_GROUP", false),
        });
    }
    // Barclay's required-argument check, before the tool's own validation: FASTQ may be left out
    // only when one of the arguments it is mutually exclusive with is given.
    let given = |key: &str| one(key).is_some();
    if opts.fastq.is_none()
        && !given("OUTPUT_PER_RG")
        && !given("COMPRESS_OUTPUTS_PER_RG")
        && !given("OUTPUT_DIR")
    {
        eprintln!("Argument FASTQ was missing: Argument 'FASTQ' is required unless one of {{[OUTPUT_PER_RG, COMPRESS_OUTPUTS_PER_RG, OUTPUT_DIR]}} are provided");
        std::process::exit(1);
    }
    let stringency = one("VALIDATION_STRINGENCY").unwrap_or_else(|| "STRICT".to_string());
    if !matches!(stringency.as_str(), "STRICT" | "LENIENT" | "SILENT") {
        eprintln!("unknown VALIDATION_STRINGENCY: {stringency}");
        std::process::exit(1);
    }
    let errors = opts.validate();
    if !errors.is_empty() {
        let tool = if with_tags {
            "SamToFastqWithTags"
        } else {
            "SamToFastq"
        };
        crate::metrics_cli::refuse_validation(tool, &errors);
    }

    let (header, records) = match crate::bam_stream::Input::open(&input) {
        Ok(input) => input.into_parts(),
        Err(e) => {
            eprintln!("{}", e.message());
            std::process::exit(1);
        }
    };
    let (outputs, result) = run(&header, records, &opts);
    let waiting = match result {
        Ok(waiting) => waiting,
        Err(thrown) => {
            // The reference throws out of writers it never closes.
            outputs.abandon_unclosed();
            crate::metrics_cli::thrown(&thrown)
        }
    };
    if let Err(failed) = outputs.finish() {
        eprintln!("{failed}");
        std::process::exit(1);
    }
    // `SAMUtils.processValidationError`, once every writer is closed.
    let error = format!("ERROR::MATE_NOT_FOUND:Found {waiting} unpaired mates");
    match stringency.as_str() {
        "STRICT" if waiting != 0 => crate::metrics_cli::thrown(&format!(
            "htsjdk.samtools.SAMFormatException: SAM validation error: {error}"
        )),
        "LENIENT" if waiting != 0 => eprintln!("Ignoring SAM validation error: {error}"),
        _ => {}
    }
    std::process::exit(0);
}

#[cfg(test)]
mod tests {
    use super::*;
    use htsjdk_bam::sam_file::read_sam_with;
    use htsjdk_bam::text_parse::ValidationStringency;

    /// Pairs whose mates sit apart, and next to each other, come out as the map alone paired
    /// them, and a read left without its mate is counted whichever of the two holds it.
    #[test]
    fn mates_pair_by_name_wherever_they_sit() {
        let dir = std::env::temp_dir().join(format!("s2f-pairs-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let read =
            |name: &str, flag: u16| format!("{name}\t{flag}\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\n");
        let sam = |names: &[(&str, u16)]| {
            let text: String = std::iter::once("@HD\tVN:1.6\tSO:unsorted\n".to_string())
                .chain(names.iter().map(|(n, f)| read(n, *f)))
                .collect();
            let (header, records) = read_sam_with(&text, ValidationStringency::Lenient).unwrap();
            (header, Records::Decoded(records.into_iter(), None))
        };
        let mut opts = Options::new("in.sam");
        opts.fastq = Some(dir.join("1.fq").display().to_string());
        opts.second_end_fastq = Some(dir.join("2.fq").display().to_string());
        // a and c apart, b next to each other.
        let (header, records) = sam(&[
            ("a", 77),
            ("b", 77),
            ("b", 141),
            ("c", 77),
            ("a", 141),
            ("c", 141),
        ]);
        let (out, result) = run(&header, records, &opts);
        assert_eq!(result, Ok(0));
        out.finish().unwrap();
        let first = std::fs::read_to_string(dir.join("1.fq")).unwrap();
        let names: Vec<&str> = first.lines().step_by(4).collect();
        assert_eq!(names, ["@b/1", "@a/1", "@c/1"]);
        for (input, unpaired) in [
            (&[("a", 77), ("b", 77)][..], 2),
            (&[("a", 77), ("b", 77), ("b", 141)], 1),
        ] {
            let (header, records) = sam(input);
            let (_, result) = run(&header, records, &opts);
            assert_eq!(result, Ok(unpaired));
        }
        std::fs::remove_dir_all(&dir).ok();
    }

    /// The files are the same from several threads as read by read, and so is the count of the reads
    /// without a mate. Pairs that are apart are left to the latter, and nothing written.
    #[test]
    fn the_files_are_the_same_in_pieces() {
        let dir = std::env::temp_dir().join(format!("s2f-pieces-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = |name: &str| dir.join(name).display().to_string();
        let opts = Options::new("in.bam");
        // Every seventh read is of no pair, and the last one has no mate.
        let flags = |i: usize| [77, 141, 77, 141, 77, 141, 4][i % 7];
        let pair = |i: usize| i / 7 * 3 + i % 7 / 2;
        for (apart, name) in [(false, "beside.bam"), (true, "apart.bam")] {
            let bam = path(name);
            let line = |i: usize, bases: &str, qualities: &str| {
                let pair = if apart { i % 15_000 } else { pair(i) };
                let rest = format!("*\t0\t0\t*\t*\t0\t0\t{bases}\t{qualities}");
                let flags = if apart {
                    [77, 141][i / 15_000]
                } else {
                    flags(i)
                };
                format!("r{pair}\t{flags}\t{rest}\n")
            };
            crate::bam_pieces::tests::write_bam(&bam, "@HD\tVN:1.6\tSO:unsorted\n", line);
            let open = || crate::bam_stream::Input::open(&bam).unwrap().into_parts();
            let (header, records) = open();
            let set = Writers {
                first: 0,
                second: Some(Some(1)),
                unpaired: 0,
            };
            let layout = Layout {
                header: &header,
                opts: &opts,
                writers: vec![(None, set)],
                tag_writers: Vec::new(),
            };
            let files = ["1.fq", "2.fq"].map(path);
            let opened = || {
                let mut out = Outputs::default();
                for file in &files {
                    out.open(file.clone());
                }
                out
            };
            let written = || files.each_ref().map(|file| std::fs::read(file).unwrap());
            let mut out = opened();
            let shared = write_in_pieces(records, &layout, &mut out);
            out.finish().unwrap();
            let in_pieces = written();
            let mut out = opened();
            let waiting = write_in_turn(open().1, &layout, &mut out).unwrap();
            out.finish().unwrap();
            if apart {
                assert!(shared.is_err());
                assert!(in_pieces.iter().all(Vec::is_empty));
            } else {
                assert_eq!((shared.ok(), waiting), (Some(1), 1));
                assert!(in_pieces == written());
            }
        }
        std::fs::remove_dir_all(&dir).ok();
    }

    /// A read written straight is the one the general way writes, in either direction.
    #[test]
    fn a_block_written_straight_is_the_general_one() {
        let opts = Options::new("in.sam");
        for flags in [0, READ_NEGATIVE_STRAND] {
            for (bases, qualities) in [
                (&b"ACGTNacgtRM"[..], &[0, 93, 40][..]),
                (b"", b""),
                (b"A", b""),
            ] {
                let rec = BamRecord {
                    read_name: "read 1".into(),
                    flags,
                    read_bases: bases.to_vec(),
                    base_qualities: qualities.to_vec(),
                    ..Default::default()
                };
                for mate in [None, Some(1), Some(2)] {
                    let mut block = Vec::new();
                    push_block(&mut block, &rec, mate, &opts, 0, None).unwrap();
                    let general = fastq_block(&rec, mate, &opts, 0, None).unwrap();
                    assert_eq!(block, general.as_bytes());
                }
            }
        }
    }
}
