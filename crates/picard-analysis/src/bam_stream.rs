//! An input read record by record, with the answers of reading it whole.
//!
//! The tools used to read the whole file, inflate all of it and decode every record into a vector
//! before doing anything, which held the inflated stream and every decoded record at once. This
//! module hands the records over one at a time instead, and keeps what that order of work
//! answered: a damaged file is refused with the message the whole-file read gave, and before any
//! record reaches the tool.
//!
//! A BAM is inflated once. A first pass walks the compressed blocks without inflating them and
//! makes the checks htsjdk's reader makes on each, which is where a truncated file or a damaged
//! block is found: such a file is answered by reading it whole, exactly as before, before any
//! record reaches the tool. A file whose blocks are sound is then inflated on several cores with
//! noodles-bgzf and its records handed over as they are decoded. Should that pass meet what the
//! whole-file read would have answered differently (a block that does not inflate, a record that
//! does not decode, an inflated length that is not the sum of the declared ones), the whole-file
//! read gives the answer: its error, raised there, or its records, taken up after the ones
//! already handed over.

use crate::bam_pieces::{Lending, Pieces, Relay, Whole, Work};
use crate::record_validation::Validator;
use htsjdk_bam::bases::NIBBLE_TO_BASE;
use htsjdk_bam::cigar::{CigarElement, Op};
use htsjdk_bam::header::{ReadGroup, SamHeader};
use htsjdk_bam::reader::{BamReader, ReadError};
use htsjdk_bam::record::BamRecord;
use htsjdk_bam::sam_file::read_sam_with;
use htsjdk_bam::tag::Tag;
use htsjdk_bam::text_parse::{ParseError, ValidationStringency};
use htsjdk_bam::writer::BAM_MAGIC;
use htsjdk_bgzf::BgzfError;
use std::cell::RefCell;
use std::convert::Infallible;
use std::fs::File;
use std::io::{self, BufRead, BufReader, Read};
use std::num::NonZeroUsize;
use std::os::unix::fs::FileExt;
use std::rc::Rc;
use std::sync::{mpsc, Arc, Mutex, OnceLock};

pub(crate) const HEADER: usize = 18;
const FOOTER: usize = 8;
pub(crate) const MAX_BLOCK: usize = 64 * 1024;
/// The most the inflated stream gives at once, [`JOB_BLOCKS`] blocks.
const CHUNK: usize = 256 * 1024;
/// How many inflated bytes of whole records the first pass hands a thread at a time.
const BATCH: usize = 256 * 1024;

/// Why an input could not be read, as the whole-file read raised it.
#[derive(Debug)]
pub enum InputError {
    /// Opening or reading the file.
    Io(io::Error),
    /// A SAM input that is not UTF-8.
    Utf8(std::string::FromUtf8Error),
    /// [`crate::bgzf::decompress_owned`].
    Bgzf(BgzfError),
    /// [`BamReader::new`], or a record it iterated to.
    Bam(ReadError),
    /// [`htsjdk_bam::sam_file::read_sam`].
    Sam(ParseError),
}

/// The throwable htsjdk raises for the BGZF errors a damaged BAM meets most, out of a reader that
/// `SamReaderFactory` opened on a stream with no name.
fn thrown_message(e: &InputError) -> Option<&'static str> {
    match e {
        InputError::Bgzf(BgzfError::PrematureEnd) => {
            Some("htsjdk.samtools.FileTruncatedException: Premature end of file: data stream")
        }
        InputError::Bgzf(BgzfError::InvalidGzipHeader) => {
            Some("htsjdk.samtools.SAMFormatException: Invalid GZIP header")
        }
        _ => None,
    }
}

/// A read that failed after records were handed over: the throwable htsjdk raises, or the
/// message [`crate::metrics_cli::open_input`] gives.
fn report(e: InputError) -> ! {
    match thrown_message(&e) {
        Some(message) => crate::metrics_cli::thrown(message),
        None => crate::metrics_cli::fail(&e.message()),
    }
}

impl From<InputError> for Box<dyn std::error::Error> {
    /// What the tools' own `main` returned: the I/O and UTF-8 errors as they are, the others as
    /// their `Debug` text.
    fn from(e: InputError) -> Self {
        match e {
            InputError::Io(e) => e.into(),
            InputError::Utf8(e) => e.into(),
            e @ InputError::Bgzf(BgzfError::PrematureEnd | BgzfError::InvalidGzipHeader) => {
                crate::metrics_cli::thrown(thrown_message(&e).unwrap_or_default())
            }
            InputError::Bgzf(e) => format!("{e:?}").into(),
            InputError::Bam(e) => format!("{e:?}").into(),
            InputError::Sam(e) => format!("{e:?}").into(),
        }
    }
}

impl InputError {
    /// What [`crate::metrics_cli::read_input`] failed with: `Display` for I/O and UTF-8, `Debug`
    /// for the rest.
    pub fn message(&self) -> String {
        match self {
            InputError::Io(e) => format!("{e}"),
            InputError::Utf8(e) => format!("{e}"),
            InputError::Bgzf(e) => format!("{e:?}"),
            InputError::Bam(e) => format!("{e:?}"),
            InputError::Sam(e) => format!("{e:?}"),
        }
    }
}

/// What `SAMLineParser.parseLine` throws at the first line of `text` with too few fields, `fields`
/// of them, whatever the stringency.
fn not_enough_fields(path: &str, text: &str, fields: usize) -> String {
    let count = |line: &str| line.strip_suffix('\t').unwrap_or(line).split('\t').count();
    let (at, line) = (1..)
        .zip(text.lines())
        .find(|(_, line)| !line.is_empty() && !line.starts_with('@') && count(line) == fields)
        .unwrap_or_default();
    format!(
        "htsjdk.samtools.SAMFormatException: Error parsing text SAM file. Not enough fields; \
         File {path}; Line {at}\nLine: {line}"
    )
}

/// One record's line of `write_sam`, without its newline, or `None` for a record the text form
/// cannot carry: a writer can then stream the file `write_sam` builds whole.
pub fn sam_line(header: &SamHeader, record: &BamRecord) -> Option<String> {
    let name_of = |index: i32| -> &str {
        usize::try_from(index)
            .ok()
            .and_then(|index| header.sequences.get(index))
            .map_or("*", |sequence| sequence.name.as_str())
    };
    htsjdk_bam::text::write_alignment(
        record,
        name_of(record.reference_index),
        name_of(record.mate_reference_index),
    )
}

/// An input that has been checked, ready to hand over its records.
pub struct Input {
    pub header: SamHeader,
    records: Records,
}

impl Input {
    /// Reads the input at `path`, BAM or SAM, and answers as reading it whole did; the records of
    /// a BAM that passes are then decoded as they are taken.
    pub fn open(path: &str) -> Result<Input, InputError> {
        Input::open_with(path, ValidationStringency::default())
    }

    /// [`Self::open`] for a tool that hands its records to [`Records::fold`], which checks the
    /// blocks as it reads them: they are checked before only where it cannot.
    pub fn open_to_fold(path: &str) -> Result<Input, InputError> {
        Input::open_as(path, ValidationStringency::default(), false)
    }

    /// [`Self::open`], a SAM input parsed at `stringency`, as the tools that pass their
    /// `VALIDATION_STRINGENCY` to `SamReaderFactory` read one.
    pub fn open_with(path: &str, stringency: ValidationStringency) -> Result<Input, InputError> {
        Input::open_as(path, stringency, true)
    }

    /// Opens a BAM with its blocks' checks made now, or left to be made when it is read.
    fn open_as(
        path: &str,
        stringency: ValidationStringency,
        checked: bool,
    ) -> Result<Input, InputError> {
        // Every tool asserts this of its input before it opens it.
        crate::stream_output::check_file_is_readable(path)
            .unwrap_or_else(|e| crate::metrics_cli::thrown(&e));
        let (named, path) = (path, &at_rest(path).map_err(InputError::Io)?);
        let mut head = Vec::new();
        File::open(path)
            .and_then(|f| f.take(4).read_to_end(&mut head))
            .map_err(InputError::Io)?;
        // A CRAM is decoded a container at a time, against the reference, as htsjdk's reader
        // hands it over.
        if crate::cram_input::is_cram(&head) {
            let raw = std::fs::read(path).map_err(InputError::Io)?;
            let (header, records) = crate::cram_input::stream(raw);
            return Ok(Input {
                header,
                records: Records::Cram(Box::new(records)),
            });
        }
        head.truncate(2);
        // A BAM begins with a BGZF block, whose first two bytes are gzip's magic; anything else is
        // read as SAM, whole.
        if head != [0x1f, 0x8b] {
            let mut raw = Vec::new();
            File::open(path)
                .and_then(|mut f| f.read_to_end(&mut raw))
                .map_err(InputError::Io)?;
            let text = String::from_utf8(raw).map_err(InputError::Utf8)?;
            let (header, mut records) = read_sam_with(&text, stringency).map_err(|e| match e {
                ParseError::NotEnoughFields(fields) => {
                    crate::metrics_cli::thrown(&not_enough_fields(named, &text, fields))
                }
                e => InputError::Sam(e),
            })?;
            // `SAMRecord.setReadString` runs `SAMUtils.normalizeBases`: upper case, `.` as `N`. A
            // BAM's 4-bit bases are upper case already.
            for record in &mut records {
                for base in &mut record.read_bases {
                    *base = match base.to_ascii_uppercase() {
                        b'.' => b'N',
                        upper => upper,
                    };
                }
            }
            // shortcut: a SAM is not validated; SAMLineParser's checks are their own port.
            return Ok(Input {
                header,
                records: Records::Decoded(records.into_iter(), None),
            });
        }
        if checked && structure_clean(path) != Some(true) {
            return whole(path);
        }
        let mut input = stream(path)?;
        if let Records::Stream(streaming, _) = &mut input.records {
            streaming.unchecked = !checked;
        }
        Ok(input)
    }

    /// Whether the records are decoded from the file as they are taken, rather than held.
    pub fn streams(&self) -> bool {
        matches!(self.records, Records::Stream(..))
    }

    /// The same input again, for a tool that reads it twice, as Picard's do. A file [`Self::open`]
    /// streamed has had its blocks checked and is streamed again without that; anything else is
    /// opened as it was the first time.
    pub fn reopen(path: &str, streamed: bool) -> Result<Input, InputError> {
        if streamed {
            stream(&at_rest(path).map_err(InputError::Io)?)
        } else {
            Input::open(path)
        }
    }

    /// The same input with only the tags `keep` names decoded on a streamed BAM's records (and
    /// not even `RG` when the header has the group): for a tool that reads no other tag, the rest
    /// of the block is checked for its structure and skipped rather than decoded. A record the skip
    /// cannot vouch for is decoded whole, as before. For a tool that writes no record: see
    /// [`decode_over`].
    pub fn keeping_tags(mut self, keep: &'static [&'static [u8; 2]]) -> Input {
        self.records = self.records.keeping_tags(keep);
        self
    }

    /// The same input with its records not validated, as `BamReader::new` hands them over.
    pub fn unvalidated(mut self) -> Input {
        match &mut self.records {
            Records::Stream(_, validator) | Records::Decoded(_, validator) => *validator = None,
            Records::Cram(_) => {}
        }
        self
    }

    /// The header, and the records in file order.
    pub fn into_parts(self) -> (SamHeader, Records) {
        (self.header, self.records)
    }
}

impl IntoIterator for Input {
    type Item = BamRecord;
    type IntoIter = Records;

    fn into_iter(self) -> Records {
        self.records
    }
}

/// The records of an [`Input`], a BAM's validated as they are taken.
pub enum Records {
    Stream(Box<Streaming>, Option<Validator>),
    Decoded(std::vec::IntoIter<BamRecord>, Option<Validator>),
    /// A CRAM's records, which htsjdk's CRAM reader does not validate.
    Cram(Box<crate::cram_input::CramStream>),
}

/// The inflated stream of a BAM file, as every pass over one reads it.
type FileStream = RecordStream<MultithreadedInflater<Blocks<BufReader<File>>>>;

/// Records, and the bytes they were read from where the tool writes those: [`Records::lend_encoded`].
#[derive(Default)]
struct Batch {
    records: Vec<Decoded>,
    raw: Vec<u8>,
}

/// A record of a [`Batch`].
#[derive(Default)]
struct Decoded {
    record: BamRecord,
    /// Whether it passes validation in silence.
    passes: bool,
    /// Where its bytes are in [`Batch::raw`], if a writer would write them for it.
    raw: Option<(usize, usize)>,
    /// [`AsRead::group`].
    group: Option<u32>,
}

/// The batches a [`Streaming`]'s tool is done with, which its decoding threads fill again.
type Used = Arc<Mutex<Vec<Batch>>>;

/// What the cutting thread hands a [`Streaming`], in the stream's order.
enum Piece {
    /// A batch a decoding thread is working on, or has finished.
    /// It answers the batch's records, and whether the batch decoded whole.
    Batch(mpsc::Receiver<(Batch, bool)>),
    Records(Batch),
    /// The stream ended there, as the whole-file read would have (`true`) or otherwise.
    End(bool),
}

/// Buffers done with, for the next of their kind: a read that drops each has the allocator give its
/// pages back to the system and fault them in again, for every one.
struct Pool(Mutex<Vec<Vec<u8>>>);

/// The compressed blocks, what each few of them inflate to, and the batches cut from that.
static BLOCKS: Pool = Pool::new();
static INFLATED: Pool = Pool::new();
static CUT: Pool = Pool::new();

impl Pool {
    const fn new() -> Pool {
        Pool(Mutex::new(Vec::new()))
    }

    /// A buffer with whatever its last user left in it.
    fn take(&self) -> Vec<u8> {
        let held = self.0.lock().ok().and_then(|mut held| held.pop());
        held.unwrap_or_default()
    }

    fn give(&self, buffer: Vec<u8>) {
        if let (true, Ok(mut held)) = (buffer.capacity() > 0, self.0.lock()) {
            held.push(buffer);
        }
    }
}

/// How many batches may be cut ahead of the tool reading them, and how many inflated bytes each
/// holds. Not a multiple of the cores: the tool takes the records on one thread, so more only holds
/// more. See decision 0015 for the measurements behind both.
const BATCHES_AHEAD: usize = 2;
const STREAMED_BATCH: usize = 1 << 19;

/// The threads that decode those batches at most. Their own and not rayon's: a batch a tool waits
/// for at the pace of its own work has them asleep on a channel, where rayon's idle workers spin
/// through their yields before each sleep, a few percent of the whole run's CPU time at this rate.
const DECODING_THREADS: usize = 3;

/// The single inflating pass over a BAM whose blocks were checked: its records, decoded on every
/// core a little ahead of the tool, and what is needed to fall back on the whole-file read if the
/// stream ends otherwise than that read.
pub struct Streaming {
    unstarted: Option<(FileStream, Validator)>,
    pieces: Option<mpsc::Receiver<Piece>>,
    /// The batch being read, and how many of its records have been handed over.
    current: Batch,
    at: usize,
    used: Used,
    /// Whether the batch `current` holds decoded whole; if not, the stream ends after it.
    whole: bool,
    path: String,
    /// Whether its blocks are still to be checked: [`Input::open_to_fold`].
    unchecked: bool,
    handed: usize,
    /// The tags to decode, when not all of them: [`Input::keeping_tags`].
    keep: Option<&'static [&'static [u8; 2]]>,
    /// Whether the records are lent and not given: [`Records::lend`].
    lending: bool,
    /// Whether they are lent with their bytes: [`Records::lend_encoded`].
    encoded: bool,
    /// Whether they are decoded with their bases and qualities: [`Records::without_sequences`].
    sequences: bool,
    /// What of them no two threads share: [`Records::by_name`].
    together: Whole,
}

impl Streaming {
    fn new(stream: FileStream, validator: Validator, path: &str) -> Streaming {
        Streaming {
            unstarted: Some((stream, validator)),
            pieces: None,
            current: Batch::default(),
            at: 0,
            used: Used::default(),
            whole: true,
            path: path.to_string(),
            unchecked: false,
            handed: 0,
            keep: None,
            lending: false,
            encoded: false,
            sequences: true,
            together: Whole::default(),
        }
    }

    /// Moves to the next record, `current[at - 1]` from then on: `false` at the end, `Err(())` where
    /// the whole-file read would have answered otherwise. Either answer stands if asked again.
    fn advance(&mut self) -> Result<bool, ()> {
        // Started at the first record: a tool that opens an input for its header and opens it again
        // to read it would otherwise inflate and decode the first batches for nothing.
        if let Some((stream, validator)) = self.unstarted.take() {
            if self.unchecked && structure_clean(&self.path) != Some(true) {
                self.whole = false;
                return Err(());
            }
            let (send, pieces) = mpsc::sync_channel(BATCHES_AHEAD);
            let how = Decoding {
                validator,
                keep: self.keep,
                over: self.lending || self.keep.is_some(),
                encoded: self.encoded,
                sequences: self.sequences,
                used: self.used.clone(),
            };
            std::thread::spawn(move || decode_ahead(stream, how, send));
            self.pieces = Some(pieces);
        }
        loop {
            if self.at < self.current.records.len() {
                self.at += 1;
                self.handed += 1;
                return Ok(true);
            }
            if !self.whole {
                self.pieces = None;
                return Err(());
            }
            let Some(pieces) = &self.pieces else {
                return Ok(false);
            };
            let next = match pieces.recv() {
                Ok(Piece::Batch(batch)) => match batch.recv() {
                    Ok((records, whole)) => {
                        self.whole = whole;
                        records
                    }
                    Err(_) => {
                        self.whole = false;
                        Batch::default()
                    }
                },
                Ok(Piece::Records(records)) => records,
                Ok(Piece::End(true)) => {
                    self.pieces = None;
                    return Ok(false);
                }
                Ok(Piece::End(false)) | Err(_) => {
                    self.whole = false;
                    continue;
                }
            };
            self.at = 0;
            let done = std::mem::replace(&mut self.current, next);
            if let (true, Ok(mut used)) = (done.records.capacity() > 0, self.used.lock()) {
                used.push(done);
            }
        }
    }
}

/// How an input's batches are decoded.
pub(crate) struct Decoding {
    /// The checks to ask of each record.
    validator: Validator,
    keep: Option<&'static [&'static [u8; 2]]>,
    /// Whether [`decode_over`] may read the records.
    over: bool,
    /// Whether the records go with their bytes.
    encoded: bool,
    /// Whether they go with their bases and qualities.
    sequences: bool,
    used: Used,
}

/// A batch for a decoding thread: its bytes, how to decode them, and where to answer.
type DecodeJob = (Vec<u8>, Arc<Decoding>, mpsc::SyncSender<(Batch, bool)>);

/// Where to send a batch to be decoded. The threads are the process's and not an input's: a tool
/// that reads several inputs otherwise holds more threads than cores, and pays in context switches.
fn decoders() -> &'static mpsc::Sender<DecodeJob> {
    static DECODERS: OnceLock<mpsc::Sender<DecodeJob>> = OnceLock::new();
    DECODERS.get_or_init(|| {
        let (jobs, queue) = mpsc::channel::<DecodeJob>();
        let queue = Arc::new(Mutex::new(queue));
        for _ in 0..DECODING_THREADS.min(rayon::current_num_threads()) {
            let queue = queue.clone();
            std::thread::spawn(move || loop {
                // The lock is held for the wait: the others wait for it instead, just as asleep.
                let job = queue.lock().ok().and_then(|queue| queue.recv().ok());
                let Some((raw, how, answer)) = job else {
                    return;
                };
                let batch = how.used.lock().ok().and_then(|mut used| used.pop());
                let _ = answer.send(decode_batch(raw, &how, batch.unwrap_or_default()));
            });
        }
        jobs
    })
}

/// The records of `raw`, decoded over those `batch` holds, and whether all of it decoded.
fn decode_batch(mut raw: Vec<u8>, how: &Decoding, mut batch: Batch) -> (Batch, bool) {
    let records = &mut batch.records;
    let (mut at, mut count) = (0, 0);
    let mut scratch = Vec::new();
    while at < raw.len() {
        if records.len() == count {
            records.push(Default::default());
        }
        let decoded = &mut records[count];
        let record = &mut decoded.record;
        let next = decode_next(&mut raw, at, how, &mut scratch, record);
        let Some(next) = next else {
            break;
        };
        decoded.raw = next.with_bytes.then_some((at, at + next.used));
        decoded.group = next.group;
        decoded.passes = next.passes;
        count += 1;
        at += next.used;
    }
    records.truncate(count);
    // A batch holds whole records only, so anything left did not decode.
    let whole = at == raw.len();
    CUT.give(if how.encoded {
        std::mem::replace(&mut batch.raw, raw)
    } else {
        raw
    });
    (batch, whole)
}

/// What [`decode_next`] answers of a record.
pub(crate) struct Next {
    /// How long it is.
    pub used: usize,
    /// Whether it can go with its bytes.
    pub with_bytes: bool,
    /// [`AsRead::group`].
    pub group: Option<u32>,
    /// [`Validator::passes`].
    pub passes: bool,
}

/// The record of `raw` at `at`, decoded over `record`. `None` for one that does not decode.
pub(crate) fn decode_next(
    raw: &mut [u8],
    at: usize,
    how: &Decoding,
    scratch: &mut Vec<u8>,
    record: &mut BamRecord,
) -> Option<Next> {
    let light = how
        .over
        .then(|| decode_over(&raw[at..], how, scratch, record))
        .flatten()
        // One that goes without its bytes is written from the record, which takes all of it.
        .filter(|(used, _)| !how.encoded || settle_bytes(&mut raw[at..at + used], record));
    if let Some((used, group)) = light {
        let bytes = &raw[at..at + used];
        let read_len = u32::from_le_bytes([bytes[20], bytes[21], bytes[22], bytes[23]]);
        // The group was looked for where the tags were chosen from.
        let plainly = how.keep.is_some() && how.validator.plainly_passes(record, read_len as usize);
        let passes = plainly || {
            if !how.sequences {
                read_sequence(record, bytes);
            }
            how.validator.passes(record)
        };
        return Some(Next {
            used,
            with_bytes: how.encoded,
            group,
            passes,
        });
    }
    let (whole, used) = BamRecord::decode(&raw[at..]).ok()??;
    *record = whole;
    Some(Next {
        used,
        with_bytes: false,
        group: None,
        passes: how.validator.passes(record),
    })
}

/// Whether `bytes`, which [`decode_over`] read `record` from, are what encoding the record read
/// whole would write, once they have the bin it would compute: all else is written back as it was
/// read, unless the name has no NUL or a read of an odd length has something after its last base.
fn settle_bytes(bytes: &mut [u8], record: &BamRecord) -> bool {
    let name = FIXED + usize::from(bytes[12]);
    let read_len = u32::from_le_bytes([bytes[20], bytes[21], bytes[22], bytes[23]]) as usize;
    let last_base = name + 4 * record.cigar.elements.len() + read_len / 2;
    let Some(bin) = indexing_bin(record) else {
        return false;
    };
    bytes[14..16].copy_from_slice(&bin.to_le_bytes());
    bytes[12] != 0
        && bytes[name - 1] == 0
        && (read_len.is_multiple_of(2) || bytes[last_base] & 0x0F == 0)
}

/// The bin `BAMRecordCodec.encode` computes for a record, if there is one for it.
pub fn indexing_bin(record: &BamRecord) -> Option<u16> {
    use htsjdk_bam::bin;
    if record.alignment_start == bin::NO_ALIGNMENT_START {
        return Some(0);
    }
    let end = record.alignment_end();
    let bin = bin::compute_indexing_bin(record.alignment_start, end).ok()?;
    Some(bin as u16)
}

/// Cuts `stream` for a [`Streaming`] into batches of whole records, and sends each in order as the
/// channel a decoding thread will answer on, the thread deciding [`Validator::passes`] as well. A
/// record that does not decode ends the pieces after the ones before it, as [`RecordStream::record`]
/// would have stopped there; what the cut leaves at the tail is decoded record by record, as before.
fn decode_ahead(mut stream: FileStream, how: Decoding, send: mpsc::SyncSender<Piece>) {
    let how = Arc::new(how);
    loop {
        let Ok((batches, tail)) = stream.cut(1, STREAMED_BATCH) else {
            let _ = send.send(Piece::End(false));
            return;
        };
        for raw in batches {
            let (answer, batch) = mpsc::sync_channel(1);
            let job = (raw, how.clone(), answer);
            if decoders().send(job).is_err() || send.send(Piece::Batch(batch)).is_err() {
                return;
            }
        }
        if tail {
            break;
        }
    }
    loop {
        match stream.record() {
            Ok(Some(record)) => {
                let passes = how.validator.passes(&record);
                let decoded = Decoded {
                    record,
                    passes,
                    raw: None,
                    group: None,
                };
                let batch = Batch {
                    records: vec![decoded],
                    raw: Vec::new(),
                };
                if send.send(Piece::Records(batch)).is_err() {
                    return;
                }
            }
            Ok(None) => break,
            Err(_) => {
                let _ = send.send(Piece::End(false));
                return;
            }
        }
    }
    let _ = send.send(Piece::End(ended_clean(stream)));
}

/// Decodes the record at the head of `raw` over `record`, into what that one had allocated, with
/// only the tags [`Decoding::keep`] names where it names any, and gives the bytes it used and the
/// read group it met on its way. `None` for what only the whole decode can answer for: a tag of a type it does not know, an `H`, a value
/// running past the record, a read group the header does not have, a name that is not ASCII, or a
/// record that is not whole.
///
/// The record answers as [`BamRecord::decode`]'s does, less the tags skipped, but is not one to
/// write to a BAM: that one also remembers its tag block's bytes, to write them back unchanged.
fn decode_over(
    raw: &[u8],
    how: &Decoding,
    scratch: &mut Vec<u8>,
    record: &mut BamRecord,
) -> Option<(usize, Option<u32>)> {
    let length = usize::try_from(i32::from_le_bytes(raw.get(..4)?.try_into().ok()?)).ok()?;
    let total = 4 + length;
    let block = raw.get(..total)?;
    let fixed: &[u8; FIXED] = block.first_chunk()?;
    let int =
        |at: usize| i32::from_le_bytes([fixed[at], fixed[at + 1], fixed[at + 2], fixed[at + 3]]);
    let short = |at: usize| u16::from_le_bytes([fixed[at], fixed[at + 1]]);
    let read_len = usize::try_from(int(20)).ok()?;
    let (name, rest) = block[FIXED..].split_at_checked(fixed[12] as usize)?;
    let (cigar, rest) = rest.split_at_checked(4 * short(16) as usize)?;
    let (packed, rest) = rest.split_at_checked(read_len.div_ceil(2))?;
    let (quals, tags) = rest.split_at_checked(read_len)?;
    let (packed, quals) = match how.sequences {
        true => (packed, quals),
        false => (&[][..], &[][..]),
    };

    // The kept tags, as those of a record that has nothing else, which `BamRecord::decode` reads.
    scratch.clear();
    scratch.extend_from_slice(&[0; FIXED]);
    let Some(keep) = how.keep else {
        scratch.extend_from_slice(tags);
        return decode_fields(scratch, record, fixed, name, cigar, packed, quals)
            .map(|()| (total, None));
    };
    let mut group = None;
    let mut at = 0;
    while at < tags.len() {
        let key = [tags[at], *tags.get(at + 1)?];
        let width = |ty: u8| match ty {
            b'A' | b'c' | b'C' => Some(1),
            b's' | b'S' => Some(2),
            b'i' | b'I' | b'f' => Some(4),
            _ => None,
        };
        let value = tags.get(at + 3..)?;
        let ty = tags[at + 2];
        let size = match ty {
            b'Z' => nul_at(value)? + 1,
            b'B' => {
                let each = width(*value.first()?)?;
                let count = i32::from_le_bytes(value.get(1..5)?.try_into().ok()?);
                5 + each * usize::try_from(count).ok()?
            }
            ty => width(ty)?,
        };
        let value = value.get(..size)?;
        // Validation reads no tag but `RG`, and only to find it in the header.
        if key == *b"RG" {
            if ty != b'Z' || group.is_some() {
                return None;
            }
            group = Some(how.validator.read_group(&value[..size - 1])?);
        }
        let end = at + 3 + size;
        if keep.iter().any(|kept| **kept == key) {
            scratch.extend_from_slice(&tags[at..end]);
        }
        at = end;
    }
    decode_fields(scratch, record, fixed, name, cigar, packed, quals).map(|()| (total, group))
}

/// Where the first NUL is, a word at a time: the texts of a record are short.
pub(crate) fn nul_at(bytes: &[u8]) -> Option<usize> {
    const ONES: u64 = u64::from_le_bytes([0x01; 8]);
    let (words, rest) = bytes.as_chunks::<8>();
    for (i, word) in words.iter().enumerate() {
        let word = u64::from_le_bytes(*word);
        // The top bit of each zero byte, and maybe of bytes after the first.
        let zeros = word.wrapping_sub(ONES) & !word & (ONES << 7);
        if zeros != 0 {
            return Some(8 * i + zeros.trailing_zeros() as usize / 8);
        }
    }
    let at = rest.iter().position(|&b| b == 0)?;
    Some(bytes.len() - rest.len() + at)
}

/// The fixed fields' size, with the length before them.
pub(crate) const FIXED: usize = 36;

/// The rest of [`decode_over`]: the tags after the [`FIXED`] zeros of `scratch`, and the fields.
fn decode_fields(
    scratch: &mut [u8],
    record: &mut BamRecord,
    fixed: &[u8; FIXED],
    name: &[u8],
    cigar: &[u8],
    packed: &[u8],
    quals: &[u8],
) -> Option<()> {
    let int =
        |at: usize| i32::from_le_bytes([fixed[at], fixed[at + 1], fixed[at + 2], fixed[at + 3]]);
    // The length counts the NUL.
    let name = &name[..name.len().saturating_sub(1)];
    if !name.is_ascii() {
        return None;
    }
    record.tags = if scratch.len() == FIXED {
        Default::default()
    } else {
        let length = (scratch.len() - 4) as i32;
        scratch[..4].copy_from_slice(&length.to_le_bytes());
        BamRecord::decode(scratch).ok()??.0.tags
    };
    record.cigar.elements.clear();
    for element in cigar.as_chunks::<4>().0 {
        let value = u32::from_le_bytes(*element);
        record.cigar.elements.push(CigarElement {
            length: value >> 4,
            op: Op::from_binary(value & 0xF)?,
        });
    }
    record.read_name.clear();
    // SAFETY: it is ASCII, looked at above, and looking again costs as much as the CIGAR.
    let name = unsafe { std::str::from_utf8_unchecked(name) };
    record.read_name.push_str(name);
    decode_sequence(record, packed, quals);
    record.reference_index = int(4);
    record.alignment_start = int(8) + 1;
    record.mapping_quality = fixed[13];
    record.flags = u16::from_le_bytes([fixed[18], fixed[19]]);
    record.mate_reference_index = int(24);
    record.mate_alignment_start = int(28) + 1;
    record.inferred_insert_size = int(32);
    Some(())
}

/// The bases and the qualities of `bytes`, read over those of `record`.
fn read_sequence(record: &mut BamRecord, bytes: &[u8]) {
    let (fixed, rest) = bytes.split_first_chunk::<FIXED>().expect("a whole record");
    let cigar = usize::from(u16::from_le_bytes([fixed[16], fixed[17]]));
    let length = u32::from_le_bytes([fixed[20], fixed[21], fixed[22], fixed[23]]) as usize;
    let rest = &rest[usize::from(fixed[12]) + 4 * cigar..];
    let (packed, rest) = rest.split_at(length.div_ceil(2));
    decode_sequence(record, packed, &rest[..length]);
}

fn decode_sequence(record: &mut BamRecord, packed: &[u8], quals: &[u8]) {
    record.read_bases.resize(2 * packed.len(), 0);
    unpack_bases(packed, &mut record.read_bases);
    record.read_bases.truncate(quals.len());
    record.base_qualities.clear();
    // All 0xFF is how a BAM spells no qualities.
    if quals.iter().any(|&q| q != 0xFF) {
        record.base_qualities.extend_from_slice(quals);
    }
}

/// The letters of `packed`, two to a byte, to `bases`.
pub(crate) fn unpack_bases(packed: &[u8], bases: &mut [u8]) {
    for (pair, &byte) in bases.as_chunks_mut::<2>().0.iter_mut().zip(packed) {
        *pair = BASES[byte as usize];
    }
}

/// Both bases of each packed byte, high nibble first.
const BASES: [[u8; 2]; 256] = {
    let mut table = [[0u8; 2]; 256];
    let mut i = 0;
    while i < 256 {
        table[i] = [NIBBLE_TO_BASE[i >> 4], NIBBLE_TO_BASE[i & 0x0F]];
        i += 1;
    }
    table
};

/// Whether a stream that has handed over its last record ended as the whole-file read would have:
/// every block clean, and as many bytes inflated as the blocks declared.
fn ended_clean(stream: FileStream) -> bool {
    let mut inflater = stream.into_inner();
    if io::copy(&mut inflater, &mut io::sink()).is_err() {
        return false;
    }
    let inflated = inflater.count;
    let Ok(mut blocks) = inflater.inner.finish() else {
        return false;
    };
    io::copy(&mut blocks, &mut io::sink()).is_ok() && !blocks.damaged && blocks.declared == inflated
}

impl Iterator for Records {
    type Item = BamRecord;

    fn next(&mut self) -> Option<BamRecord> {
        self.try_next().unwrap_or_else(|e| report(e))
    }
}

impl Records {
    /// The next record, validated, or the error the whole-file read raised where the single pass
    /// met what that read answers otherwise; [`Iterator::next`] reports that error and exits.
    pub fn try_next(&mut self) -> Result<Option<BamRecord>, InputError> {
        let (record, passed) = match self {
            Records::Decoded(records, _) => (records.next(), false),
            Records::Cram(records) => return Ok(records.next()),
            Records::Stream(streaming, validator) => match streaming.advance() {
                Ok(true) => {
                    let taken = &mut streaming.current.records[streaming.at - 1];
                    (Some(std::mem::take(&mut taken.record)), taken.passes)
                }
                Ok(false) => (None, false),
                // The whole-file read answers: its error, or its records after the ones already
                // handed over.
                Err(()) => {
                    let handed = streaming.handed;
                    let validator = validator.take();
                    let mut rest = match whole(&streaming.path)?.records {
                        Records::Decoded(rest, _) => rest,
                        Records::Stream(..) | Records::Cram(_) => {
                            unreachable!("the whole-file read decodes")
                        }
                    };
                    if handed > 0 {
                        rest.nth(handed - 1);
                    }
                    *self = Records::Decoded(rest, validator);
                    return self.try_next();
                }
            },
        };
        let validator = match self {
            Records::Stream(_, validator) | Records::Decoded(_, validator) => validator.as_mut(),
            Records::Cram(_) => None,
        };
        if let Some(record) = &record {
            validate(validator, record, passed);
        }
        Ok(record)
    }
}

impl Records {
    /// Hands every record to one of several accumulators, each `new` and on a thread of its own, for
    /// a tool to which their order is nothing; with `in_order` they are held to go through the
    /// references in turn. `Err` has the records back, none of them handed over, where only a read
    /// from first to last can answer: that of a SAM, or of a BAM with something to say about one of
    /// its records, or whose `accept` answered `false`.
    pub fn fold<A: Send>(
        self,
        in_order: bool,
        new: impl Fn() -> A + Sync,
        accept: impl Fn(&mut A, &mut AsRead) -> bool + Sync,
    ) -> Result<Vec<A>, Records> {
        struct Fold<N, F>(N, F);

        impl<A: Send, N: Fn() -> A + Sync, F: Fn(&mut A, &mut AsRead) -> bool + Sync> Work for Fold<N, F> {
            type Part = A;

            fn begin(&self) -> A {
                (self.0)()
            }

            fn accept(&self, part: &mut A, read: &mut AsRead) -> bool {
                (self.1)(part, read)
            }
        }

        self.share(false, in_order, &Fold(new, accept))
    }

    /// [`Self::fold`] for a tool whose records do matter in their order. An accumulator has a stretch
    /// of the records at a time. After each it has a `turn`, in the order of the stretches and with no
    /// other accumulator in its own, with what one leaves to the next, which is `first` at first; then,
    /// beside the others, `close` puts away what is settled. The last answer is what the last one left.
    pub fn fold_in_turn<A: Send, T: Send>(
        self,
        new: impl Fn() -> A + Sync,
        accept: impl Fn(&mut A, &mut AsRead) -> bool + Sync,
        first: T,
        turn: impl Fn(&mut A, &mut T) -> bool + Sync,
        close: impl Fn(&mut A) -> bool + Sync,
    ) -> Result<(Vec<A>, T), Records> {
        struct InTurn<N, F, T, U, C> {
            new: N,
            accept: F,
            relay: Relay<T>,
            turn: U,
            close: C,
        }

        impl<A, T, N, F, U, C> Work for InTurn<N, F, T, U, C>
        where
            A: Send,
            T: Send,
            N: Fn() -> A + Sync,
            F: Fn(&mut A, &mut AsRead) -> bool + Sync,
            U: Fn(&mut A, &mut T) -> bool + Sync,
            C: Fn(&mut A) -> bool + Sync,
        {
            type Part = A;

            fn begin(&self) -> A {
                (self.new)()
            }

            fn accept(&self, part: &mut A, read: &mut AsRead) -> bool {
                (self.accept)(part, read)
            }

            fn end(&self, part: &mut A, number: u64) -> bool {
                let turn = |left: &mut T| (self.turn)(part, left);
                self.relay.pass(number, turn) == Some(true) && (self.close)(part)
            }

            fn stop(&self) {
                self.relay.stop();
            }
        }

        let work = InTurn {
            new,
            accept,
            relay: Relay::new(cores(), first),
            turn,
            close,
        };
        let parts = self.share(false, false, &work)?;
        let (_, left) = work.relay.into_inner().expect("no thread panicked");
        Ok((parts, left))
    }

    /// [`Self::fold`] of any work, its records `encoded` as [`Self::lend_encoded`] lends them.
    pub(crate) fn share<W: Work>(
        self,
        encoded: bool,
        in_order: bool,
        work: &W,
    ) -> Result<Vec<W::Part>, Records> {
        let share = |pieces| Ok::<_, Infallible>(crate::bam_pieces::share(&pieces, work));
        let Ok(parts) = self.in_pieces(encoded, in_order, share);
        parts
    }

    /// What `with` makes of the records by the piece, `encoded` as [`Self::lend_encoded`] lends them
    /// and held to go through the references in turn with `in_order`: or the records back where they
    /// cannot be had like that, or it makes nothing of them.
    pub fn in_pieces<T, E>(
        self,
        encoded: bool,
        in_order: bool,
        with: impl FnOnce(Pieces) -> Result<Option<T>, E>,
    ) -> Result<Result<T, Records>, E> {
        let (mut streaming, validator) = match self {
            Records::Stream(streaming, validator) => (streaming, validator),
            other => return Ok(Err(other)),
        };
        let Some((unread, ahead)) = streaming.unstarted.take() else {
            return Ok(Err(Records::Stream(streaming, validator)));
        };
        let how = Decoding {
            validator: ahead,
            keep: streaming.keep,
            over: true,
            encoded,
            sequences: streaming.sequences,
            used: Used::default(),
        };
        // Nothing but the header has been read from it.
        let header = unread.start;
        drop(unread);
        let (path, validated) = (&streaming.path, validator.is_some());
        let pieces = Pieces::new(path, header, how, validated, in_order, streaming.together);
        if let Some(made) = pieces.map(with).transpose()?.flatten() {
            return Ok(Ok(made));
        }
        let mut again = stream(path).unwrap_or_else(|e| report(e)).records;
        if let Records::Stream(again, checks) = &mut again {
            again.keep = streaming.keep;
            again.sequences = streaming.sequences;
            again.unchecked = streaming.unchecked;
            again.together = streaming.together;
            *checks = checks.take().filter(|_| validated);
        }
        Ok(Err(again))
    }

    /// [`Input::keeping_tags`].
    pub fn keeping_tags(mut self, keep: &'static [&'static [u8; 2]]) -> Records {
        if let Records::Stream(streaming, _) = &mut self {
            streaming.keep = Some(keep);
        }
        self
    }

    /// For a tool that asks for no base and no quality, and writes records only from their bytes:
    /// they may be left out of those that are lent.
    pub fn without_sequences(mut self) -> Records {
        if let Records::Stream(streaming, _) = &mut self {
            streaming.sequences = false;
        }
        self
    }

    /// For a tool that looks at the records of a template together: records one after the other that
    /// have the same name are never shared out to more than one thread.
    pub fn by_name(mut self) -> Records {
        if let Records::Stream(streaming, _) = &mut self {
            streaming.together = Whole::Names;
        }
        self
    }

    /// [`Self::by_name`], for a tool that looks at the records that begin at one place together.
    pub fn by_place(mut self) -> Records {
        if let Records::Stream(streaming, _) = &mut self {
            streaming.together = Whole::Places;
        }
        self
    }

    /// The records lent one at a time, for a tool that looks at each and keeps none, nor writes one
    /// to a BAM ([`decode_over`] says why). The decoding threads read the next ones into those it is
    /// done with, so a run allocates the records of the batches in flight and no others.
    pub fn lend(mut self) -> Lent {
        if let Records::Stream(streaming, _) = &mut self {
            streaming.lending = true;
        }
        Lent {
            records: self,
            lent: 0,
            taken: None,
        }
    }

    /// The records lent with their bytes, for a tool that writes them to a BAM as they are, or with
    /// other tags or fixed fields. `to_bam` is [`crate::stream_output::Output::takes_encoded`]:
    /// where it is false the records are whole, whatever tags the tool keeps, to be written as any.
    pub fn lend_encoded(mut self, to_bam: bool) -> Lent {
        if let Records::Stream(streaming, _) = &mut self {
            streaming.lending = to_bam;
            streaming.encoded = to_bam;
            streaming.keep = streaming.keep.filter(|_| to_bam);
            streaming.sequences |= !to_bam;
        }
        Lent {
            records: self,
            lent: 0,
            taken: None,
        }
    }
}

/// A record of [`Records::lend_encoded`].
pub struct AsRead<'a> {
    /// Its fixed fields may be changed, and nothing else: [`crate::stream_output::Output`] says
    /// what is written then.
    pub record: &'a mut BamRecord,
    /// What a BAM writer would write for it as it was read. Without them, `record` is whole.
    pub(crate) bytes: Option<&'a [u8]>,
    /// The place of its read group in the header of its file, or `None` where the tags of `record`
    /// say whether it has one.
    pub(crate) group: Option<u32>,
    /// Its place among the records of the file, from zero on, where the file's reader lends it.
    pub number: u64,
}

impl AsRead<'_> {
    /// The place in `groups`, the header's of the file it was read from, of the record's. The tool
    /// need not keep `RG` for it.
    pub fn group_place(&self, groups: &[ReadGroup]) -> Option<usize> {
        self.group.map(|place| place as usize).or_else(|| {
            let place = |id: &str| crate::metrics_cli::group_place(groups, id);
            (self.record.tags).with_str(Tag::new(b"RG"), |id| id.and_then(place))
        })
    }

    /// What a BAM writer would write for the record as it was read, if it was lent with that.
    pub fn bytes(&self) -> Option<&[u8]> {
        self.bytes
    }

    /// The record with all its tags and with the fixed fields it has now, for a tool that changes
    /// more of it.
    pub fn take_whole(&mut self) -> BamRecord {
        match self.bytes {
            Some(bytes) => whole_of(bytes, self.record),
            None => std::mem::take(self.record),
        }
    }

    /// Moves the record to `kept`, whose own the next one is read over. One with its bytes goes
    /// without its bases and qualities, which those hold.
    pub fn keep(&mut self, kept: &mut Kept) {
        std::mem::swap(self.record, &mut kept.record);
        kept.group = self.group;
        kept.bytes.clear();
        if let Some(bytes) = self.bytes {
            kept.bytes.extend_from_slice(bytes);
            let (record, kept) = (&mut *self.record, &mut kept.record);
            record.read_bases = std::mem::take(&mut kept.read_bases);
            record.base_qualities = std::mem::take(&mut kept.base_qualities);
        }
    }

    /// The read with the qualities `fastq` spells instead of its own, in a copy of its bytes made in
    /// `buffer`. `None` where that takes the whole record: one lent without them, or as many
    /// characters as it has not bases, or one that spells no quality.
    pub fn with_qualities<'a>(
        &'a mut self,
        fastq: &str,
        buffer: &'a mut Vec<u8>,
    ) -> Option<AsRead<'a>> {
        let bytes = self.bytes?;
        let read_len = u32::from_le_bytes(bytes[20..24].try_into().ok()?) as usize;
        let refused = |c: u8| c.wrapping_sub(33) > 126 - 33;
        if fastq.len() != read_len || crate::base_class::any(fastq.as_bytes(), refused) {
            return None;
        }
        let cigar = usize::from(u16::from_le_bytes([bytes[16], bytes[17]]));
        let quals = FIXED + usize::from(bytes[12]) + 4 * cigar + read_len.div_ceil(2);
        buffer.clear();
        buffer.extend_from_slice(bytes);
        for (quality, c) in buffer[quals..quals + read_len]
            .iter_mut()
            .zip(fastq.bytes())
        {
            *quality = c.wrapping_sub(33);
        }
        self.record.base_qualities.clear();
        let qualities = &buffer[quals..quals + read_len];
        self.record.base_qualities.extend_from_slice(qualities);
        Some(AsRead {
            record: self.record,
            bytes: Some(buffer),
            group: self.group,
            number: self.number,
        })
    }
}

/// A record lent, held past the next one.
#[derive(Clone, Default)]
pub struct Kept {
    /// As [`AsRead::record`], but for what [`AsRead::keep`] leaves out.
    pub record: BamRecord,
    /// Empty where it was lent without them.
    pub(crate) bytes: Vec<u8>,
    /// [`AsRead::group`].
    group: Option<u32>,
}

impl From<BamRecord> for Kept {
    fn from(record: BamRecord) -> Kept {
        Kept {
            record,
            ..Kept::default()
        }
    }
}

impl Kept {
    /// Reads the record `bytes` hold over this one, with its fixed fields, its name and its CIGAR
    /// alone: `false` where the name is not ASCII, for the whole decode to read.
    pub(crate) fn read_outline(&mut self, bytes: &[u8]) -> bool {
        self.group = None;
        self.bytes.clear();
        self.bytes.extend_from_slice(bytes);
        read_outline(&mut self.record, bytes).is_some()
    }

    /// Reads the bases and the qualities [`Self::read_outline`] left.
    pub fn read_sequence(&mut self) {
        if !self.bytes.is_empty() {
            read_sequence(&mut self.record, &self.bytes);
        }
    }

    pub fn as_read(&mut self) -> AsRead<'_> {
        AsRead {
            record: &mut self.record,
            bytes: (!self.bytes.is_empty()).then_some(&self.bytes),
            group: self.group,
            number: 0,
        }
    }

    /// [`AsRead::take_whole`], of a copy.
    pub fn whole(&self) -> BamRecord {
        match &self.bytes[..] {
            [] => self.record.clone(),
            bytes => whole_of(bytes, &self.record),
        }
    }
}

/// Reads the record `bytes` hold over `record`, with its fixed fields, its name and its CIGAR alone.
/// `None` where the name is not ASCII.
pub(crate) fn read_outline(record: &mut BamRecord, bytes: &[u8]) -> Option<()> {
    let (fixed, rest) = bytes.split_first_chunk().expect("a whole record");
    let (name, rest) = rest.split_at(usize::from(fixed[12]));
    let cigar = &rest[..4 * usize::from(u16::from_le_bytes([fixed[16], fixed[17]]))];
    decode_fields(&mut [0; FIXED], record, fixed, name, cigar, &[], &[])
}

/// The record `bytes` hold, with the fixed fields of `record`, which was read from them.
fn whole_of(bytes: &[u8], record: &BamRecord) -> BamRecord {
    let decoded = BamRecord::decode(bytes).ok().flatten();
    let (whole, _) = decoded.expect("a record was read from them");
    BamRecord {
        reference_index: record.reference_index,
        alignment_start: record.alignment_start,
        mapping_quality: record.mapping_quality,
        flags: record.flags,
        mate_reference_index: record.mate_reference_index,
        mate_alignment_start: record.mate_alignment_start,
        inferred_insert_size: record.inferred_insert_size,
        ..whole
    }
}

/// Records that are done with, for the next ones to be read over.
#[derive(Clone, Default)]
pub struct Spares(Rc<RefCell<Vec<BamRecord>>>);

impl Spares {
    pub fn take(&self) -> BamRecord {
        self.0.borrow_mut().pop().unwrap_or_default()
    }

    /// Keeps `record`, unless there are plenty: not every reader takes them.
    pub fn give(&self, record: BamRecord) {
        let mut spares = self.0.borrow_mut();
        if spares.len() < 1 << 12 {
            spares.push(record);
        }
    }

    /// What [`Self::give`] gave and [`Self::take`] did not take.
    pub fn take_all(&self) -> Vec<BamRecord> {
        self.0.take()
    }
}

impl From<Vec<BamRecord>> for Spares {
    fn from(spares: Vec<BamRecord>) -> Self {
        Spares(Rc::new(RefCell::new(spares)))
    }
}

/// [`Records::lend`].
pub struct Lent {
    records: Records,
    /// How many records have been lent.
    lent: u64,
    /// The record lent, where the input is one that gives them.
    taken: Option<BamRecord>,
}

impl Lent {
    /// The records to keep, each in the place of one of `spares`.
    pub fn taken(mut self, spares: &Spares) -> impl Iterator<Item = BamRecord> {
        let spares = spares.clone();
        std::iter::from_fn(move || {
            let lent = self.next_encoded()?.record;
            let mut record = spares.take();
            std::mem::swap(&mut record, lent);
            Some(record)
        })
    }

    /// The next record, as [`Iterator::next`] on [`Records`] gives it.
    pub fn next_record(&mut self) -> Option<&BamRecord> {
        self.next_encoded().map(|lent| &*lent.record)
    }

    /// The next record with its bytes, if it is lent with them.
    pub fn next_encoded(&mut self) -> Option<AsRead<'_>> {
        self.advance().then(|| self.current())
    }

    /// Moves to the next record, if there is one.
    pub fn advance(&mut self) -> bool {
        self.lent += 1;
        if let Records::Stream(streaming, validator) = &mut self.records {
            if streaming.advance() == Ok(true) {
                let lent = &streaming.current.records[streaming.at - 1];
                validate(validator.as_mut(), &lent.record, lent.passes);
                return true;
            }
        }
        self.taken = self.records.next();
        self.taken.is_some()
    }

    /// [`Self::next_encoded`], for a reading that is to say nothing: `None` at a record that would be
    /// refused or warned about, and where the file cannot be read on.
    pub fn next_silently(&mut self) -> Option<Option<AsRead<'_>>> {
        self.lent += 1;
        match &mut self.records {
            Records::Stream(streaming, validator) => {
                if !streaming.advance().ok()? {
                    return Some(None);
                }
                let passes = streaming.current.records[streaming.at - 1].passes;
                if let Some(validator) = validator {
                    passes.then(|| validator.skip())?;
                }
            }
            Records::Decoded(records, validator) => {
                let Some(record) = records.next() else {
                    return Some(None);
                };
                if let Some(validator) = validator {
                    validator.passes(&record).then(|| validator.skip())?;
                }
                self.taken = Some(record);
            }
            // Its reader says what it has to by itself.
            Records::Cram(_) => return None,
        }
        Some(Some(self.current()))
    }

    /// The record the last [`Self::advance`] moved to.
    pub fn head(&self) -> &BamRecord {
        match (&self.taken, &self.records) {
            (Some(taken), _) => taken,
            (None, Records::Stream(streaming, _)) => {
                &streaming.current.records[streaming.at - 1].record
            }
            _ => unreachable!("advanced to a record"),
        }
    }

    /// [`Self::head`], with its bytes if it is lent with them.
    pub fn current(&mut self) -> AsRead<'_> {
        match (&mut self.taken, &mut self.records) {
            (Some(taken), _) => AsRead {
                record: taken,
                bytes: None,
                group: None,
                number: self.lent - 1,
            },
            (None, Records::Stream(streaming, _)) => {
                let Batch { records, raw } = &mut streaming.current;
                let lent = &mut records[streaming.at - 1];
                AsRead {
                    record: &mut lent.record,
                    bytes: lent.raw.map(|(from, to)| &raw[from..to]),
                    group: lent.group,
                    number: self.lent - 1,
                }
            }
            _ => unreachable!("advanced to a record"),
        }
    }
}

impl Lending for Lent {
    fn next_encoded(&mut self) -> Option<AsRead<'_>> {
        self.advance().then(|| self.current())
    }
}

/// What reading `record` answers of its validity. One a decoding thread found valid is only
/// counted: its checks would throw nothing and print nothing.
fn validate(validator: Option<&mut Validator>, record: &BamRecord, passed: bool) {
    let Some(validator) = validator else {
        return;
    };
    if passed {
        validator.skip();
    } else if let Err(message) = validator.check(record) {
        crate::metrics_cli::thrown(&message);
    }
}

/// `path`, or where it is not a file, as `/dev/stdin` is not, the copy of what it gave: an input is
/// opened several times, and a pipe gives its bytes once. The copies go when the process ends.
// shortcut: the copy is on disk, in TMP_DIR; read a pipe as it comes once that is too slow or large.
fn at_rest(path: &str) -> io::Result<String> {
    static COPIES: Mutex<Vec<(String, String)>> = Mutex::new(Vec::new());
    extern "C" fn remove() {
        let copies = COPIES
            .lock()
            .unwrap_or_else(|poisoned| poisoned.into_inner());
        copies
            .iter()
            .for_each(|(_, copy)| drop(std::fs::remove_file(copy)));
    }
    // Opened again, `/dev/stdin` goes on from where it was on macOS, a file given with `<` or not.
    let goes_on = cfg!(target_os = "macos") && path == "/dev/stdin";
    if !goes_on && std::fs::metadata(path)?.is_file() {
        return Ok(path.to_string());
    }
    let mut copies = COPIES.lock().expect("no thread has failed");
    if let Some((_, copy)) = copies.iter().find(|(of, _)| of == path) {
        return Ok(copy.clone());
    }
    let dir = crate::sort_sam::tmp_dir(&crate::args::process());
    let name = format!("picard-rs-input-{}-{}", std::process::id(), copies.len());
    let copy = dir.join(name).display().to_string();
    let mut file = File::options().write(true).create_new(true).open(&copy)?;
    if copies.is_empty() {
        // SAFETY: the handler takes nothing and unwinds nowhere.
        unsafe { libc::atexit(remove) };
    }
    copies.push((path.to_string(), copy.clone()));
    io::copy(&mut File::open(path)?, &mut file)?;
    Ok(copy)
}

/// The file at `path`, which may be a pipe that [`Input::open`] is given too.
pub fn open_file(path: &str) -> io::Result<File> {
    File::open(at_rest(path)?)
}

/// The second pass, over a file the first has vouched for.
fn stream(path: &str) -> Result<Input, InputError> {
    let mut stream = RecordStream::new(inflater(Blocks::new(BufReader::new(
        File::open(path).map_err(InputError::Io)?,
    ))));
    // A header that does not decode is answered by the whole-file read, before any record.
    let Ok(header) = stream.header() else {
        return whole(path);
    };
    // Each pass validates, as each of Picard's readers does.
    let validator = Validator::new(&header, &stream.binary_sequences);
    let ahead = Validator::new(&header, &stream.binary_sequences);
    Ok(Input {
        header,
        records: Records::Stream(
            Box::new(Streaming::new(stream, ahead, path)),
            Some(validator),
        ),
    })
}

/// Whether every block of the BAM at `path` passes the checks htsjdk's reader makes, read without
/// inflating anything; `None` when the file cannot be read. `Some(false)` is a file that
/// [`Input::open`] refuses.
pub fn structure_clean(path: &str) -> Option<bool> {
    let file = open_file(path).ok()?;
    let metadata = file.metadata().ok()?;
    // Those checks read the block headers only, so the blocks' bodies stay on the disk, to be read
    // once, by the pass that inflates them.
    let length = metadata.len();
    let mut at = 0;
    let mut head = [0u8; HEADER];
    while at < length {
        if length - at < HEADER as u64 {
            return Some(false);
        }
        file.read_exact_at(&mut head, at).ok()?;
        let Some(block_length) = block_length(&head) else {
            return Some(false);
        };
        if length - at < block_length as u64 {
            return Some(false);
        }
        at += block_length as u64;
    }
    Some(true)
}

/// The length a BGZF block's header declares, when it passes the checks
/// `BgzfReader::next_block` makes, and no others.
pub(crate) fn block_length(h: &[u8]) -> Option<usize> {
    let block_length = u16::from_le_bytes([h[16], h[17]]) as usize + 1;
    (h[0] == 0x1f
        && h[1] == 0x8b
        && h[2] == 8
        && h[3] == 4
        && u16::from_le_bytes([h[10], h[11]]) == 6
        && (HEADER + FOOTER..=MAX_BLOCK).contains(&block_length))
    .then_some(block_length)
}

/// The whole-file read, for a BAM the first pass could not vouch for.
fn whole(path: &str) -> Result<Input, InputError> {
    let mut raw = Vec::new();
    open_file(path)
        .and_then(|mut f| f.read_to_end(&mut raw))
        .map_err(InputError::Io)?;
    let raw = crate::cram_input::uncram(raw);
    let plain = crate::bgzf::decompress_owned(raw).map_err(InputError::Bgzf)?;
    let reader = BamReader::new(&plain).map_err(InputError::Bam)?;
    let header = reader.header.text.clone();
    let validator = Validator::new(&header, &reader.header.binary_sequences);
    let records = reader
        .collect::<Result<Vec<_>, _>>()
        .map_err(InputError::Bam)?;
    Ok(Input {
        header,
        records: Records::Decoded(records.into_iter(), Some(validator)),
    })
}

/// The header of the BAM at `path`, read as [`BamReader::new`] reads it, when the whole file
/// inflates as cleanly as [`crate::bgzf::decompress_owned`] would have inflated it; `None` for
/// anything else, which the caller answers by reading the file whole, as before. Holds no more
/// than the header and a few blocks, for a tool that only needs the header and copies the blocks.
pub fn header_if_clean(path: &str) -> Option<SamHeader> {
    let file = open_file(path).ok()?;
    let mut stream = RecordStream::new(inflater(Blocks::new(BufReader::new(file))));
    let header = stream.header().ok()?;
    let mut inflater = stream.into_inner();
    io::copy(&mut inflater, &mut io::sink()).ok()?;
    let inflated = inflater.count;
    let mut blocks = inflater.inner.finish().ok()?;
    io::copy(&mut blocks, &mut io::sink()).ok()?;
    (!blocks.damaged && blocks.declared == inflated).then_some(header)
}

/// What noodles reads: the compressed bytes, a block at a time, refusing to go on past the first
/// block that `BgzfReader::next_block` would not have read as a clean one, and adding up the
/// inflated lengths the blocks declare.
pub struct Blocks<R> {
    inner: R,
    block: Vec<u8>,
    served: usize,
    damaged: bool,
    declared: u64,
}

impl<R: Read> Blocks<R> {
    fn new(inner: R) -> Self {
        Blocks {
            inner,
            block: Vec::with_capacity(MAX_BLOCK),
            served: 0,
            damaged: false,
            declared: 0,
        }
    }

    /// The next block into `self.block`, or `false` at the end, clean or damaged.
    fn next_block(&mut self) -> io::Result<bool> {
        self.block.clear();
        self.served = 0;
        if self.damaged {
            return Ok(false);
        }
        let got = read_up_to(&mut self.inner, &mut self.block, HEADER)?;
        if got == 0 {
            return Ok(false);
        }
        if got < HEADER {
            self.damaged = true;
            return Ok(false);
        }
        let Some(block_length) = block_length(&self.block) else {
            self.damaged = true;
            return Ok(false);
        };
        let rest = block_length - HEADER;
        if read_up_to(&mut self.inner, &mut self.block, rest)? < rest {
            self.damaged = true;
            return Ok(false);
        }
        let f = &self.block[block_length - FOOTER..];
        self.declared += u64::from(u32::from_le_bytes([f[4], f[5], f[6], f[7]]));
        Ok(true)
    }
}

impl<R: Read> Read for Blocks<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if self.served == self.block.len() && !self.next_block()? {
            return Ok(0);
        }
        let rest = &self.block[self.served..];
        let n = rest.len().min(buf.len());
        buf[..n].copy_from_slice(&rest[..n]);
        self.served += n;
        Ok(n)
    }
}

/// Appends up to `n` bytes of `inner` to `out`, fewer only at the end; how many it appended.
fn read_up_to(inner: &mut impl Read, out: &mut Vec<u8>, n: usize) -> io::Result<usize> {
    inner.by_ref().take(n as u64).read_to_end(out)
}

/// The header of a BAM, read from its first blocks alone, the way `SamReader.getFileHeader` reads
/// it: a damaged or truncated block after the header changes nothing, as it changes nothing for
/// htsjdk. `None` when the header itself does not read, for the caller's whole-file read to give
/// the refusal it gave.
pub fn header_only(path: &str) -> Option<SamHeader> {
    let file = open_file(path).ok()?;
    RecordStream::new(BufReader::new(htsjdk_bgzf::BgzfReader::new(
        BufReader::new(file),
    )))
    .header()
    .ok()
}

/// A BGZF stream inflated a few blocks ahead on several threads, counting what it inflates.
pub struct MultithreadedInflater<R> {
    inner: BlockInflater<R>,
    count: u64,
}

/// The cores a run may keep busy at once: `RAYON_NUM_THREADS` when set, as rayon reads it (0 or
/// unparsable is the default), else every core. Read from the environment, not from rayon, so
/// [`budget_threads`] can still size the global pool.
pub fn cores() -> usize {
    std::env::var("RAYON_NUM_THREADS")
        .ok()
        .and_then(|n| n.parse::<usize>().ok())
        .filter(|&n| n > 0)
        .unwrap_or_else(|| std::thread::available_parallelism().map_or(1, NonZeroUsize::get))
}

/// The inflating workers' share of the cores: half, the other half going to rayon, which deflates
/// the output and runs the tools' parallel work. Measured on 16 cores against 2, 4 and 8 inflating
/// workers, half kept the wall time of two full pools and cut their CPU time by 8 to 25%.
pub fn inflate_workers() -> usize {
    (cores() / 2).max(1)
}

/// Sizes rayon's global pool to the cores the inflating workers leave, so that the two pools
/// together never ask for more threads than there are cores. An explicit `RAYON_NUM_THREADS`
/// wins, as rayon's own default lets it.
pub fn budget_threads() {
    if std::env::var_os("RAYON_NUM_THREADS").is_some() {
        return;
    }
    let rest = cores().saturating_sub(inflate_workers()).max(1);
    // A pool someone already built keeps its size.
    let _ = rayon::ThreadPoolBuilder::new()
        .num_threads(rest)
        .build_global();
}

/// How many workers inflate an input a tool takes record by record: a quarter of the cores. That
/// keeps up with the tool, and the idle workers of a larger crew cost context switches, more so with
/// several inputs. See decision 0015.
fn inflater<R: Read + Send + 'static>(inner: R) -> MultithreadedInflater<R> {
    inflater_of((cores() / 4).max(1), inner)
}

fn inflater_of<R: Read + Send + 'static>(workers: usize, inner: R) -> MultithreadedInflater<R> {
    let workers = NonZeroUsize::new(workers).unwrap_or(NonZeroUsize::MIN);
    MultithreadedInflater {
        inner: BlockInflater::new(workers.get(), inner),
        count: 0,
    }
}

impl<R: Read + Send + 'static> Read for MultithreadedInflater<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let n = self.inner.read(buf)?;
        self.count += n as u64;
        Ok(n)
    }
}

impl<R: Read + Send + 'static> BufRead for MultithreadedInflater<R> {
    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        self.inner.fill_buf()
    }

    fn consume(&mut self, n: usize) {
        self.inner.consume(n);
        self.count += n as u64;
    }
}

/// How many blocks one inflating job takes: about 256 KiB inflated. Sixteen cut CPU as much but
/// doubled peak RSS (CollectQualityYieldMetrics on chr20, 79 to 159 MB); one gave back the CPU.
const JOB_BLOCKS: usize = 4;

/// What an inflating job answers: the bytes of its blocks up to the first that did not inflate, in
/// order, and why that one did not. The bytes before a bad block are handed over before its error,
/// as a reader inflating one block at a time hands them.
type Inflated = (Vec<u8>, Option<io::Error>);

/// A job for an inflating thread: the compressed blocks, and where to answer.
type InflateJob = (Vec<Vec<u8>>, mpsc::SyncSender<Inflated>);

/// Where to send blocks to be inflated. The threads are the process's, sleep on a channel between
/// jobs and are as many as [`inflate_workers`]: noodles' reader ran one job per 64 KiB block on a
/// rayon pool of its own, whose idle workers spun through their yields between blocks. On 16
/// cores, chr20 30x, that spinning cost CollectQualityYieldMetrics 20.6 s of CPU against 18.8 s here
/// and ValidateSamFile 23.7 s against 22.3 s, at the same peak RSS.
fn inflaters() -> &'static mpsc::Sender<InflateJob> {
    static INFLATERS: OnceLock<mpsc::Sender<InflateJob>> = OnceLock::new();
    INFLATERS.get_or_init(|| {
        let (jobs, queue) = mpsc::channel::<InflateJob>();
        let queue = Arc::new(Mutex::new(queue));
        for _ in 0..inflate_workers() {
            let queue = Arc::clone(&queue);
            std::thread::spawn(move || {
                let mut decompressor = libdeflater::Decompressor::new();
                loop {
                    let job = queue.lock().unwrap().recv();
                    let Ok((blocks, answer)) = job else { return };
                    let _ = answer.send(inflate_blocks(&mut decompressor, &blocks));
                    blocks.into_iter().for_each(|block| BLOCKS.give(block));
                }
            });
        }
        jobs
    })
}

/// The blocks' bytes, with the checks noodles' `frame::inflate` made: the inflated length is the
/// declared ISIZE and its CRC32 the declared one.
fn inflate_blocks(decompressor: &mut libdeflater::Decompressor, blocks: &[Vec<u8>]) -> Inflated {
    let total: usize = blocks.iter().map(|b| declared_size(b) as usize).sum();
    // Written over whole, so zeroed only where it grows.
    let mut out = INFLATED.take();
    out.resize(total, 0);
    let mut at = 0;
    for block in blocks {
        if let Err(e) = inflate_block(decompressor, block, &mut out[at..]) {
            out.truncate(at);
            return (out, Some(e));
        }
        at += declared_size(block) as usize;
    }
    (out, None)
}

/// One block into the head of `out`, which holds at least its declared size.
pub(crate) fn inflate_block(
    decompressor: &mut libdeflater::Decompressor,
    block: &[u8],
    out: &mut [u8],
) -> io::Result<()> {
    let invalid = |what: &str| io::Error::new(io::ErrorKind::InvalidData, what.to_string());
    let size = declared_size(block) as usize;
    let footer = &block[block.len() - FOOTER..];
    let crc = u32::from_le_bytes([footer[0], footer[1], footer[2], footer[3]]);
    let target = &mut out[..size];
    let n = decompressor
        .deflate_decompress(&block[HEADER..block.len() - FOOTER], target)
        .map_err(|_| invalid("invalid deflate data"))?;
    if n != size {
        return Err(invalid("block size mismatch"));
    }
    let mut sum = libdeflater::Crc::new();
    sum.update(target);
    if sum.sum() != crc {
        return Err(invalid("block data checksum mismatch"));
    }
    Ok(())
}

/// The ISIZE a whole block's footer declares.
fn declared_size(block: &[u8]) -> u32 {
    let f = &block[block.len() - 4..];
    u32::from_le_bytes([f[0], f[1], f[2], f[3]])
}

/// The jobs of one stream, in its order, a bounded number ahead of the reader, cut by a thread of
/// its own that owns the compressed stream until [`BlockInflater::finish`] takes it back.
pub struct BlockInflater<R> {
    results: Option<mpsc::Receiver<mpsc::Receiver<Inflated>>>,
    cutter: Option<std::thread::JoinHandle<R>>,
    current: Vec<u8>,
    at: usize,
    /// The error to raise once `current` is handed over.
    failed: Option<io::Error>,
}

impl<R: Read + Send + 'static> BlockInflater<R> {
    fn new(workers: usize, mut inner: R) -> Self {
        let (send, results) = mpsc::sync_channel(2 * workers.max(1));
        let cutter = std::thread::spawn(move || {
            loop {
                let mut blocks = Vec::with_capacity(JOB_BLOCKS);
                let mut failed = None;
                while blocks.len() < JOB_BLOCKS {
                    match next_raw_block(&mut inner) {
                        Ok(Some(block)) => blocks.push(block),
                        Ok(None) => break,
                        Err(e) => {
                            failed = Some(e);
                            break;
                        }
                    }
                }
                let ended = blocks.len() < JOB_BLOCKS;
                if !blocks.is_empty() {
                    let (answer, result) = mpsc::sync_channel(1);
                    if inflaters().send((blocks, answer)).is_err() || send.send(result).is_err() {
                        break;
                    }
                }
                if let Some(e) = failed {
                    let (answer, result) = mpsc::sync_channel(1);
                    let _ = answer.send((Vec::new(), Some(e)));
                    let _ = send.send(result);
                }
                if ended {
                    break;
                }
            }
            inner
        });
        BlockInflater {
            results: Some(results),
            cutter: Some(cutter),
            current: Vec::new(),
            at: 0,
            failed: None,
        }
    }

    /// The compressed stream back, where the cutting thread left it.
    pub fn finish(mut self) -> io::Result<R> {
        self.results = None;
        self.cutter
            .take()
            .expect("finished once")
            .join()
            .map_err(|_| io::Error::other("the cutting thread panicked"))
    }
}

/// One whole block as it is on the disk, header to footer, or `None` at the end of the stream.
fn next_raw_block<R: Read>(inner: &mut R) -> io::Result<Option<Vec<u8>>> {
    let mut block = BLOCKS.take();
    block.clear();
    block.reserve_exact(MAX_BLOCK);
    let got = read_up_to(inner, &mut block, HEADER)?;
    if got == 0 {
        return Ok(None);
    }
    let length = (got == HEADER)
        .then(|| block_length(&block))
        .flatten()
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "invalid BGZF header"))?;
    if read_up_to(inner, &mut block, length - HEADER)? < length - HEADER {
        return Err(io::ErrorKind::UnexpectedEof.into());
    }
    Ok(Some(block))
}

impl<R> Read for BlockInflater<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let n = self.fill_buf()?.read(buf)?;
        self.consume(n);
        Ok(n)
    }
}

impl<R> BufRead for BlockInflater<R> {
    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        while self.at == self.current.len() {
            if let Some(e) = self.failed.take() {
                self.results = None;
                return Err(e);
            }
            let Some(results) = &self.results else {
                break;
            };
            let Ok(result) = results.recv() else {
                self.results = None;
                break;
            };
            match result.recv() {
                Ok((bytes, failed)) => {
                    INFLATED.give(std::mem::replace(&mut self.current, bytes));
                    self.at = 0;
                    self.failed = failed;
                }
                Err(_) => {
                    self.results = None;
                    return Err(io::Error::other("an inflating thread stopped"));
                }
            }
        }
        Ok(&self.current[self.at..])
    }

    fn consume(&mut self, n: usize) {
        self.at += n;
    }
}

/// Why decoding a stream stopped.
#[derive(Debug)]
pub enum Failure {
    /// The inflated stream could not be read.
    Io(io::Error),
    /// What [`BamReader`] raised on the same bytes.
    Bam(ReadError),
}

impl From<io::Error> for Failure {
    fn from(e: io::Error) -> Self {
        Failure::Io(e)
    }
}

/// Appends what `inner` has ready to `out`, or waits for more; `false` at the end of it.
fn append(inner: &mut impl BufRead, out: &mut Vec<u8>) -> io::Result<bool> {
    loop {
        match inner.fill_buf() {
            Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
            Err(e) => return Err(e),
            Ok(ready) => {
                let n = ready.len();
                out.extend_from_slice(ready);
                inner.consume(n);
                return Ok(n > 0);
            }
        }
    }
}

/// [`BamReader`] over an inflated stream rather than a slice: the same header, the same records
/// and the same errors, holding no more of the stream than the record being decoded.
pub struct RecordStream<R> {
    inner: R,
    buf: Vec<u8>,
    start: usize,
    end_of_stream: bool,
    /// The header's binary dictionary, once [`Self::header`] has read it.
    pub binary_sequences: Vec<(String, i32)>,
}

impl<R: BufRead> RecordStream<R> {
    pub fn new(inner: R) -> Self {
        RecordStream {
            inner,
            buf: Vec::new(),
            start: 0,
            end_of_stream: false,
            binary_sequences: Vec::new(),
        }
    }

    /// Reads until `n` bytes past `start` are held, or the stream ends.
    fn fill(&mut self, n: usize) -> io::Result<()> {
        while self.buf.len() - self.start < n && !self.end_of_stream {
            if self.start > 0 && self.start >= self.buf.len() / 2 {
                self.buf.drain(..self.start);
                self.start = 0;
            }
            self.end_of_stream = !append(&mut self.inner, &mut self.buf)?;
        }
        Ok(())
    }

    /// Reads what a BAM's header takes, going by the lengths in it. A dictionary may have a million
    /// contigs: [`BamReader::new`] is not to begin it again at every block.
    fn fill_header(&mut self) -> io::Result<()> {
        self.fill(8)?;
        let number = |held: &[u8], at: usize| {
            let number = held.get(at..at + 4)?;
            usize::try_from(i32::from_le_bytes(number.try_into().unwrap())).ok()
        };
        let text = number(&self.buf, 4).filter(|_| self.buf.starts_with(&BAM_MAGIC));
        let Some(text) = text else { return Ok(()) };
        let mut end = 8 + text;
        self.fill(end + 4)?;
        for _ in 0..number(&self.buf, end).unwrap_or(0) {
            end += 4;
            self.fill(end + 4)?;
            let name = number(&self.buf, end).filter(|&length| length > 0);
            let Some(name) = name else { break };
            end += 4 + name;
        }
        self.fill(end + 4)
    }

    /// [`BamReader::new`]. A `Truncated` answer is only final once the whole stream is held,
    /// which is when it reports the length the whole-file read would have.
    pub fn header(&mut self) -> Result<SamHeader, Failure> {
        self.fill_header()?;
        loop {
            match BamReader::new(&self.buf) {
                Ok(reader) => {
                    self.start = reader.records_start();
                    self.binary_sequences = reader.header.binary_sequences;
                    return Ok(reader.header.text);
                }
                Err(ReadError::Truncated { need, .. }) if !self.end_of_stream => self.fill(need)?,
                Err(e) => return Err(Failure::Bam(e)),
            }
        }
    }

    /// [`BamReader`]'s next record. `BamRecord::decode` reads no further than the length the
    /// record declares, and only reports how much it was given when that is short, by which time
    /// the rest of the stream is held, so it answers here as it did on the whole stream.
    pub fn record(&mut self) -> Result<Option<BamRecord>, Failure> {
        self.fill(4)?;
        let held = &self.buf[self.start..];
        if held.is_empty() {
            return Ok(None);
        }
        if held.len() >= 4 {
            let length = i32::from_le_bytes(held[..4].try_into().unwrap());
            if length >= 0 {
                self.fill(4 + length as usize)?;
            }
        }
        match BamRecord::decode(&self.buf[self.start..]) {
            Ok(None) => {
                self.start = self.buf.len();
                Ok(None)
            }
            Ok(Some((record, used))) => {
                self.start += used;
                Ok(Some(record))
            }
            Err(e) => {
                self.start = self.buf.len();
                Err(Failure::Bam(ReadError::Record(e)))
            }
        }
    }

    /// Up to `count` batches of whole records, each about `size` bytes, cut at the lengths
    /// they declare; and whether the cut stopped at the stream's tail: its end, or a record whose
    /// length runs past it or cannot be a length, which is left to [`Self::record`].
    fn cut(&mut self, count: usize, size: usize) -> Result<(Vec<Vec<u8>>, bool), Failure> {
        let mut batches: Vec<Vec<u8>> = Vec::with_capacity(count);
        let mut tail = false;
        while batches.len() < count && !tail {
            // What is held starts the batch, and the stream is read straight into it after that.
            let mut batch = CUT.take();
            batch.clear();
            batch.reserve(size + CHUNK);
            batch.extend_from_slice(&self.buf[self.start..]);
            self.buf.clear();
            self.start = 0;
            // How many bytes of whole records the batch begins with.
            let mut whole = 0;
            loop {
                while batch.len() - whole >= 4 {
                    let length = i32::from_le_bytes(batch[whole..whole + 4].try_into().unwrap());
                    if length < 0 {
                        tail = true;
                        break;
                    }
                    let total = 4 + length as usize;
                    if batch.len() - whole < total {
                        break;
                    }
                    whole += total;
                }
                if tail || whole >= size {
                    break;
                }
                if self.end_of_stream {
                    tail = true;
                    break;
                }
                self.end_of_stream = !append(&mut self.inner, &mut batch)?;
            }
            // The bytes past the whole records are held, for the next batch or for `record`.
            self.buf.extend_from_slice(&batch[whole..]);
            batch.truncate(whole);
            if !batch.is_empty() {
                batches.push(batch);
            }
        }
        Ok((batches, tail))
    }

    /// Decodes every remaining record and keeps none, answering with the first error
    /// [`Self::record`] would have met. The records are cut at the lengths they declare and
    /// decoded on every core, a batch at a time; a record whose length runs past the end of the
    /// stream, or cannot be a length, is left to [`Self::record`], after the batches before it.
    pub fn check_records(&mut self) -> Result<(), Failure> {
        let threads = rayon::current_num_threads().max(1);
        loop {
            let (batches, tail) = self.cut(threads, BATCH)?;
            use rayon::prelude::*;
            let first_error = batches
                .par_iter()
                .map(|batch| {
                    let mut p = 0;
                    while p < batch.len() {
                        match BamRecord::decode(&batch[p..]) {
                            Ok(Some((_, used))) => p += used,
                            Ok(None) => break,
                            Err(e) => return Some(e),
                        }
                    }
                    None
                })
                .collect::<Vec<_>>()
                .into_iter()
                .flatten()
                .next();
            if let Some(e) = first_error {
                self.start = self.buf.len();
                return Err(Failure::Bam(ReadError::Record(e)));
            }
            if tail {
                while self.record()?.is_some() {}
                return Ok(());
            }
        }
    }

    pub fn into_inner(self) -> R {
        self.inner
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    /// A record with every kind of tag, its tag block written by hand after `tags`.
    fn record_with(tags: &[u8]) -> Vec<u8> {
        use htsjdk_bam::cigar::{Cigar, CigarElement, Op};
        let record = BamRecord {
            read_name: "r1".to_string(),
            flags: 0,
            reference_index: 0,
            alignment_start: 5,
            mapping_quality: 60,
            cigar: Cigar::new(vec![CigarElement {
                length: 4,
                op: Op::M,
            }]),
            mate_reference_index: -1,
            mate_alignment_start: 0,
            inferred_insert_size: 0,
            read_bases: b"ACGT".to_vec(),
            base_qualities: vec![30, 31, 32, 33],
            tags: htsjdk_bam::tag::Tags::new(),
        };
        let mut raw = record.encode().unwrap();
        raw.extend_from_slice(tags);
        let length = (raw.len() - 4) as i32;
        raw[..4].copy_from_slice(&length.to_le_bytes());
        raw
    }

    /// The bytes a record goes with are those a writer writes for it, whatever its bin was.
    #[test]
    fn the_bytes_lent_are_the_ones_the_record_is_encoded_to() {
        let header = SamHeader::new();
        let how = Decoding {
            validator: Validator::new(&header, &[]),
            keep: Some(&[]),
            over: true,
            encoded: true,
            sequences: true,
            used: Used::default(),
        };
        let edited = |at: usize, value: u8| {
            let mut raw = record_with(b"XBc\x01NMi\x01\0\0\0AZZa\0");
            raw[at] = value;
            raw
        };
        // As it is; another bin; unmapped but placed; no place.
        let mut raws = vec![edited(14, 0), edited(14, 9), edited(18, 4), edited(8, 0)];
        raws[3][8..12].fill(0xFF);
        let name = 36 + usize::from(raws[0][12]);
        let bases = name + 4 * usize::from(raws[0][16]);
        let read_len = usize::from(raws[0][20]);
        let quals = bases + read_len.div_ceil(2);
        // No qualities; none at the first base only.
        for end in [quals + read_len, quals + 1] {
            let mut raw = edited(14, 0);
            raw[quals..end].fill(0xFF);
            raws.push(raw);
        }
        let batch = raws.concat();
        let ends = |batch: &Batch| batch.records.iter().map(|r| r.raw).collect::<Vec<_>>();
        let (lent, whole) = decode_batch(batch, &how, Batch::default());
        assert!(whole);
        for (raw, place) in raws.iter().zip(ends(&lent)) {
            let (from, to) = place.expect("vouched for");
            let record = BamRecord::decode(raw).unwrap().unwrap().0;
            assert_eq!(lent.raw[from..to], record.encode().unwrap());
        }

        // Something after the last of an odd number of bases is not written back.
        let mut odd = BamRecord::decode(&raws[0]).unwrap().unwrap().0;
        odd.read_bases.pop();
        odd.base_qualities.pop();
        let mut raw = odd.encode().unwrap();
        for (after, whole) in [(0, false), (5, true)] {
            raw[bases + 1] |= after;
            let (lent, _) = decode_batch(raw.clone(), &how, Batch::default());
            assert_eq!(lent.records[0].raw.is_none(), whole);
        }

        // Nor is a name with no NUL: the record goes whole.
        let (lent, _) = decode_batch(edited(name - 1, b'x'), &how, Batch::default());
        assert_eq!(ends(&lent), [None]);
        assert!(lent.records[0]
            .record
            .tags
            .contains(htsjdk_bam::tag::Tag::new(b"AZ")));
    }

    /// Only the kept tags decode, as the whole decode gives them, over whatever the record held; a
    /// block holding what only the whole decode answers for is left to it.
    #[test]
    fn the_first_nul_is_found_wherever_it_is() {
        for length in 0..20 {
            // 0x01 after a NUL is what the borrow would flag, and 0x80 has the top bit of its own.
            for filler in [1, 0x80, 0xFF] {
                let mut bytes = vec![filler; length];
                assert_eq!(nul_at(&bytes), None);
                for at in (0..length).rev() {
                    bytes[at] = 0;
                    assert_eq!(nul_at(&bytes), Some(at));
                }
            }
        }
    }

    #[test]
    fn a_record_decodes_over_another_as_it_does_whole() {
        use htsjdk_bam::header::ReadGroup;
        use htsjdk_bam::tag::{Tag, Tags};
        let mut header = SamHeader::new();
        for id in ["first", "group", "group"] {
            header.read_groups.push(ReadGroup::new(id));
        }
        let mut how = Decoding {
            validator: Validator::new(&header, &[]),
            keep: Some(&[b"OQ"]),
            over: true,
            encoded: false,
            sequences: true,
            used: Used::default(),
        };
        let mut block = Vec::new();
        block.extend_from_slice(b"XAZchr1,+5,4M,0;\0");
        block.extend_from_slice(b"OQZ!!!!\0");
        block.extend_from_slice(b"NMc\x01");
        block.extend_from_slice(b"XBBs\x02\0\0\0\x01\0\x02\0");
        block.extend_from_slice(b"RGZgroup\0");
        block.extend_from_slice(b"XFf\0\0\x80\x3f");
        let raw = record_with(&block);
        let mut scratch = Vec::new();
        let mut record = BamRecord {
            read_name: "another".to_string(),
            read_bases: vec![b'N'; 9],
            base_qualities: vec![1; 9],
            ..Default::default()
        };
        for keep in [Some(&[b"OQ"][..]), None, Some(&[])] {
            how.keep = keep;
            let used = decode_over(&raw, &how, &mut scratch, &mut record);
            // Where all the tags are read none is looked at on its own; of two groups with one id the
            // last is the header's.
            assert_eq!(used, Some((raw.len(), keep.map(|_| 2))));
            let mut whole = BamRecord::decode(&raw).unwrap().unwrap().0;
            for key in [b"OQ", b"RG", b"XA", b"NM", b"XB", b"XF"] {
                let tag = Tag::new(key);
                let kept = keep.is_none_or(|keep| keep.contains(&key));
                assert_eq!(record.tags.get(tag), whole.tags.get(tag).filter(|_| kept));
                assert!(whole.tags.get(tag).is_some());
            }
            (record.tags, whole.tags) = (Tags::new(), Tags::new());
            assert_eq!(format!("{record:?}"), format!("{whole:?}"));
        }

        for refused in [
            &b"XHH0A\0"[..],
            b"XAZunterminated",
            b"XBBq\x01\0\0\0\x01",
            b"XBBc\xff\xff\xff\xff",
            b"XBBi\x02\0\0\0\x01\0\0\0",
            b"X",
            b"RGZanother\0",
        ] {
            assert!(decode_over(&record_with(refused), &how, &mut scratch, &mut record).is_none());
        }
        // With the group in the header it is the tag to skip that it was.
        header.read_groups[0].id = "another".to_string();
        how.validator = Validator::new(&header, &[]);
        assert!(decode_over(
            &record_with(b"RGZanother\0"),
            &how,
            &mut scratch,
            &mut record
        )
        .is_some());
    }

    /// The check that skips the blocks' bodies answers as the walk through all of them does.
    #[test]
    fn the_structure_check_answers_as_reading_every_block_does() {
        let eof: &[u8] = &[
            0x1f, 0x8b, 8, 4, 0, 0, 0, 0, 0, 0xff, 6, 0, 0x42, 0x43, 2, 0, 0x1b, 0, 3, 0, 0, 0, 0,
            0, 0, 0, 0, 0,
        ];
        let two = [eof, eof].concat();
        let mut bad_magic = two.clone();
        bad_magic[28] = 0;
        let mut bad_length = two.clone();
        bad_length[28 + 16] = 0;
        let cases: [&[u8]; 7] = [
            b"",
            eof,
            &two,
            &two[..two.len() - 1],
            &two[..28 + 10],
            &bad_magic,
            &bad_length,
        ];
        let path = std::env::temp_dir().join(format!("structure.{}.bam", std::process::id()));
        for (i, case) in cases.iter().enumerate() {
            std::fs::write(&path, case).unwrap();
            let mut blocks = Blocks::new(*case);
            io::copy(&mut blocks, &mut io::sink()).unwrap();
            assert_eq!(
                structure_clean(path.to_str().unwrap()),
                Some(!blocks.damaged),
                "case {i}"
            );
        }
        std::fs::remove_file(&path).unwrap();
    }

    /// What the tools did before: the whole file, inflated, every record decoded.
    fn whole_file(path: &str) -> Result<(SamHeader, Vec<BamRecord>), String> {
        let raw = std::fs::read(path).map_err(|e| format!("{e}"))?;
        if raw.starts_with(&[0x1f, 0x8b]) {
            let plain = crate::bgzf::decompress_owned(raw).map_err(|e| format!("{e:?}"))?;
            let reader = BamReader::new(&plain).map_err(|e| format!("{e:?}"))?;
            let header = reader.header.text.clone();
            let records = reader
                .collect::<Result<Vec<_>, _>>()
                .map_err(|e| format!("{e:?}"))?;
            Ok((header, records))
        } else {
            let text = String::from_utf8(raw).map_err(|e| format!("{e}"))?;
            htsjdk_bam::sam_file::read_sam(&text).map_err(|e| format!("{e:?}"))
        }
    }

    /// The records of a file with one contig in the order of their places, and whether they were
    /// shared out among threads.
    fn folded(path: &str) -> (Result<Vec<BamRecord>, String>, bool) {
        let input = match Input::open_to_fold(path) {
            Ok(input) => input,
            Err(e) => return (Err(e.message()), false),
        };
        let keep = |part: &mut Vec<BamRecord>, read: &mut AsRead| {
            part.push(read.record.clone());
            true
        };
        match input.records.fold(true, Vec::new, keep) {
            Ok(parts) => {
                let mut all = parts.concat();
                all.sort_by_key(|record| (record.alignment_start == 0, record.alignment_start));
                (Ok(all), true)
            }
            Err(mut records) => {
                let all: Result<Vec<_>, InputError> =
                    std::iter::from_fn(|| records.try_next().transpose()).collect();
                (all.map_err(|e| e.message()), false)
            }
        }
    }

    /// BGZF blocks of `size` bytes each, not compressed.
    fn stored(plain: &[u8], size: usize) -> Vec<u8> {
        let mut out = Vec::new();
        for data in plain.chunks(size).chain([&[][..]]) {
            let length = data.len() as u16;
            out.extend_from_slice(&[31, 139, 8, 4, 0, 0, 0, 0, 0, 255, 6, 0, 66, 67, 2, 0]);
            out.extend_from_slice(&(length + 30).to_le_bytes());
            out.push(1);
            out.extend_from_slice(&length.to_le_bytes());
            out.extend_from_slice(&(!length).to_le_bytes());
            out.extend_from_slice(data);
            let mut crc = libdeflater::Crc::new();
            crc.update(data);
            out.extend_from_slice(&crc.sum().to_le_bytes());
            out.extend_from_slice(&u32::from(length).to_le_bytes());
        }
        out
    }

    /// Whatever its blocks and its records are, a file shared out among threads has the records it
    /// has when it is read through.
    #[test]
    fn a_file_shared_out_has_the_same_records() {
        let (plain, start) = plain_bam(20_000);
        let last = record_at(&plain, start, 19_999);
        let unplaced = sam_text(19_999) + "u\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\n";
        let (unplaced, _) = plain_of(&unplaced);
        let mut back = plain.clone();
        back[record_at(&plain, start, 9_000) + 4] = 1;
        let mut damaged = stored(&plain, 60_000);
        let end = damaged.len();
        damaged[end / 2] ^= 0xff;
        let truncated = stored(&plain, 60_000)[..end / 2].to_vec();
        let cases = [
            (stored(&plain, 60_000), true),
            (stored(&plain, 777), true),
            (stored(&plain[..start], 60_000), true),
            (stored(&unplaced, 60_000), true),
            (stored(&back, 60_000), false),
            (stored(&plain[..last + 50], 60_000), false),
            (damaged, false),
            (truncated, false),
        ];
        let dir = std::env::temp_dir().join(format!("bam-shared-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        for (i, (bytes, shared)) in cases.iter().enumerate() {
            let path = dir.join(format!("{i}.bam"));
            std::fs::write(&path, bytes).unwrap();
            let path = path.to_str().unwrap();
            let (ours, threads) = folded(path);
            let (through, _) = streamed(path);
            let through = through.map(|(_, records)| records);
            assert!(ours == through, "case {i}");
            assert_eq!(threads, *shared, "case {i}");
        }
        std::fs::remove_dir_all(&dir).unwrap();
    }

    /// Opens and reads to the end, as a tool does, with the error a mid-stream fallback raises
    /// returned rather than reported.
    fn streamed(path: &str) -> (Result<(SamHeader, Vec<BamRecord>), String>, bool) {
        match Input::open(path) {
            Ok(input) => {
                let (header, mut records) = input.into_parts();
                let streaming = matches!(records, Records::Stream(..));
                let mut all = Vec::new();
                loop {
                    match records.try_next() {
                        Ok(Some(record)) => all.push(record),
                        Ok(None) => break,
                        Err(e) => return (Err(e.message()), streaming),
                    }
                }
                (Ok((header, all)), streaming)
            }
            Err(e) => (Err(e.message()), false),
        }
    }

    fn sam_text(n: usize) -> String {
        let mut text = String::from("@HD\tVN:1.6\tSO:coordinate\n");
        text += "@SQ\tSN:chr1\tLN:100000\n@SQ\tSN:chr2\tLN:100000\n";
        for i in 0..n {
            let seq: String = (0..50).map(|j| b"ACGT"[(i + j) % 4] as char).collect();
            text.push_str(&format!(
                "read{i}\t0\tchr1\t{}\t60\t50M\t*\t0\t0\t{seq}\t{}\tNM:i:{}\n",
                i + 1,
                "I".repeat(50),
                i % 3
            ));
        }
        text
    }

    #[test]
    fn records_one_line_at_a_time_write_the_sam_the_whole_slice_does() {
        let (header, records) = htsjdk_bam::sam_file::read_sam(&sam_text(50)).unwrap();
        let mut text = header.encode();
        for record in &records {
            text.push_str(&sam_line(&header, record).unwrap());
            text.push('\n');
        }
        assert_eq!(
            Some(text),
            htsjdk_bam::sam_file::write_sam(&header, &records)
        );
    }

    /// The plain BAM stream of `n` records, and where its records begin.
    fn plain_bam(n: usize) -> (Vec<u8>, usize) {
        plain_of(&sam_text(n))
    }

    fn plain_of(sam: &str) -> (Vec<u8>, usize) {
        let (header, records) = htsjdk_bam::sam_file::read_sam(sam).unwrap();
        let mut writer = htsjdk_bam::writer::BamWriter::new(Vec::new(), &header).unwrap();
        for record in &records {
            writer.write(record).unwrap();
        }
        let plain = htsjdk_bgzf::decompress_all(&writer.finish().unwrap()).unwrap();
        let start = BamReader::new(&plain).unwrap().records_start();
        (plain, start)
    }

    fn bgzf(plain: &[u8]) -> Vec<u8> {
        let mut w = htsjdk_bgzf::BgzfWriter::new(Vec::new());
        w.write_all(plain).unwrap();
        w.into_inner().unwrap()
    }

    /// Offset of the `k`th record.
    fn record_at(plain: &[u8], start: usize, k: usize) -> usize {
        let mut p = start;
        for _ in 0..k {
            p += 4 + i32::from_le_bytes(plain[p..p + 4].try_into().unwrap()) as usize;
        }
        p
    }

    fn block_end(file: &[u8], at: usize) -> usize {
        at + u16::from_le_bytes([file[at + 16], file[at + 17]]) as usize + 1
    }

    /// The header alone is read, so a damaged or truncated block after it changes nothing, and a
    /// file whose header does not read is left to the caller.
    #[test]
    fn the_header_alone_reads_past_damage_after_it() {
        let (plain, _) = plain_bam(20_000);
        let file = bgzf(&plain);
        let second = block_end(&file, 0);
        let mut flipped = file.clone();
        flipped[block_end(&file, second) + 40] ^= 0xff;
        let truncated = file[..block_end(&file, second) + 40].to_vec();
        let expected = BamReader::new(&plain).unwrap().header.text.clone();
        let path = std::env::temp_dir().join(format!("header_only.{}.bam", std::process::id()));
        let path_str = path.to_str().unwrap();
        for case in [&file, &flipped, &truncated] {
            std::fs::write(&path, case).unwrap();
            assert_eq!(
                header_only(path_str).map(|h| h.encode()),
                Some(expected.encode())
            );
        }
        std::fs::write(&path, &file[..20]).unwrap();
        assert!(header_only(path_str).is_none());
        std::fs::remove_file(&path).unwrap();
    }

    /// The answer is that of the whole stream, wherever this stops and whatever a length says, and
    /// what follows a header is not waited for.
    #[test]
    fn a_header_is_held_to_its_end() {
        let contig = |n| format!("@SQ\tSN:c{n}\tLN:{}\n", n + 1);
        let contigs: String = (0..40).map(contig).collect();
        let read = "r\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\n";
        let (plain, start) = plain_of(&format!("@HD\tVN:1.6\n{contigs}{read}"));
        let mut cases: Vec<Vec<u8>> = (0..=plain.len()).map(|n| plain[..n].to_vec()).collect();
        // The length of the text, how many contigs there are, and the length of each one's name.
        let number = |at: usize| i32::from_le_bytes(plain[at..at + 4].try_into().unwrap());
        let mut lengths = vec![4, 8 + number(4) as usize];
        let mut at = lengths[1] + 4;
        while at < start {
            lengths.push(at);
            at += 4 + number(at) as usize + 4;
        }
        assert_eq!((lengths.len(), at), (42, start));
        for at in lengths {
            for other in [-1, 100_000, number(at) - 1] {
                let mut case = plain.clone();
                case[at..at + 4].copy_from_slice(&other.to_le_bytes());
                cases.push(case);
            }
        }
        for case in &cases {
            let mut stream = RecordStream::new(BufReader::with_capacity(7, &case[..]));
            match (BamReader::new(case), stream.header()) {
                (Ok(whole), Ok(header)) => {
                    assert_eq!(header.encode(), whole.header.text.encode());
                    assert_eq!(stream.binary_sequences, whole.header.binary_sequences);
                    assert_eq!(stream.start, whole.records_start());
                    assert!(stream.buf.len() < stream.start + 7);
                }
                (Err(whole), Err(Failure::Bam(streamed))) => assert_eq!(streamed, whole),
                (whole, _) => panic!("not as {whole:?}"),
            }
        }
    }

    #[test]
    fn answers_as_the_whole_file_read_did() {
        let (plain, start) = plain_bam(20_000);
        let clean = bgzf(&plain);
        let second = block_end(&clean, 0);
        assert!(block_end(&clean, second) < clean.len(), "several blocks");

        // Whether the single pass streams: every file whose blocks are sound and whose header
        // decodes. A damaged block, a truncated file, or a header that does not decode is
        // answered by the whole-file read at open, before any record.
        let mut cases: Vec<(&str, Vec<u8>, bool)> = vec![("clean", clean.clone(), true)];
        cases.push(("truncated", clean[..clean.len() - 30].to_vec(), false));
        let mut corrupt = clean.clone();
        corrupt[second + HEADER + 40] ^= 0xff;
        cases.push(("corrupt payload", corrupt, true));
        let mut lying = clean.clone();
        lying[second - 4] = lying[second - 4].wrapping_add(1);
        cases.push(("lying ISIZE", lying, false));
        let mut crc = clean.clone();
        crc[second - 8] ^= 0xff;
        cases.push(("bad CRC, which htsjdk does not check", crc, false));
        let mut trailing = clean.clone();
        trailing.extend_from_slice(b"xyz");
        cases.push(("trailing bytes", trailing, false));
        let mut short = plain.clone();
        short.truncate(short.len() - 10);
        cases.push(("truncated last record", bgzf(&short), true));
        let mut bad_length = plain.clone();
        let r = record_at(&plain, start, 2);
        bad_length[r..r + 4].copy_from_slice(&5i32.to_le_bytes());
        cases.push(("bad record length", bgzf(&bad_length), true));
        let mut huge_length = plain.clone();
        huge_length[r..r + 4].copy_from_slice(&i32::MAX.to_le_bytes());
        cases.push(("record longer than the file", bgzf(&huge_length), true));
        let mut bad_cigar = plain.clone();
        let r = record_at(&plain, start, 15_000);
        let cigar = r + 36 + bad_cigar[r + 12] as usize;
        bad_cigar[cigar] |= 0x0f;
        let bad_cigar = bgzf(&bad_cigar);
        cases.push(("unknown CIGAR operator", bad_cigar.clone(), true));
        cases.push((
            "unknown CIGAR operator, then a truncated file",
            bad_cigar[..bad_cigar.len() - 30].to_vec(),
            false,
        ));
        cases.push(("truncated header", bgzf(&plain[..20]), false));
        cases.push(("not a BAM", bgzf(b"SAM\x01 and more"), false));
        cases.push(("SAM", sam_text(20).into_bytes(), false));
        cases.push(("empty", Vec::new(), false));

        let dir = std::env::temp_dir().join(format!("bam-stream-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        for (i, (name, bytes, streams)) in cases.iter().enumerate() {
            let path = dir.join(format!("{i}.bam"));
            std::fs::write(&path, bytes).unwrap();
            let path = path.to_str().unwrap();
            let (ours, streaming) = streamed(path);
            assert_eq!(
                format!("{ours:?}"),
                format!("{:?}", whole_file(path)),
                "{name}"
            );
            assert_eq!(streaming, *streams, "{name}");
        }
        std::fs::remove_dir_all(&dir).unwrap();
    }
}
