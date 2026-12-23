//! An output written record by record, with the files the whole-file writers left.
//!
//! The tools used to build the whole SAM text or BAM stream in memory and write it at the end, so a
//! record that failed to encode, or a reader that threw halfway, left either no file or the empty
//! one the tool had opened first. This writer streams to the file instead and, on any of those
//! failures, leaves what the whole-file writer left: the file removed, or emptied.

use std::fs::File;
use std::io::{self, BufWriter, Seek, SeekFrom, Write};
use std::sync::{Arc, Mutex};

use crate::bam_edit::{self, Editor, TagEdit};
use crate::bam_pieces::numbered;
use crate::bam_stream::{AsRead, Records};
use crate::build_bam_index::build_bam_index_from;
use crate::rewrite::{Begun, Part, Pen, Put, Rewriting, Target};
use htsjdk_bam::header::SamHeader;
use htsjdk_bam::record::BamRecord;
use htsjdk_bam::writer::WriteError;

use crate::sort_sam::encoded::{too_long_for_a_bin, Encoded, EncodedBamWriter};
use crate::sort_sam::runs::Sorted;

use crate::java_writer;
use crate::sam_text::push_line;

/// What a run that writes a record SAM text cannot carry ends with.
const NOT_SAM: &str = "records failed to re-encode as SAM";

/// The outputs being written, each with whether a refusal leaves it empty rather than absent, for
/// [`crate::metrics_cli::thrown`] to clean up after a reader that throws mid-stream.
static OPEN: Mutex<Vec<(String, bool)>> = Mutex::new(Vec::new());

/// What a throw while an [`Output`] is open leaves on disk: called by
/// [`crate::metrics_cli::thrown`] before it exits.
pub fn on_thrown() {
    let open = OPEN.lock().map(|mut open| std::mem::take(&mut *open));
    // Last opened first, so that a directory goes after the files in it.
    for (path, empty) in open.unwrap_or_default().into_iter().rev() {
        leave(&path, empty);
    }
}

fn leave(path: &str, empty: bool) {
    // A pipe or a device is not the run's to take away.
    if !goes_to_a_file(path) && !std::path::Path::new(path).is_dir() {
        return;
    }
    // Best effort: the run is failing already, with its own message.
    let _ = if empty {
        File::create(path).map(drop)
    } else {
        // An [`OutputDir`] goes with the outputs already finished in it.
        std::fs::remove_file(path).or_else(|_| std::fs::remove_dir_all(path))
    };
}

/// Whether what is written to `path` goes to a file, not to a pipe or a device: it can be begun again,
/// and its blocks written where they belong in any order.
pub fn goes_to_a_file(path: &str) -> bool {
    !path.starts_with("/dev/") && std::fs::metadata(path).map_or(true, |there| there.is_file())
}

/// `IOUtil.assertDirectoryIsWritable`: refuses, as htsjdk throws, a directory that does not exist,
/// is not one, or cannot be written to. `toUri()` ends an existing directory's URI with `/`.
pub fn assert_directory_is_writable(dir: &str) {
    let path = std::path::Path::new(dir);
    let uri = crate::fingerprint::file_uri(dir);
    let message = if !path.exists() {
        format!("Directory does not exist: {uri}")
    } else if !path.is_dir() {
        format!("Cannot write to directory because it is not a directory: {uri}")
    } else if !writable(path) {
        format!("Directory exists but is not writable: {uri}/")
    } else {
        return;
    };
    eprintln!("Exception in thread \"main\" htsjdk.samtools.SAMException: {message}");
    std::process::exit(1);
}

/// `IOUtil.assertDirectoryIsReadable`, which names the directory by its absolute path.
pub fn assert_directory_is_readable(dir: &str) {
    let path = std::path::Path::new(dir);
    let message = if !path.exists() {
        "Directory does not exist"
    } else if !path.is_dir() {
        "Cannot read from directory because it is not a directory"
    } else if !accessible(path, libc::R_OK) {
        "Directory exists but is not readable"
    } else {
        return;
    };
    crate::metrics_cli::thrown(&format!(
        "htsjdk.samtools.SAMException: {message}: {}",
        crate::fingerprint::reference_path(dir)
    ));
}

/// `IOUtil.assertFileIsReadable`: what htsjdk throws for a file that does not exist, is a
/// directory or cannot be read, naming it by its URI.
pub fn check_file_is_readable(path: &str) -> Result<(), String> {
    let file = std::path::Path::new(path);
    let uri = crate::fingerprint::file_uri(path);
    let message = if !file.exists() {
        format!("Cannot read non-existent file: {uri}")
    } else if file.is_dir() {
        format!("Cannot read file because it is a directory: {uri}/")
    } else if !accessible(file, libc::R_OK) {
        format!("File exists but is not readable: {uri}")
    } else {
        return Ok(());
    };
    Err(format!("htsjdk.samtools.SAMException: {message}"))
}

/// `IOUtil.assertFileIsWritable`: the same for a file to be written, or for the directory it would
/// be made in, naming the file by its absolute path.
pub fn check_file_is_writable(path: &str) -> Result<(), String> {
    let file = std::path::Path::new(path);
    let shown = crate::fingerprint::reference_path(path);
    let message = if file.is_dir() {
        format!("Cannot write file because it is a directory: {shown}")
    } else if file.exists() {
        if writable(file) {
            return Ok(());
        }
        format!("File exists but is not writable: {shown}")
    } else {
        let absolute = std::path::absolute(file).unwrap_or_else(|_| file.to_path_buf());
        let parent = absolute.parent().unwrap_or(&absolute);
        let reason = if !parent.exists() {
            "Neither file nor parent directory exist."
        } else if !parent.is_dir() {
            "File does not exist and parent is not a directory."
        } else if !writable(parent) {
            "File does not exist and parent directory is not writable.."
        } else {
            return Ok(());
        };
        format!("Cannot write file: {shown}. {reason}")
    };
    Err(format!("htsjdk.samtools.SAMException: {message}"))
}

/// `Files.isWritable`.
fn writable(path: &std::path::Path) -> bool {
    accessible(path, libc::W_OK)
}

/// Whether this process may read or write `path`, which `access(2)` answers for the user it runs
/// as, where the mode bits alone do not (a root-owned 755 directory reads as writable).
fn accessible(path: &std::path::Path, mode: libc::c_int) -> bool {
    use std::os::unix::ffi::OsStrExt;
    let Ok(c) = std::ffi::CString::new(path.as_os_str().as_bytes()) else {
        return false;
    };
    // SAFETY: `c` is a valid NUL-terminated path for the duration of the call.
    unsafe { libc::access(c.as_ptr(), mode) == 0 }
}

/// An output directory the tool creates, removed again with everything in it if the run fails
/// before [`OutputDir::keep`], as the whole-file writers had not created it yet.
pub struct OutputDir(Option<String>);

impl OutputDir {
    pub fn create(path: &str) -> io::Result<OutputDir> {
        if std::path::Path::new(path).exists() {
            return Ok(OutputDir(None));
        }
        std::fs::create_dir_all(path)?;
        OPEN.lock()
            .expect("not poisoned")
            .push((path.to_string(), false));
        Ok(OutputDir(Some(path.to_string())))
    }

    pub fn keep(mut self) {
        if let Some(path) = self.0.take() {
            close(&path);
        }
    }
}

impl Drop for OutputDir {
    fn drop(&mut self) {
        if let Some(path) = self.0.take() {
            close(&path);
            let _ = std::fs::remove_dir_all(path);
        }
    }
}

/// Puts a file the tool writes itself on the open list: a throw before [`untrack`] removes it, as
/// a writer that held the file in memory had not created it yet.
pub fn track(path: &str) {
    OPEN.lock()
        .expect("not poisoned")
        .push((path.to_string(), false));
}

/// Takes a file [`track`] listed off the open list, once the tool is done with it.
pub fn untrack(path: &str) {
    close(path);
}

/// Takes `path` off the open list: whether it was on it, and how a failure leaves it.
/// `path` no longer open: a failure leaves it as it is.
pub fn forget(path: &str) {
    close(path);
}

fn close(path: &str) -> Option<bool> {
    let mut open = OPEN.lock().ok()?;
    let at = open.iter().position(|(p, _)| p == path)?;
    Some(open.remove(at).1)
}

// One per open output, so the BAM writer's size does not matter.
#[allow(clippy::large_enum_variant)]
enum Sink {
    /// The text writer, and the header length that [`java_writer::sam_on_disk`] keeps.
    Sam(BufWriter<File>, Arc<SamHeader>, usize),
    /// Its index built as it is written, where one is, without waiting for the blocks in flight.
    Bam(EncodedBamWriter<BufWriter<File>>),
    /// While records are poured into it.
    Pouring,
    /// After that: the file, the header length where it is text, and what the next ones continue.
    Poured(File, Option<usize>, Begun),
    /// Written as each container completes.
    Cram(crate::cram_output::CramFile),
}

/// `SAMFileWriterFactory.makeWriter`: SAM for a `.sam` name, CRAM for a CRAM one, BAM otherwise.
/// Dropped before [`Output::finish`], as by a `?` in the tool, it is abandoned.
pub struct Output {
    path: String,
    sink: Option<Sink>,
    checker: Option<Checker>,
    takes_encoded: bool,
    editor: Editor,
    /// The bytes of the record [`Self::write_edited`] writes, reused.
    edited: Vec<u8>,
    /// The line of the record it writes as text, reused.
    line: Vec<u8>,
    /// Whether the header says coordinate, the only order htsjdk's writer indexes a BAM in.
    coordinate: bool,
    header: Arc<SamHeader>,
}

/// `SAMSortOrderChecker`, which a writer opened presorted runs on every record when its header's
/// order is coordinate or queryname, as almost every Picard tool opens its writer: the previous
/// record's `fileOrderCompare` key, and the contig names its coordinate key is printed with.
#[derive(Clone)]
pub(crate) struct Checker {
    queryname: bool,
    names: Arc<[String]>,
    pub previous: Option<Key>,
}

/// What `fileOrderCompare` reads: the reference index and start, or the read name.
#[derive(Clone, PartialEq)]
pub(crate) enum Key {
    Coordinate(i32, i32),
    Queryname(String),
}

impl Checker {
    fn for_header(header: &SamHeader) -> Option<Checker> {
        let queryname = match header.attributes.get("SO") {
            Some("coordinate") => false,
            Some("queryname") => true,
            _ => return None,
        };
        Some(Checker {
            queryname,
            names: header.sequences.iter().map(|s| s.name.clone()).collect(),
            previous: None,
        })
    }

    fn key(&self, record: &BamRecord) -> Key {
        if self.queryname {
            Key::Queryname(record.read_name.clone())
        } else {
            Key::Coordinate(record.reference_index, record.alignment_start)
        }
    }

    /// Makes `record` the previous one, and says whether it goes after the one that was.
    pub fn next(&mut self, record: &BamRecord) -> bool {
        if let (true, Some(Key::Queryname(before))) = (self.queryname, &mut self.previous) {
            let turned = *before > record.read_name;
            before.clone_from(&record.read_name);
            return !turned;
        }
        let key = self.key(record);
        let turned = (self.previous.as_ref()).is_some_and(|before| Checker::after(before, &key));
        self.previous = Some(key);
        !turned
    }

    /// `SAMRecordCoordinateComparator` / `SAMRecordQueryNameComparator.fileOrderCompare`.
    pub fn after(a: &Key, b: &Key) -> bool {
        match (a, b) {
            (Key::Queryname(a), Key::Queryname(b)) => a > b,
            (Key::Coordinate(r1, s1), Key::Coordinate(r2, s2)) => match (*r1 == -1, *r2 == -1) {
                (true, true) => false,
                (true, false) => true,
                (false, true) => false,
                (false, false) => (r1, s1) > (r2, s2),
            },
            _ => false,
        }
    }

    /// `SAMSortOrderChecker.getSortKey`: `name:start` (`*:0` unmapped), or the read name.
    fn printed(&self, key: &Key) -> String {
        match key {
            Key::Queryname(name) => name.clone(),
            Key::Coordinate(index, start) => {
                let name = usize::try_from(*index)
                    .ok()
                    .and_then(|i| self.names.get(i))
                    .map_or("*", String::as_str);
                format!("{name}:{start}")
            }
        }
    }
}

impl Output {
    /// Opens `path` for `header`, as `SAMFileWriterFactory.makeWriter` picks the format: `.sam`
    /// is SAM text, `.cram` CRAM, any other name BAM. `opened_first` says whether the tool's
    /// whole-file writer had already created the file when a record failed, so a failure leaves
    /// it empty, not absent.
    pub fn create(path: &str, header: &SamHeader, opened_first: bool) -> io::Result<Output> {
        // Nor is what was there before the run, a link to a file say, the run's to remove.
        let opened_first = opened_first || std::fs::symlink_metadata(path).is_ok();
        let open = || {
            File::create(path).unwrap_or_else(|_| {
                crate::metrics_cli::thrown(&format!(
                    "htsjdk.samtools.util.RuntimeIOException: Error opening file: {}",
                    crate::fingerprint::file_uri(path)
                ))
            })
        };
        let sam = path.ends_with(".sam");
        let coordinate = header.attributes.get("SO") == Some("coordinate");
        let shared = Arc::new(header.clone());
        let sink = if crate::cram_output::is_cram(path) {
            Sink::Cram(crate::cram_output::CramFile::create(path, header)?)
        } else if sam {
            let mut out = BufWriter::with_capacity(1 << 20, open());
            let text = header.encode_replacing_version();
            out.write_all(text.as_bytes())?;
            Sink::Sam(out, shared.clone(), text.len())
        } else {
            bam_sink(open(), header)?
        };
        OPEN.lock()
            .expect("not poisoned")
            .push((path.to_string(), opened_first));
        let mut lengths = header.sequences.iter().map(|s| s.length);
        Ok(Output {
            path: path.to_string(),
            takes_encoded: match sink {
                Sink::Bam(_) => !lengths.any(too_long_for_a_bin),
                Sink::Sam(..) => true,
                Sink::Cram(_) | Sink::Pouring | Sink::Poured(..) => false,
            },
            sink: Some(sink),
            checker: Checker::for_header(header),
            editor: Editor::default(),
            edited: Vec::new(),
            line: Vec::new(),
            coordinate,
            header: shared,
        })
    }

    /// Hands every record to `edit`, which puts it here, in some form, or does not, and what else
    /// there is to know of it into a state that was `new`. The records are shared out among threads,
    /// each with a state of its own, where the file and all of them are plain: what is written is the
    /// same. Nothing is to be written before, nor after but by this, [`Self::fill`] or
    /// [`Self::write_sorted`]. Without `in_any_order`, they are all handed to one state in turn.
    pub fn pour<S: Clone + Send + Sync>(
        &mut self,
        records: Records,
        in_any_order: bool,
        new: S,
        edit: impl Fn(&mut S, &mut AsRead, &mut dyn Put) -> Result<(), Box<dyn std::error::Error>>
            + Sync,
    ) -> Result<Vec<S>, Box<dyn std::error::Error>> {
        let mut state = new.clone();
        let records = if in_any_order {
            match self.pour_shared(records, new, &edit)? {
                Ok(states) => return Ok(states),
                Err(records) => records,
            }
        } else {
            records
        };
        let mut records = records.lend_encoded(self.takes_encoded);
        while let Some(mut read) = records.next_encoded() {
            edit(&mut state, &mut read, &mut *self)?;
        }
        Ok(vec![state])
    }

    /// [`Self::pour`] where the records can be shared out, or all of them back and nothing written.
    pub fn pour_shared<S: Clone + Send + Sync>(
        &mut self,
        records: Records,
        new: S,
        edit: impl Fn(&mut S, &mut AsRead, &mut dyn Put) -> Result<(), Box<dyn std::error::Error>>
            + Sync,
    ) -> io::Result<Result<Vec<S>, Records>> {
        if !self.takes_encoded || !goes_to_a_file(&self.path) {
            return Ok(Err(records));
        }
        self.in_pieces(new, edit, |pieces| records.share(true, false, pieces))
    }

    /// Writes the pieces that `next` gives with their numbers, from zero on, until it has no more,
    /// `put` putting the records of each, on several threads: if this is a file that takes them, and
    /// all of that goes well. Nothing is written otherwise, and it is an error where something was
    /// before.
    pub fn fill<P: Default>(
        &mut self,
        next: impl Fn(&mut P) -> Option<Option<u64>> + Sync,
        put: impl Fn(&mut P, u64, &mut dyn Put) -> Option<()> + Sync,
    ) -> io::Result<bool> {
        if !self.takes_encoded {
            return Ok(false);
        }
        self.fill_pens(next, |piece, number, pen| put(piece, number, pen))
    }

    /// [`Self::fill`] of an output that is known to take encoded records, or is given none, with the
    /// pens themselves.
    pub fn fill_pens<P: Default>(
        &mut self,
        next: impl Fn(&mut P) -> Option<Option<u64>> + Sync,
        put: impl Fn(&mut P, u64, &mut Pen) -> Option<()> + Sync,
    ) -> io::Result<bool> {
        if !goes_to_a_file(&self.path) {
            return Ok(false);
        }
        let edit = |_: &mut (), _: &mut AsRead, _: &mut dyn Put| refuse();
        fn refuse() -> Result<(), Box<dyn std::error::Error>> {
            unreachable!("no record is read for it")
        }
        let filled = self.in_pieces((), edit, |out| out.fill(next, put).ok_or(()))?;
        Ok(filled.is_ok())
    }

    /// Everything there is to write, by `write` on several threads, or nothing and its error.
    fn in_pieces<S, F, E>(
        &mut self,
        new: S,
        edit: F,
        write: impl FnOnce(&Rewriting<S, F>) -> Result<Vec<Part<S>>, E>,
    ) -> io::Result<Result<Vec<S>, E>> {
        let into_file = |out: BufWriter<File>| out.into_inner().map_err(|e| e.into_error());
        let sink = self.sink.replace(Sink::Pouring);
        let mut begun = Begun {
            rest: Vec::new(),
            at: 0,
            indexer: None,
            last: None,
        };
        let mut first = true;
        let (file, length) = match sink.expect("open until finished") {
            Sink::Bam(writer) => {
                let (out, rest, indexer) = writer.into_unwritten()?;
                (begun.rest, begun.indexer) = (rest, indexer);
                (into_file(out)?, None)
            }
            Sink::Sam(out, _, length) => {
                begun.at = length as u64;
                (into_file(out)?, Some(length))
            }
            Sink::Poured(file, length, before) => {
                (begun, first) = (before, false);
                (file, length)
            }
            Sink::Cram(_) | Sink::Pouring => unreachable!("it takes no encoded record"),
        };
        let (level, deflater) = crate::output::bam();
        let target = Target {
            header: &self.header,
            file,
            text: length.is_some(),
            level,
            deflater,
            checker: self.checker.clone(),
            reference_lengths: self.header.sequences.iter().map(|s| s.length).collect(),
        };
        let rewriting = Rewriting::new(target, begun, new, edit);
        match write(&rewriting) {
            Ok(parts) => {
                let (file, begun, states) = rewriting.finish(parts)?;
                self.sink = Some(Sink::Poured(file, length, begun));
                Ok(Ok(states))
            }
            Err(_) if !first => Err(io::Error::other("not written after what was poured")),
            Err(error) => {
                let mut file = rewriting.into_file();
                file.set_len(length.unwrap_or(0) as u64)?;
                file.seek(SeekFrom::Start(length.unwrap_or(0) as u64))?;
                self.sink = Some(match length {
                    Some(length) => {
                        let out = BufWriter::with_capacity(1 << 20, file);
                        Sink::Sam(out, self.header.clone(), length)
                    }
                    None => bam_sink(file, &self.header)?,
                });
                Ok(Err(error))
            }
        }
    }

    /// Whether records can be given with the bytes they were read from: SAM text, or a BAM whose
    /// indexing bins are all computed.
    pub fn takes_encoded(&self) -> bool {
        self.takes_encoded
    }

    /// [`Self::write`] of a record as it was read, but for its fixed fields.
    pub fn write_as_read(&mut self, read: &mut AsRead) -> Result<(), Box<dyn std::error::Error>> {
        self.write_edited(read, &[])
    }

    /// [`Self::write`] of a record with the fixed fields `read.record` has and `edits` made on its
    /// tags in turn.
    pub fn write_edited(
        &mut self,
        read: &mut AsRead,
        edits: &[TagEdit],
    ) -> Result<(), Box<dyn std::error::Error>> {
        let Some(bytes) = read.bytes else {
            bam_edit::edit(read.record, edits);
            return self.write(read.record);
        };
        if self.takes_encoded {
            let mut edited = std::mem::take(&mut self.edited);
            edited.clear();
            let written = self.editor.write(bytes, read.record, edits, &mut edited);
            if written {
                self.check_order(read.record)?;
                let failed = match self.sink.as_mut().expect("open until finished") {
                    Sink::Bam(writer) => writer
                        .write_edited(&edited, read.record)
                        .err()
                        .map(|e| format!("{:?}", WriteError::Io(e))),
                    Sink::Sam(out, header, _) => {
                        let mut read = AsRead {
                            record: &mut *read.record,
                            bytes: Some(&edited),
                            group: None,
                            number: read.number,
                        };
                        self.line.clear();
                        if push_line(&mut self.line, header, &mut read) {
                            out.write_all(&self.line)?;
                            None
                        } else {
                            Some(NOT_SAM.to_string())
                        }
                    }
                    Sink::Cram(_) => unreachable!("it takes no encoded record"),
                    Sink::Pouring | Sink::Poured(..) => unreachable!("only more is poured"),
                };
                self.edited = edited;
                let Some(failed) = failed else {
                    return Ok(());
                };
                self.abandon();
                return Err(failed.into());
            }
            self.edited = edited;
        }
        let mut whole = read.take_whole();
        bam_edit::edit(&mut whole, edits);
        self.write(&whole)
    }

    /// Ends the run as a writer opened presorted does at a record that is not in its header's order.
    fn check_order(&mut self, record: &BamRecord) -> io::Result<()> {
        if let Some(mut checker) = self.checker.take() {
            let key = checker.key(record);
            if let Some(previous) = &checker.previous {
                if Checker::after(previous, &key) {
                    // `isSorted` has already made this record the previous one when the message
                    // asks for it, so both keys printed are this record's.
                    let message =
                        format!(
                        "Alignments added out of order in SAMFileWriterImpl.addAlignment for {}. \
                         Sort order is {}. Offending records are at [{}] and [{}]",
                        self.writer_name(),
                        if checker.queryname { "queryname" } else { "coordinate" },
                        checker.printed(&key),
                        checker.printed(&key)
                    );
                    // `addAlignment` throws before the record is written, out of a writer that is
                    // never closed.
                    self.leave_unclosed()?;
                    eprintln!(
                        "Exception in thread \"main\" java.lang.IllegalArgumentException: {message}"
                    );
                    std::process::exit(1);
                }
            }
            checker.previous = Some(key);
            self.checker = Some(checker);
        }
        Ok(())
    }

    /// Writes `record`; a record the format cannot carry ends the output as a failure leaves it,
    /// with the message the whole-file writer returned.
    pub fn write(&mut self, record: &BamRecord) -> Result<(), Box<dyn std::error::Error>> {
        self.check_order(record)?;
        let failed = match self.sink.as_mut().expect("open until finished") {
            Sink::Sam(out, header, _) => match crate::bam_stream::sam_line(header, record) {
                Some(line) => {
                    out.write_all(line.as_bytes())?;
                    out.write_all(b"\n")?;
                    return Ok(());
                }
                None => NOT_SAM.to_string(),
            },
            Sink::Bam(writer) => match writer.write_record(record) {
                Ok(()) => return Ok(()),
                Err(e) => format!("{e:?}"),
            },
            Sink::Cram(writer) => return Ok(writer.write(record.clone())?),
            Sink::Pouring | Sink::Poured(..) => unreachable!("only more is poured"),
        };
        self.abandon();
        Err(failed.into())
    }

    /// Writes the records of a sort into this output's order, on several threads where it is a file
    /// and there is more than a little of them. What [`Self::pour`] says of before and after holds.
    pub fn write_sorted(&mut self, mut sorted: Sorted) -> Result<(), Box<dyn std::error::Error>> {
        if !matches!(self.sink, Some(Sink::Cram(_))) {
            let parts = sorted.parts(false)?;
            let written = self.fill_pens(numbered(parts.len()), |_, at, pen| {
                let mut part = parts.part(at as usize).ok()?;
                while let Some(record) = part.next_encoded().ok()? {
                    pen.put_sorted(record).ok()?;
                }
                Some(())
            });
            if written? {
                return Ok(());
            }
        }
        while let Some(record) = sorted.next_encoded()? {
            self.write_encoded(record)?;
        }
        Ok(())
    }

    /// [`Self::write`] of the next record of a sort into this output's order.
    fn write_encoded(&mut self, record: Encoded) -> Result<(), Box<dyn std::error::Error>> {
        let Some(Sink::Bam(writer)) = &mut self.sink else {
            return self.write(&record.decoded()?);
        };
        if let Err(e) = writer.write(record) {
            self.abandon();
            return Err(format!("{:?}", WriteError::Io(e)).into());
        }
        Ok(())
    }

    /// Ends a failed run: the file removed, or left empty when the tool had opened it first.
    fn abandon(&mut self) {
        // The writer goes first, or what it still buffers would land in the emptied file.
        if self.sink.take().is_some() {
            if let Some(empty) = close(&self.path) {
                leave(&self.path, empty);
            }
        }
    }

    /// `getFilename()`: a BAM writer's absolute path as a URI, its links not resolved, and `null`
    /// for a SAM writer, which `SAMFileWriterFactory.makeSAMWriter` makes on a stream.
    /// shortcut: the URI is not percent-encoded; encode it once a path with a space matters.
    fn writer_name(&self) -> String {
        if matches!(self.sink, Some(Sink::Sam(..))) {
            return "null".to_string();
        }
        let absolute = std::path::absolute(&self.path)
            .map(|p| p.display().to_string())
            .unwrap_or_else(|_| self.path.clone());
        format!("file://{absolute}")
    }

    /// Ends a run that threw after the records written so far: the file as htsjdk's unclosed
    /// writer leaves it ([`java_writer`]), whatever the format.
    pub fn abandon_unclosed(mut self) -> io::Result<()> {
        self.leave_unclosed()
    }

    fn leave_unclosed(&mut self) -> io::Result<()> {
        close(&self.path);
        let sink = self.sink.take().expect("open until finished");
        if !goes_to_a_file(&self.path) {
            // What a pipe or a device was given cannot be cut.
            return Ok(());
        }
        match sink {
            Sink::Sam(out, _, header_len) => {
                cut_sam_on_disk(&out.into_inner().map_err(|e| e.into_error())?, header_len)
            }
            Sink::Poured(file, Some(header_len), _) => cut_sam_on_disk(&file, header_len),
            Sink::Bam(writer) => {
                writer.finish()?.0.flush()?;
                java_writer::cut_bam_on_disk(&self.path)
            }
            Sink::Poured(file, None, begun) => {
                begun.close(file)?;
                java_writer::cut_bam_on_disk(&self.path)
            }
            Sink::Pouring => unreachable!("it was abandoned"),
            // shortcut: the containers completed so far, all of them; `CRAMFileWriter`'s buffer
            // would hold back up to its last 128 KiB. Model it if a test reaches it.
            Sink::Cram(writer) => writer.leave_unclosed(),
        }
    }

    /// [`Self::finish`] with `CREATE_INDEX` from the command line, as a writer from Picard's
    /// default factory takes it: a CRAM is indexed, and a BAM when its header is coordinate.
    pub fn finish_create_index(self) -> Result<(), Box<dyn std::error::Error>> {
        let create_index = crate::cram_output::create_index_argument();
        let index_bam = create_index && self.coordinate;
        self.finish(create_index, index_bam)
    }

    /// Closes the output. A CRAM is indexed when `create_index` (`CREATE_INDEX`) is set, whatever
    /// its order, and a BAM when `index_bam` is: the tool decides whether its order asks for one.
    pub fn finish(
        mut self,
        create_index: bool,
        index_bam: bool,
    ) -> Result<(), Box<dyn std::error::Error>> {
        close(&self.path);
        match self.sink.take().expect("open until finished") {
            Sink::Sam(mut out, ..) => out.flush()?,
            Sink::Bam(writer) => {
                let (mut out, index) = writer.finish()?;
                out.flush()?;
                write_index(&self.path, index, index_bam)?;
            }
            Sink::Poured(_, Some(_), _) => {}
            Sink::Poured(file, None, begun) => {
                write_index(&self.path, begun.close(file)?, index_bam)?;
            }
            Sink::Pouring => unreachable!("it was abandoned"),
            Sink::Cram(writer) => return Ok(writer.finish(create_index)?),
        }
        Ok(crate::cram_output::write_digest(&self.path)?)
    }
}

impl Put for Output {
    fn put(&mut self, record: &BamRecord) -> Result<(), Box<dyn std::error::Error>> {
        self.write(record)
    }

    fn put_edited(
        &mut self,
        read: &mut AsRead,
        edits: &[TagEdit],
    ) -> Result<(), Box<dyn std::error::Error>> {
        self.write_edited(read, edits)
    }
}

/// A BAM to be written to `file`, which is empty. `SAMFileWriterFactory` builds the index while it
/// writes, for `CREATE_INDEX` and a coordinate header: its chunks end where the record ends, not
/// where the next block starts, as an index read back from the file would have them.
fn bam_sink(file: File, header: &SamHeader) -> io::Result<Sink> {
    let index = crate::cram_output::create_index_argument()
        && header.attributes.get("SO") == Some("coordinate");
    let writer = EncodedBamWriter::new(BufWriter::new(file), header, index)?;
    Ok(Sink::Bam(writer))
}

/// The index beside the BAM at `path`, where it is `wanted`: `built` as the BAM was written, or read
/// back from it, a block at a time, as for a tool that indexes one whose header is not coordinate.
fn write_index(
    path: &str,
    built: Option<Vec<u8>>,
    wanted: bool,
) -> Result<(), Box<dyn std::error::Error>> {
    if !wanted {
        return Ok(());
    }
    let index = match built {
        Some(index) => index,
        None => {
            let bam = io::BufReader::with_capacity(1 << 20, File::open(path)?);
            build_bam_index_from(bam).map_err(|e| format!("{e:?}"))?
        }
    };
    Ok(std::fs::write(index_path(path), index)?)
}

/// What is on disk of a SAM whose writer was not closed: its header and the buffers that were full.
fn cut_sam_on_disk(file: &File, header_len: usize) -> io::Result<()> {
    let records = file.metadata()?.len() as usize - header_len;
    let buffers = records / java_writer::BUFFER_SIZE * java_writer::BUFFER_SIZE;
    file.set_len((header_len + buffers) as u64)
}

impl Drop for Output {
    fn drop(&mut self) {
        self.abandon();
    }
}

/// What `CREATE_INDEX` and `CREATE_MD5_FILE` leave beside a BAM whose blocks were copied
/// (BamFileIoUtils.java:166, 205): the digest, and the index, read back from the file, unless
/// `BAMIndexer` refuses the header's order. A gathered BAM's index is [`index_path`], and a
/// reheadered one's has `.bai` after the whole name.
pub fn write_side_files(path: &str, index_path: &str) -> Result<(), Box<dyn std::error::Error>> {
    use crate::{bam_stream::header_only, cram_output, metrics_cli::sort_order};
    let taken = |header| matches!(sort_order(&header), "coordinate" | "unsorted");
    if cram_output::create_index_argument() && header_only(path).is_some_and(taken) {
        let bam = io::BufReader::with_capacity(1 << 20, File::open(path)?);
        let index = build_bam_index_from(bam).map_err(|e| format!("{e:?}"))?;
        std::fs::write(index_path, index)?;
    }
    Ok(cram_output::write_digest(path)?)
}

/// `BAMFileWriter.createBamIndex`: the `.bam` suffix is dropped, anything else is kept.
pub fn index_path(output: &str) -> String {
    match output.strip_suffix(".bam") {
        Some(stem) => format!("{stem}.bai"),
        None => format!("{output}.bai"),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use htsjdk_bam::sam_file::{read_sam, write_sam};

    const SAM: &str = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100\n\
                       r1\t0\tchr1\t5\t60\t4M\t*\t0\t0\tACGT\tIIII\n\
                       r2\t0\tchr1\t9\t60\t4M\t*\t0\t0\tACGT\tIIII\n";

    fn scratch(name: &str) -> String {
        let dir = std::env::temp_dir().join(format!("stream_output_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        dir.join(name).display().to_string()
    }

    /// The words of htsjdk 5.0.0's `IOUtil.assertFileIsReadable` and `assertFileIsWritable`.
    #[test]
    fn a_file_is_refused_in_htsjdks_words() {
        let file = scratch("here.txt");
        std::fs::write(&file, "").unwrap();
        let dir = file.strip_suffix("/here.txt").unwrap();
        assert_eq!(check_file_is_readable(&file), Ok(()));
        assert_eq!(
            check_file_is_readable(&format!("{dir}/gone")).unwrap_err(),
            format!(
                "htsjdk.samtools.SAMException: Cannot read non-existent file: file://{dir}/gone"
            )
        );
        // `Path.toUri()` keeps a `.` component, as RevertSamTest.testNoRgInfoOutputByRg prints it.
        assert_eq!(
            check_file_is_readable(&format!("{dir}/.//gone")).unwrap_err(),
            format!(
                "htsjdk.samtools.SAMException: Cannot read non-existent file: file://{dir}/./gone"
            )
        );
        assert_eq!(
            check_file_is_readable(dir).unwrap_err(),
            format!("htsjdk.samtools.SAMException: Cannot read file because it is a directory: file://{dir}/")
        );
        assert_eq!(check_file_is_writable(&file), Ok(()));
        assert_eq!(check_file_is_writable(&format!("{dir}/new")), Ok(()));
        for (path, message) in [
            (
                dir.to_string(),
                "Cannot write file because it is a directory: {}",
            ),
            (
                format!("{dir}/no/f"),
                "Cannot write file: {}. Neither file nor parent directory exist.",
            ),
            (
                format!("{file}/f"),
                "Cannot write file: {}. File does not exist and parent is not a directory.",
            ),
        ] {
            assert_eq!(
                check_file_is_writable(&path).unwrap_err(),
                format!(
                    "htsjdk.samtools.SAMException: {}",
                    message.replace("{}", &path)
                )
            );
        }
    }

    #[test]
    fn a_finished_sam_is_the_whole_file_writers() {
        let (header, records) = read_sam(SAM).unwrap();
        let path = scratch("whole.sam");
        let mut out = Output::create(&path, &header, false).unwrap();
        for record in &records {
            out.write(record).unwrap();
        }
        out.finish(false, false).unwrap();
        assert_eq!(
            std::fs::read_to_string(&path).unwrap(),
            write_sam(&header, &records).unwrap()
        );
    }

    #[test]
    fn a_dropped_output_is_removed_or_emptied() {
        let (header, records) = read_sam(SAM).unwrap();
        let link = scratch("link.bam");
        std::os::unix::fs::symlink(scratch("far.bam"), &link).unwrap();
        for (opened_first, name) in [
            (false, "dropped.bam"),
            (true, "emptied.bam"),
            (false, "link.bam"),
        ] {
            let path = scratch(name);
            let mut out = Output::create(&path, &header, opened_first).unwrap();
            out.write(&records[0]).unwrap();
            drop(out);
            match name {
                "dropped.bam" => assert!(!std::path::Path::new(&path).exists()),
                _ => assert_eq!(std::fs::metadata(&path).unwrap().len(), 0),
            }
        }
        assert!(std::fs::symlink_metadata(link).unwrap().is_symlink());
    }

    #[test]
    fn an_unclosed_sam_keeps_its_header() {
        let (header, records) = read_sam(SAM).unwrap();
        let path = scratch("unclosed.sam");
        let mut out = Output::create(&path, &header, false).unwrap();
        out.write(&records[0]).unwrap();
        out.abandon_unclosed().unwrap();
        assert_eq!(
            std::fs::read_to_string(&path).unwrap(),
            header.encode_replacing_version()
        );
    }

    /// The file, the index beside it and what the tool counted are the same whether the records of a
    /// BAM are poured on several threads or in turn. That the refusal of one out of order is, which
    /// ends the process, is for `tests/shared_out.rs`.
    #[test]
    fn what_is_poured_is_what_is_written_in_turn() {
        let input = scratch("to_pour.bam");
        let head = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:9000000\n";
        crate::bam_pieces::tests::write_bam(&input, head, |i, bases, qualities| {
            let (start, length) = (1 + i * 200, bases.len());
            let place = format!("0\tchr1\t{start}\t60\t{length}M\t*\t0\t0");
            format!("r{i}\t{place}\t{bases}\t{qualities}\tNM:i:1\n")
        });
        let (header, _) = read_sam(head).unwrap();

        let poured = |name: &str, in_any_order: bool| {
            let path = scratch(name);
            let mut out = Output::create(&path, &header, false).unwrap();
            if name.ends_with(".bam") {
                let file = BufWriter::new(File::create(&path).unwrap());
                let writer = EncodedBamWriter::new(file, &header, true).unwrap();
                out.sink = Some(Sink::Bam(writer));
            }
            let records = crate::bam_stream::Input::open(&input)
                .unwrap()
                .into_parts()
                .1;
            let parts = out.pour(records, in_any_order, 0, |count, read, out| {
                *count += 1;
                match read.number {
                    n if n % 7 == 0 => Ok(()),
                    n if n % 5 == 0 => out.put(&read.take_whole()),
                    _ => {
                        read.record.flags |= 0x400;
                        out.put_edited(read, &[(htsjdk_bam::tag::Tag::new(b"NM"), None)])
                    }
                }
            });
            let shared = matches!(out.sink, Some(Sink::Poured(..)));
            assert_eq!(shared, in_any_order);
            let count: u64 = parts.unwrap().iter().sum();
            out.finish(false, true).unwrap();
            let index = std::fs::read(index_path(&path)).unwrap_or_default();
            (count, std::fs::read(&path).unwrap(), index)
        };
        for name in ["poured.bam", "poured.sam"] {
            let in_turn = poured(name, false);
            assert_eq!(in_turn.0, 30_000);
            assert!(in_turn == poured(name, true), "{name}");
        }
    }

    /// What is poured in two goes is the file, and its index, that the records written in turn make.
    #[test]
    fn what_is_poured_goes_on_from_what_was() {
        let mut sam = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:900000\n".to_string();
        for i in 0..9_000 {
            let start = 1 + 31 * i;
            sam += &format!("r{i}\t0\tchr1\t{start}\t60\t4M\t*\t0\t0\tACGT\tIIII\n");
        }
        let (header, records) = read_sam(&sam).unwrap();
        for name in ["two_goes.bam", "two_goes.sam"] {
            let [in_turn, poured] = [false, true].map(|pour| {
                let path = scratch(name);
                let mut out = Output::create(&path, &header, false).unwrap();
                if name.ends_with(".bam") {
                    let file = BufWriter::new(File::create(&path).unwrap());
                    let writer = EncodedBamWriter::new(file, &header, true).unwrap();
                    out.sink = Some(Sink::Bam(writer));
                }
                let (first, second) = records.split_at(4_321);
                for records in [first, second] {
                    if pour {
                        let pieces: Vec<&[BamRecord]> = records.chunks(100).collect();
                        let filled = out.fill(numbered(pieces.len()), |_, at, out| {
                            let mut records = pieces[at as usize].iter();
                            records.try_for_each(|record| out.put(record).ok())
                        });
                        assert!(filled.unwrap());
                    } else {
                        records.iter().for_each(|record| out.write(record).unwrap());
                    }
                }
                out.finish(false, true).unwrap();
                let index = std::fs::read(index_path(&path)).unwrap_or_default();
                (std::fs::read(&path).unwrap(), index)
            });
            assert!(in_turn == poured, "{name}");
        }
    }

    /// `SAMTextWriter` encodes the header with `keepExistingVersionNumber = false`: a `VN:1.0`
    /// input comes out as `VN:1.6`, as CleanSamTest's outputs do.
    #[test]
    fn a_sam_gets_the_current_version() {
        let (header, _) = read_sam(&SAM.replace("VN:1.6", "VN:1.0")).unwrap();
        let path = scratch("version.sam");
        Output::create(&path, &header, false)
            .unwrap()
            .finish(false, false)
            .unwrap();
        assert!(std::fs::read_to_string(&path)
            .unwrap()
            .starts_with("@HD\tVN:1.6\tSO:coordinate\n"));
    }
}
