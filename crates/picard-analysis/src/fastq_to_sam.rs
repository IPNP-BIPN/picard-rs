//! `FastqToSam`, the unpaired default path.
//!
//! Ports `picard.sam.FastqToSam.createSamFileHeader`, `createSamRecord`, and `doUnpaired` at tag
//! 3.4.0, for **a single FASTQ input with default options** written as SAM. The counterpart to
//! `SamToFastq`, and the other half of the FASTQ round trip at the tool level.
//!
//! Two things make the whole SAM output comparable raw, with no canonicalization. First,
//! `createSamFileHeader` builds the header by hand with only an `@HD` and one `@RG`, and adds **no
//! `@PG`**, so there is no command line to strip. Second, the header carries no timestamp. What is
//! left is exact: `@HD VN:1.6 SO:queryname`, then `@RG ID:<rg> SM:<sample>`, then the reads.
//!
//! Each read becomes an **unmapped** record whose name is the FASTQ header cleaned by
//! `getSamReadNameFromFastqHeader`, whose bases and Standard-format qualities are decoded from the
//! record, and which carries the `RG` tag. The reads are then **queryname-sorted** (the default
//! `SORT_ORDER`), which is why this waited on `SAMRecordQueryNameComparator`.
//!
//! Only the unpaired, Standard-quality path is claimed. Paired input (two FASTQs), the Solexa and
//! Illumina quality formats, and the other read-group and sort-order options are separate surfaces.

use htsjdk_bam::fastq::{
    as_sam_record, get_sam_read_name_from_fastq_header, parse_fastq, FastqError, FastqReader,
    FastqRecord,
};
use htsjdk_bam::header::{ReadGroup, SamHeader};
use htsjdk_bam::query_name;
use htsjdk_bam::record::BamRecord;
use htsjdk_bam::sam_file::write_sam;
use htsjdk_bam::tag::{Tag, TagValue, Tags};

/// The options that gate the unpaired path.
#[derive(Debug, Clone)]
pub struct Options {
    /// `READ_GROUP_NAME`, default `"A"`.
    pub read_group_name: String,
    /// `SAMPLE_NAME` (required, no default).
    pub sample_name: String,
    /// `SORT_ORDER`, `queryname` by default. It is written into the header AND it decides the
    /// order: the writer is given the header's order, so asking for coordinate on a file of
    /// unmapped reads keeps them in the order the FASTQ had them.
    pub sort_order: String,
}

impl Options {
    pub fn new(sample_name: &str) -> Self {
        Options {
            read_group_name: "A".to_string(),
            sample_name: sample_name.to_string(),
            sort_order: "queryname".to_string(),
        }
    }
}

/// `createSamFileHeader`: an `@HD` with `SO:queryname` and a single `@RG`, nothing else.
fn build_header(read_group_name: &str, sample_name: &str) -> SamHeader {
    let mut header = SamHeader::new();
    header.set_sort_order("queryname");
    let mut rg = ReadGroup::new(read_group_name);
    rg.attributes.set("SM", sample_name);
    header.read_groups.push(rg);
    header
}

/// `doUnpaired`: convert every FASTQ read to an unmapped record, queryname-sort, and write SAM.
///
/// Blank-line skipping is off (`ALLOW_AND_IGNORE_EMPTY_LINES` defaults false), matching the reader
/// FastqToSam constructs.
pub fn fastq_to_sam_unpaired(fastq_text: &str, opts: &Options) -> Result<String, FastqError> {
    let (header, records) = fastq_to_records_unpaired(fastq_text, opts)?;
    Ok(write_sam(&header, &records).expect("unmapped records always encode as SAM text"))
}

/// `doUnpaired` up to the write: the header and the queryname-sorted unmapped records. Shared by the
/// SAM and BAM renderers so they cannot drift.
fn fastq_to_records_unpaired(
    fastq_text: &str,
    opts: &Options,
) -> Result<(SamHeader, Vec<BamRecord>), FastqError> {
    let mut header = build_header(&opts.read_group_name, &opts.sample_name);
    header.set_sort_order(&opts.sort_order);

    use rayon::prelude::*;
    // Converting each FASTQ record to an unmapped SAM record is independent; the parallel map's
    // `collect` preserves order, so the pre-sort record list is identical to the serial one
    // (decision 0006). The queryname sort below then imposes the final order.
    let mut records: Vec<BamRecord> = parse_fastq(fastq_text, false)?
        .par_iter()
        .map(|frec| {
            // createSamRecord: asSAMRecord gives the unmapped read (name cleaned, bases, quals);
            // FastqToSam then tags it with the read group.
            let mut rec = as_sam_record(frec);
            rec.tags
                .insert(Tag::new(b"RG"), TagValue::Str(opts.read_group_name.clone()));
            rec
        })
        .collect();

    // The writer sorts by whatever the header says. Every record here is unmapped, so a
    // coordinate sort has nothing to order by and the FASTQ's own order survives.
    if opts.sort_order == "queryname" {
        records.sort_by(query_name::compare);
    }
    Ok((header, records))
}

/// `FastqToSam` `doUnpaired` for **BAM** output: the same unmapped, queryname-sorted records written
/// through htsjdk-rs's byte-identical `BamWriter`. FastqToSam adds no `@PG`, so byte-identity to
/// Picard with `USE_JDK_DEFLATER=true` follows transitively (the records are those the SAM path
/// already reproduces, and `BamWriter` is oracle-gated over arbitrary records).
pub fn fastq_to_sam_unpaired_to_bam(
    fastq_text: &str,
    opts: &Options,
) -> Result<Vec<u8>, FastqError> {
    let (header, records) = fastq_to_records_unpaired(fastq_text, opts)?;
    let mut w =
        crate::output::bam_writer(Vec::new(), &header).expect("in-memory BAM writer never fails");
    for rec in &records {
        w.write(rec).expect("unmapped record re-encodes as BAM");
    }
    Ok(w.finish().expect("finish never fails on a Vec"))
}

/// Every `FastqToSam` argument that decides an output byte, for [`fastq_to_bam_full`].
#[derive(Debug, Clone)]
pub struct FullOptions {
    pub read_group_name: String,
    pub sample_name: String,
    pub sort_order: String,
    pub library_name: Option<String>,
    pub platform: Option<String>,
    pub platform_unit: Option<String>,
    pub sequencing_center: Option<String>,
    pub predicted_insert_size: Option<i32>,
    pub description: Option<String>,
    /// `RUN_DATE`, already in the form `Iso8601Date.toString` writes.
    pub run_date: Option<String>,
    pub platform_model: Option<String>,
    pub program_group: Option<String>,
    pub comments: Vec<String>,
    pub min_q: i32,
    pub max_q: i32,
    /// `Standard`, `Illumina` or `Solexa`: the encoding the qualities are read in.
    pub quality_format: String,
    pub allow_and_ignore_empty_lines: bool,
}

/// `createSamFileHeader`: the read group's fields in setter order, then the comments.
pub fn full_header(opts: &FullOptions) -> SamHeader {
    let mut header = build_header(&opts.read_group_name, &opts.sample_name);
    let group = &mut header.read_groups[0];
    let optional = [
        ("LB", opts.library_name.clone()),
        ("PL", opts.platform.clone()),
        ("PU", opts.platform_unit.clone()),
        ("CN", opts.sequencing_center.clone()),
        ("PI", opts.predicted_insert_size.map(|v| v.to_string())),
        ("DS", opts.description.clone()),
        ("DT", opts.run_date.clone()),
        ("PM", opts.platform_model.clone()),
        ("PG", opts.program_group.clone()),
    ];
    for (tag, value) in optional {
        if let Some(value) = value {
            group.attributes.set(tag, &value);
        }
    }
    for comment in &opts.comments {
        header.comments.push(if comment.starts_with("@CO\t") {
            comment.clone()
        } else {
            format!("@CO\t{comment}")
        });
    }
    header.set_sort_order(&opts.sort_order);
    header
}

/// `convertQuality`: the quality characters as Phred values, in the encoding they were read in, over
/// `qualities`.
fn convert_quality(text: &[u8], format: &str, qualities: &mut Vec<u8>) {
    qualities.clear();
    match format {
        "Illumina" => qualities.extend(text.iter().map(|q| q.wrapping_sub(64))),
        "Solexa" => qualities.extend(text.iter().map(|&q| {
            // `SolexaQualityConverter`: below the addend a quality is zero, above it the log-odds
            // conversion, rounded.
            if q < 64 {
                return 0;
            }
            let solexa = (q as f64 - 64.0) / 10.0;
            (10.0 * jmath::math::log10(1.0 + jmath::strict_math::pow(10.0, solexa))).round() as u8
        })),
        _ => qualities.extend(text.iter().map(|q| q.wrapping_sub(33))),
    }
}

/// `createSamRecord`, for the records of one run.
pub(crate) struct Maker<'a> {
    opts: &'a FullOptions,
    /// Every record's tags, as they are read back: a copy of those is a copy of their bytes.
    tags: Tags,
}

impl<'a> Maker<'a> {
    pub fn new(opts: &'a FullOptions) -> Maker<'a> {
        let mut group = BamRecord::default();
        let id = TagValue::Str(opts.read_group_name.clone());
        group.tags.insert(Tag::new(b"RG"), id);
        let read_back = (group.encode().ok()).and_then(|bytes| BamRecord::decode(&bytes).ok()?);
        Maker {
            opts,
            tags: read_back.map_or(group.tags, |(record, _)| record.tags),
        }
    }

    /// A record for [`Self::make`] to go over.
    pub fn blank(&self) -> BamRecord {
        BamRecord {
            tags: self.tags.clone(),
            ..Default::default()
        }
    }

    /// Makes `record`, which was [`Self::blank`] once, that of a read; or gives the first quality
    /// that is out of range.
    pub fn make(
        &self,
        (bases, qualities): (&str, &str),
        name: &str,
        flags: u16,
        record: &mut BamRecord,
    ) -> Result<(), u8> {
        let made = &mut record.base_qualities;
        convert_quality(qualities.as_bytes(), &self.opts.quality_format, made);
        let refused = |q: u8| i32::from(q) < self.opts.min_q || i32::from(q) > self.opts.max_q;
        if crate::base_class::any(made, refused) {
            let first = made.iter().find(|&&q| refused(q));
            return Err(first.copied().unwrap_or_default());
        }
        record.read_name.clear();
        record.read_name.push_str(name);
        record.flags = flags;
        // `SAMRecord.setReadString` keeps them as `SAMUtils.normalizeBases` makes them.
        record.read_bases.clear();
        let normal = bases.bytes().map(|base| match base.to_ascii_uppercase() {
            b'.' => b'N',
            upper => upper,
        });
        record.read_bases.extend(normal);
        Ok(())
    }
}

/// `doPaired`'s checks of the names of a pair: the one both go by, or the throwable.
pub(crate) fn pair_name<'n>(name1: &'n str, name2: &str) -> Result<&'n str, String> {
    if name1.is_empty() || name2.is_empty() {
        return Err("picard.PicardException: Pair read name cannot be empty".to_string());
    }
    let ((base1, num1), (base2, num2)) = (read_name_tokens(name1), read_name_tokens(name2));
    if base1 != base2 {
        return Err(format!(
            "picard.PicardException: In paired mode, read name 1 ({base1}) does not match read name 2 ({base2})"
        ));
    }
    if num1.is_some() != num2.is_some()
        || num1.is_some_and(|n| n != "1")
        || num2.is_some_and(|n| n != "2")
    {
        return Err(format!(
            "picard.PicardException: the pair numbers of {name1} and {name2} do not read 1 and 2"
        ));
    }
    Ok(base1)
}

/// `getReadNameTokens`: the name and, when it ends in `/1` or `/2`, that number.
fn read_name_tokens(name: &str) -> (&str, Option<&str>) {
    match name.rfind('/') {
        Some(idx) if matches!(&name[idx + 1..], "1" | "2") => {
            (&name[..idx], Some(&name[idx + 1..]))
        }
        _ => (name, None),
    }
}

/// `doUnpaired` or `doPaired`, from the FASTQ text to the BAM the writer produces. An `Err` is a
/// Java throwable, class and message.
pub fn fastq_to_bam_full(
    fastq1: &str,
    fastq2: Option<&str>,
    opts: &FullOptions,
) -> Result<Vec<u8>, String> {
    let header = full_header(opts);
    let fastq1 = FastqSource::Text(fastq1.to_string());
    let fastq2 = fastq2.map(|text| FastqSource::Text(text.to_string()));
    let mut records =
        fastq_records(&fastq1, fastq2.as_ref(), opts)?.collect::<Result<Vec<_>, _>>()?;
    if opts.sort_order == "queryname" {
        records.sort_by(query_name::compare);
    }
    let mut w =
        crate::output::bam_writer(Vec::new(), &header).expect("in-memory BAM writer never fails");
    for rec in &records {
        w.write(rec).expect("unmapped record re-encodes as BAM");
    }
    Ok(w.finish().expect("finish never fails on a Vec"))
}

/// The exception `FastqReader.error` throws for `error`, raised while reading the record that
/// starts at `line` (htsjdk counts four lines a record, skipped blank lines aside). Picard opens
/// its readers with no `File`, so the message ends `in fastq ` and a space.
pub fn fastq_exception(error: &FastqError, line: usize) -> String {
    // shortcut: htsjdk-rs's checkLine names the line kinds by their enum constants, not by
    // `LineType.toString`; drop the renaming once htsjdk-rs prints the printable names.
    let message = error
        .0
        .replace("SequenceLine", "Sequence Line")
        .replace("QualityHeader", "Quality Header")
        .replace("QualityLine", "Quality Line");
    format!("htsjdk.samtools.SAMException: {message} at line {line} in fastq ")
}

/// `htsjdk.samtools.fastq.FastqReader` as Picard drives it: the constructor and every `next()`
/// read one record ahead, so a malformed record throws when the record before it is taken.
pub struct ReadAhead<'a> {
    reader: FastqReader<'a>,
    read: usize,
    next: Option<FastqRecord>,
}

impl<'a> ReadAhead<'a> {
    /// The constructor, which reads the first record.
    pub fn open(text: &'a str, skip_blank_lines: bool) -> Result<Self, String> {
        let mut reader = ReadAhead {
            reader: FastqReader::new(text, skip_blank_lines),
            read: 0,
            next: None,
        };
        reader.advance()?;
        Ok(reader)
    }

    fn advance(&mut self) -> Result<(), String> {
        let line = 1 + 4 * self.read;
        self.next = self
            .reader
            .next_record()
            .map_err(|e| fastq_exception(&e, line))?;
        self.read += usize::from(self.next.is_some());
        Ok(())
    }

    pub fn has_next(&self) -> bool {
        self.next.is_some()
    }

    /// `next()`: the record read ahead, once the one after it is read.
    pub fn next_record(&mut self) -> Result<FastqRecord, String> {
        let record = self.next.take().expect("next() called when !hasNext()");
        self.advance()?;
        Ok(record)
    }
}

/// `QualityEncodingDetector.DEFAULT_MAX_RECORDS_TO_ITERATE`.
pub const MAX_RECORDS_TO_ITERATE: usize = 10_000;

/// `FastqToSam.determineQualityFormat`: the quality characters of the first 10000 records, the
/// readers taken in turn, and `generateBestGuess(FASTQ, expected)` over them. A record the
/// readers throw on in that window is thrown from here.
pub fn determine_quality_format(
    readers: Vec<ReadAhead<'_>>,
    expected: Option<&str>,
) -> Result<&'static str, String> {
    let mut queue: std::collections::VecDeque<_> = readers.into();
    let mut seen = [false; 256];
    let mut count = 0;
    loop {
        while queue.front().is_some_and(|r| !r.has_next()) {
            queue.pop_front();
        }
        let Some(mut reader) = queue.pop_front() else {
            break;
        };
        if count == MAX_RECORDS_TO_ITERATE {
            break;
        }
        count += 1;
        let record = reader.next_record()?;
        for &b in record.quality_string.as_deref().unwrap_or("").as_bytes() {
            seen[usize::from(b)] = true;
        }
        queue.push_back(reader);
    }
    best_guess(&seen, expected)
}

/// `generateCandidateQualities` and `generateBestGuess` for a FASTQ, over the set of quality
/// characters seen.
fn best_guess(seen: &[bool; 256], expected: Option<&str>) -> Result<&'static str, String> {
    let exception = |m: &str| format!("htsjdk.samtools.SAMException: {m}");
    if !seen.iter().any(|&s| s) {
        return Err(exception(
            "Cannot determine candidate qualities: no qualities found.",
        ));
    }
    // `QualityScheme`, in `FastqQualityFormat`'s order: the ASCII range every quality must fall
    // in, and the range at least one must fall in when that is checked.
    type Range = std::ops::RangeInclusive<usize>;
    let schemes: [(&'static str, Range, Option<Range>); 3] = [
        ("Solexa", 59..=126, None),
        ("Illumina", 64..=126, None),
        ("Standard", 33..=126, Some(33..=58)),
    ];
    let candidates = |check_expected: bool| -> Vec<&'static str> {
        schemes
            .iter()
            .filter(|(_, range, wanted)| {
                (0..256).all(|q| !seen[q] || range.contains(&q))
                    && !(check_expected
                        && wanted.as_ref().is_some_and(|w| !w.clone().any(|q| seen[q])))
            })
            .map(|(name, ..)| *name)
            .collect()
    };
    if let Some(expected) = expected {
        return candidates(false)
            .into_iter()
            .find(|c| *c == expected)
            .ok_or_else(|| {
                exception(&format!(
                    "The quality values do not fall in the range appropriate for the expected \
                     quality of {expected}."
                ))
            });
    }
    match candidates(true).as_slice() {
        [one] => Ok(one),
        // {Solexa, Illumina} and, for a FASTQ, {Illumina, Standard} are Illumina.
        ["Solexa", "Illumina"] | ["Illumina", "Standard"] => Ok("Illumina"),
        ["Solexa", "Standard"] => Ok("Standard"),
        [] => Err(exception(
            "The quality format cannot be determined: all formats were excluded.",
        )),
        _ => Err(exception(
            "The quality format cannot be determined: no formats were excluded.",
        )),
    }
}

/// `IOUtil.openFileForBufferedReading`: a `.gz`, `.gzip` or `.bfq` name is gunzipped.
pub fn read_fastq(path: &str) -> std::io::Result<String> {
    use std::io::Read;
    let file = std::fs::File::open(path)?;
    let mut text = String::new();
    if [".gz", ".gzip", ".bfq"].iter().any(|e| path.ends_with(e)) {
        flate2::read::MultiGzDecoder::new(file).read_to_string(&mut text)?;
    } else {
        std::io::BufReader::new(file).read_to_string(&mut text)?;
    }
    Ok(text)
}

/// The opened FASTQ or FASTA, gunzipped when its name says so, as [`read_fastq`] reads it.
pub fn open_fastq(path: &str) -> std::io::Result<Box<dyn std::io::BufRead + Send>> {
    let file = std::fs::File::open(path)?;
    Ok(
        if [".gz", ".gzip", ".bfq"].iter().any(|e| path.ends_with(e)) {
            Box::new(std::io::BufReader::with_capacity(
                1 << 20,
                flate2::read::MultiGzDecoder::new(file),
            ))
        } else {
            Box::new(std::io::BufReader::with_capacity(1 << 20, file))
        },
    )
}

/// Up to `lines` lines of `reader`, each with its line end, as one string; empty at the end.
fn read_lines(reader: &mut dyn std::io::BufRead, lines: usize) -> std::io::Result<String> {
    let mut text = String::new();
    for _ in 0..lines {
        if reader.read_line(&mut text)? == 0 {
            break;
        }
    }
    Ok(text)
}

/// The four lines a record is read from, reused.
#[derive(Default)]
struct FourLines {
    text: String,
}

impl FourLines {
    /// The next record of `reader`, as a `FastqReader` that skips no line has it.
    fn read(
        &mut self,
        reader: &mut dyn std::io::BufRead,
    ) -> std::io::Result<Result<Option<FastqRecord>, FastqError>> {
        let text = &mut self.text;
        text.clear();
        let mut ends = [0; 4];
        for end in &mut ends {
            reader.read_line(text)?;
            *end = text.len();
        }
        let Some(plain) = plain(text, 0, ends) else {
            return Ok(FastqReader::new(text, false).next_record());
        };
        Ok(Ok(Some(FastqRecord {
            read_name: Some(plain.name.to_string()),
            read_string: Some(plain.bases.to_string()),
            quality_header: Some(plain.quality_header.to_string()),
            quality_string: Some(plain.qualities.to_string()),
        })))
    }
}

/// The four lines of a record, less what begins two of them.
pub(crate) struct Plain<'t> {
    pub name: &'t str,
    pub bases: &'t str,
    quality_header: &'t str,
    pub qualities: &'t str,
}

/// The record of the four lines of `text` that begin at `from` and end at `ends`, where there is
/// nothing to refuse in them.
pub(crate) fn plain(text: &str, from: usize, ends: [usize; 4]) -> Option<Plain<'_>> {
    let line = |from: usize, to: usize| {
        let line = text[from..to].strip_suffix('\n')?;
        Some(line.strip_suffix('\r').unwrap_or(line))
    };
    let name = line(from, ends[0])?.strip_prefix('@')?;
    let bases = line(ends[0], ends[1])?;
    let quality_header = line(ends[1], ends[2])?.strip_prefix('+')?;
    let qualities = line(ends[2], ends[3])?;
    // A line that begins so is not blank.
    let begins = |line: &str| line.bytes().next().is_some_and(|b| b.is_ascii_graphic());
    let whole = begins(bases) && begins(qualities) && bases.len() == qualities.len();
    whole.then_some(Plain {
        name,
        bases,
        quality_header,
        qualities,
    })
}

/// `htsjdk.samtools.fastq.FastqReader` as Picard drives it, over a [`FastqSource`]: every `next()`
/// reads one record ahead, so a record that is refused is thrown when the one before it is taken.
struct Reader<'a> {
    records: Box<dyn Iterator<Item = Result<FastqRecord, FastqError>> + 'a>,
    read: usize,
    next: Option<FastqRecord>,
}

impl<'a> Reader<'a> {
    fn open(source: &'a FastqSource, skip_blank_lines: bool) -> Result<Self, String> {
        let mut reader = Reader {
            records: source.records(skip_blank_lines),
            read: 0,
            next: None,
        };
        reader.next()?;
        Ok(reader)
    }

    fn has_next(&self) -> bool {
        self.next.is_some()
    }

    fn next(&mut self) -> Result<Option<FastqRecord>, String> {
        let ahead = (self.records.next().transpose())
            .map_err(|e| fastq_exception(&e, 1 + 4 * self.read))?;
        self.read += usize::from(ahead.is_some());
        Ok(std::mem::replace(&mut self.next, ahead))
    }
}

/// The records of a FASTQ: from the text held whole, or from the file, four lines at a time.
///
/// Those parse as the records of the whole text do, because every record is exactly four lines
/// when blank lines are not skipped; when they are, the text is held whole.
pub enum FastqSource {
    Text(String),
    File(String),
}

impl FastqSource {
    /// The text of the first `records` four-line records and the line after, as [`read_fastq`]
    /// would have begun it: enough for a [`ReadAhead`] to read `records` and know what follows.
    pub fn head(&self, records: usize) -> std::io::Result<std::borrow::Cow<'_, str>> {
        Ok(match self {
            FastqSource::Text(text) => std::borrow::Cow::Borrowed(text),
            FastqSource::File(path) => {
                std::borrow::Cow::Owned(read_lines(&mut *open_fastq(path)?, 4 * records + 1)?)
            }
        })
    }

    /// The `FastqReader` records, in order, ending at the first it refuses.
    fn records<'a>(
        &'a self,
        skip_blank_lines: bool,
    ) -> Box<dyn Iterator<Item = Result<FastqRecord, FastqError>> + 'a> {
        match self {
            FastqSource::Text(text) => {
                let mut reader = FastqReader::new(text, skip_blank_lines);
                let mut refused = false;
                Box::new(std::iter::from_fn(move || {
                    let next = (!refused).then(|| reader.next_record().transpose())??;
                    refused = next.is_err();
                    Some(next)
                }))
            }
            FastqSource::File(path) => {
                let mut file = Some(open_fastq(path));
                let mut lines = FourLines::default();
                Box::new(std::iter::from_fn(move || {
                    let mut reader = match file.take()? {
                        Ok(reader) => reader,
                        Err(e) => return Some(Err(FastqError(e.to_string()))),
                    };
                    let record = match lines.read(&mut *reader) {
                        Ok(record) => record.transpose()?,
                        Err(e) => Err(FastqError(e.to_string())),
                    };
                    if record.is_ok() {
                        file = Some(Ok(reader));
                    }
                    Some(record)
                }))
            }
        }
    }
}

/// [`fastq_to_bam_full`]'s records in the order the FASTQs give them, built one at a time up to
/// what the first throwable they meet is thrown for: a record that is refused, or, as the record
/// before it is taken, one that does not parse.
pub fn fastq_records<'a>(
    fastq1: &'a FastqSource,
    fastq2: Option<&'a FastqSource>,
    opts: &'a FullOptions,
) -> Result<impl Iterator<Item = Result<BamRecord, String>> + 'a, String> {
    let skip = opts.allow_and_ignore_empty_lines;
    let mut reader1 = Reader::open(fastq1, skip)?;
    let mut reader2 = fastq2
        .map(|fastq2| Reader::open(fastq2, skip))
        .transpose()?;
    let maker = Maker::new(opts);
    let make = move |read: FastqRecord, name: &str, flags: u16| -> Result<BamRecord, String> {
        let text = |line: &Option<String>| line.clone().unwrap_or_default();
        let (bases, qualities) = (text(&read.read_string), text(&read.quality_string));
        let mut record = maker.blank();
        let made = maker.make((&bases, &qualities), name, flags, &mut record);
        made.map(|()| record).map_err(|q| {
            format!(
                "picard.PicardException: Base quality {q} is not in the range {}..{} for read {}",
                opts.min_q,
                opts.max_q,
                read.read_name.unwrap_or_default()
            )
        })
    };
    let name_of = |read: &FastqRecord| {
        get_sam_read_name_from_fastq_header(read.read_name.as_deref().unwrap_or(""))
    };
    // The second of a pair, for after the first.
    let mut second: Option<(FastqRecord, String)> = None;
    let mut next = move || -> Result<Option<BamRecord>, String> {
        if let Some((read, name)) = second.take() {
            return make(read, &name, 0x1 | 0x4 | 0x8 | 0x80).map(Some);
        }
        let Some(reader2) = &mut reader2 else {
            let Some(read) = reader1.next()? else {
                return Ok(None);
            };
            let name = name_of(&read);
            return make(read, &name, 0x4).map(Some);
        };
        if !reader1.has_next() || !reader2.has_next() {
            if reader1.has_next() || reader2.has_next() {
                return Err(
                    "picard.PicardException: Input paired fastq files must be the same length"
                        .to_string(),
                );
            }
            return Ok(None);
        }
        let (Some(read1), Some(read2)) = (reader1.next()?, reader2.next()?) else {
            unreachable!("both have a next");
        };
        let (name1, name2) = (name_of(&read1), name_of(&read2));
        let name = pair_name(&name1, &name2)?;
        second = Some((read2, name.to_string()));
        make(read1, name, 0x1 | 0x4 | 0x8 | 0x40).map(Some)
    };
    Ok(std::iter::from_fn(move || next().transpose()))
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;

    pub fn options() -> FullOptions {
        FullOptions {
            read_group_name: "A".into(),
            sample_name: "s".into(),
            sort_order: "queryname".into(),
            library_name: None,
            platform: None,
            platform_unit: None,
            sequencing_center: None,
            predicted_insert_size: None,
            description: None,
            run_date: None,
            platform_model: None,
            program_group: None,
            comments: Vec::new(),
            min_q: 0,
            max_q: 93,
            quality_format: "Standard".into(),
            allow_and_ignore_empty_lines: false,
        }
    }

    /// Picard 3.5.0 writes the read of `@a/1\nacgtnRYK.\n+\nIIIIIIIII\n` as `ACGTNRYKN`.
    #[test]
    fn the_bases_are_those_picard_keeps() {
        let text = "@a/1\nacgtnRYK.\n+\nIIIIIIIII\n";
        let fastq = FastqSource::Text(text.to_string());
        let options = options();
        let mut records = fastq_records(&fastq, None, &options).unwrap();
        let record = records.next().unwrap().unwrap();
        assert_eq!(record.read_bases, b"ACGTNRYKN");
    }

    /// A FASTQ read from its file four lines at a time gives the records, and the refusal, the
    /// text held whole gives.
    #[test]
    fn a_file_read_by_records_is_the_text_read_whole() {
        let dir = std::env::temp_dir().join(format!("fastq-runs-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let clean: String = (0..5000)
            .map(|i| format!("@r{i}\nACGT\n+\nIIII\n"))
            .collect();
        for (n, tail) in [
            "",
            "@bad\nACGT\n+\nIII\n@after\n",
            "@r x/1\r\nAC\r\n+r\r\nII\r\n@r\nA\n+\nI\n",
            "@no end\nAC\n+\nII",
            "@lone return\nAC\n+\nII\r",
            "@\n \u{e9}\n+\nIII\n@next\nA\n+\nI\n",
            "@blank\n\n+\n\n",
            "@blank\n  \n+\nII\n",
            "\n",
            "\n@r\nA\n+\nI\n",
            "r\nA\n+\nI\n",
            "@r\nA\n-\nI\n",
            "@r\nA\n",
        ]
        .into_iter()
        .enumerate()
        {
            let name = format!("{n}.fq");
            let text = format!("{clean}{tail}");
            let path = dir.join(&name);
            std::fs::write(&path, &text).unwrap();
            let file = FastqSource::File(path.display().to_string());
            let whole = FastqSource::Text(text.clone());
            let records = |source: &FastqSource| source.records(false).collect::<Vec<_>>();
            assert!(records(&file) == records(&whole), "{name}");
            assert_eq!(
                file.head(3).unwrap(),
                whole.head(3).unwrap()[..file.head(3).unwrap().len()]
            );
        }
        std::fs::remove_dir_all(&dir).ok();
    }

    fn guess(qualities: &str, expected: Option<&str>) -> Result<&'static str, String> {
        let text = format!("@r\n{}\n+\n{qualities}\n", "A".repeat(qualities.len()));
        determine_quality_format(vec![ReadAhead::open(&text, false).unwrap()], expected)
    }

    #[test]
    fn the_detector_guesses_as_generate_best_guess_does() {
        // '#' (35) is in Standard's expected range 33..=58 and below Solexa's and Illumina's.
        assert_eq!(guess("#I", None), Ok("Standard"));
        // 'h' (104) fits all three, and nothing falls in 33..=58: Solexa and Illumina, so Illumina.
        assert_eq!(guess("h", None), Ok("Illumina"));
        // ';' (59) excludes Illumina and is not in 33..=58: Solexa alone.
        assert_eq!(guess(";h", None), Ok("Solexa"));
        // A claim is checked against the ranges only.
        assert_eq!(guess("h", Some("Standard")), Ok("Standard"));
        assert!(guess("#", Some("Illumina"))
            .unwrap_err()
            .ends_with("the expected quality of Illumina."));
        assert!(guess("\u{7f}", None)
            .unwrap_err()
            .ends_with("all formats were excluded."));
    }

    #[test]
    fn a_malformed_record_throws_with_its_line_when_the_one_before_is_taken() {
        let text = "@a\nA\n+\nI\n@b\nA\n+\n";
        let mut reader = ReadAhead::open(text, false).unwrap();
        assert_eq!(
            reader.next_record().unwrap_err(),
            "htsjdk.samtools.SAMException: File is too short - missing Quality Line at line 5 \
             in fastq "
        );
    }

    #[test]
    fn the_header_has_no_program_record_and_is_queryname_sorted() {
        let text = fastq_to_sam_unpaired("@r1\nACGT\n+\nIIII\n", &Options::new("s1")).unwrap();
        assert!(text.contains("@HD\tVN:1.6\tSO:queryname"), "got {text}");
        assert!(text.contains("@RG\tID:A\tSM:s1"), "got {text}");
        assert!(!text.contains("@PG"), "FastqToSam writes no @PG: {text}");
    }

    #[test]
    fn the_bam_output_round_trips_to_the_sam_output() {
        use htsjdk_bam::reader::BamReader;
        let input = "@r2\nAA\n+\nII\n@r1\nCC\n+\nII\n@r10\nGG\n+\nII\n";
        let opts = Options::new("s1");
        let sam = fastq_to_sam_unpaired(input, &opts).unwrap();
        let bam = fastq_to_sam_unpaired_to_bam(input, &opts).unwrap();
        let plain = htsjdk_bgzf::decompress_all(&bam).unwrap();
        let reader = BamReader::new(&plain).unwrap();
        let header = reader.header.text.clone();
        let records: Vec<BamRecord> = reader.map(|r| r.unwrap()).collect();
        assert_eq!(write_sam(&header, &records).unwrap(), sam);
    }

    #[test]
    fn reads_are_emitted_in_queryname_order_not_input_order() {
        // Input order r2, r1, r10; queryname (String.compareTo) order is r1, r10, r2.
        let input = "@r2\nAA\n+\nII\n@r1\nCC\n+\nII\n@r10\nGG\n+\nII\n";
        let text = fastq_to_sam_unpaired(input, &Options::new("s1")).unwrap();
        let names: Vec<&str> = text
            .lines()
            .filter(|l| !l.starts_with('@'))
            .filter_map(|l| l.split('\t').next())
            .collect();
        assert_eq!(names, ["r1", "r10", "r2"]);
    }

    #[test]
    fn a_read_is_unmapped_with_its_rg_tag_and_decoded_quals() {
        let text = fastq_to_sam_unpaired("@r/1\nACGT\n+\nII?5\n", &Options::new("s1")).unwrap();
        let row = text.lines().find(|l| !l.starts_with('@')).unwrap();
        let f: Vec<&str> = row.split('\t').collect();
        assert_eq!(f[0], "r"); // /1 suffix stripped by the read-name cleanup
        assert_eq!(f[1], "4"); // unmapped flag, not paired
        assert_eq!(f[9], "ACGT"); // SEQ
        assert_eq!(f[10], "II?5"); // QUAL round-trips
        assert!(row.contains("RG:Z:A"));
    }
}
