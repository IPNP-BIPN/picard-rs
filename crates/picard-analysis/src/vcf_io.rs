//! Reading a VCF the way `VCFFileReader` hands it to a tool that writes it back out, and writing it.
//!
//! The five `picard.vcf` manipulation tools (`MakeSitesOnlyVcf`, `RenameSampleInVcf`, `SortVcf`,
//! `UpdateVcfSequenceDictionary`, and the reading half of `VcfToIntervalList`) share one
//! round trip, and one fact about it decides the bytes of every genotype column they write.
//!
//! # A genotype block is copied, not re-encoded, when the samples were already sorted
//!
//! `AbstractVCFCodec.parseVCFLine` wraps `parts[8]` -- the FORMAT column and every sample column,
//! joined back with tabs -- in a `LazyGenotypesContext`, and decodes it at once only when
//!
//! ```java
//! if ( !header.samplesWereAlreadySorted() )
//!     lazy.decode();
//! ```
//!
//! `VCFEncoder.write` then has a fast path for a context that is still lazy:
//!
//! ```java
//! if (gc.isLazyWithData() && ((LazyGenotypesContext) gc).getUnparsedGenotypeData() instanceof String) {
//!     vcfOutput.append(VCFConstants.FIELD_SEPARATOR);
//!     vcfOutput.append(((LazyGenotypesContext) gc).getUnparsedGenotypeData().toString());
//! ```
//!
//! So the same record comes out two different ways. In a file whose sample names are in sorted
//! order the block is copied verbatim -- `GT:GQ:DP` stays in that order and `0/0:.:.` keeps its
//! trailing dots -- and in a file whose names are not, it is decoded and re-encoded: the FORMAT keys
//! sorted after `GT`, the trailing missing fields trimmed, and the columns written in the order of
//! the header the writer was given. Measured on the oracle with the same records under the two
//! sample orders.
//!
//! It also explains how `RenameSampleInVcf` works at all: the header it writes names a sample
//! nobody's genotypes are keyed by, and the copy never looks the name up.
//!
//! Anything that touches the genotypes decodes them (`MakeSitesOnlyVcf`'s `subsetToSamples`), and a
//! decoded record is re-encoded whatever the sample order was.

use htsjdk_vcf::encoder::{EncodeError, MissingFields, VcfEncoder};
use htsjdk_vcf::genotype_parse::VcfGenotypeSource;
use htsjdk_vcf::header::{HeaderLine, VcfHeader};
use htsjdk_vcf::header_parse::VcfVersion;
use htsjdk_vcf::reader::{read_vcf, GenotypeParsing, ReadFailure, VcfFile};
use htsjdk_vcf::record_parse::{split_condensed, NUM_STANDARD_FIELDS};
use htsjdk_vcf::variant::{format_vcf_double, Genotype, VariantContext};

/// One record as the codec hands it over: decoded, plus the block it would copy if nothing decodes
/// it first.
#[derive(Debug, Clone, PartialEq)]
pub struct Record {
    pub variant: VariantContext,
    /// `parts[8]` while the context is still lazy; `None` once it has been decoded, or when the
    /// line had no genotype columns at all.
    pub lazy_genotypes: Option<String>,
    /// `isFullyDecoded()`: true for a record the BCF2 codec made, whose values are already typed
    /// and whose attributes are already in the order the record iterates them. A BCF writer runs
    /// `fullyDecode` on any other record first, and that decides the INFO order it writes.
    pub fully_decoded: bool,
    /// The whole line as the encoder would write it, when [`raw_record`] proved what that is
    /// without decoding it; the context then carries no INFO attributes and no genotypes. Only a
    /// reader asked with [`VcfReader::raw_lines`] makes one, for a tool that neither reads INFO or
    /// the genotypes nor changes a column.
    pub raw: Option<String>,
    /// INFO and the columns after it, of a record read by [`VcfReader::raw_calls`] without being
    /// decoded: see [`Record::calls`].
    pub calls: Option<String>,
}

impl Record {
    /// `LazyGenotypesContext.decode()`, or any access that forces it: the copy is gone and the
    /// genotypes will be encoded from what was parsed.
    pub fn decode(&mut self) {
        self.lazy_genotypes = None;
    }

    /// What the line has for INFO and the samples, when [`VcfReader::raw_calls`] read it; `None`
    /// for a record that was decoded, whose context has both.
    pub fn calls(&self) -> Option<RawCalls<'_>> {
        let columns = self.calls.as_deref()?;
        let (info, block) = cut(columns, b'\t').unzip();
        Some(RawCalls {
            info: info.unwrap_or(columns),
            block: block.and_then(|block| cut(block, b'\t')),
        })
    }
}

/// See [`Record::calls`].
#[derive(Clone, Copy)]
pub struct RawCalls<'a> {
    info: &'a str,
    /// FORMAT, and the samples' columns.
    block: Option<(&'a str, &'a str)>,
}

impl<'a> RawCalls<'a> {
    /// The text of an INFO value; of a key written twice the last, which the codec's map keeps.
    pub fn info(self, key: &str) -> Option<&'a str> {
        let values = fields(self.info, b';').filter_map(|field| match field.strip_prefix(key)? {
            "" => Some("true"),
            value => value.strip_prefix('='),
        });
        values.last()
    }

    /// Each sample's call, in the header's order.
    pub fn samples(self) -> impl Iterator<Item = RawCall<'a>> {
        let block = self.block.into_iter();
        block.flat_map(|(keys, samples)| {
            fields(samples, b'\t').map(move |values| RawCall { keys, values })
        })
    }
}

/// One sample's call off a line, whose values [`genotypes_as_encoded`] has looked at.
#[derive(Clone, Copy)]
pub struct RawCall<'a> {
    keys: &'a str,
    values: &'a str,
}

impl<'a> RawCall<'a> {
    /// Each FORMAT key with its value. A missing one is left out, as the codec does, but for GT.
    pub fn fields(self) -> impl Iterator<Item = (&'a str, &'a str)> {
        let fields = short_fields(self.keys, b':').zip(short_fields(self.values, b':'));
        fields.filter(|&(key, value)| value != "." || key == "GT")
    }

    /// The call at `site` as the codec decodes it, `header` being the file's with this sample alone.
    pub fn decode(
        self,
        site: &VariantContext,
        header: &VcfHeader,
        version: VcfVersion,
    ) -> Vec<Genotype> {
        use htsjdk_vcf::genotype_parse::{parse_genotypes, GenotypeContext};
        let context = GenotypeContext {
            line: "",
            header,
            version,
            contig: &site.contig,
            pos: site.start,
            line_number: 0,
        };
        let block = format!("{}\t{}", self.keys, self.values);
        parse_genotypes(&block, &site.alleles, &context).expect("a call the grammar proved")
    }
}

/// The alleles a [`RawCall`]'s GT names, by their place in the record; `None` for a no-call.
pub fn allele_indices(gt: &str) -> impl Iterator<Item = Option<usize>> + '_ {
    gt.split(['/', '|']).map(|index| index.parse().ok())
}

/// The numbers of a [`RawCall`]'s AD or PL.
pub fn whole_numbers(list: &str) -> Vec<i32> {
    let numbers = short_fields(list, b',').map(|number| number.parse());
    numbers.collect::<Result<_, _>>().expect("whole numbers")
}

/// A whole file, read by `VCFFileReader(file, false)` and iterated.
#[derive(Debug, Clone, PartialEq)]
pub struct LazyVcf {
    pub file: VcfFile,
    pub records: Vec<Record>,
}

/// `ParsingUtils.isSorted`: each name no greater than the next, by `String.compareTo`, which is
/// UTF-16 code unit order.
pub fn is_sorted(names: &[String]) -> bool {
    names
        .windows(2)
        .all(|pair| java_compare(&pair[0], &pair[1]) != std::cmp::Ordering::Greater)
}

/// `String.compareTo`.
pub fn java_compare(a: &str, b: &str) -> std::cmp::Ordering {
    a.encode_utf16().cmp(b.encode_utf16())
}

/// `VCFHeader.getSampleNamesInOrder`: the genotype samples, sorted.
pub fn sample_names_in_order(header: &VcfHeader) -> Vec<String> {
    let mut names = header.samples.clone();
    names.sort_by(|a, b| java_compare(a, b));
    names
}

/// Read a VCF, keeping each record's genotype block while the codec would have kept it lazy.
pub fn read_lazy(text: &str) -> Result<LazyVcf, ReadFailure> {
    let file = read_vcf(text)?;
    let lazy = is_sorted(&file.header.samples) && !file.header.samples.is_empty();

    // The body starts after the `#CHROM` line, exactly where `read_vcf` started decoding, and the
    // records are its non-`#` lines in order.
    let body = text
        .lines()
        .skip_while(|line| !line.starts_with("#CHROM"))
        .skip(1)
        .filter(|line| !line.starts_with('#'));
    let records = file
        .records
        .iter()
        .zip(body)
        .map(|(variant, line)| {
            let lazy_genotypes = if lazy {
                split_condensed(line, '\t', NUM_STANDARD_FIELDS + 1, true)
                    .into_iter()
                    .nth(NUM_STANDARD_FIELDS)
            } else {
                None
            };
            Record {
                variant: variant.clone(),
                lazy_genotypes,
                fully_decoded: false,
                raw: None,
                calls: None,
            }
        })
        .collect();
    Ok(LazyVcf { file, records })
}

/// `VCFWriter.writeHeader` and then `add` per record: the whole file.
pub fn write_records(header: &VcfHeader, records: &[Record]) -> Result<String, EncodeError> {
    write_records_with(header, records, MissingFields::default())
}

/// [`write_records`] under the writer's `ALLOW_MISSING_FIELDS_IN_HEADER` option.
pub fn write_records_with(
    header: &VcfHeader,
    records: &[Record],
    missing: MissingFields,
) -> Result<String, EncodeError> {
    match written(header, records, missing) {
        (text, None) => Ok(text),
        (_, Some(error)) => Err(error),
    }
}

/// [`write_records_with`] up to the first refusal: the header and every whole line before it, and
/// the refusal. A refused line never leaves `VCFWriter`'s line buffer.
fn written(
    header: &VcfHeader,
    records: &[Record],
    missing: MissingFields,
) -> (String, Option<EncodeError>) {
    let encoders = Encoders::new(header, missing);
    let mut out = header.write();
    for record in records {
        let start = out.len();
        if let Err(error) = encoders.encode(record, &mut out) {
            out.truncate(start);
            return (out, Some(error));
        }
    }
    (out, None)
}

/// The exception `VCFEncoder` throws for a refusal.
pub fn encode_exception(error: &EncodeError) -> String {
    match error {
        EncodeError::MissingFromHeader {
            key,
            field,
            contig,
            start,
        } => format!(
            "java.lang.IllegalStateException: Key {key} found in VariantContext field {field} at \
             {contig}:{start} but this key isn't defined in the VCFHeader.  We require all VCFs \
             to have complete VCF headers by default."
        ),
        other => format!("{other:?}"),
    }
}

/// The two encoders one record line goes through: the full one, and one over the same lines with
/// no samples for the site columns of a lazy record, which writes no FORMAT of its own because the
/// copied block supplies it.
struct Encoders {
    full: VcfEncoder<'static>,
    sites: VcfEncoder<'static>,
}

impl Encoders {
    /// Both encoders built once, not once per record: building one collects every id the header
    /// declares.
    fn new(header: &VcfHeader, missing: MissingFields) -> Self {
        // shortcut: the two header copies the encoders borrow are leaked, one pair per writer;
        // no tool opens writers without bound, hold them beside the encoders if one ever does.
        let full: &'static VcfHeader = Box::leak(Box::new(header.clone()));
        let sites: &'static VcfHeader = Box::leak(Box::new(VcfHeader {
            lines: header.lines.clone(),
            samples: Vec::new(),
        }));
        Self {
            full: VcfEncoder::new(full).with_missing_fields(missing),
            sites: VcfEncoder::new(sites).with_missing_fields(missing),
        }
    }

    /// One record's line, newline included, appended to `out`.
    fn encode(&self, record: &Record, out: &mut String) -> Result<(), EncodeError> {
        if let Some(line) = &record.raw {
            assert!(
                !line.is_empty(),
                "a record read by raw_positions is not written"
            );
            out.push_str(line);
            out.push('\n');
            return Ok(());
        }
        match &record.lazy_genotypes {
            // Still as read, the block is copied by the encoder itself.
            Some(block) if record.variant.genotypes.unparsed() == Some(block) => {
                self.sites.encode_into(&record.variant, out)?
            }
            Some(block) => {
                let mut site = record.variant.clone();
                site.genotypes = Default::default();
                self.sites.encode_into(&site, out)?;
                out.push('\t');
                out.push_str(block);
            }
            // The reader keeps its own copy of the block whatever the sample order, so a record
            // this module decoded is marked decoded there too, or the encoder would copy it.
            None => {
                record.variant.genotypes.decode();
                self.full.encode_into(&record.variant, out)?
            }
        }
        out.push('\n');
        Ok(())
    }
}

/// `VCFWriter` with `INDEX_ON_THE_FLY`, and the `.idx` it leaves beside the file at `close()`.
///
/// `IndexingVariantContextWriter.add` hands the indexer each record's position BEFORE the line is
/// written, so a record's block starts where its line does and the header is counted in every
/// position. Nothing here checks the order: the on-the-fly creator takes what it is given, and a
/// file out of coordinate order is written and indexed without complaint -- measured on the
/// oracle, which is why MakeSitesOnlyVcf can index an unsorted input that SortVcf exists to fix.
pub struct Indexed<'a> {
    /// `setReferenceDictionary`: one `DICT:` property per sequence, in dictionary order.
    pub dictionary: &'a [Sequence],
    /// The output path; the index records it as the absolute `file:` URI.
    pub path: &'a std::path::Path,
    /// The written file's modification time in milliseconds, which the header records beside its
    /// size. The size is the text's length; the time is the file system's, so no two runs agree
    /// on it.
    pub timestamp: i64,
}

/// The whole text, and the index when one was asked for.
pub fn write_indexed(
    header: &VcfHeader,
    records: &[Record],
    indexed: Option<Indexed>,
) -> Result<(String, Option<Vec<u8>>), EncodeError> {
    let text = write_records(header, records)?;
    let index = indexed.and_then(|indexed| text_index(header, &text, records, &indexed));
    Ok((text, index))
}

/// The `.idx` of `text`, already written: each line's feature at the position its bytes start at.
fn text_index(
    header: &VcfHeader,
    text: &str,
    records: &[Record],
    indexed: &Indexed,
) -> Option<Vec<u8>> {
    // Positions in the bytes written, which [`latin1`] makes one per character.
    let header_text = header.write();
    let mut at = latin1_len(&header_text) as i64;
    let mut positions = Vec::with_capacity(records.len());
    for line in text[header_text.len()..].split_terminator('\n') {
        positions.push(at);
        at += latin1_len(line) as i64 + 1;
    }
    tribble_index(
        features_of(records),
        &positions,
        latin1_len(text) as i64,
        indexed,
    )
}

/// The `.idx` `IndexingVariantContextWriter` writes at `close()`: each record's feature at the
/// position its bytes start at, and the file's length as the end.
fn tribble_index(
    features: impl IntoIterator<Item = (String, i64, i64)>,
    positions: &[i64],
    file_length: i64,
    indexed: &Indexed,
) -> Option<Vec<u8>> {
    use htsjdk_tribble::index_write::{BalanceApproach, DynamicIndexCreator, Feature};

    let mut creator = DynamicIndexCreator::new(BalanceApproach::ForSeekTime);
    for ((contig, start, end), &at) in features.into_iter().zip(positions) {
        creator.add_feature(
            &Feature {
                contig,
                start: start as i32,
                end: end as i32,
            },
            at,
        );
    }
    finish_tribble(creator, file_length, indexed)
}

/// The `.idx` of the features `creator` was given, the file being `file_length` bytes long.
fn finish_tribble(
    creator: htsjdk_tribble::index_write::DynamicIndexCreator,
    file_length: i64,
    indexed: &Indexed,
) -> Option<Vec<u8>> {
    use htsjdk_tribble::index::{TribbleIndex, INTERVAL_TREE, LINEAR, VERSION};
    use htsjdk_tribble::index_write::BuiltIndex;

    let mut properties: Vec<(String, String)> = indexed
        .dictionary
        .iter()
        .map(|sequence| {
            (
                format!("DICT:{}", sequence.name),
                sequence.length.to_string(),
            )
        })
        .collect();
    properties.extend(creator.properties());
    // The creator starts a new per-contig index whenever the contig changes, so a contig that
    // comes back after another is two of them; the index then puts each into a `LinkedHashMap` by
    // name, where the second REPLACES the first and keeps the first's place.
    let (index_type, contigs, interval_contigs) = match creator.finalize(file_length) {
        Ok(BuiltIndex::Linear(contigs)) => (LINEAR, by_name(contigs, |c| &c.name), Vec::new()),
        Ok(BuiltIndex::IntervalTree(intervals)) => {
            (INTERVAL_TREE, Vec::new(), by_name(intervals, |c| &c.name))
        }
        // Only an empty linear index refuses, and a VCF always has a header.
        Err(_) => return None,
    };
    let absolute = std::path::absolute(indexed.path).unwrap_or_else(|_| indexed.path.into());
    let index = TribbleIndex {
        index_type,
        version: VERSION,
        indexed_path: format!("file://{}", absolute.display()),
        indexed_file_size: file_length,
        indexed_file_timestamp: indexed.timestamp,
        indexed_file_md5: String::new(),
        flags: 0,
        properties,
        contigs,
        interval_contigs,
    };
    index.write().ok()
}

/// Write a VCF the tool rendered as text, and its `.idx` beside it the way
/// `VariantContextWriterBuilder`'s default `INDEX_ON_THE_FLY` writes one for a `.vcf`: whatever
/// `CREATE_INDEX` says, given the dictionary the writer was built with. A block-compressed or BCF
/// output is written as it is, without an index here.
///
/// The features are read back off the record lines: the contig, `POS`, and the end, which is
/// `INFO`'s `END` when there is one and the last base of `REF` otherwise, as `getEnd` has it.
pub fn write_text_indexed(
    path: &str,
    text: &str,
    dictionary: Option<&[Sequence]>,
) -> std::io::Result<()> {
    std::fs::write(path, latin1(text))?;
    let lower = path.to_ascii_lowercase();
    let Some(dictionary) = dictionary else {
        return Ok(());
    };
    if [".gz", ".bgz", ".bcf"]
        .iter()
        .any(|ext| lower.ends_with(ext))
    {
        return Ok(());
    }
    let header_length = match text.find("\n#CHROM") {
        Some(at) => text[at + 1..]
            .find('\n')
            .map_or(text.len(), |end| at + 1 + end + 1),
        None => return Ok(()),
    };
    // Positions in the bytes written, which [`latin1`] makes one per character.
    let mut positions = Vec::new();
    let mut at = latin1_len(&text[..header_length]) as i64;
    let features = text[header_length..].split_terminator('\n').map(|line| {
        positions.push(at);
        at += latin1_len(line) as i64 + 1;
        let fields: Vec<&str> = line.splitn(9, '\t').collect();
        let start: i64 = fields.get(1).and_then(|p| p.parse().ok()).unwrap_or(0);
        let reference = fields.get(3).map_or(1, |r| r.len() as i64);
        let end = fields
            .get(7)
            .and_then(|info| {
                info.split(';')
                    .find_map(|entry| entry.strip_prefix("END="))
                    .and_then(|end| end.parse().ok())
            })
            .unwrap_or(start + reference - 1);
        (fields[0].to_string(), start, end)
    });
    let output = std::path::Path::new(path);
    let timestamp = std::fs::metadata(output)?
        .modified()?
        .duration_since(std::time::UNIX_EPOCH)
        .map(|elapsed| elapsed.as_millis() as i64)
        .unwrap_or(0);
    let indexed = Indexed {
        dictionary,
        path: output,
        timestamp,
    };
    let features: Vec<_> = features.collect();
    if let Some(index) = tribble_index(features, &positions, latin1_len(text) as i64, &indexed) {
        std::fs::write(format!("{path}.idx"), index)?;
    }
    Ok(())
}

/// Each record's feature: its contig, start and end.
fn features_of(records: &[Record]) -> impl Iterator<Item = (String, i64, i64)> + '_ {
    records.iter().map(|record| {
        (
            record.variant.contig.clone(),
            record.variant.start,
            record.variant.stop,
        )
    })
}

/// `LinkedHashMap.put` over a list: a repeated key keeps its first position and its last value.
fn by_name<T>(items: Vec<T>, name: impl Fn(&T) -> &String) -> Vec<T> {
    let mut kept: Vec<T> = Vec::with_capacity(items.len());
    for item in items {
        match kept.iter().position(|k| name(k) == name(&item)) {
            Some(at) => kept[at] = item,
            None => kept.push(item),
        }
    }
    kept
}

/// `VariantContextWriterBuilder.determineOutputTypeFromFile`: a name in
/// `FileExtensions.COMPRESSED_VCF_LIST` is a `BLOCK_COMPRESSED_VCF`.
pub fn is_compressed_vcf(path: &str) -> bool {
    path.ends_with(".vcf.gz") || path.ends_with(".vcf.bgz")
}

/// Write the file, and its index beside it when there is one: a `.tbi` for a block-compressed
/// name, a `.idx` for any other.
pub fn write_output(
    path: &str,
    header: &VcfHeader,
    records: &[Record],
    index_dictionary: Option<&[Sequence]>,
) -> Result<(), Box<dyn std::error::Error>> {
    Ok(write_output_with(
        path,
        header,
        records,
        index_dictionary,
        MissingFields::default(),
    )?)
}

/// [`write_output`] under the writer's `ALLOW_MISSING_FIELDS_IN_HEADER` option: every record through
/// one [`VcfWriter`]. What the writer refuses is the JVM's exception and exit, with what the
/// buffered stream had flushed left on disk; an I/O failure is returned.
pub fn write_output_with(
    path: &str,
    header: &VcfHeader,
    records: &[Record],
    index_dictionary: Option<&[Sequence]>,
    missing: MissingFields,
) -> Result<(), WriteError> {
    let mut writer = VcfWriter::create(path, header, index_dictionary, missing).or_else(thrown)?;
    for record in records {
        writer.add(record).or_else(thrown)?;
    }
    writer.finish().or_else(thrown)
}

/// An I/O failure as it is, and anything the JVM would have thrown, thrown.
pub fn thrown<T>(error: WriteError) -> Result<T, WriteError> {
    match error {
        WriteError::Io(_) | WriteError::Other(_) => Err(error),
        other => die(&other.exception()),
    }
}

/// `Defaults.BUFFER_SIZE`, the `BufferedOutputStream` the builder puts between the BGZF stream and
/// the file.
const BUFFER_SIZE: usize = 128 * 1024;

/// What `VariantContextWriterBuilder` builds for a name, one record at a time: `BCF2Writer` for a
/// `.bcf`, `VCFWriter` over BGZF for a block-compressed name, `VCFWriter` over text for any other,
/// each with `INDEX_ON_THE_FLY` when it is given a dictionary.
///
/// `IndexingVariantContextWriter.add` hands the indexer each record's position BEFORE the record is
/// encoded and written, so a record's block starts where its line does and the header is counted
/// in every position. The `.idx` creator takes features in any order: a file out of coordinate
/// order is written and indexed without complaint -- measured on the oracle, which is why
/// MakeSitesOnlyVcf can index an unsorted input that SortVcf exists to fix. The tabix creator a
/// block-compressed name gets checks the order: a record that goes back on its contig, or a contig
/// that comes back, is an uncaught `IllegalArgumentException`.
///
/// A refusal is returned rather than thrown, so that a caller still reading its input can let a
/// read failure further on win, as it does when the whole input is read first. Nothing is flushed
/// after one: the file holds what the stream had already passed on.
pub struct VcfWriter {
    path: String,
    sink: Sink,
    index: Index,
    encoders: Encoders,
    line: String,
}

enum Sink {
    /// The byte count, which is a text line's position.
    Text { out: JavaBuffered, at: u64 },
    /// `VCFWriter` over a `BlockCompressedOutputStream` at the installed level and deflater.
    Bgzf(Box<htsjdk_bgzf::BgzfWriter<std::io::BufWriter<std::fs::File>>>),
    Bcf {
        out: JavaBuffered,
        writer: Box<htsjdk_vcf::bcf2::writer::Bcf2Writer>,
        at: u64,
        /// The INFO fields written as a list of integers: see [`refuse_null_in_integer_list`].
        integer_lists: std::collections::HashSet<String>,
    },
}

/// The INFO ids `BCF2FieldWriterManager` gives a `GenericInts` encoder: Integer, not `Number=1`,
/// by the first line of each id.
fn integer_list_fields(header: &VcfHeader) -> std::collections::HashSet<String> {
    use htsjdk_vcf::header::{Cardinality, LineType};
    let index = htsjdk_vcf::bcf2::decode::FieldIndex::new(header);
    header
        .lines
        .iter()
        .filter_map(|line| match line {
            HeaderLine::Compound { key, id, .. } if key == "INFO" => {
                index.compound(header, "INFO", id)
            }
            _ => None,
        })
        .filter(|c| c.line_type == LineType::Integer && c.number != Cardinality::Fixed(1))
        .map(|c| c.id.to_string())
        .collect()
}

/// Picard 3.5.0 runs htsjdk 5.0.0, whose `BCF2FieldEncoder.GenericInts.getType` unboxes every
/// element of an Integer INFO list (`for (final int value : values)`), and the VCF codec decodes a
/// `.` among the values to null: `AC=1,.` throws this `NullPointerException` and the tool stops,
/// its output cut before the record. htsjdk-rs writes the record since its #295, as htsjdk 6.0.0
/// does (samtools/htsjdk #1828), so the refusal Picard 3.5.0 makes is made here, at the write.
///
/// What the encoder refuses before it reaches the list still comes first: a sites-only writer is
/// asked for the attributes up to the list, and when it refuses, the caller's own encode gives
/// that refusal.
// shortcut: only a record read from VCF text is checked. A BCF input's MISSING inside a vector,
// which 5.0.0's reader dropped and htsjdk-rs #295 keeps, is still written in its place; matching
// that needs htsjdk-rs to read and write as 5.0.0 does.
fn refuse_null_in_integer_list(
    writer: &htsjdk_vcf::bcf2::writer::Bcf2Writer,
    integer_lists: &std::collections::HashSet<String>,
    variant: &VariantContext,
) -> Result<(), WriteError> {
    use htsjdk_vcf::bcf2::writer::{Bcf2Writer, Origin};
    use htsjdk_vcf::variant::Value;
    // The common record has no such list: nothing is decoded for it.
    let dotted = |value: &Value| match value {
        Value::Str(text) => text.contains(',') && text.split(',').any(|piece| piece == "."),
        Value::List(items) => items.iter().any(|item| {
            matches!(item, Value::Missing) || matches!(item, Value::Str(s) if s == ".")
        }),
        _ => false,
    };
    if !variant
        .attributes
        .iter()
        .any(|(field, value)| integer_lists.contains(field) && dotted(value))
    {
        return Ok(());
    }
    // A record `fullyDecode` refuses is refused by the encode that follows, in its own words.
    let Ok(decoded) = htsjdk_vcf::bcf2::decode::fully_decode(variant, writer.header()) else {
        return Ok(());
    };
    let Some(list) = decoded.attributes.iter().position(|(field, value)| {
        integer_lists.contains(field)
            && matches!(value, Value::List(items) if items.contains(&Value::Missing))
    }) else {
        return Ok(());
    };
    let up_to_the_list = VariantContext {
        attributes: decoded.attributes[..=list].to_vec(),
        ..decoded
    };
    if Bcf2Writer::new(writer.header(), true)
        .and_then(|mut sites_only| sites_only.encode(&up_to_the_list, Origin::Bcf2Codec))
        .is_err()
    {
        return Ok(());
    }
    Err(WriteError::Exception(
        htsjdk_vcf::bcf2::Bcf2Error::null_pointer(
            "Cannot invoke \"java.lang.Integer.intValue()\" because the return value of \
             \"java.util.Iterator.next()\" is null",
        )
        .to_string(),
    ))
}

enum Index {
    None,
    /// The `.idx` of a `.vcf` or `.bcf`, and the dictionary its `DICT:` properties come from.
    Tribble {
        creator: htsjdk_tribble::index_write::DynamicIndexCreator,
        dictionary: Vec<Sequence>,
    },
    /// `TabixIndexCreator(refDict, TabixFormat.VCF)`, written as `.tbi` at `close()` through the
    /// same deflater.
    Tabix {
        creator: htsjdk_tribble::tabix::TabixIndexCreator,
        dictionary: Vec<Sequence>,
        lengths: std::collections::HashMap<String, i32>,
    },
}

impl VcfWriter {
    /// The writer, its header written. The builder opens the file before the writer exists, so a
    /// header `BCF2Writer` refuses leaves an empty file behind.
    pub fn create(
        path: &str,
        header: &VcfHeader,
        index_dictionary: Option<&[Sequence]>,
        missing: MissingFields,
    ) -> Result<Self, WriteError> {
        use htsjdk_tribble::index_write::{BalanceApproach, DynamicIndexCreator};
        use htsjdk_tribble::tabix::{TabixFormat, TabixIndexCreator};

        let bcf = is_bcf(path);
        let index = match index_dictionary {
            None => Index::None,
            Some(dictionary) if !bcf && is_compressed_vcf(path) => Index::Tabix {
                creator: TabixIndexCreator::new(TabixFormat::VCF),
                lengths: dictionary
                    .iter()
                    .map(|sequence| (sequence.name.clone(), sequence.length as i32))
                    .collect(),
                dictionary: dictionary.to_vec(),
            },
            Some(dictionary) => Index::Tribble {
                creator: DynamicIndexCreator::new(BalanceApproach::ForSeekTime),
                dictionary: dictionary.to_vec(),
            },
        };
        let file = std::fs::File::create(path)?;
        let sink = if bcf {
            let writer = htsjdk_vcf::bcf2::writer::Bcf2Writer::new(header, false)
                .map_err(|e| WriteError::Exception(e.to_string()))?;
            let bytes = writer.header_bytes();
            let mut out = JavaBuffered::new(file);
            // `BCFVersion.write` is the magic as one call and each version byte as another, and
            // `BCF2Type.INT32.write` is four single bytes.
            let mut at = 0;
            for len in [3, 1, 1, 1, 1, 1, 1, bytes.len() - 9] {
                out.write(&bytes[at..at + len])?;
                at += len;
            }
            Sink::Bcf {
                out,
                integer_lists: integer_list_fields(writer.header()),
                writer: Box::new(writer),
                at: at as u64,
            }
        } else if is_compressed_vcf(path) {
            let mut bgzf =
                crate::output::bgzf_writer(std::io::BufWriter::with_capacity(BUFFER_SIZE, file));
            std::io::Write::write_all(&mut bgzf, &latin1(&header.write()))?;
            Sink::Bgzf(Box::new(bgzf))
        } else {
            let text = header.write();
            let bytes = latin1(&text);
            let mut out = JavaBuffered::new(file);
            out.write(&bytes)?;
            Sink::Text {
                out,
                at: bytes.len() as u64,
            }
        };
        Ok(VcfWriter {
            path: path.to_string(),
            sink,
            index,
            encoders: Encoders::new(header, missing),
            line: String::new(),
        })
    }

    /// `IndexingVariantContextWriter.add`: the indexer, then the writer.
    pub fn add(&mut self, record: &Record) -> Result<(), WriteError> {
        // Anything but a copied block encodes the genotypes, which is when a deferred one is
        // refused, before the record reaches the index or the file.
        if (record.lazy_genotypes.is_none() && record.raw.is_none())
            || matches!(self.sink, Sink::Bcf { .. })
        {
            record
                .variant
                .genotypes
                .try_peek()
                .map_err(|refused| WriteError::Exception(refused.to_string()))?;
        }
        let at = self.position()?;
        self.index(record, at)?;
        self.write(record)
    }

    /// [`VcfWriter::add`] of a [`Record::raw`] line held without its record, which ended at `stop`.
    pub fn add_line(&mut self, line: &str, stop: i64) -> Result<(), WriteError> {
        let mut columns = line.splitn(3, '\t');
        let (contig, start) = (
            columns.next(),
            columns.next().and_then(|at| at.parse().ok()),
        );
        let at = self.position()?;
        self.index_at(
            contig.expect("a line"),
            start.expect("its position"),
            stop,
            at,
        )?;
        self.line.clear();
        self.line.push_str(line);
        self.line.push('\n');
        self.write_line()
    }

    /// Where the next record starts: a byte count, or the BGZF virtual offset.
    pub fn position(&mut self) -> Result<u64, WriteError> {
        Ok(match &mut self.sink {
            Sink::Text { at, .. } | Sink::Bcf { at, .. } => *at,
            Sink::Bgzf(bgzf) => bgzf.file_pointer()?,
        })
    }

    /// This writer's indexer given `record` at `position`, which may be another file's: a
    /// builder can hand one tabix creator to two writers.
    pub fn index(&mut self, record: &Record, position: u64) -> Result<(), WriteError> {
        let variant = &record.variant;
        self.index_at(&variant.contig, variant.start, variant.stop, position)
    }

    fn index_at(
        &mut self,
        contig: &str,
        start: i64,
        stop: i64,
        position: u64,
    ) -> Result<(), WriteError> {
        match &mut self.index {
            Index::None => {}
            Index::Tribble { creator, .. } => creator.add_feature(
                &htsjdk_tribble::index_write::Feature {
                    contig: contig.to_string(),
                    start: start as i32,
                    end: stop as i32,
                },
                position as i64,
            ),
            Index::Tabix {
                creator,
                dictionary,
                lengths,
            } => {
                // `sequenceDictionary.getSequence(name).getSequenceLength()` when a new contig
                // opens, which throws on a contig the dictionary lacks.
                let sequence_length = match lengths.get(contig) {
                    None if !dictionary.is_empty() => {
                        return Err(WriteError::Exception(MISSING_SEQUENCE.to_string()))
                    }
                    length => length.copied().unwrap_or(0),
                };
                let feature = htsjdk_tribble::tabix::FeatureRef {
                    contig,
                    start: start as i32,
                    end: stop as i32,
                    // `VariantContext.toString()`, which only the contig-out-of-order refusal
                    // quotes and which this port does not reproduce.
                    description: contig,
                    sequence_length,
                };
                creator
                    .add_feature(feature, position as i64)
                    .map_err(|error| {
                        WriteError::Exception(format!(
                            "{}: {}",
                            error.java_class(),
                            error.message()
                        ))
                    })?;
            }
        }
        Ok(())
    }

    /// `VCFWriter.add` or `BCF2Writer.add` once the indexer has the position: the record encoded,
    /// or the encoder's refusal, and its bytes written.
    pub fn write(&mut self, record: &Record) -> Result<(), WriteError> {
        match &mut self.sink {
            Sink::Text { .. } | Sink::Bgzf(_) => {
                self.line.clear();
                self.encoders.encode(record, &mut self.line)?;
                self.write_line()?;
            }
            Sink::Bcf {
                out,
                writer,
                at,
                integer_lists,
            } => {
                use htsjdk_vcf::bcf2::writer::Origin;
                assert!(
                    record.raw.is_none(),
                    "a raw line has no INFO to write as BCF"
                );
                let origin = if record.fully_decoded {
                    Origin::Bcf2Codec
                } else {
                    refuse_null_in_integer_list(writer, integer_lists, &record.variant)?;
                    Origin::VcfCodec
                };
                let encoded = writer
                    .encode(&record.variant, origin)
                    .map_err(|e| WriteError::Exception(e.to_string()))?;
                // `writeBlock`: two INT32 lengths, then the site block and the genotype block.
                let sites = u32::from_le_bytes(encoded[..4].try_into().expect("a length")) as usize;
                let mut from = 0;
                for len in [1, 1, 1, 1, 1, 1, 1, 1, sites, encoded.len() - 8 - sites] {
                    out.write(&encoded[from..from + len])?;
                    from += len;
                }
                *at += encoded.len() as u64;
            }
        }
        Ok(())
    }

    /// The text line encoded, written.
    fn write_line(&mut self) -> Result<(), WriteError> {
        let bytes = latin1(&self.line);
        match &mut self.sink {
            Sink::Text { out, at } => {
                out.write(&bytes)?;
                *at += bytes.len() as u64;
            }
            Sink::Bgzf(bgzf) => std::io::Write::write_all(bgzf, &bytes)?,
            Sink::Bcf { .. } => unreachable!("a BCF record is not a line"),
        }
        Ok(())
    }

    /// `close()`: the file, then its index beside it.
    pub fn finish(self) -> Result<(), WriteError> {
        let output = std::path::Path::new(&self.path);
        let length = match self.sink {
            Sink::Text { out, at } | Sink::Bcf { out, at, .. } => {
                out.finish()?;
                at as i64
            }
            Sink::Bgzf(mut bgzf) => {
                // `VCFWriter.close()` flushes before `IndexingVariantContextWriter.close()` asks
                // for the final position, and `BlockCompressedOutputStream.flush()` deflates the
                // pending block: the last chunk ends at the next block's address with offset
                // zero, not inside the last block.
                std::io::Write::flush(&mut bgzf)?;
                let end = bgzf.file_pointer()? as i64;
                bgzf.into_inner()?
                    .into_inner()
                    .map_err(|e| e.into_error())?;
                end
            }
        };
        match self.index {
            Index::None => {}
            Index::Tribble {
                creator,
                dictionary,
            } => {
                let indexed = Indexed {
                    dictionary: &dictionary,
                    path: output,
                    timestamp: modified_millis(output)?,
                };
                if let Some(index) = finish_tribble(creator, length, &indexed) {
                    std::fs::write(format!("{}.idx", self.path), index)?;
                }
            }
            Index::Tabix { creator, .. } => {
                let index = creator.finish(length).map_err(|error| {
                    WriteError::Exception(format!("{}: {}", error.java_class(), error.message()))
                })?;
                let (level, deflater) = crate::output::current();
                std::fs::write(
                    format!("{}.tbi", self.path),
                    index.write_with_level(level, deflater),
                )?;
            }
        }
        Ok(())
    }
}

/// What reaches the file through `IOUtil.maybeBufferOutputStream(out, Defaults.BUFFER_SIZE)`,
/// counted per `write` call as the writer makes them: a write that does not fit flushes what is
/// buffered first, and one at least as large as the buffer goes straight through. Nothing else
/// flushes before `close()`, which a run that throws never reaches, so a refusal leaves exactly
/// `flushed` bytes on disk -- none on a small file, whole buffers' worth on a large one.
struct JavaBuffered {
    file: std::fs::File,
    buffer: Vec<u8>,
}

impl JavaBuffered {
    /// `samjdk.buffer_size`'s default.
    const SIZE: usize = 128 * 1024;

    fn new(file: std::fs::File) -> Self {
        JavaBuffered {
            file,
            buffer: Vec::with_capacity(Self::SIZE),
        }
    }

    fn write(&mut self, bytes: &[u8]) -> std::io::Result<()> {
        use std::io::Write;
        if bytes.len() > Self::SIZE - self.buffer.len() {
            self.file.write_all(&self.buffer)?;
            self.buffer.clear();
        }
        if bytes.len() >= Self::SIZE {
            self.file.write_all(bytes)
        } else {
            self.buffer.extend_from_slice(bytes);
            Ok(())
        }
    }

    fn finish(mut self) -> std::io::Result<()> {
        std::io::Write::write_all(&mut self.file, &self.buffer)
    }
}

/// The helpful `NullPointerException` the tabix creator throws for a contig its dictionary lacks.
const MISSING_SEQUENCE: &str = "java.lang.NullPointerException: Cannot invoke \
     \"htsjdk.samtools.SAMSequenceRecord.getSequenceLength()\" because the return value of \
     \"htsjdk.samtools.SAMSequenceDictionary.getSequence(String)\" is null";

/// Why a block-compressed VCF could not be written: a record the header cannot carry, or the file.
#[derive(Debug)]
pub enum WriteError {
    Encode(EncodeError),
    Io(std::io::Error),
    /// What the BCF2 writer refused with.
    Other(Box<dyn std::error::Error>),
    /// Anything else the writer or its indexer throws, as the JVM prints it.
    Exception(String),
}

impl WriteError {
    /// The exception the JVM prints for it.
    pub fn exception(&self) -> String {
        match self {
            WriteError::Encode(error) => encode_exception(error),
            WriteError::Exception(exception) => exception.clone(),
            other => other.to_string(),
        }
    }
}

impl From<EncodeError> for WriteError {
    fn from(error: EncodeError) -> Self {
        WriteError::Encode(error)
    }
}

impl From<std::io::Error> for WriteError {
    fn from(error: std::io::Error) -> Self {
        WriteError::Io(error)
    }
}

impl std::fmt::Display for WriteError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            WriteError::Encode(error) => write!(f, "{error:?}"),
            WriteError::Io(error) => write!(f, "{error}"),
            WriteError::Other(error) => write!(f, "{error}"),
            WriteError::Exception(exception) => write!(f, "{exception}"),
        }
    }
}

impl std::error::Error for WriteError {}

/// `std::fs::read_to_string` for a VCF, which inflates a gzip file whatever its name as
/// `VCFFileReader` does, and fails as `read_to_string` would on anything else.
pub fn read_to_string(path: &str) -> std::io::Result<String> {
    let bytes = std::fs::read(path)?;
    let bytes = if bytes.starts_with(&[0x1f, 0x8b]) {
        htsjdk_bgzf::read::decompress_all(&bytes)
            .map_err(|e| std::io::Error::new(std::io::ErrorKind::InvalidData, format!("{e:?}")))?
    } else {
        bytes
    };
    // htsjdk's readers replace what does not decode; see `utf8_at`.
    Ok(String::from_utf8(bytes).unwrap_or_else(|e| lossy(e.as_bytes()).into_owned()))
}

/// A VCF's text, inflated when the file is gzip, which `VCFFileReader` reads whatever its name.
pub fn read_text(path: &str) -> Result<String, String> {
    let bytes = std::fs::read(path).map_err(|e| format!("java.io.IOException: {e}"))?;
    let bytes = if bytes.starts_with(&[0x1f, 0x8b]) {
        crate::bgzf::decompress_owned(bytes)
            .map_err(|e| format!("htsjdk.samtools.SAMException: {e:?}"))?
    } else {
        bytes
    };
    // htsjdk's readers replace what does not decode; see `utf8_at`.
    Ok(String::from_utf8(bytes).unwrap_or_else(|e| lossy(e.as_bytes()).into_owned()))
}

/// `VCFFileReader.isBCF` and `VariantContextWriterBuilder.isBCF`: the name decides, not the bytes.
pub fn is_bcf(path: &str) -> bool {
    std::path::Path::new(path)
        .file_name()
        .is_some_and(|name| name.to_string_lossy().ends_with(".bcf"))
}

/// The modification time `IndexingVariantContextWriter` records, in milliseconds.
fn modified_millis(path: &std::path::Path) -> std::io::Result<i64> {
    Ok(std::fs::metadata(path)?
        .modified()?
        .duration_since(std::time::UNIX_EPOCH)
        .map(|elapsed| elapsed.as_millis() as i64)
        .unwrap_or(0))
}

/// `VCFFileReader` on a `.bcf`: the BCF2 codec, every record fully decoded.
pub fn read_bcf_path(path: &str) -> Result<LazyVcf, String> {
    let file = read_bcf_file(path)?;
    let records = file
        .records
        .iter()
        .map(|variant| Record {
            variant: variant.clone(),
            lazy_genotypes: None,
            fully_decoded: true,
            raw: None,
            calls: None,
        })
        .collect();
    Ok(LazyVcf { file, records })
}

/// The BCF2 codec's whole file, with a refusal as `VCFFileReader` surfaces it.
fn read_bcf_file(path: &str) -> Result<VcfFile, String> {
    use htsjdk_vcf::bcf2::codec::read_bcf;

    let bytes = std::fs::read(path).map_err(|e| format!("java.io.IOException: {e}"))?;
    let absolute = std::path::absolute(path).unwrap_or_else(|_| path.into());
    let source = format!("file://{}", absolute.display());
    let file = read_bcf(&bytes).map_err(|failure| failure.reader_exception(&source).to_string())?;
    Ok(VcfFile {
        header: file.header,
        codec_version: file.codec_version,
        header_version: file.header_version,
        records: file.records,
        skipped: Vec::new(),
    })
}

/// The whole file as [`read_vcf`] gives it, for a tool that reads the records and writes none:
/// a `.bcf` through the BCF2 codec, anything else as VCF text.
pub fn read_vcf_file(path: &str) -> Result<VcfFile, Box<dyn std::error::Error>> {
    if is_bcf(path) {
        return Ok(read_bcf_file(path)?);
    }
    Ok(read_vcf(&read_to_string(path)?).map_err(|e| format!("{e:?}"))?)
}

/// `VCFFileReader(file, false)` on a path, with a read failure as the exception it was upstream.
///
/// A gzip file is a `.vcf.gz`, which the reader inflates whatever its name, and a `.bcf` is read
/// by the BCF2 codec whatever its contents.
pub fn read_path(path: &str) -> Result<LazyVcf, String> {
    if is_bcf(path) {
        return read_bcf_path(path);
    }
    // Which refuses the header in its own words.
    VcfReader::open(path)?;
    let text = read_text(path)?;
    read_lazy(&text)
        .map_err(|failure| format!("{}: {}", failure.error.class(), failure.error.message()))
}

/// [`read_path`] a record at a time: the header when it is opened, then each record as it is read,
/// with `lazy_genotypes` as [`read_lazy`] keeps it.
///
/// A tool that streams still answers a bad input with the exception the whole-file read gave,
/// which is the first of: the gzip stream's failure anywhere in the file, the first byte that is
/// not UTF-8, the header's refusal, the first record's refusal. So any failure, the reader's own
/// or one the tool raises on the way through ([`VcfReader::fail`]), first reads the rest of the
/// input for a failure that outranks it.
///
/// shortcut: a `.bcf` input is still read whole by the BCF2 codec, then handed over a record at a
/// time; stream it when a BCF input that size turns up.
pub struct VcfReader {
    /// The header and versions; `records` stays empty.
    pub file: VcfFile,
    source: Source,
    /// `WFIterator.currentRecord`: the record after the one last handed out, read as that one was,
    /// once the first has been asked for. `Some(None)` once the input is done.
    ahead: Option<Option<Result<Record, String>>>,
    /// The line of the record last handed out, which [`VcfReader::keep`] keeps; the source's own
    /// line is the one read ahead.
    handed: Vec<u8>,
}

enum Source {
    Bcf(std::vec::IntoIter<Record>),
    Text(Box<TextSource>),
}

struct TextSource {
    lines: Lines,
    /// Bytes read so far, which is where a UTF-8 failure is counted from.
    offset: u64,
    /// `lineNo` as the codec counts it.
    line_number: usize,
    samples: std::sync::Arc<[String]>,
    /// `samplesWereAlreadySorted`, which decides whether the codec decodes each record.
    sorted: bool,
    /// Whether [`read_lazy`] keeps the genotype block.
    lazy: bool,
    /// The codec a block is parsed by on first access, for a reader opened to defer them. A file
    /// whose samples are not sorted has none: `parseVCFLine` decodes each of its records.
    genotypes: Option<std::sync::Arc<VcfGenotypeSource>>,
    line: Vec<u8>,
    /// Set once a failure was reported: nothing further is read.
    done: bool,
    /// Lines read ahead and decoded on every core, handed out in file order.
    pending: std::collections::VecDeque<Ahead>,
    /// The read failure met while reading ahead, after every line in `pending`.
    pending_failure: Option<String>,
    /// `line_number` as it will be once every line read so far is handed out.
    ahead_number: usize,
    /// Whether the input has been read to its end.
    exhausted: bool,
    /// What a line is kept raw by: see [`VcfReader::raw_lines`].
    raw: Option<RawTypes>,
    /// Whether a record was decoded whose genotypes may yet be parsed, which is when the codec's
    /// place in the file is asked for.
    decoded: bool,
}

/// A line read ahead: its bytes (what [`VcfReader::keep`] keeps), where it began, and how it
/// decoded.
struct Ahead {
    line: Vec<u8>,
    offset: u64,
    decoded: Result<Option<Record>, Failure>,
}

/// How many lines are read ahead and decoded together, and how many bytes of them at most: a
/// decoded record with genotypes holds several times its line.
const AHEAD: usize = 16384;
const AHEAD_BYTES: usize = 4 << 20;

/// The input's lines, `\n` included, inflated when the file is gzip.
enum Lines {
    Plain(Box<dyn std::io::BufRead + Send>),
    Bgzf {
        reader: Box<htsjdk_bgzf::BgzfReader<std::io::BufReader<std::fs::File>>>,
        block: Vec<u8>,
        at: usize,
    },
}

/// A failure, by what outranks what in a whole-file read.
#[derive(Debug)]
enum Failure {
    /// The file or its gzip stream: nothing is read after it.
    Bytes(String),
    Utf8(String),
    Parse(String),
}

/// Each line of a text file, inflated when it is gzip whatever its name, without its terminator.
pub fn each_line(path: &str, mut on: impl FnMut(&str)) -> std::io::Result<()> {
    let mut lines = Lines::open(path)?;
    let mut line = Vec::new();
    while lines.read(&mut line).map_err(std::io::Error::other)? {
        on(without_terminator(&lossy(&line)));
        line.clear();
    }
    Ok(())
}

impl Lines {
    fn open(path: &str) -> std::io::Result<Lines> {
        use std::io::BufRead;

        let mut reader = std::io::BufReader::with_capacity(BUFFER_SIZE, std::fs::File::open(path)?);
        let head = reader.fill_buf()?;
        let (gzip, extra) = (head.starts_with(&[0x1f, 0x8b]), head.get(3).copied());
        Ok(if gzip && extra.is_some_and(|flags| flags & 4 == 0) {
            // No extra field, so no BGZF: `gzip`'s own, one stream.
            let inflated = flate2::bufread::MultiGzDecoder::new(reader);
            let inflated = std::io::BufReader::with_capacity(BUFFER_SIZE, inflated);
            Lines::Plain(Box::new(inflated))
        } else if gzip {
            Lines::Bgzf {
                reader: Box::new(htsjdk_bgzf::BgzfReader::new(reader)),
                block: Vec::new(),
                at: 0,
            }
        } else {
            Lines::Plain(Box::new(reader))
        })
    }

    /// The next line appended to `line`, or false at the end of the input.
    fn read(&mut self, line: &mut Vec<u8>) -> Result<bool, String> {
        use std::io::BufRead;
        match self {
            Lines::Plain(reader) => reader
                .read_until(b'\n', line)
                .map(|n| n > 0)
                .map_err(|e| format!("java.io.IOException: {e}")),
            Lines::Bgzf { reader, block, at } => loop {
                let rest = &block[*at..];
                // A slice's `read_until` is std's memchr scan: up to and with the newline.
                let taken = std::io::BufRead::read_until(&mut &rest[..], b'\n', line)
                    .expect("a slice reads");
                *at += taken;
                if rest[..taken].ends_with(b"\n") {
                    return Ok(true);
                }
                match reader
                    .next_block()
                    .map_err(|e| format!("htsjdk.samtools.SAMException: {e:?}"))?
                {
                    Some(next) => {
                        *block = next.data;
                        *at = 0;
                    }
                    None => {
                        block.clear();
                        *at = 0;
                        return Ok(!line.is_empty());
                    }
                }
            },
        }
    }
}

/// `VCFEncoder.VCF_CHARSET`, ISO-8859-1, as the writer's `OutputStreamWriter` encodes the text it
/// is given: a character up to U+00FF is its one byte, and any other is `?`. So an `é` read from a
/// UTF-8 file is written as the single byte E9, and a U+FFFD the reader put in place of a bad byte
/// as `?`.
pub fn latin1(text: &str) -> std::borrow::Cow<'_, [u8]> {
    if text.is_ascii() {
        std::borrow::Cow::Borrowed(text.as_bytes())
    } else {
        std::borrow::Cow::Owned(
            text.chars()
                .map(|c| u8::try_from(u32::from(c)).unwrap_or(b'?'))
                .collect(),
        )
    }
}

/// How many bytes [`latin1`] writes `text` as: one per character.
fn latin1_len(text: &str) -> usize {
    if text.is_ascii() {
        text.len()
    } else {
        text.chars().count()
    }
}

/// `String::from_utf8_lossy`, the strict check first: it is the faster of the two on the valid text
/// nearly all of it is.
pub fn lossy(text: &[u8]) -> std::borrow::Cow<'_, str> {
    std::str::from_utf8(text).map_or_else(|_| String::from_utf8_lossy(text), Into::into)
}

/// One line's text as htsjdk's line readers decode it: with the platform charset, UTF-8, through
/// an `InputStreamReader` for a plain VCF and `ByteArrayOutputStream.toString()` for a block
/// compressed one, both of which replace a sequence that does not decode with U+FFFD rather than
/// throw. So a VCF with a bad byte reads on, and fails, if at all, as its text then fails.
fn utf8_at(line: &[u8], _offset: u64) -> Result<std::borrow::Cow<'_, str>, String> {
    Ok(lossy(line))
}

/// `str::lines`' line: without its `\n`, and without a `\r` before that.
fn without_terminator(line: &str) -> &str {
    match line.strip_suffix('\n') {
        Some(line) => line.strip_suffix('\r').unwrap_or(line),
        None => line,
    }
}

/// [`TextSource::decode`] for a line whose counter is `line_number`: free of the source, so the
/// lines read ahead decode on every core.
#[allow(clippy::too_many_arguments)]
fn decode_at(
    file: &VcfFile,
    info_types: &htsjdk_vcf::record_parse::InfoTypes,
    samples: &std::sync::Arc<[String]>,
    sorted: bool,
    lazy: bool,
    deferred: Option<&std::sync::Arc<VcfGenotypeSource>>,
    line_number: usize,
    buffer: &[u8],
    offset: u64,
    raw: Option<&RawTypes>,
) -> Result<Option<Record>, Failure> {
    use htsjdk_vcf::genotype_parse::{parse_genotypes, DeferredVcfGenotypes, GenotypeContext};
    use htsjdk_vcf::genotypes_context::GenotypesContext;
    use htsjdk_vcf::record_parse::decode_line_with;

    let text = utf8_at(buffer, offset).map_err(Failure::Utf8)?;
    let line = without_terminator(&text);
    if let Some(record) = raw.and_then(|types| raw_record(line, &file.header, types)) {
        return Ok(Some(record));
    }
    let decoded = decode_line_with(
        line,
        &file.header,
        info_types,
        line_number,
        file.codec_version,
    )
    .map_err(|e| Failure::Parse(format!("{}: {}", e.class(), e.message())))?;
    let Some(decoded) = decoded else {
        // A `#` line: no record, no refusal, and no increment of the counter.
        return Ok(None);
    };
    let (mut variant, genotype_block) = (decoded.variant, decoded.genotype_block);
    // `parseVCFLine` increments on entry.
    let line_number = line_number + 1;
    if let Some(block) = genotype_block {
        if let Some(source) = deferred {
            let parser = DeferredVcfGenotypes::new(
                source,
                variant.alleles.clone(),
                &variant.contig,
                variant.start,
            );
            variant.genotypes = GenotypesContext::deferred_vcf(block, samples.clone(), parser);
            return Ok(Some(finish_record(variant, lazy, line)));
        }
        let context = GenotypeContext {
            line,
            header: &file.header,
            version: file.codec_version,
            contig: &variant.contig,
            pos: variant.start,
            line_number,
        };
        let genotypes = parse_genotypes(&block, &variant.alleles, &context)
            .map_err(|e| Failure::Parse(format!("{}: {}", e.class(), e.message())))?;
        variant.genotypes = GenotypesContext::lazy(genotypes, block, samples.clone());
        if !sorted {
            variant.genotypes.decode();
        }
    }
    Ok(Some(finish_record(variant, lazy, line)))
}

/// A decoded line's record, with the copy of its block [`read_lazy`] keeps.
fn finish_record(variant: VariantContext, lazy: bool, line: &str) -> Record {
    use htsjdk_vcf::record_parse::split_condensed_borrowed;
    let lazy_genotypes = lazy
        .then(|| {
            // As the genotypes hold it, when they do: the same columns split off the same way.
            variant
                .genotypes
                .unparsed()
                .map(str::to_string)
                .or_else(|| {
                    split_condensed_borrowed(line, '\t', NUM_STANDARD_FIELDS + 1, true)
                        .into_iter()
                        .nth(NUM_STANDARD_FIELDS)
                        .map(str::to_string)
                })
        })
        .flatten();
    Record {
        variant,
        lazy_genotypes,
        fully_decoded: false,
        raw: None,
        calls: None,
    }
}

/// `str::split_once` at an ASCII character. std's calls `memchr` and then `memcmp` for each one it
/// finds, which costs more than the few bytes between two of them; this looks at eight at a time.
pub fn cut(text: &str, by: u8) -> Option<(&str, &str)> {
    const ONES: u64 = u64::from_ne_bytes([1; 8]);
    let (eights, rest) = text.as_bytes().as_chunks::<8>();
    let in_eight = |eight: &[u8; 8]| {
        let differ = u64::from_le_bytes(*eight) ^ (ONES * u64::from(by));
        // The lowest high bit left is that of the first byte that does not differ.
        let found = differ.wrapping_sub(ONES) & !differ & (ONES << 7);
        (found != 0).then_some(found.trailing_zeros() as usize / 8)
    };
    let at = (eights.iter().enumerate())
        .find_map(|(n, eight)| Some(8 * n + in_eight(eight)?))
        .or_else(|| Some(8 * eights.len() + rest.iter().position(|&byte| byte == by)?))?;
    Some((&text[..at], &text[at + 1..]))
}

/// `str::split` at an ASCII character, as [`cut`] finds it.
pub fn fields(text: &str, by: u8) -> impl Iterator<Item = &str> {
    let mut rest = Some(text);
    std::iter::from_fn(move || {
        let text = rest?;
        let (field, after) = match cut(text, by) {
            Some((field, after)) => (field, Some(after)),
            None => (text, None),
        };
        rest = after;
        Some(field)
    })
}

/// [`fields`] for a text whose fields are a few bytes each, which are looked at one by one.
fn short_fields(text: &str, by: u8) -> impl Iterator<Item = &str> {
    let mut rest = Some(text);
    std::iter::from_fn(move || {
        let text = rest?;
        let at = text.bytes().position(|byte| byte == by);
        let (field, after) = text.split_at(at.unwrap_or(text.len()));
        rest = at.map(|_| &after[1..]);
        Some(field)
    })
}

/// Whether `list` is whole numbers between commas, each without a sign or a leading zero and of
/// up to nine digits, which an `int` always holds.
fn are_whole(list: &str) -> bool {
    let (mut digits, mut number) = (0, 0u32);
    for byte in list.bytes() {
        match byte {
            b',' if digits > 0 => (digits, number) = (0, 0),
            b'0'..=b'9' if digits < 9 && (digits == 0 || number > 0) => {
                digits += 1;
                number = 10 * number + u32::from(byte - b'0');
            }
            _ => return false,
        }
    }
    digits > 0
}

/// The columns of a [`Record::raw`] line up to FORMAT, and the samples' after it.
pub fn raw_columns(line: &str) -> Option<([&str; 9], &str)> {
    let mut rest = line;
    let mut columns = [""; 9];
    for column in &mut columns {
        (*column, rest) = cut(rest, b'\t')?;
    }
    Some((columns, rest))
}

/// The INFO of a [`Record::raw`] line with `values` put in it, both in the order of their keys.
pub fn with_info(info: &str, values: &[(&str, String)]) -> String {
    fn put(out: &mut String, parts: [&str; 3]) {
        if !out.is_empty() {
            out.push(';');
        }
        out.extend(parts);
    }
    let mut out = String::with_capacity(info.len() + 64);
    let mut values = values.iter().peekable();
    for field in fields(info, b';').filter(|field| *field != ".") {
        let key = cut(field, b'=').map_or(field, |(key, _)| key);
        let mut replaced = false;
        while let Some((new, value)) = values.next_if(|(new, _)| *new <= key) {
            put(&mut out, [new, "=", value]);
            replaced = *new == key;
        }
        if !replaced {
            put(&mut out, [field, "", ""]);
        }
    }
    for (new, value) in values {
        put(&mut out, [new, "=", value]);
    }
    out
}

/// `VariantContextUtils.calculateChromosomeCounts` as the encoder writes it, over the alleles
/// `called` by their place in a record of `alternates` alternate alleles.
pub fn chromosome_counts(
    alternates: usize,
    called: impl Iterator<Item = usize>,
) -> [(&'static str, String); 3] {
    let mut counts = vec![0u32; alternates + 1];
    called.for_each(|allele| counts[allele] += 1);
    let total: u32 = counts.iter().sum();
    let frequency = |count: &u32| f64::from(*count) / f64::from(total.max(1));
    let list = |texts: Vec<String>| texts.join(",");
    let alternates = &counts[1..];
    let frequencies = alternates.iter().map(frequency).map(format_vcf_double);
    [
        ("AC", list(alternates.iter().map(u32::to_string).collect())),
        ("AF", list(frequencies.collect())),
        ("AN", total.to_string()),
    ]
}

/// `value` in decimal, as `Display` writes it, for one written many times a record.
pub fn push_int(out: &mut String, value: i64) {
    let mut digits = [0u8; 20];
    let mut at = digits.len();
    let mut rest = value.unsigned_abs();
    loop {
        at -= 1;
        digits[at] = b'0' + (rest % 10) as u8;
        rest /= 10;
        if rest == 0 {
            break;
        }
    }
    if value < 0 {
        out.push('-');
    }
    for &digit in &digits[at..] {
        out.push(digit as char);
    }
}

/// What `%.2f` with `.00` trimmed prints for the double nearest `text`, when `text` is digits
/// with no leading zero and at most two decimals, 15 significant digits in all: the text padded
/// to two decimals, or without them when they are zero. That double is within 0.5 ulp of the
/// text, far inside the 0.005 that rounding to two places forgives. `None` for any other text.
fn plain_qual(text: &str) -> Option<std::borrow::Cow<'_, str>> {
    let (whole, decimals) = cut(text, b'.').unwrap_or((text, ""));
    let digits = |part: &str| part.bytes().all(|b| b.is_ascii_digit());
    let plain = !whole.is_empty()
        && digits(whole)
        && digits(decimals)
        && (whole == "0" || !whole.starts_with('0'))
        && decimals.len() <= 2
        && (decimals.is_empty() == (whole.len() == text.len()))
        && whole.trim_start_matches('0').len() + decimals.len() <= 15;
    if !plain {
        return None;
    }
    Some(if decimals.bytes().all(|b| b == b'0') {
        whole.into()
    } else if decimals.len() == 2 {
        text.into()
    } else {
        format!("{whole}.{decimals}0").into()
    })
}

/// A record line as the raw path reads it: the line the encoder would write for it, and its fixed
/// site columns. `None` for a line the grammar does not prove, which takes the full decode.
pub fn raw_record(line: &str, header: &VcfHeader, types: &RawTypes) -> Option<Record> {
    let line = without_terminator(line);
    if line.starts_with('#') {
        return None;
    }
    // The site columns, then the genotypes in one; INFO is the last where there are none.
    let expected = NUM_STANDARD_FIELDS + usize::from(!header.samples.is_empty());
    let mut parts = [""; NUM_STANDARD_FIELDS + 1];
    let mut rest = line;
    for part in &mut parts[..expected - 1] {
        (*part, rest) = cut(rest, b'\t')?;
    }
    parts[expected - 1] = rest;
    let parts = &parts[..expected];
    let (variant, mut raw) = raw_sites(line, parts, types)?;
    let info_at = parts[NUM_STANDARD_FIELDS - 1].as_ptr() as usize - line.as_ptr() as usize;
    let calls = types.calls.then(|| line[info_at..].to_string());
    if let Some(block) = parts.get(NUM_STANDARD_FIELDS) {
        let alleles = variant.alleles.len();
        if types.parsed && !genotypes_as_encoded(block, alleles, header.samples.len(), types) {
            return None;
        }
        match &types.columns {
            _ if !types.kept => {}
            None => {
                raw.push('\t');
                raw.push_str(block);
            }
            Some(columns) => {
                let read: Vec<&str> = fields(block, b'\t').collect();
                for &column in columns {
                    raw.push('\t');
                    raw.push_str(read[column]);
                }
            }
        }
    }
    Some(Record {
        variant,
        lazy_genotypes: None,
        fully_decoded: false,
        raw: Some(raw),
        calls,
    })
}

/// Whether the encoder writes back, byte for byte, the FORMAT column and the `samples` sample
/// columns of `block` once the codec has parsed them, for a record of `alleles` alleles.
///
/// FORMAT must be GT and then ascending keys, the order `calcVCFGenotypeKeys` sorts them into,
/// each declared and each with a value in some sample, without which the encoder drops it. FT is
/// left out for its own rules and GL for becoming PL. A sample's values must be the text their
/// parse prints: whole numbers without a sign or a leading zero, a GQ no more than the 99 it is
/// capped at, allele indices of the record between separators of one kind. A `.` is written
/// back, but for the last value, where the encoder trims it.
///
/// A line that is not `kept` is only read: it may have its keys in any order, none twice, with or
/// without a value, any GQ and a last `.`.
fn genotypes_as_encoded(block: &str, alleles: usize, samples: usize, types: &RawTypes) -> bool {
    use htsjdk_vcf::encoder::is_missing_value;
    let whole = |text: &str| are_whole(text) && !text.contains(',');
    // From 4.3 a value is percent-decoded.
    if block.contains('%') {
        return false;
    }
    let mut columns = fields(block, b'\t');
    let mut keys = [""; 32];
    let mut count = 0;
    for key in short_fields(columns.next().unwrap_or_default(), b':') {
        let ascending = match count {
            0 => key == "GT",
            1 => !key.is_empty(),
            n if types.kept => key > keys[n - 1],
            n => !key.is_empty() && !keys[..n].contains(&key),
        };
        let declared = types.declared.as_ref();
        if !ascending
            || count == keys.len()
            || (count > 0 && matches!(key, "GT" | "FT" | "GL"))
            || declared.is_some_and(|declared| !declared.formats.contains(key))
        {
            return false;
        }
        keys[count] = key;
        count += 1;
    }
    let mut seen = 0u32;
    let mut read = 0;
    for column in columns {
        read += 1;
        let mut last = "";
        for (at, value) in short_fields(column, b':').enumerate() {
            let written_back = match keys[..count].get(at) {
                None => false,
                Some(&"GT") => {
                    let separator = if value.bytes().any(|byte| byte == b'|') {
                        b'|'
                    } else {
                        b'/'
                    };
                    short_fields(value, separator).all(|index| {
                        index == "."
                            || (whole(index) && index.parse().is_ok_and(|i: usize| i < alleles))
                    })
                }
                Some(_) if value == "." => {
                    last = value;
                    continue;
                }
                Some(&"DP") => whole(value),
                Some(&"GQ") => whole(value) && (value.len() <= 2 || !types.kept),
                Some(&("AD" | "PL")) => are_whole(value),
                Some(_) => !value.is_empty(),
            };
            if !written_back {
                return false;
            }
            seen |= 1 << at;
            last = if at == 0 { "GT" } else { value };
        }
        if types.kept && is_missing_value(last) {
            return false;
        }
    }
    read == samples && (!types.kept || seen.count_ones() as usize == count)
}

/// What [`raw_record`] holds a line against.
pub struct RawTypes {
    /// The INFO ids either header has: whether the input's first declaration is a Flag, as the
    /// codec's `InfoTypes` decides, `None` where it has none; and whether the output has the id.
    info: foldhash::HashMap<String, (Option<bool>, bool)>,
    /// The other ids the output's header has, for a record with one it lacks is the encoder's to
    /// refuse; `None` when no header is held against the records.
    declared: Option<Declared>,
    /// Whether the line is kept to be written, or only proved.
    kept: bool,
    /// Whether its INFO and genotypes are kept to be read: [`Record::calls`].
    calls: bool,
    /// Whether the codec parses the genotypes, and so refuses a bad one and has the encoder write
    /// them; otherwise the block is copied whatever it holds.
    parsed: bool,
    /// The columns of the genotype block to write, FORMAT being 0; `None` for all, as read.
    columns: Option<Vec<usize>>,
}

struct Declared {
    filters: foldhash::HashSet<String>,
    formats: foldhash::HashSet<String>,
}

impl RawTypes {
    /// For lines read under `input` and written under `output`, whose genotypes the codec has
    /// `parsed` or not. `None` when a line cannot be known without the encoder: the samples are
    /// not the same ones.
    ///
    /// The block of an `input` whose samples are in order is copied, parsed or not, in the order it
    /// has: `output` may well name its columns otherwise.
    ///
    /// An `output` without samples is for a tool that drops the genotypes.
    pub fn new(input: &VcfHeader, output: &VcfHeader, parsed: bool) -> Option<Self> {
        let same_samples = || {
            let columns: Vec<usize> = output
                .samples
                .iter()
                .filter_map(|name| input.samples.iter().position(|read| read == name))
                .collect();
            let mut sorted = columns.clone();
            sorted.sort_unstable();
            (columns.len() == output.samples.len() && sorted.into_iter().eq(0..input.samples.len()))
                .then_some(columns)
        };
        let columns = if output.samples.is_empty() {
            Some(Vec::new())
        } else if input.samples.is_empty() {
            return None;
        } else if parsed && !is_sorted(&input.samples) {
            let samples = same_samples()?;
            (!samples.is_sorted()).then(|| {
                std::iter::once(0)
                    .chain(samples.into_iter().map(|at| at + 1))
                    .collect()
            })
        } else {
            None
        };
        Some(RawTypes {
            kept: true,
            parsed,
            columns,
            ..Self::unwritten(input, Some(output))
        })
    }

    /// For lines that are not written; with an `output`, one with an id it lacks is not taken.
    fn unwritten(input: &VcfHeader, output: Option<&VcfHeader>) -> Self {
        use htsjdk_vcf::header::LineType;
        let mut info: foldhash::HashMap<String, (Option<bool>, bool)> = Default::default();
        for line in &input.lines {
            if let HeaderLine::Compound {
                key, id, line_type, ..
            } = line
            {
                if key == "INFO" {
                    info.entry(id.clone())
                        .or_insert((Some(*line_type == LineType::Flag), output.is_none()));
                }
            }
        }
        let declared = output.map(|output| {
            let mut declared = Declared {
                filters: Default::default(),
                formats: Default::default(),
            };
            // The shapes `VcfEncoder::new` collects, both FILTER shapes included.
            for line in &output.lines {
                match line {
                    HeaderLine::Compound { key, id, .. } if key == "INFO" => {
                        info.entry(id.clone()).or_insert((None, true)).1 = true;
                    }
                    HeaderLine::Compound { key, id, .. } if key == "FORMAT" => {
                        declared.formats.insert(id.clone());
                    }
                    HeaderLine::Filter { id, .. } => {
                        declared.filters.insert(id.clone());
                    }
                    HeaderLine::Structured { key, fields } if key == "FILTER" => {
                        for (name, value) in fields {
                            if name == "ID" {
                                declared.filters.insert(value.clone());
                            }
                        }
                    }
                    _ => {}
                }
            }
            declared
        });
        RawTypes {
            info,
            declared,
            kept: false,
            calls: false,
            parsed: true,
            columns: None,
        }
    }
}

/// The site of a line whose eight site columns the encoder would write back exactly as they
/// are, and those columns; `None` for any other line, which then takes the codec's whole decode.
///
/// The fixed columns are proved by writing them as `VCFEncoder` does and comparing, but for QUAL,
/// which is written that way into the columns kept. INFO, the
/// costly one, is proved by a grammar under which `parseInfo` and `writeInfoString` are each
/// other's inverse: keys strictly ascending (the TreeMap's order, and no repeat for the HashMap
/// to fold), every entry non-empty, no `%` (the 4.3 transformer), no value on a Flag (a `=0` is
/// dropped), no empty value (it becomes `.`), and no bare key that is declared but not a Flag
/// (it becomes `.` too). Inside the grammar the codec cannot refuse the line either: the
/// alleles are bases with no repeat, POS and END are integers, nothing is empty, so the error
/// it would have raised is never skipped. The context carries no INFO attributes. The order of the
/// keys is for the writing only: a line that is not `kept` may have them in any.
fn raw_sites(line: &str, parts: &[&str], types: &RawTypes) -> Option<(VariantContext, String)> {
    use htsjdk_vcf::allele::Allele;
    use htsjdk_vcf::encoder::format_qual_value;
    use htsjdk_vcf::variant::NO_LOG10_PERROR;

    if parts[..NUM_STANDARD_FIELDS]
        .iter()
        .any(|part| part.is_empty())
    {
        return None;
    }
    let [contig, pos, id, reference, alts, qual, filter, info] = parts[..NUM_STANDARD_FIELDS]
    else {
        return None;
    };
    let bases = |text: &str| {
        text.bytes()
            .all(|b| matches!(b, b'A' | b'C' | b'G' | b'T' | b'N'))
    };
    // POS as `Integer.parseInt`-free digits that print back the same.
    if pos.len() > 18
        || !pos.bytes().all(|b| b.is_ascii_digit())
        || (pos.len() > 1 && pos.starts_with('0'))
    {
        return None;
    }
    let start: i64 = pos.parse().ok()?;
    if !bases(reference) {
        return None;
    }
    let mut alleles = vec![Allele::from_str(reference, true).ok()?];
    if alts != "." {
        for alt in fields(alts, b',') {
            if alt.is_empty()
                || !bases(alt)
                || alt == reference
                || alleles[1..].iter().any(|a| a.display_string() == alt)
            {
                return None;
            }
            alleles.push(Allele::from_str(alt, false).ok()?);
        }
    }
    let mut variant = VariantContext::new(contig, start, alleles);
    variant.id = id.to_string();
    // `parseQual`.
    let value: f64 = if qual == "." { 0.0 } else { qual.parse().ok()? };
    variant.log10_p_error = if qual == "." || (value < 0.0 && (value - -1.0).abs() < 1e-6) {
        NO_LOG10_PERROR
    } else {
        value / -10.0
    };
    let written = if !types.kept {
        String::new()
    } else if !variant.has_log10_p_error() {
        ".".to_string()
    } else if let Some(written) =
        plain_qual(qual).filter(|_| variant.phred_scaled_qual().to_bits() == value.to_bits())
    {
        // The double came back from `/ -10 * -10` unchanged, so it prints as its text does.
        written.into_owned()
    } else {
        format_qual_value(variant.phred_scaled_qual())
    };

    // `parseFilters`, and `getFilterString`'s sorted list.
    variant.filters = match filter {
        "." => None,
        "PASS" => Some(Vec::new()),
        "0" => return None,
        listed => {
            let filters: Vec<&str> = fields(listed, b';').collect();
            let declared = types.declared.as_ref();
            if filters.iter().any(|f| f.is_empty())
                || !filters.windows(2).all(|w| w[0] <= w[1])
                || declared.is_some_and(|d| filters.iter().any(|&f| !d.filters.contains(f)))
            {
                return None;
            }
            Some(filters.into_iter().map(str::to_string).collect())
        }
    };
    // INFO, and the END it may carry.
    // `parseInfo` refuses whitespace in INFO, so such a line is left for the codec to refuse. A
    // tab is a sites-only line's ninth column folded into INFO; a space is the line's own.
    if crate::base_class::any(info.as_bytes(), |b| {
        (b == b'\t') | (b == b' ') | (b == b'%')
    }) {
        return None;
    }
    if info != "." {
        let mut previous: Option<&str> = None;
        for field in fields(info, b';') {
            let (key, value) = match cut(field, b'=') {
                Some((key, value)) => (key, Some(value)),
                None => (field, None),
            };
            if key.is_empty() || (types.kept && previous.is_some_and(|p| p >= key)) {
                return None;
            }
            previous = Some(key);
            let (flag, declared) = match types.info.get(key) {
                Some(&known) => known,
                None => (None, types.declared.is_none()),
            };
            if !declared {
                return None;
            }
            match value {
                Some(value) => {
                    if value.is_empty() || flag == Some(true) {
                        return None;
                    }
                    if key == "END" {
                        variant.stop = value.parse().ok()?;
                    }
                }
                None => {
                    if flag == Some(false) {
                        return None;
                    }
                    if key == "END" {
                        return None;
                    }
                }
            }
        }
    }
    let at = |part: &str| part.as_ptr() as usize - line.as_ptr() as usize;
    let (qual_at, info_end) = (at(qual), at(info) + info.len());
    // QUAL is the one column the encoder rewrites in place (`626.4` is `626.40`): it is written
    // as the encoder writes it, around the columns as read.
    let mut site = String::new();
    if types.kept {
        // Room for the genotype block after it.
        site.reserve_exact(line.len() + written.len());
        site.push_str(&line[..qual_at]);
        site.push_str(&written);
        site.push_str(&line[qual_at + qual.len()..info_end]);
    }
    Some((variant, site))
}

impl TextSource {
    /// The exception the whole-file read would have thrown, given the first failure met here:
    /// the rest of the input is read for one that outranks it.
    fn resolve(&mut self, first: Failure) -> String {
        self.done = true;
        let (mut utf8, parse) = match first {
            Failure::Bytes(exception) => return exception,
            Failure::Utf8(exception) => (Some(exception), None),
            Failure::Parse(exception) => (None, Some(exception)),
        };
        // The lines read ahead come first, then the read failure that ended them.
        for ahead in std::mem::take(&mut self.pending) {
            if utf8.is_none() {
                utf8 = utf8_at(&ahead.line, ahead.offset).err();
            }
        }
        if let Some(exception) = self.pending_failure.take() {
            return exception;
        }
        loop {
            self.line.clear();
            match self.lines.read(&mut self.line) {
                Err(exception) => return exception,
                Ok(false) => break,
                Ok(true) => {}
            }
            if utf8.is_none() {
                utf8 = utf8_at(&self.line, self.offset).err();
            }
            self.offset += self.line.len() as u64;
        }
        utf8.or(parse).expect("a failure")
    }

    /// Whether a genotype block nothing looks at is copied without being parsed.
    fn copied(&self) -> bool {
        self.lazy && self.genotypes.is_some()
    }

    /// One line of the input `offset` bytes in, as the codec decodes it: `None` for a `#` line.
    fn decode(
        &mut self,
        file: &VcfFile,
        info_types: &htsjdk_vcf::record_parse::InfoTypes,
        buffer: &[u8],
        offset: u64,
    ) -> Result<Option<Record>, Failure> {
        let decoded = decode_at(
            file,
            info_types,
            &self.samples,
            self.sorted,
            self.lazy,
            self.genotypes.as_ref(),
            self.line_number,
            buffer,
            offset,
            None,
        );
        if let Ok(Some(_)) = decoded {
            self.line_number += 1;
        }
        decoded
    }

    /// The next lines read ahead and decoded on every core, into `pending`; false when the input
    /// had none left.
    fn read_ahead(&mut self, file: &VcfFile) -> bool {
        use rayon::prelude::*;
        if self.exhausted {
            return false;
        }
        let mut lines = Vec::with_capacity(AHEAD);
        let mut bytes = 0;
        while lines.len() < AHEAD && bytes < AHEAD_BYTES {
            let mut buffer = Vec::new();
            match self.lines.read(&mut buffer) {
                Err(exception) => {
                    self.pending_failure = Some(exception);
                    self.exhausted = true;
                    break;
                }
                Ok(false) => {
                    self.exhausted = true;
                    break;
                }
                Ok(true) => {}
            }
            let offset = self.offset;
            self.offset += buffer.len() as u64;
            bytes += buffer.len();
            // The counter this line meets: one more for every record line before it.
            let at = self.ahead_number;
            if !buffer.starts_with(b"#") {
                self.ahead_number += 1;
            }
            lines.push((buffer, offset, at));
        }
        let (samples, sorted, lazy) = (&self.samples, self.sorted, self.lazy);
        let deferred = self.genotypes.as_ref();
        // The header's INFO types, once for all the lines read ahead.
        let info_types = htsjdk_vcf::record_parse::InfoTypes::new(&file.header);
        let raw = self.raw.as_ref();
        let decoded: Vec<Ahead> = lines
            .into_par_iter()
            .with_min_len(256)
            .map(|(line, offset, at)| {
                let decoded = decode_at(
                    file,
                    &info_types,
                    samples,
                    sorted,
                    lazy,
                    deferred,
                    at,
                    &line,
                    offset,
                    raw,
                );
                Ahead {
                    line,
                    offset,
                    decoded,
                }
            })
            .collect();
        let any = !decoded.is_empty();
        self.pending.extend(decoded);
        any
    }

    fn next(&mut self, file: &VcfFile) -> Option<Result<Record, String>> {
        if self.done {
            return None;
        }
        loop {
            if self.pending.is_empty() {
                if let Some(exception) = self.pending_failure.take() {
                    return Some(Err(self.resolve(Failure::Bytes(exception))));
                }
                if !self.read_ahead(file) {
                    if let Some(exception) = self.pending_failure.take() {
                        return Some(Err(self.resolve(Failure::Bytes(exception))));
                    }
                    self.done = true;
                    return None;
                }
            }
            let ahead = self.pending.pop_front().expect("read ahead");
            // [`VcfReader::keep`] keeps the line of the record last handed out.
            self.line = ahead.line;
            match ahead.decoded {
                Ok(Some(record)) => {
                    self.line_number += 1;
                    // What a parse on first access sees: the codec stands on the line it read
                    // last, which is the one after the record handed out.
                    self.decoded |= record.raw.is_none();
                    if let Some(source) = self.genotypes.as_ref().filter(|_| self.decoded) {
                        let text = lossy(&self.line);
                        source.advance(self.line_number, without_terminator(&text));
                    }
                    return Some(Ok(record));
                }
                Ok(None) => continue,
                Err(failure) => return Some(Err(self.resolve(failure))),
            }
        }
    }
}

impl VcfReader {
    /// `VCFFileReader(file, false)` up to its header: the file opened and the header read, or the
    /// exception the whole-file read gave.
    pub fn open(path: &str) -> Result<VcfReader, String> {
        Self::open_with(path, GenotypeParsing::Eager)
    }

    /// [`VcfReader::open`] for a tool that does not look at the genotypes, or looks through
    /// `try_get`: a block is parsed on first access, as `LazyGenotypesContext` does, so a malformed
    /// one is refused only if something looks and a copy passes it through. A BCF input has its
    /// own reader and is unchanged.
    pub fn open_deferred(path: &str) -> Result<VcfReader, String> {
        Self::open_with(path, GenotypeParsing::Deferred)
    }

    fn open_with(path: &str, parsing: GenotypeParsing) -> Result<VcfReader, String> {
        if is_bcf(path) {
            let LazyVcf { mut file, records } = read_bcf_path(path)?;
            file.records = Vec::new();
            return Ok(VcfReader {
                file,
                source: Source::Bcf(records.into_iter()),
                ahead: None,
                handed: Vec::new(),
            });
        }
        let mut source = TextSource {
            lines: Lines::open(path).map_err(|e| format!("java.io.IOException: {e}"))?,
            offset: 0,
            line_number: 0,
            samples: std::sync::Arc::from(Vec::new()),
            sorted: true,
            lazy: false,
            genotypes: None,
            line: Vec::new(),
            done: false,
            pending: std::collections::VecDeque::new(),
            pending_failure: None,
            ahead_number: 0,
            exhausted: false,
            raw: None,
            decoded: false,
        };

        // The header is every `##` line and the one after them, which `read_header_frame` takes
        // as `#CHROM` or refuses.
        let mut header = Vec::new();
        loop {
            let start = header.len();
            match source.lines.read(&mut header) {
                Err(exception) => return Err(source.resolve(Failure::Bytes(exception))),
                Ok(false) => break,
                Ok(true) => {}
            }
            source.line_number += 1;
            if !header[start..].starts_with(b"##") {
                break;
            }
        }
        source.offset = header.len() as u64;
        // The header lines are counted; the records read ahead count on from them.
        source.ahead_number = source.line_number;
        let text = match utf8_at(&header, 0) {
            Ok(text) => text,
            Err(exception) => return Err(source.resolve(Failure::Utf8(exception))),
        };
        let file = match read_vcf(&text) {
            Ok(file) => file,
            Err(failure) => {
                // `TribbleIndexedFeatureReader.readHeader`, whatever the codec threw.
                return Err(source.resolve(Failure::Parse(format!(
                    "htsjdk.tribble.TribbleException$MalformedFeatureFile: Unable to parse header \
                     with error: {}, for input source: {}",
                    failure.error.message(),
                    crate::fingerprint::file_uri(path)
                ))));
            }
        };
        let samples = &file.header.samples;
        source.samples = std::sync::Arc::from(samples.clone());
        source.sorted = samples.windows(2).all(|pair| {
            htsjdk_vcf::genotype_type::compare_sample_names(&pair[0], &pair[1])
                != std::cmp::Ordering::Greater
        });
        source.lazy = is_sorted(samples) && !samples.is_empty();
        source.genotypes = (parsing == GenotypeParsing::Deferred && source.sorted)
            .then(|| VcfGenotypeSource::new(file.header.clone(), file.codec_version));
        Ok(VcfReader {
            file,
            source: Source::Text(Box::new(source)),
            ahead: None,
            handed: Vec::new(),
        })
    }

    /// The next record, or the exception the whole-file read gave.
    ///
    /// `WFIterator` reads the first record when the iterator is made and, in each `next()`, the
    /// one after before it returns: a record that fails to decode throws as the one before it is
    /// handed out, which is then lost.
    pub fn try_next(&mut self) -> Option<Result<Record, String>> {
        match &mut self.source {
            Source::Bcf(records) => records.next().map(Ok),
            Source::Text(source) => {
                let current = match self.ahead.take() {
                    Some(current) => current,
                    None => source.next(&self.file),
                };
                let record = match current {
                    Some(Ok(record)) => record,
                    other => {
                        self.ahead = Some(None);
                        return other;
                    }
                };
                // The source's line is overwritten before it is read again.
                std::mem::swap(&mut self.handed, &mut source.line);
                match source.next(&self.file) {
                    Some(Err(e)) => {
                        self.ahead = Some(None);
                        Some(Err(e))
                    }
                    next => {
                        self.ahead = Some(next);
                        Some(Ok(record))
                    }
                }
            }
        }
    }

    /// The rest of the input read, and the exception the whole-file read gave if there is one.
    pub fn check(&mut self) -> Result<(), String> {
        while let Some(record) = self.try_next() {
            record?;
        }
        Ok(())
    }

    /// Throw `exception` as a tool that had read its whole input first would: unless the rest of
    /// the input fails to read, which it would have thrown instead.
    pub fn fail(&mut self, exception: &str) -> ! {
        if let Err(read) = self.check() {
            die(&read);
        }
        die(exception)
    }

    /// [`VcfReader::fail`] for what a writer refused: its exception, or an I/O failure as a
    /// `main` returning it prints it.
    pub fn fail_write(&mut self, error: WriteError) -> ! {
        if let Err(read) = self.check() {
            die(&read);
        }
        match error {
            WriteError::Io(_) | WriteError::Other(_) => {
                eprintln!("Error: {error:?}");
                std::process::exit(1)
            }
            refused => die(&refused.exception()),
        }
    }

    /// The record [`VcfReader::try_next`] just returned, kept to be decoded again by
    /// [`VcfReader::restore`]: a text record as its line, a BCF record as it is.
    pub fn keep(&self, record: Record) -> Kept {
        match &self.source {
            Source::Bcf(_) => Kept::Record(Box::new(record)),
            Source::Text(_) => Kept::Line(self.handed.clone().into_boxed_slice()),
        }
    }

    /// A record [`VcfReader::keep`] kept, decoded again as it was the first time, with the INFO
    /// types of this reader's header, which the caller builds once for every record it restores.
    pub fn restore(
        &mut self,
        kept: Kept,
        info_types: &htsjdk_vcf::record_parse::InfoTypes,
    ) -> Record {
        match (kept, &mut self.source) {
            (Kept::Record(record), _) => *record,
            (Kept::Line(line), Source::Text(source)) => {
                // The counter only names a failing line, and this line has decoded once already.
                let line_number = source.line_number;
                let decoded = source.decode(&self.file, info_types, &line, 0);
                source.line_number = line_number;
                match decoded {
                    Ok(Some(record)) => record,
                    _ => unreachable!("a kept line decodes as it did"),
                }
            }
            (Kept::Line(_), Source::Bcf(_)) => unreachable!("a BCF record is kept whole"),
        }
    }

    /// From here on, a record whose line the encoder of `output` would write as this reader can
    /// tell keeps that line ([`Record::raw`]) and is not decoded past its fixed site columns: no
    /// INFO attribute, no genotype. For a tool that reads neither, changes no column and writes
    /// text VCF only; a BCF input has no lines to keep.
    pub fn raw_lines(&mut self, output: &VcfHeader) {
        if let Source::Text(source) = &mut self.source {
            source.raw = RawTypes::new(&self.file.header, output, !source.copied());
        }
    }

    /// `record` with its INFO and genotypes, where only its line was kept.
    pub fn decoded(&self, record: Record) -> Record {
        let (Some(line), Source::Text(source)) = (&record.raw, &self.source) else {
            return record;
        };
        let read = decode_at(
            &self.file,
            &htsjdk_vcf::record_parse::InfoTypes::new(&self.file.header),
            &source.samples,
            source.sorted,
            source.lazy,
            source.genotypes.as_ref(),
            0,
            line.as_bytes(),
            0,
            None,
        );
        read.ok().flatten().expect("a line the grammar proved")
    }

    /// [`VcfReader::raw_lines`] for a tool that writes no record: the lines are checked and
    /// decoded as there but not kept, and a record read so cannot be written. A line with an
    /// INFO, FILTER or FORMAT id that `declared` lacks is decoded whole.
    pub fn raw_positions(&mut self, declared: Option<&VcfHeader>) {
        if let Source::Text(source) = &mut self.source {
            source.raw = Some(RawTypes {
                parsed: !source.copied(),
                ..RawTypes::unwritten(&self.file.header, declared)
            });
        }
    }

    /// [`VcfReader::raw_positions`] for a tool that reads INFO or the genotypes as well, off the
    /// text [`Record::calls`] gives: a record that has it carries neither in its context.
    pub fn raw_calls(&mut self) {
        if let Source::Text(source) = &mut self.source {
            source.raw = Some(RawTypes {
                calls: true,
                ..RawTypes::unwritten(&self.file.header, None)
            });
        }
    }

    /// Every record, through `map`, into a writer at `path` with `header`: one record in memory at
    /// a time. What `map` or the writer refuses is thrown through [`VcfReader::fail`].
    pub fn copy_to(
        &mut self,
        path: &str,
        header: &VcfHeader,
        index_dictionary: Option<&[Sequence]>,
        mut map: impl FnMut(Record) -> Result<Record, String>,
    ) {
        let mut writer =
            VcfWriter::create(path, header, index_dictionary, MissingFields::default())
                .unwrap_or_else(|error| self.fail_write(error));
        while let Some(record) = self.next() {
            let record = map(record).unwrap_or_else(|exception| self.fail(&exception));
            writer
                .add(&record)
                .unwrap_or_else(|error| self.fail_write(error));
        }
        writer
            .finish()
            .unwrap_or_else(|error| self.fail_write(error));
    }
}

/// A record held for later at a fraction of its decoded size: see [`VcfReader::keep`].
pub enum Kept {
    Line(Box<[u8]>),
    Record(Box<Record>),
}

/// The records, dying with the whole-file read's exception at the first that fails.
impl Iterator for VcfReader {
    type Item = Record;

    fn next(&mut self) -> Option<Record> {
        self.try_next()
            .map(|record| record.unwrap_or_else(|exception| die(&exception)))
    }
}

/// [`VcfReader::fail`] for a tool that read several inputs whole, in order, before `exception`:
/// the first of them that fails to read throws instead. A reader's own failure is `exception`
/// with `files` the inputs before it.
pub fn fail_all(files: &mut [VcfReader], exception: &str) -> ! {
    for file in files {
        if let Err(read) = file.check() {
            die(&read);
        }
    }
    die(exception)
}

/// `FileExtensions.VCF_LIST`: what `IOUtil.unrollPaths` takes as a variant file rather than a list.
pub const VCF_LIST: [&str; 4] = [".vcf", ".vcf.gz", ".vcf.bgz", ".bcf"];

/// `IOUtil.unrollPaths`: a path whose file name ends in one of `extensions` is itself, and any other
/// is read as a list of paths, one per non-blank trimmed line, recursively.
///
/// The Java walks a stack and reverses what it collected, which is the input order, lists
/// expanded in place.
pub fn unroll_paths(inputs: &[String], extensions: &[&str]) -> Result<Vec<String>, String> {
    let mut stack: Vec<String> = inputs.to_vec();
    let mut output: Vec<String> = Vec::new();
    while let Some(path) = stack.pop() {
        let name = std::path::Path::new(&path)
            .file_name()
            .map(|n| n.to_string_lossy().into_owned())
            .unwrap_or_default();
        if extensions.iter().any(|ext| name.ends_with(ext)) {
            output.push(path);
            continue;
        }
        let text = std::fs::read_to_string(&path).map_err(|_| {
            format!(
                "java.lang.IllegalArgumentException: had trouble reading from {}",
                crate::fingerprint::file_uri(&path)
            )
        })?;
        stack.extend(
            text.lines()
                .map(str::trim)
                .filter(|l| !l.is_empty())
                .map(crate::fingerprint::host_path),
        );
    }
    output.reverse();
    Ok(output)
}

/// `VCFHeader.addMetaDataLine` for an unstructured line: it goes in only when no line of the
/// "other" kind (anything but INFO, FORMAT, FILTER and contig) already has its key, so of two
/// comments with one key the first is the one that stays.
pub fn add_other_meta_data_line(header: &mut VcfHeader, key: &str, value: &str) {
    let taken = header.lines.iter().any(|line| match line {
        HeaderLine::Unstructured { key: k, .. } | HeaderLine::Structured { key: k, .. } => k == key,
        _ => false,
    });
    if !taken {
        header.lines.push(HeaderLine::Unstructured {
            key: key.to_string(),
            value: value.to_string(),
        });
    }
}

/// The line htsjdk's `Log.error` prints: level, time, the tool's class name and the message parts
/// run together, a throwable among them by its `toString()`.
///
/// The time is `yyyy-MM-dd HH:mm:ss` in the JVM's zone, which the oracle image leaves at UTC.
pub fn log_error(tool: &str, message: &str) {
    log("ERROR", tool, message);
}

/// The same line at another of `Log.LogLevel`'s levels, named as the enum names it (`WARNING`).
pub fn log(level: &str, tool: &str, message: &str) {
    eprintln!("{}", log_line(level, tool, message));
}

/// What [`log`] prints, without the line's end.
pub fn log_line(level: &str, tool: &str, message: &str) -> String {
    let now = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|d| d.as_secs() as i64)
        .unwrap_or(0);
    let (days, seconds) = (now.div_euclid(86_400), now.rem_euclid(86_400));
    // Howard Hinnant's `civil_from_days`.
    let z = days + 719_468;
    let era = z.div_euclid(146_097);
    let doe = z - era * 146_097;
    let yoe = (doe - doe / 1_460 + doe / 36_524 - doe / 146_096) / 365;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let day = doy - (153 * mp + 2) / 5 + 1;
    let month = if mp < 10 { mp + 3 } else { mp - 9 };
    let year = yoe + era * 400 + i64::from(month <= 2);
    format!(
        "{level}\t{year:04}-{month:02}-{day:02} {:02}:{:02}:{:02}\t{tool}\t{message}",
        seconds / 3_600,
        seconds % 3_600 / 60,
        seconds % 60
    )
}

/// Print the line the JVM prints for an uncaught exception, and exit the way it does.
pub fn die(exception: &str) -> ! {
    eprintln!("Exception in thread \"main\" {exception}");
    std::process::exit(1);
}

/// One `SAMSequenceRecord`, with the one attribute a VCF contig line can carry.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Sequence {
    pub name: String,
    pub length: i64,
    /// `AS`, which `VCFContigHeaderLine` writes as `assembly`.
    pub assembly: Option<String>,
    /// `M5`, which only matters to `isSameSequence`.
    pub md5: Option<String>,
}

impl Sequence {
    /// `SAMSequenceRecord.toString`, with the index the dictionary gives it.
    pub fn describe(&self, index: usize) -> String {
        format!(
            "SAMSequenceRecord(name={},length={},dict_index={},assembly={},alternate_names=[])",
            self.name,
            self.length,
            index,
            self.assembly.as_deref().unwrap_or("null")
        )
    }
}

/// `VCFHeader.getSequenceDictionary`: one record per contig line, or `None` when there are none.
///
/// A contig line without a length reads as `UNKNOWN_SEQUENCE_LENGTH`, zero.
pub fn header_dictionary(header: &VcfHeader) -> Option<Vec<Sequence>> {
    let sequences: Vec<Sequence> = header
        .lines
        .iter()
        .filter_map(|line| match line {
            HeaderLine::Contig { fields, .. } => {
                let field = |key: &str| {
                    fields
                        .iter()
                        .find(|(k, _)| k == key)
                        .map(|(_, v)| v.clone())
                };
                Some(Sequence {
                    name: field("ID").unwrap_or_default(),
                    length: field("length").and_then(|l| l.parse().ok()).unwrap_or(0),
                    assembly: field("assembly"),
                    md5: None,
                })
            }
            _ => None,
        })
        .collect();
    if sequences.is_empty() {
        None
    } else {
        Some(sequences)
    }
}

/// The `@SQ` lines of a SAM text header, which is what a `.dict` and an interval list's header are.
pub fn parse_sam_dictionary(text: &str) -> Vec<Sequence> {
    text.lines()
        .filter(|line| line.starts_with("@SQ\t"))
        .map(|line| {
            let mut sequence = Sequence {
                name: String::new(),
                length: 0,
                assembly: None,
                md5: None,
            };
            for field in line.split('\t').skip(1) {
                let Some((tag, value)) = field.split_once(':') else {
                    continue;
                };
                match tag {
                    "SN" => sequence.name = value.to_string(),
                    "LN" => sequence.length = value.parse().unwrap_or(0),
                    "AS" => sequence.assembly = Some(value.to_string()),
                    "M5" => sequence.md5 = Some(value.to_string()),
                    _ => {}
                }
            }
            sequence
        })
        .collect()
}

/// `VCFHeader.setSequenceDictionary`: every contig line goes and one per sequence comes back, at the
/// sequence's dictionary index, with `ID`, `length` and -- only when the record has one --
/// `assembly`, in that order.
pub fn set_sequence_dictionary(header: &mut VcfHeader, dictionary: &[Sequence]) {
    header
        .lines
        .retain(|line| !matches!(line, HeaderLine::Contig { .. }));
    for (index, sequence) in dictionary.iter().enumerate() {
        let mut fields = vec![
            ("ID".to_string(), sequence.name.clone()),
            ("length".to_string(), sequence.length.to_string()),
        ];
        if let Some(assembly) = &sequence.assembly {
            fields.push(("assembly".to_string(), assembly.clone()));
        }
        header.lines.push(HeaderLine::Contig {
            index: index as i32,
            fields,
        });
    }
}

/// `SAMSequenceRecord.isSameSequence`, for two records at the same position in their dictionaries.
///
/// A zero length is unknown and matches any. The MD5s decide when both carry one, and the names do
/// otherwise; the assembly is not compared at all.
pub fn is_same_sequence(this: &Sequence, that: &Sequence) -> bool {
    if this.length != 0 && that.length != 0 && this.length != that.length {
        return false;
    }
    match (&this.md5, &that.md5) {
        (Some(a), Some(b)) => {
            a.trim_start_matches('0').to_lowercase() == b.trim_start_matches('0').to_lowercase()
        }
        _ => this.name == that.name,
    }
}

/// `SAMSequenceDictionary.assertSameDictionary`, as the `AssertionError` message it throws.
pub fn assert_same_dictionary(this: &[Sequence], that: &[Sequence]) -> Result<(), String> {
    let template = |detail: String| format!("SAM dictionaries are not the same: {detail}.");
    let mut those = that.iter().enumerate();
    for (index, this_sequence) in this.iter().enumerate() {
        match those.next() {
            None => {
                return Err(template(format!(
                    "{} is present in only one dictionary",
                    this_sequence.describe(index)
                )))
            }
            Some((that_index, that_sequence)) => {
                if !is_same_sequence(that_sequence, this_sequence) {
                    return Err(template(format!(
                        "{} was found when {} was expected",
                        that_sequence.describe(that_index),
                        this_sequence.describe(index)
                    )));
                }
            }
        }
    }
    if let Some((index, sequence)) = those.next() {
        return Err(template(format!(
            "{} is present in only one dictionary",
            sequence.describe(index)
        )));
    }
    Ok(())
}

/// `SAMSequenceDictionaryExtractor.extractDictionary`, for the shapes this repository's corpus has.
///
/// A FASTA is not read: `ReferenceSequenceFileFactory` looks for the `.dict` beside it. A VCF
/// contributes its contig lines -- and `null` when it has none, which is the one shape that comes
/// back empty-handed -- and a `.dict` or an interval list its `@SQ` lines.
pub fn extract_dictionary(path: &str) -> std::io::Result<Option<Vec<Sequence>>> {
    let candidate = std::path::Path::new(path);
    let extension = candidate
        .extension()
        .and_then(|e| e.to_str())
        .unwrap_or_default();
    match extension {
        "fasta" | "fa" | "fna" => {
            let text = std::fs::read_to_string(candidate.with_extension("dict"))?;
            Ok(Some(parse_sam_dictionary(&text)))
        }
        "vcf" => {
            let text = std::fs::read_to_string(path)?;
            let file = read_vcf(&text).map_err(|failure| {
                std::io::Error::new(std::io::ErrorKind::InvalidData, failure.error.message())
            })?;
            Ok(header_dictionary(&file.header))
        }
        _ => Ok(Some(parse_sam_dictionary(&std::fs::read_to_string(path)?))),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const HEADER: &str = "##fileformat=VCFv4.2\n\
        ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
        ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype quality\">\n\
        ##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n\
        ##contig=<ID=chr1,length=2000>\n";

    #[test]
    fn a_text_is_cut_where_std_cuts_it() {
        let text = "AC=2;;DB;AF=0.5,0.25;caf\u{e9};:\u{3b}\u{bb}END=12345678;ANN=x|y=z;";
        for from in text.char_indices().map(|(at, _)| at) {
            for by in [';', '=', ',', ':', '|', '\t'] {
                let text = &text[from..];
                assert_eq!(cut(text, by as u8), text.split_once(by));
                assert!(fields(text, by as u8).eq(text.split(by)));
            }
        }
    }

    fn file(samples: &str) -> String {
        format!(
            "{HEADER}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{samples}\n\
             chr1\t100\t.\tA\tG\t.\t.\t.\tGT:GQ:DP\t0/1:30:8\t0/0:.:.\n"
        )
    }

    #[test]
    fn sorted_samples_copy_the_genotype_block() {
        let vcf = read_lazy(&file("a\tb")).unwrap();
        let text = write_records(&vcf.file.header, &vcf.records).unwrap();
        assert!(text.ends_with("GT:GQ:DP\t0/1:30:8\t0/0:.:.\n"), "{text}");
    }

    #[test]
    fn unsorted_samples_are_decoded_and_re_encoded() {
        let vcf = read_lazy(&file("b\ta")).unwrap();
        assert!(vcf.records[0].lazy_genotypes.is_none());
        let text = write_records(&vcf.file.header, &vcf.records).unwrap();
        assert!(text.ends_with("GT:DP:GQ\t0/1:8:30\t0/0\n"), "{text}");
    }

    #[test]
    fn a_dictionary_mismatch_names_the_found_record_first() {
        let expected = parse_sam_dictionary("@SQ\tSN:chr1\tLN:2000\n@SQ\tSN:chr2\tLN:1500\n");
        let found = parse_sam_dictionary("@SQ\tSN:chr1\tLN:2000\tAS:x\n@SQ\tSN:chr2\tLN:1000\n");
        assert_eq!(
            assert_same_dictionary(&expected, &found).unwrap_err(),
            "SAM dictionaries are not the same: SAMSequenceRecord(name=chr2,length=1000,\
             dict_index=1,assembly=null,alternate_names=[]) was found when \
             SAMSequenceRecord(name=chr2,length=1500,dict_index=1,assembly=null,\
             alternate_names=[]) was expected."
        );
        assert!(assert_same_dictionary(&expected[..1], &found[..1]).is_ok());
    }

    #[test]
    fn a_compressed_name_is_bgzf_with_a_tabix_index_beside_it() {
        let dir = std::env::temp_dir().join(format!("vcf_io_gz_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("out.vcf.gz");
        let path = path.to_str().unwrap();
        let vcf = read_lazy(&file("a\tb")).unwrap();
        let dictionary = header_dictionary(&vcf.file.header).unwrap();
        write_output(path, &vcf.file.header, &vcf.records, Some(&dictionary)).unwrap();

        let bytes = std::fs::read(path).unwrap();
        assert!(bytes.ends_with(&htsjdk_bgzf::EMPTY_GZIP_BLOCK));
        let text = write_records(&vcf.file.header, &vcf.records).unwrap();
        assert_eq!(read_to_string(path).unwrap(), text);
        assert_eq!(read_path(path).unwrap().records, vcf.records);
        let index = std::fs::read(format!("{path}.tbi")).unwrap();
        assert!(htsjdk_bgzf::decompress_all(&index)
            .unwrap()
            .starts_with(b"TBI\x01"));
        assert!(!std::path::Path::new(&format!("{path}.idx")).exists());
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn only_the_compressed_vcf_list_is_block_compressed() {
        assert!(is_compressed_vcf("a.vcf.gz"));
        assert!(is_compressed_vcf("a.vcf.bgz"));
        assert!(!is_compressed_vcf("a.vcf"));
        assert!(!is_compressed_vcf("a.gz"));
    }

    /// What [`VcfReader`] hands over, record by record and then the failure, against [`read_path`].
    fn streamed(path: &str) -> Result<(VcfFile, Vec<Record>), String> {
        let mut reader = VcfReader::open(path)?;
        let mut records = Vec::new();
        while let Some(record) = reader.try_next() {
            records.push(record?);
        }
        Ok((reader.file, records))
    }

    #[test]
    fn the_stream_reads_what_the_whole_file_read_reads_and_fails_as_it_fails() {
        let dir = std::env::temp_dir().join(format!("vcf_io_stream_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let record = "chr1\t200\t.\tC\tT\t.\t.\t.\tGT:GQ:DP\t0/0:.:.\t1/1:9:3\n";
        let cases = [
            ("sorted", format!("{}{record}", file("a\tb")).into_bytes()),
            (
                "unsorted",
                format!("{}# x\r\n{record}", file("b\ta")).into_bytes(),
            ),
            ("no-newline", file("a\tb").trim_end().as_bytes().to_vec()),
            (
                "bad-record",
                format!("{}chr1\t5\n{record}", file("a\tb")).into_bytes(),
            ),
            ("no-chrom", HEADER.as_bytes().to_vec()),
            // A record refused early, a byte that is not UTF-8 later: the UTF-8 failure wins.
            (
                "utf8-after-record",
                [
                    format!("{}chr1\t5\n", file("a\tb")).as_bytes(),
                    b"chr1\t9\t\xff\n",
                ]
                .concat(),
            ),
            (
                "utf8-in-header",
                [
                    b"##fileformat=VCFv4.2\n##x=\xe2\n".as_slice(),
                    file("a\tb").as_bytes(),
                ]
                .concat(),
            ),
        ];
        for (name, bytes) in cases {
            for gz in [false, true] {
                let path = dir.join(format!("{name}.vcf{}", if gz { ".gz" } else { "" }));
                let bytes = if gz {
                    let mut bgzf = htsjdk_bgzf::BgzfWriter::new(Vec::new());
                    std::io::Write::write_all(&mut bgzf, &bytes).unwrap();
                    bgzf.into_inner().unwrap()
                } else {
                    bytes.clone()
                };
                std::fs::write(&path, bytes).unwrap();
                let path = path.to_str().unwrap();
                let whole = read_path(path).map(|vcf| {
                    let mut file = vcf.file;
                    file.records.clear();
                    file.skipped.clear();
                    (file, vcf.records)
                });
                assert_eq!(streamed(path), whole, "{name} gz={gz}");
            }
        }
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn a_refused_record_leaves_what_the_buffered_stream_had_flushed() {
        let dir = std::env::temp_dir().join(format!("vcf_io_refused_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("out.vcf");
        let path = path.to_str().unwrap();
        let vcf = read_lazy(&file("a\tb")).unwrap();
        let mut writer =
            VcfWriter::create(path, &vcf.file.header, None, MissingFields::default()).unwrap();
        // Whole lines past one buffer's worth: the first buffer reaches the file, the rest waits.
        let line = write_records(&vcf.file.header, &vcf.records).unwrap()
            [vcf.file.header.write().len()..]
            .len();
        let lines = JavaBuffered::SIZE / line + 2;
        for _ in 0..lines {
            writer.add(&vcf.records[0]).unwrap();
        }
        let flushed = std::fs::metadata(path).unwrap().len() as usize;
        let header = vcf.file.header.write().len();
        assert_eq!(
            flushed,
            header + (JavaBuffered::SIZE - header) / line * line
        );
        writer.finish().unwrap();
        assert_eq!(
            std::fs::metadata(path).unwrap().len() as usize,
            header + lines * line
        );
        std::fs::remove_dir_all(&dir).unwrap();
    }

    /// What [`Paths::both`] needs of a header, built once: the encoders leak their header.
    struct Paths<'f> {
        file: &'f VcfFile,
        info_types: htsjdk_vcf::record_parse::InfoTypes<'f>,
        raw_types: RawTypes,
        samples: std::sync::Arc<[String]>,
        encoders: Encoders,
    }

    impl<'f> Paths<'f> {
        fn new(file: &'f VcfFile) -> Self {
            Paths {
                file,
                info_types: htsjdk_vcf::record_parse::InfoTypes::new(&file.header),
                raw_types: RawTypes::new(
                    &file.header,
                    &file.header,
                    !is_sorted(&file.header.samples),
                )
                .expect("the same samples"),
                samples: std::sync::Arc::from(file.header.samples.clone()),
                encoders: Encoders::new(&file.header, MissingFields::Refuse),
            }
        }

        fn decode(&self, line: &str, raw: Option<&RawTypes>) -> Result<Record, Failure> {
            let sorted = is_sorted(&self.samples);
            let record = decode_at(
                self.file,
                &self.info_types,
                &self.samples,
                sorted,
                sorted && !self.samples.is_empty(),
                None,
                0,
                line.as_bytes(),
                0,
                raw,
            );
            record.map(|record| record.expect("a record line"))
        }

        /// One line through both paths: the raw path's line when it took the line, and the
        /// whole decode's line or refusal. A taken line must also decode, to the same site.
        fn both(&self, line: &str) -> (Option<String>, Result<String, String>) {
            let decode = |raw| self.decode(line, raw);
            let encode = |record: &Record| {
                let mut out = String::new();
                self.encoders
                    .encode(record, &mut out)
                    .map(|()| out)
                    .map_err(|e| encode_exception(&e))
            };
            let full = decode(None);
            let raw = decode(Some(&self.raw_types))
                .ok()
                .filter(|record| record.raw.is_some());
            let Some(raw) = raw else {
                let full = full
                    .map_err(|e| format!("{e:?}"))
                    .and_then(|record| encode(&record));
                return (None, full);
            };
            let full = full.unwrap_or_else(|e| {
                panic!("the raw path took a line the codec refuses: {e:?}\n{line}")
            });
            let (a, b) = (&raw.variant, &full.variant);
            assert_eq!(
                (
                    &a.contig,
                    a.start,
                    a.stop,
                    &a.id,
                    &a.alleles,
                    a.log10_p_error.to_bits(),
                    &a.filters
                ),
                (
                    &b.contig,
                    b.start,
                    b.stop,
                    &b.id,
                    &b.alleles,
                    b.log10_p_error.to_bits(),
                    &b.filters
                ),
                "{line}"
            );
            (Some(encode(&raw).unwrap_or_else(|e| e)), encode(&full))
        }
    }

    const RAW_HEADER: &str = "##fileformat=VCFv4.2\n\
        ##INFO=<ID=AC,Number=A,Type=Integer,Description=\"c\">\n\
        ##INFO=<ID=AF,Number=A,Type=Float,Description=\"f\">\n\
        ##INFO=<ID=DB,Number=0,Type=Flag,Description=\"dbsnp\">\n\
        ##INFO=<ID=END,Number=1,Type=Integer,Description=\"end\">\n\
        ##INFO=<ID=NOTE,Number=1,Type=String,Description=\"n\">\n\
        ##FILTER=<ID=q10,Description=\"q\">\n\
        ##FILTER=<ID=lowDP,Description=\"d\">\n\
        ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
        ##contig=<ID=chr1,length=2000>\n";

    /// Every line either takes the raw path and writes what the whole decode writes, or is left
    /// to the whole decode; the second list is lines the grammar must leave.
    #[test]
    fn a_raw_line_is_the_line_the_encoder_writes() {
        for samples in ["", "\tFORMAT\ta\tb", "\tFORMAT\tb\ta"] {
            let header =
                format!("{RAW_HEADER}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO{samples}\n");
            let file = read_vcf(&header).unwrap();
            let paths = Paths::new(&file);
            let block = if samples.is_empty() {
                ""
            } else {
                "\tGT\t0/0\t./."
            };
            let taken = [
                "chr1\t100\t.\tA\tG\t.\t.\t.",
                "chr1\t100\trs1\tA\tG,T\t50\tPASS\tAC=1,2;AF=0.5,0.25;DB",
                "chr1\t100\trs1\tAC\t.\t12.50\tlowDP;q10\tEND=150;NOTE=a=b",
                "chr1\t0\t.\tN\tA\t0\tq10\tAF=.,;NOTE=.",
                "chr1\t5\t.\tA\tC\t3.14\t.\tDB",
                "chr1\t100\t.\tA\tG\t50.0\t.\t.",
                "chr1\t100\t.\tA\tG\t626.4\t.\t.",
                "chr1\t100\t.\tA\tG\t-1\t.\t.",
                "chr1\t100\t.\tA\tG\t1e2\t.\t.",
                "chr1\t100\t.\tA\tG\t0.001\t.\t.",
            ];
            let left = [
                // htsjdk 5.0.0's `parseInfo` refuses a space in INFO; the codec raises it.
                "chr1\t100\trs1\tAC\t.\t12.50\tlowDP;q10\tEND=150;NOTE=a=b c",
                "chr1\t100\t.\ta\tG\t.\t.\t.",
                "chr1\t0100\t.\tA\tG\t.\t.\t.",
                "chr1\t100\t.\tA\tG\t.\tq10;lowDP\t.",
                "chr1\t100\t.\tA\tG\t.\tq10;\t.",
                "chr1\t100\t.\tA\tG\t.\t0\t.",
                "chr1\t100\t.\tA\tG\t.\t.\tAF=1;AC=2",
                "chr1\t100\t.\tA\tG\t.\t.\tAC=1;AC=2",
                "chr1\t100\t.\tA\tG\t.\t.\tAC=",
                "chr1\t100\t.\tA\tG\t.\t.\tNOTE",
                "chr1\t100\t.\tA\tG\t.\t.\tDB=0",
                "chr1\t100\t.\tA\tG\t.\t.\tNOTE=%3B",
                "chr1\t100\t.\tA\tG\t.\t.\tAC=1;;AF=2",
                "chr1\t100\t.\tA\tG\t.\t.\tEND=x",
                "chr1\t100\t.\tA\tG\tq\t.\t.",
                "chr1\t100\t.\tA\tA\t.\t.\t.",
                "chr1\t100\t.\tA\tG,G\t.\t.\t.",
                "chr1\t100\t.\tA\tG,.\t.\t.\t.",
                "chr1\t100\t.\tA\t<DEL>\t.\t.\t.",
                "chr1\t100\t\tA\tG\t.\t.\t.",
                "\tchr1\t100\t.\tA\tG\t.\t.\t.",
            ];
            for line in taken {
                let line = format!("{line}{block}");
                let (raw, full) = paths.both(&line);
                let raw = raw.unwrap_or_else(|| panic!("left: {line}"));
                assert_eq!(raw, full.unwrap_or_else(|e| e), "{line}");
            }
            for line in left {
                let line = format!("{line}{block}");
                assert_eq!(paths.both(&line).0, None, "{line}");
            }
        }
        // A key the header lacks is left for the encoder to refuse.
        let file = read_vcf(&format!(
            "{RAW_HEADER}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        ))
        .unwrap();
        let paths = Paths::new(&file);
        for line in [
            "chr1\t5\t.\tA\tC\t.\tzz\tUNDECLARED",
            "chr1\t5\t.\tA\tC\t.\t.\tAC=1;ZZ",
        ] {
            let (raw, full) = paths.both(line);
            assert!(raw.is_none() && full.is_err(), "{line}");
        }
    }

    /// INFO and the genotypes of random lines, good and bad: read off the line they are what the
    /// codec decodes, and a line it refuses is not read so.
    #[test]
    fn raw_calls_are_what_the_codec_decodes() {
        use htsjdk_vcf::variant::Value;
        let header =
            format!("{RAW_HEADER}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tb\ta\n");
        let file = read_vcf(&header).unwrap();
        let paths = Paths::new(&file);
        let types = RawTypes {
            calls: true,
            ..RawTypes::unwritten(&file.header, None)
        };
        let mut random = 11u64;
        let mut next = |n: usize| {
            random = random
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (random >> 33) as usize % n
        };
        let info = [
            ".",
            "AC=1",
            "AC=2,3",
            "DB",
            "END=120",
            "END=99",
            "ZZ=x",
            "ZZ=y,z",
            "AF=0.5",
            "YY",
            "NOTE=.",
            "END=x",
            "DB=0",
            "NOTE",
            "AC=",
            "",
            "NOTE=a%20b",
            "A B",
        ];
        let keys = [
            "GQ", "DP", "AD", "PL", "X", "GTA", "GQ", "DP", "AD", "PL", "FT", "GL", "GT", "",
        ];
        let genotypes = [
            "0/1", "1|2", "./.", ".", "0", "./1", "2/2", "0/3", "0/1|1", "", "/1",
        ];
        let values = [
            ".", "7", "0", "35", "120", "3,4,5", ".", "./.", "0,0,9", "07", "-1", "1.5", "3,.", "",
        ];
        let (mut taken, mut refused) = (0, 0);
        for _ in 0..60_000 {
            // The last of each list are the odd ones, and seldom drawn.
            let mut odd = |all: usize, plain: usize| {
                let seldom = next(12) == 0;
                next(if seldom { all } else { plain })
            };
            let infos: Vec<&str> = (0..1 + odd(4, 3))
                .map(|_| info[odd(info.len(), 10)])
                .collect();
            let format: Vec<&str> = std::iter::once("GT")
                .chain((0..odd(5, 4)).map(|_| keys[odd(keys.len(), 6)]))
                .collect();
            let mut line = format!("chr1\t100\t.\tA\tG,TT\t50\tPASS\t{}", infos.join(";"));
            line = format!("{line}\t{}", format.join(":"));
            for _ in 0..2 {
                line += "\t";
                line += genotypes[odd(genotypes.len(), 7)];
                for _ in 1..format.len() + usize::from(odd(40, 39) == 39)
                    - odd(2, 1).min(format.len() - 1)
                {
                    line += ":";
                    line += values[odd(values.len(), 7)];
                }
            }
            let full = paths.decode(&line, None);
            refused += usize::from(full.is_err());
            let Ok(raw) = paths.decode(&line, Some(&types)) else {
                assert!(full.is_err(), "{line}");
                continue;
            };
            let Some(calls) = raw.calls() else {
                continue;
            };
            taken += 1;
            let full = full.unwrap_or_else(|e| panic!("{e:?}: {line}")).variant;
            assert_eq!(
                (raw.variant.start, raw.variant.stop),
                (full.start, full.stop),
                "{line}"
            );
            for key in ["AC", "DB", "END", "ZZ", "AF", "YY", "NOTE"] {
                let value = full.attributes.iter().find(|(name, _)| name == key);
                let value = value.map(|(_, value)| match value {
                    Value::Bool(flag) => flag.to_string(),
                    Value::List(list) => {
                        let list = list.iter().map(|value| match value {
                            Value::Str(text) => text.as_str(),
                            other => panic!("{other:?}"),
                        });
                        list.collect::<Vec<_>>().join(",")
                    }
                    Value::Str(text) => text.clone(),
                    other => panic!("{other:?}"),
                });
                assert_eq!(calls.info(key), value.as_deref(), "{key}: {line}");
            }
            assert_eq!(calls.samples().count(), full.genotypes.len());
            for (at, (call, name)) in calls.samples().zip(&file.header.samples).enumerate() {
                let own = VcfHeader {
                    samples: vec![name.clone()],
                    ..file.header.clone()
                };
                assert_eq!(
                    call.decode(&raw.variant, &own, file.codec_version),
                    full.genotypes
                        .iter()
                        .skip(at)
                        .take(1)
                        .cloned()
                        .collect::<Vec<_>>(),
                    "{line}"
                );
            }
            for (call, genotype) in calls.samples().zip(full.genotypes.iter()) {
                let alleles = genotype.alleles.iter().map(|allele| {
                    (!allele.is_no_call())
                        .then(|| full.alleles.iter().position(|a| a == allele).unwrap())
                });
                let mut read =
                    htsjdk_vcf::variant::Genotype::new(&genotype.sample_name, Vec::new());
                for (key, value) in call.fields() {
                    match key {
                        "GT" => assert!(alleles.clone().eq(allele_indices(value)), "{line}"),
                        "GQ" => read.gq = value.parse().ok(),
                        "DP" => read.dp = value.parse().ok(),
                        "AD" => read.ad = Some(whole_numbers(value)),
                        "PL" => read.pl = Some(whole_numbers(value)),
                        _ => read.extended.push((key.into(), Value::Str(value.into()))),
                    }
                }
                assert_eq!(
                    (read.gq, read.dp, &read.ad, &read.pl, &read.extended),
                    (
                        genotype.gq,
                        genotype.dp,
                        &genotype.ad,
                        &genotype.pl,
                        &genotype.extended
                    ),
                    "{line}"
                );
            }
        }
        assert!(taken > 15_000 && refused > 5_000, "{taken} {refused}");
    }

    #[test]
    fn values_are_put_in_info_by_their_keys() {
        let put = |info: &str, values: &[(&str, &str)]| {
            let values: Vec<_> = values.iter().map(|(k, v)| (*k, v.to_string())).collect();
            with_info(info, &values)
        };
        let counts = [("AC", "1"), ("AF", "0.500"), ("AN", "2")];
        assert_eq!(put(".", &counts), "AC=1;AF=0.500;AN=2");
        assert_eq!(put("AC=0;AF=x;AN=9;DB", &counts), "AC=1;AF=0.500;AN=2;DB");
        assert_eq!(
            put("AA=1;AE;B=2", &counts),
            "AA=1;AC=1;AE;AF=0.500;AN=2;B=2"
        );
        assert_eq!(
            put("AC;zz=1", &[("AC", "3"), ("zzz", "4")]),
            "AC=3;zz=1;zzz=4"
        );
        let counts = chromosome_counts(2, [0, 2, 2, 1].into_iter());
        assert_eq!(with_info("AN=1", &counts), "AC=1,2;AF=0.250,0.500;AN=4");
        let counts = chromosome_counts(1, std::iter::empty());
        assert_eq!(with_info(".", &counts), "AC=0;AF=0.00;AN=0");
    }

    /// Genotypes the codec parses, because the samples are not in order: taken where the encoder
    /// writes the block back, in the output's order of samples, and left where it does not.
    #[test]
    fn raw_genotypes_are_the_ones_the_encoder_writes() {
        let formats: String = ["AB", "AD", "DP", "FT", "GL", "GQ", "PL"]
            .map(|id| format!("##FORMAT=<ID={id},Number=.,Type=String,Description=\"x\">\n"))
            .concat();
        let header = format!(
            "{}{formats}##contig=<ID=chr2,length=9>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\t\
             FORMAT\tb\ta\n",
            RAW_HEADER.replace("4.2", "4.3")
        );
        let file = read_vcf(&header).unwrap();
        let paths = Paths::new(&file);
        let site = "chr1\t100\t.\tA\tG,T\t50\tPASS\tAC=1,2";
        for block in [
            "GT\t0/1\t./.",
            "GT\t0\t1|2",
            "GT:AB:AD:DP:GQ:PL\t0/1:0.5:3,4,0:7:99:0,1,2\t1/1:.:0,9,0:.:5:7,0,0",
            "GT:AD:DP\t0/1\t./.:1,2,3:6",
            "GT:AB:DP\t0/1:.,.:3\t./.",
            "GT:DP:ZZ\t0/1:1:x\t0/1:2:y",
        ] {
            let (raw, full) = paths.both(&format!("{site}\t{block}"));
            // The last has an id no line declares.
            assert_eq!(raw.is_none(), block.contains("ZZ"), "{block}");
            if let Some(raw) = raw {
                assert_eq!(raw, full.unwrap(), "{block}");
            }
        }
        for block in [
            "GT:DP:AD\t0/1:7:3,4\t0/1:7:3,4",
            "GT:DP\t0/1:.\t0/1:7",
            "GT:DP:GQ\t0/1:.:3\t0/1:.:4",
            "GT:DP\t0/1:07\t0/1:7",
            "GT:DP\t0/1:-1\t0/1:7",
            "GT:GQ\t0/1:100\t0/1:7",
            "GT:GQ\t0/1:7.5\t0/1:7",
            "GT:AD\t0/1:3,.\t0/1:3,4",
            "GT:AB\t0/1:a%3Ab\t0/1:7",
            "GT:AB\t0/1:\t0/1:7",
            "GT:FT\t0/1:PASS\t0/1:q10",
            "GT:GL\t0/1:-1,0,-2\t0/1:-1,0,-2",
            "GT\t0/3\t0/1",
            "GT\t0/1|2\t0/1",
            "GT\t0//1\t0/1",
            "GT\t00/1\t0/1",
            "GT\t\t0/1",
            "GT\t0/1",
            "GT\t0/1:3\t0/1",
            "DP\t3\t4",
        ] {
            assert_eq!(paths.both(&format!("{site}\t{block}")).0, None, "{block}");
        }
        // Under a header with the samples in order, the columns follow it; under one without
        // samples there are none, and other samples than these are the encoder's to look up.
        let named = |samples: &[&str]| VcfHeader {
            lines: file.header.lines.clone(),
            samples: samples.iter().map(|name| name.to_string()).collect(),
        };
        let line = format!("{site}\tGT:DP\t0/1:7\t1/1:8");
        for (samples, written) in [
            (&["a", "b"][..], format!("{site}\tGT:DP\t1/1:8\t0/1:7")),
            (&[], site.to_string()),
        ] {
            let types = RawTypes::new(&file.header, &named(samples), true).unwrap();
            let record = raw_record(&line, &file.header, &types).unwrap();
            assert_eq!(record.raw, Some(written));
        }
        for samples in [&["a"][..], &["a", "c"], &["a", "a"]] {
            assert!(RawTypes::new(&file.header, &named(samples), true).is_none());
        }
        // The block of a file that has them in order is written as it stands under any header.
        let file = read_vcf(&header.replace("FORMAT\tb\ta", "FORMAT\ta\tb")).unwrap();
        for samples in [&["a", "b"][..], &["b", "a"], &["c", "d"]] {
            let types = RawTypes::new(&file.header, &named(samples), true).unwrap();
            let record = raw_record(&line, &file.header, &types).unwrap();
            assert_eq!(record.raw.as_ref(), Some(&line));
        }
    }

    #[test]
    fn a_plain_qual_prints_as_the_encoder_prints_it() {
        use htsjdk_vcf::encoder::format_qual_value;
        let mut rng = 0x9e3779b97f4a7c15u64;
        let mut checked = 0;
        for i in 0..300_000u64 {
            rng ^= rng << 13;
            rng ^= rng >> 7;
            rng ^= rng << 17;
            let whole = rng % [10, 1000, 100_000, 10_000_000_000_000][(i % 4) as usize];
            let text = match i % 3 {
                0 => format!("{whole}"),
                1 => format!("{whole}.{}", (rng >> 40) % 10),
                _ => format!("{whole}.{:02}", (rng >> 40) % 100),
            };
            let Some(written) = plain_qual(&text) else {
                continue;
            };
            let value: f64 = text.parse().unwrap();
            if (((value / -10.0) * -10.0) + 0.0).to_bits() == value.to_bits() {
                assert_eq!(format_qual_value(value), written, "{text}");
                checked += 1;
            }
        }
        assert!(checked > 100_000);
        for (text, written) in [
            ("0", "0"),
            ("7", "7"),
            ("308.94", "308.94"),
            ("626.4", "626.40"),
            ("5.0", "5"),
            ("5.00", "5"),
        ] {
            assert_eq!(plain_qual(text).as_deref(), Some(written));
        }
        for text in [
            "01",
            "1.",
            ".5",
            "1.234",
            "1e5",
            "-1",
            "+1",
            "1234567890123456",
            "nan",
        ] {
            assert_eq!(plain_qual(text), None, "{text}");
        }
    }

    /// Both paths over whole files: `RAW_SITES_CORPUS` is a `:`-separated list of VCFs, plain
    /// or gzipped. Every line the raw path takes must write what the whole decode writes.
    #[test]
    #[ignore = "needs RAW_SITES_CORPUS"]
    fn the_raw_path_over_a_corpus() {
        use rayon::prelude::*;
        use std::io::BufRead;
        let corpus = std::env::var("RAW_SITES_CORPUS").expect("RAW_SITES_CORPUS");
        for path in corpus.split(':') {
            let mut reader: Box<dyn BufRead> = Box::new(std::io::BufReader::new(
                flate2::read::MultiGzDecoder::new(std::fs::File::open(path).expect(path)),
            ));
            if !path.ends_with("gz") {
                reader = Box::new(std::io::BufReader::new(std::fs::File::open(path).unwrap()));
            }
            let mut header = String::new();
            let mut lines = reader.lines();
            for line in lines.by_ref() {
                let line = line.unwrap();
                header.push_str(&line);
                header.push('\n');
                if line.starts_with("#CHROM") {
                    break;
                }
            }
            let file = read_vcf(&header).unwrap();
            let paths = Paths::new(&file);
            let (mut total, mut taken) = (0usize, 0usize);
            let mut batch = Vec::new();
            let mut check = |batch: &mut Vec<String>| {
                let results: Vec<bool> = batch
                    .par_iter()
                    .map(|line| {
                        let (raw, full) = paths.both(line);
                        match raw {
                            Some(raw) => {
                                assert_eq!(raw, full.unwrap_or_else(|e| e), "{path}: {line}");
                                true
                            }
                            None => false,
                        }
                    })
                    .collect();
                total += results.len();
                taken += results.iter().filter(|&&t| t).count();
                batch.clear();
            };
            for line in lines {
                batch.push(line.unwrap());
                if batch.len() == 1 << 12 {
                    check(&mut batch);
                }
            }
            check(&mut batch);
            eprintln!("{path}: {taken} of {total} lines raw");
        }
    }
}
