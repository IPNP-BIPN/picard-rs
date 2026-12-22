//! `ValidateSamFile`.
//!
//! Ports `picard.sam.ValidateSamFile` + `htsjdk.samtools.SamFileValidator` at tags 3.4.0 / 4.2.0,
//! for **both output modes** (VERBOSE, the default, and SUMMARY), SAM text input, and an optional
//! reference. In VERBOSE mode the tool prints one raw [`SAMValidationError.toString`] line per error
//! as it is found (no timestamp, no banner); in SUMMARY mode it prints a `MetricsFile` histogram of
//! error-type counts (rendered by [`htsjdk_metrics`], with no command-line banner because
//! `SamFileValidator` adds none). Either mode prints `No errors found` when the file is clean, so
//! the whole output is compared raw.
//!
//! Covered so far are the header checks and the per-record checks that need no reference:
//!
//! - Header: version present/acceptable, empty read groups, missing/invalid read-group platform,
//!   and the empty-sequence-dictionary tracking (`REF_SEQ_TOO_LONG_FOR_BAI` is wired but never
//!   exercised by the corpus).
//! - Per record: a record missing its read group, a mapped read missing its `NM` tag (presence
//!   only, since there is no reference), the `QUAL == *` warning, and the first mapped read under
//!   an empty dictionary.
//! - Mate pairs (`SamFileValidator.validateMateFields` / `PairEndInfo.validateMates`): a paired
//!   read whose mate never arrives (`MATE_NOT_FOUND`), and the mate-field mismatches
//!   `MISMATCH_MATE_ALIGNMENT_START`, `MISMATCH_FLAG_MATE_NEG_STRAND`, `MISMATCH_MATE_REF_INDEX`,
//!   `MISMATCH_FLAG_MATE_UNMAPPED`, `MISMATCH_MATE_CIGAR_STRING` (via the `MC` tag), and
//!   `MATES_ARE_SAME_END`. Pairs are matched on one reference, as htsjdk's coordinate-sorted map
//!   does; cross-reference pairing and multi-leftover ordering are deferred.
//! - `SAMRecord.isValid()`, the reference-free / dictionary-independent subset, emitted first per
//!   record in htsjdk's own order: the unpaired-read flag checks (`INVALID_FLAG_PROPER_PAIR`,
//!   `INVALID_FLAG_MATE_UNMAPPED`, `INVALID_FLAG_MATE_NEG_STRAND`, `INVALID_FLAG_FIRST_OF_PAIR`,
//!   `INVALID_FLAG_SECOND_OF_PAIR`), the unmapped-read checks (`INVALID_FLAG_NOT_PRIM_ALIGNMENT`,
//!   `INVALID_FLAG_SUPPLEMENTARY_ALIGNMENT`, `INVALID_MAPPING_QUALITY`), the mapped-read
//!   `INVALID_CIGAR`, and `READ_GROUP_NOT_FOUND`.
//!
//! - The reference-based `NM` **value** check (`INVALID_TAG_NM`), when a `REFERENCE_SEQUENCE` is
//!   given: each mapped read's `NM` tag is compared against the value recomputed from the reference
//!   by [`md_and_nm`], reusing the same primitive as `SetNmMdAndUqTags`.
//! - The sort-order check (`SAMSortOrderChecker` / `RECORD_OUT_OF_ORDER`): each record is compared
//!   against the previous one under the header's comparator for `SO:coordinate`
//!   (`SAMRecordCoordinateComparator.fileOrderCompare`) and `SO:queryname` (`String.compareTo`).
//!   `unsorted` / `unknown` / a missing `SO` skip the check; `duplicate` is deferred.
//!
//! Deferred to follow-up slices (each entangled with a wider htsjdk surface): the rest of
//! `SAMRecord.isValid()` (the unpaired mate-reference checks, the paired branch's
//! reference/position checks, `INVALID_INSERT_SIZE`, the mapped read's empty-dictionary /
//! missing-reference-name checks, and `isValidReferenceIndexAndPosition`), the `duplicate`
//! sort order, the secondary base calls (`E2`/`U2`) and duplicate/`CG` tag checks, the header parser's own
//! validation errors (`HEADER_RECORD_MISSING_REQUIRED_TAG`, `MISSING_VERSION_NUMBER` when `VN` is
//! absent), BAM/CRAM input, and the quality-format detector.
//!
//! The quality-format detector is safe to defer here: `ValidateSamFile` calls
//! `generateBestGuess(SAM, Standard)`, the expected-quality branch with `checkExpected = false`,
//! which excludes Standard (Phred) only if some observed `QUAL` byte falls outside ASCII `[33,126]`.
//! Every spec-conformant SAM `QUAL` character is in `[33,126]`, so Standard always survives and the
//! tool never emits `INVALID_QUALITY_FORMAT` for conformant input.

use crate::set_nm_md_and_uq_tags::md_and_nm;
use std::collections::{BTreeMap, HashMap};

use htsjdk_bam::cigar::Cigar;
use htsjdk_bam::fasta::{read_fasta, FastaError};
use htsjdk_bam::header::SamHeader;
use htsjdk_bam::record::BamRecord;
use htsjdk_bam::sam_file::read_sam_with;
use htsjdk_bam::tag::Tag;
use htsjdk_bam::text_parse::{ParseError, ValidationStringency};

use crate::bam_stream::Records;
use crate::java_hash_map::JavaHashMap;
use crate::mates::Mates;

/// Why `ValidateSamFile` could not run: the input failed to parse, or the reference FASTA did.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum ValidateError {
    Parse(ParseError),
    Fasta(String),
}

impl From<ParseError> for ValidateError {
    fn from(e: ParseError) -> Self {
        ValidateError::Parse(e)
    }
}

impl From<FastaError> for ValidateError {
    fn from(e: FastaError) -> Self {
        ValidateError::Fasta(format!("{e:?}"))
    }
}

const READ_PAIRED: u16 = 0x1;
const PROPER_PAIR: u16 = 0x2;
const READ_UNMAPPED: u16 = 0x4;
const MATE_UNMAPPED: u16 = 0x8;
const READ_REVERSE: u16 = 0x10;
const MATE_REVERSE: u16 = 0x20;
const FIRST_OF_PAIR: u16 = 0x40;
const SECOND_OF_PAIR: u16 = 0x80;
const SECONDARY: u16 = 0x100;
const SUPPLEMENTARY: u16 = 0x800;

/// `SAMFileHeader.ACCEPTABLE_VERSIONS`.
const ACCEPTABLE_VERSIONS: [&str; 5] = ["1.0", "1.3", "1.4", "1.5", "1.6"];

/// `SAMReadGroupRecord.PlatformValue` (compared case-insensitively, as htsjdk uppercases first).
const PLATFORM_VALUES: [&str; 14] = [
    "BGI",
    "CAPILLARY",
    "DNBSEQ",
    "ELEMENT",
    "HELICOS",
    "ILLUMINA",
    "IONTORRENT",
    "LS454",
    "ONT",
    "OTHER",
    "PACBIO",
    "SINGULAR",
    "SOLID",
    "ULTIMA",
];

/// `GenomicIndexUtil.BIN_GENOMIC_SPAN` (512 MiB): a reference longer than this cannot be BAI-indexed.
const BIN_GENOMIC_SPAN: i64 = 512 * 1024 * 1024;

const WARNING: &str = "WARNING";
const ERROR: &str = "ERROR";

/// Accumulates a validation run. In verbose mode `out` gets one `SAMValidationError.toString` line
/// per error; in summary mode nothing is printed per error, but `counts` (keyed by the histogram
/// string `SEVERITY:TYPE`, ordered as htsjdk's `TreeMap` orders it) drives the summary histogram.
/// `count` is `errorsByType.getCount()`, which decides whether `No errors found` is printed.
struct Report<'a> {
    options: &'a Options,
    out: String,
    count: usize,
    counts: BTreeMap<(&'static str, &'static str), f64>,
    exceeded: bool,
    errors: usize,
    warnings: usize,
}

impl<'a> Report<'a> {
    fn new(options: &'a Options) -> Self {
        Report {
            options,
            out: String::new(),
            count: 0,
            counts: BTreeMap::new(),
            exceeded: false,
            errors: 0,
            warnings: 0,
        }
    }

    /// `errorsByType.increment` plus, in verbose mode, `out.println(error)`: bumps the count and the
    /// per-type bin, and renders one `SAMValidationError.toString` (there is never a file source
    /// here) when verbose.
    fn add(
        &mut self,
        severity: &'static str,
        ty: &'static str,
        record_number: Option<i64>,
        read_name: Option<&str>,
        message: &str,
    ) {
        // Once the verbose cap has been reached htsjdk is unwinding through
        // `MaxOutputExceededException`, so nothing further is recorded at all.
        if self.exceeded || self.options.drops(severity, ty) {
            return;
        }
        match severity {
            WARNING => self.warnings += 1,
            _ => self.errors += 1,
        }
        self.count += 1;
        *self.counts.entry((severity, ty)).or_insert(0.0) += 1.0;
        if !self.options.verbose {
            return;
        }
        self.out.push_str(severity);
        self.out.push_str("::");
        self.out.push_str(ty);
        self.out.push(':');
        if let Some(n) = record_number {
            if n > 0 {
                self.out.push_str(&format!("Record {n}, "));
            }
        }
        if let Some(r) = read_name {
            self.out.push_str(&format!("Read name {r}, "));
        }
        self.out.push_str(message);
        self.out.push('\n');
        if self.count >= self.options.max_output {
            self.exceeded = true;
        }
    }

    /// Counts what `other` has too, for a summary.
    fn merge(&mut self, other: Report) {
        self.count += other.count;
        self.errors += other.errors;
        self.warnings += other.warnings;
        for (which, n) in other.counts {
            *self.counts.entry(which).or_insert(0.0) += n;
        }
    }
}

/// An error of a verbose report, until those of the records before it are all there.
struct Found {
    /// The record at which it is found, and at which of the checks on it, in htsjdk's order.
    at: (i64, u8),
    severity: &'static str,
    ty: &'static str,
    record_number: Option<i64>,
    read_name: Option<String>,
    message: String,
}

/// What is wrong with a stretch of the records.
struct Findings<'a> {
    /// The place of the check that is being made.
    at: (i64, u8),
    /// Counts what goes in a summary, where the order is nothing.
    counted: Report<'a>,
    /// What goes in a verbose report.
    found: Vec<Found>,
}

impl Findings<'_> {
    /// As [`Report::add`].
    fn add(
        &mut self,
        severity: &'static str,
        ty: &'static str,
        record_number: Option<i64>,
        read_name: Option<&str>,
        message: &str,
    ) {
        let options = self.counted.options;
        if !options.verbose {
            (self.counted).add(severity, ty, record_number, read_name, message);
        } else if !options.drops(severity, ty) {
            self.found.push(Found {
                at: self.at,
                severity,
                ty,
                record_number,
                read_name: read_name.map(str::to_string),
                message: message.to_string(),
            });
        }
    }

    /// Has the report say what was found of the records after those it has.
    fn tell(&mut self, report: &mut Report) {
        self.found.sort_by_key(|found| found.at);
        for found in self.found.drain(..) {
            let name = found.read_name.as_deref();
            let (severity, ty) = (found.severity, found.ty);
            report.add(severity, ty, found.record_number, name, &found.message);
        }
    }
}

/// `SamFileValidator.validateHeader`, restricted to the reference-free checks in scope.
fn validate_header(header: &SamHeader, rep: &mut Report) {
    // Version: getVersion() is the @HD VN attribute. (A missing VN is a parser-level error here and
    // is deferred; if present it must be one of the acceptable versions.)
    match header.attributes.get("VN") {
        None => rep.add(
            ERROR,
            "MISSING_VERSION_NUMBER",
            None,
            None,
            "Header has no version number",
        ),
        Some(v) if !ACCEPTABLE_VERSIONS.contains(&v) => rep.add(
            ERROR,
            "INVALID_VERSION_NUMBER",
            None,
            None,
            &format!(
                "Header version: {v} does not match any of the acceptable versions: {}",
                ACCEPTABLE_VERSIONS.join(", ")
            ),
        ),
        Some(_) => {}
    }

    // Sequence dictionary: an empty one only arms a warning that fires on the first mapped read.
    if !header.sequences.is_empty() {
        let long: Vec<&str> = header
            .sequences
            .iter()
            .filter(|s| s.length as i64 > BIN_GENOMIC_SPAN)
            .map(|s| s.name.as_str())
            .collect();
        if !long.is_empty() {
            rep.add(
                WARNING,
                "REF_SEQ_TOO_LONG_FOR_BAI",
                None,
                None,
                &format!(
                    "Reference sequences are too long for BAI indexing: {}",
                    long.join(", ")
                ),
            );
        }
    }

    if header.read_groups.is_empty() {
        rep.add(
            ERROR,
            "MISSING_READ_GROUP",
            None,
            None,
            "Read groups is empty",
        );
    }

    // Read groups: duplicate id, then missing / invalid platform.
    let mut seen: Vec<&str> = Vec::new();
    for rg in &header.read_groups {
        let id = rg.id.as_str();
        if seen.contains(&id) {
            rep.add(
                ERROR,
                "DUPLICATE_READ_GROUP_ID",
                None,
                None,
                &format!("Duplicate read group id: {id}"),
            );
        } else {
            seen.push(id);
        }

        match rg.attributes.get("PL") {
            None | Some("") => rep.add(
                ERROR,
                "MISSING_PLATFORM_VALUE",
                None,
                Some(id),
                "A platform (PL) attribute was not found for read group ",
            ),
            Some(pl) if !PLATFORM_VALUES.contains(&pl.to_ascii_uppercase().as_str()) => rep.add(
                ERROR,
                "INVALID_PLATFORM_VALUE",
                None,
                Some(id),
                &format!(
                    "The platform (PL) attribute ({pl}) + was not one of the valid values for read group "
                ),
            ),
            Some(_) => {}
        }
    }
}

/// `SamFileValidator.PairEndInfo`: the per-read view kept while waiting to meet a read's mate,
/// carrying both the read's own fields and what the read asserts about its mate.
#[derive(Default)]
struct PairEndInfo {
    read_alignment_start: i32,
    read_reference_index: i32,
    read_neg_strand: bool,
    read_unmapped: bool,
    read_cigar: Cigar,
    mate_alignment_start: i32,
    mate_reference_index: i32,
    mate_neg_strand: bool,
    mate_unmapped: bool,
    mate_cigar: String,
    has_mate_cigar: bool,
    first_of_pair: bool,
    record_number: i64,
}

impl PairEndInfo {
    /// Makes this the view of `rec`, in the space the last one took.
    fn set(&mut self, rec: &BamRecord, record_number: i64) {
        self.read_alignment_start = rec.alignment_start;
        self.read_reference_index = rec.reference_index;
        self.read_neg_strand = rec.flags & READ_REVERSE != 0;
        self.read_unmapped = rec.flags & READ_UNMAPPED != 0;
        self.read_cigar.clone_from(&rec.cigar);
        self.mate_alignment_start = rec.mate_alignment_start;
        self.mate_reference_index = rec.mate_reference_index;
        self.mate_neg_strand = rec.flags & MATE_REVERSE != 0;
        self.mate_unmapped = rec.flags & MATE_UNMAPPED != 0;
        self.mate_cigar.clear();
        self.has_mate_cigar = rec.tags.with_str(Tag::new(b"MC"), |cigar| {
            cigar.map(|cigar| self.mate_cigar.push_str(cigar)).is_some()
        });
        self.first_of_pair = rec.flags & FIRST_OF_PAIR != 0;
        self.record_number = record_number;
    }
}

/// Whether `text` is what [`Cigar::to_text`] writes for `cigar`, read from its end.
fn is_text_of(text: &str, cigar: &Cigar) -> bool {
    if cigar.is_empty() {
        return text == cigar.to_text();
    }
    let mut rest = text.as_bytes();
    let mut ends_with = |byte: u8| match rest.split_last() {
        Some((&last, before)) => {
            rest = before;
            last == byte
        }
        None => false,
    };
    let all = cigar.elements.iter().rev().all(|element| {
        let mut length = element.length;
        let mut same = ends_with(element.op.to_char());
        loop {
            same = same && ends_with(b'0' + (length % 10) as u8);
            length /= 10;
            if length == 0 || !same {
                return same;
            }
        }
    });
    all && rest.is_empty()
}

/// `PairEndInfo.validateMateFields(end1, end2)`: the mate fields `end1` asserts must agree with
/// `end2`'s own fields. All errors carry `end1`'s record number.
fn validate_mate_fields(
    end1: &PairEndInfo,
    end2: &PairEndInfo,
    read_name: &str,
    rep: &mut Findings,
) {
    let rn = Some(end1.record_number);
    if end1.mate_alignment_start != end2.read_alignment_start {
        rep.add(
            ERROR,
            "MISMATCH_MATE_ALIGNMENT_START",
            rn,
            Some(read_name),
            "Mate alignment does not match alignment start of mate",
        );
    }
    if end1.mate_neg_strand != end2.read_neg_strand {
        rep.add(
            ERROR,
            "MISMATCH_FLAG_MATE_NEG_STRAND",
            rn,
            Some(read_name),
            "Mate negative strand flag does not match read negative strand flag of mate",
        );
    }
    if end1.mate_reference_index != end2.read_reference_index {
        rep.add(
            ERROR,
            "MISMATCH_MATE_REF_INDEX",
            rn,
            Some(read_name),
            "Mate reference index (MRNM) does not match reference index of mate",
        );
    }
    if end1.mate_unmapped != end2.read_unmapped {
        rep.add(
            ERROR,
            "MISMATCH_FLAG_MATE_UNMAPPED",
            rn,
            Some(read_name),
            "Mate unmapped flag does not match read unmapped flag of mate",
        );
    }
    if end1.has_mate_cigar && !is_text_of(&end1.mate_cigar, &end2.read_cigar) {
        rep.add(
            ERROR,
            "MISMATCH_MATE_CIGAR_STRING",
            rn,
            Some(read_name),
            "Mate CIGAR string does not match CIGAR string of mate",
        );
    }
}

/// `PairEndInfo.validateMates`: both directions, then the both-marked-same-end check (reported once,
/// against the first-seen read's record number).
fn validate_mates(first: &PairEndInfo, second: &PairEndInfo, read_name: &str, rep: &mut Findings) {
    validate_mate_fields(first, second, read_name, rep);
    validate_mate_fields(second, first, read_name, rep);
    if first.first_of_pair == second.first_of_pair {
        let which = if first.first_of_pair {
            "first"
        } else {
            "second"
        };
        rep.add(
            ERROR,
            "MATES_ARE_SAME_END",
            Some(first.record_number),
            Some(read_name),
            &format!("Both mates are marked as {which} of pair"),
        );
    }
}

/// `SAMRecord.isValid`, restricted to the reference-free, dictionary-independent flag / mapping /
/// CIGAR / read-group checks, emitted in htsjdk's own order. Every error carries the record number
/// (`SamFileValidator` calls `setRecordNumber` on each). The mate-reference checks for unpaired
/// reads, the paired branch's reference/position checks, `INVALID_INSERT_SIZE`, the mapped read's
/// empty-dictionary / missing-reference-name checks, and `isValidReferenceIndexAndPosition` are
/// deferred (each needs the mate reference, the insert-size bound, or the sequence dictionary).
/// Answers whether the record names a read group of the header.
fn is_valid_record(
    header: &SamHeader,
    rec: &BamRecord,
    record_number: i64,
    rep: &mut Findings,
) -> bool {
    let rn = Some(record_number);
    let name = Some(rec.read_name.as_str());
    let paired = rec.flags & READ_PAIRED != 0;
    let unmapped = rec.flags & READ_UNMAPPED != 0;

    if !paired {
        if rec.flags & PROPER_PAIR != 0 {
            rep.add(
                ERROR,
                "INVALID_FLAG_PROPER_PAIR",
                rn,
                name,
                "Proper pair flag should not be set for unpaired read.",
            );
        }
        if rec.flags & MATE_UNMAPPED != 0 {
            rep.add(
                ERROR,
                "INVALID_FLAG_MATE_UNMAPPED",
                rn,
                name,
                "Mate unmapped flag should not be set for unpaired read.",
            );
        }
        if rec.flags & MATE_REVERSE != 0 {
            rep.add(
                ERROR,
                "INVALID_FLAG_MATE_NEG_STRAND",
                rn,
                name,
                "Mate negative strand flag should not be set for unpaired read.",
            );
        }
        if rec.flags & FIRST_OF_PAIR != 0 {
            rep.add(
                ERROR,
                "INVALID_FLAG_FIRST_OF_PAIR",
                rn,
                name,
                "First of pair flag should not be set for unpaired read.",
            );
        }
        if rec.flags & SECOND_OF_PAIR != 0 {
            rep.add(
                ERROR,
                "INVALID_FLAG_SECOND_OF_PAIR",
                rn,
                name,
                "Second of pair flag should not be set for unpaired read.",
            );
        }
    }

    if unmapped {
        if rec.flags & SECONDARY != 0 {
            rep.add(
                ERROR,
                "INVALID_FLAG_NOT_PRIM_ALIGNMENT",
                rn,
                name,
                "Secondary alignment flag should not be set for unmapped read.",
            );
        }
        if rec.flags & SUPPLEMENTARY != 0 {
            rep.add(
                ERROR,
                "INVALID_FLAG_SUPPLEMENTARY_ALIGNMENT",
                rn,
                name,
                "Supplementary alignment flag should not be set for unmapped read.",
            );
        }
        if rec.mapping_quality != 0 {
            rep.add(
                ERROR,
                "INVALID_MAPPING_QUALITY",
                rn,
                name,
                "MAPQ should be 0 for unmapped read.",
            );
        }
    } else if rec.cigar.elements.is_empty() {
        // (MAPQ >= 256 is unreachable: the field is a single byte.)
        rep.add(
            ERROR,
            "INVALID_CIGAR",
            rn,
            name,
            "CIGAR should have > zero elements for mapped read.",
        );
    }

    // The RG ID, when present, must resolve in the header.
    rec.tags.with_str(Tag::new(b"RG"), |id| {
        let Some(id) = id else {
            return false;
        };
        let known = header.read_groups.iter().any(|rg| rg.id == id);
        if !known {
            rep.add(
                ERROR,
                "READ_GROUP_NOT_FOUND",
                rn,
                name,
                &format!("RG ID on SAMRecord not found in header: {id}"),
            );
        }
        known
    })
}

/// What the sort-order check asks of a record.
#[derive(Default)]
struct Place {
    read_name: String,
    reference_index: i32,
    alignment_start: i32,
}

impl Place {
    /// Makes this the place of `rec`, in the space the last one took.
    fn set(&mut self, rec: &BamRecord) {
        self.read_name.clone_from(&rec.read_name);
        self.reference_index = rec.reference_index;
        self.alignment_start = rec.alignment_start;
    }
}

/// The header sort orders that carry a comparator (`SortOrder.getComparatorInstance`). `unsorted`,
/// `unknown`, a missing `SO`, and `duplicate` (deferred) get no order check.
enum SortOrder {
    Coordinate,
    Queryname,
    Unchecked,
}

impl SortOrder {
    fn of(header: &SamHeader) -> Self {
        match header.attributes.get("SO") {
            Some("coordinate") => SortOrder::Coordinate,
            Some("queryname") => SortOrder::Queryname,
            _ => SortOrder::Unchecked,
        }
    }

    fn name(&self) -> &'static str {
        match self {
            SortOrder::Coordinate => "coordinate",
            SortOrder::Queryname => "queryname",
            SortOrder::Unchecked => "unsorted",
        }
    }

    /// `SAMRecordCoordinateComparator` / `SAMRecordQueryNameComparator` `fileOrderCompare`. `prev` is
    /// in order iff this is `<= 0`.
    fn file_order_compare(&self, prev: &Place, rec: &Place) -> i32 {
        match self {
            SortOrder::Coordinate => {
                let (r1, r2) = (prev.reference_index, rec.reference_index);
                if r1 == -1 {
                    return if r2 == -1 { 0 } else { 1 };
                }
                if r2 == -1 {
                    return -1;
                }
                if r1 != r2 {
                    return r1 - r2;
                }
                prev.alignment_start - rec.alignment_start
            }
            // compareReadNames is String.compareTo, i.e. UTF-16 code-unit order, which equals Rust's
            // byte order for the ASCII read names in practice.
            SortOrder::Queryname => match prev.read_name.cmp(&rec.read_name) {
                std::cmp::Ordering::Less => -1,
                std::cmp::Ordering::Equal => 0,
                std::cmp::Ordering::Greater => 1,
            },
            SortOrder::Unchecked => 0,
        }
    }
}

/// The tool's arguments, with Picard's defaults.
#[derive(Debug, Clone)]
pub struct Options {
    /// `MODE`: VERBOSE prints one line per error, SUMMARY prints the histogram of counts.
    pub verbose: bool,
    /// `IGNORE`: error types dropped before they are counted.
    pub ignore: Vec<String>,
    /// `IGNORE_WARNINGS`: drop every warning, which also removes it from the exit code.
    pub ignore_warnings: bool,
    /// `SKIP_MATE_VALIDATION`: skip the mate checks and the unmatched-pair pass.
    pub skip_mate_validation: bool,
    /// `MAX_OUTPUT`, 100: in verbose mode, the error that reaches this count is the last one.
    pub max_output: usize,
}

impl Options {
    /// `addError`: an ignored type never reaches the counters, and neither does a warning when
    /// warnings are ignored.
    fn drops(&self, severity: &str, ty: &str) -> bool {
        severity == WARNING && self.ignore_warnings || self.ignore.iter().any(|t| t == ty)
    }
}

impl Default for Options {
    fn default() -> Self {
        Options {
            verbose: true,
            ignore: Vec::new(),
            ignore_warnings: false,
            skip_mate_validation: false,
            max_output: 100,
        }
    }
}

/// What a validation found: its report, and the counts the exit code is derived from.
pub struct Validation {
    pub report: String,
    pub errors: usize,
    pub warnings: usize,
}

impl Validation {
    /// `ValidateSamFile.ReturnTypes`: 0 clean, 1 warnings only, 2 errors and warnings, 3 errors
    /// only. It is the tool's answer rather than a failure, which is why the row records it.
    pub fn exit_code(&self) -> i32 {
        match (self.errors, self.warnings) {
            (0, 0) => 0,
            (0, _) => 1,
            (_, 0) => 3,
            _ => 2,
        }
    }
}

/// A read whose mate has not come.
#[derive(Default)]
struct Waiting {
    end: PairEndInfo,
    /// Which of the [`Stretch::steps`] is its.
    step: usize,
}

/// What a thread has of a stretch of the records, or of the one that was read last.
struct Stretch<'a, N> {
    findings: Findings<'a>,
    nm_of: Option<N>,
    /// The first record's number, and the places of the first and the last.
    ends: Option<(i64, Place, Place)>,
    /// The reads whose mates have not come within the stretch.
    waiting: Mates<Waiting>,
    /// What each read that has a mate to wait for adds to the number that wait: one, or it is the
    /// mate of one of them and takes it away.
    steps: Vec<i32>,
    /// Done with, to be written over.
    spare: Vec<Waiting>,
    /// Reused.
    place: Place,
    second: PairEndInfo,
    /// The first mapped record's number, asked for where the dictionary is empty.
    mapped: Option<i64>,
}

/// What a stretch of the records leaves to the next one.
struct Sofar<'a> {
    /// The verbose report, or that of the header.
    report: Report<'a>,
    prev: Option<Place>,
    waiting: Mates<Waiting>,
    /// The most that have waited at a time.
    most: usize,
    /// Armed by an empty dictionary, disarmed by the first mapped read it reports on.
    dict_empty_pending: bool,
}

struct Checks<'a> {
    header: &'a SamHeader,
    options: &'a Options,
    /// The comparator from the header's `SO`.
    sort_order: SortOrder,
}

impl<'a> Checks<'a> {
    fn new(header: &'a SamHeader, options: &'a Options) -> Checks<'a> {
        Checks {
            header,
            options,
            sort_order: SortOrder::of(header),
        }
    }

    /// What there is before any record.
    fn first(&self) -> Sofar<'a> {
        let mut report = Report::new(self.options);
        validate_header(self.header, &mut report);
        Sofar {
            report,
            prev: None,
            waiting: Mates::default(),
            most: 0,
            dict_empty_pending: self.header.sequences.is_empty(),
        }
    }

    fn begin<N>(&self, nm_of: Option<N>) -> Stretch<'a, N> {
        Stretch {
            findings: Findings {
                at: (0, 0),
                counted: Report::new(self.options),
                found: Vec::new(),
            },
            nm_of,
            ends: None,
            waiting: Mates::default(),
            steps: Vec::new(),
            spare: Vec::new(),
            place: Place::default(),
            second: PairEndInfo::default(),
            mapped: None,
        }
    }

    /// Makes the checks on a record, but for those that ask for one before the stretch.
    fn look<N: FnMut(&BamRecord) -> Option<i32>>(
        &self,
        own: &mut Stretch<N>,
        rec: &BamRecord,
        record_number: i64,
    ) {
        let rep = &mut own.findings;
        let unmapped = rec.flags & READ_UNMAPPED != 0;

        // isValid(): the per-record flag / mapping / CIGAR / read-group checks, emitted first.
        rep.at = (record_number, 0);
        let read_group_present = is_valid_record(self.header, rec, record_number, rep);

        // validateMateFields: only for paired, primary reads, and only when the caller has not
        // asked for the mate checks to be skipped. (The MC-as-valid-cigar check is deferred; the
        // corpus MC tags are valid cigars.)
        rep.at.1 = MATES;
        if !self.options.skip_mate_validation
            && rec.flags & READ_PAIRED != 0
            && rec.flags & (SECONDARY | SUPPLEMENTARY) == 0
        {
            let (steps, spare) = (&mut own.steps, &mut own.spare);
            let waits = own.waiting.meet(&rec.read_name, || {
                let mut first: Waiting = spare.pop().unwrap_or_default();
                first.end.set(rec, record_number);
                first.step = steps.len();
                first
            });
            steps.push(if waits.is_some() { -1 } else { 1 });
            if let Some(first) = waits {
                own.second.set(rec, record_number);
                validate_mates(&first.end, &own.second, &rec.read_name, rep);
                spare.push(first);
            }
        }

        // validateSortOrder: compare against the previous record under the header's comparator.
        rep.at.1 = ORDER;
        own.place.set(rec);
        match &mut own.ends {
            Some((_, _, last)) => {
                self.compare(last, &own.place, record_number, rep);
                std::mem::swap(last, &mut own.place);
            }
            ends => {
                let mut last = Place::default();
                last.set(rec);
                *ends = Some((record_number, std::mem::take(&mut own.place), last));
            }
        }

        // validateReadGroup
        rep.at.1 = 3;
        if !read_group_present {
            rep.add(
                WARNING,
                "RECORD_MISSING_READ_GROUP",
                None,
                Some(&rec.read_name),
                "A record is missing a read group",
            );
        }

        // validateNmTag: the tag must be present (MISSING_TAG_NM) and, when a reference is given,
        // must equal the value recomputed from the reference (INVALID_TAG_NM).
        rep.at.1 = 4;
        if !unmapped {
            own.mapped.get_or_insert(record_number);
            match rec.tags.find(Tag::new(b"NM")).as_deref() {
                None => rep.add(
                    WARNING,
                    "MISSING_TAG_NM",
                    Some(record_number),
                    Some(&rec.read_name),
                    "NM tag (nucleotide differences) is missing",
                ),
                Some(htsjdk_bam::tag::TagValue::Int(tag_nm)) => {
                    if let Some(actual) = own.nm_of.as_mut().and_then(|nm_of| nm_of(rec)) {
                        if *tag_nm != actual as i64 {
                            rep.add(
                                ERROR,
                                "INVALID_TAG_NM",
                                Some(record_number),
                                Some(&rec.read_name),
                                &format!(
                                    "NM tag (nucleotide differences) in file [{tag_nm}] does not match reality [{actual}]"
                                ),
                            );
                        }
                    }
                }
                Some(_) => {}
            }
        }

        // QUAL == '*' (no stored qualities).
        rep.at.1 = 6;
        if rec.base_qualities.is_empty() {
            rep.add(
                WARNING,
                "QUALITY_NOT_STORED",
                Some(record_number),
                Some(&rec.read_name),
                "QUAL field is set to * (unspecified quality scores), this is allowed by the SAM \
                 specification but many tools expect reads to include qualities ",
            );
        }
    }

    fn compare(&self, prev: &Place, rec: &Place, record_number: i64, rep: &mut Findings) {
        if self.sort_order.file_order_compare(prev, rec) > 0 {
            rep.add(
                ERROR,
                "RECORD_OUT_OF_ORDER",
                Some(record_number),
                Some(&rec.read_name),
                &format!(
                    "The record is out of [{}] order, prior read name [{}], prior coodinates [{}:{}]",
                    self.sort_order.name(),
                    prev.read_name,
                    prev.reference_index,
                    prev.alignment_start,
                ),
            );
        }
    }

    /// Makes the checks of a stretch that ask for the records before it. `false` where nothing is
    /// known of it but one record after the other: a name it has a pair of was waiting before it.
    fn settle<N>(&self, own: &mut Stretch<N>, sofar: &mut Sofar) -> bool {
        let Stretch {
            findings: rep,
            steps,
            spare,
            ..
        } = own;
        let before = sofar.waiting.len();
        let met = |name: &str, first: Waiting, second: Waiting| {
            rep.at = (second.end.record_number, MATES);
            validate_mates(&first.end, &second.end, name, rep);
            steps[second.step] = -1;
            spare.extend([first, second]);
        };
        if !sofar.waiting.take(&mut own.waiting, met) {
            return false;
        }
        let rep = &mut own.findings;
        let mut waited = before as i64;
        for step in own.steps.drain(..) {
            waited += i64::from(step);
            sofar.most = sofar.most.max(waited as usize);
        }

        if let Some((number, first, last)) = own.ends.take() {
            if let Some(prev) = sofar.prev.replace(last) {
                rep.at = (number, ORDER);
                self.compare(&prev, &first, number, rep);
            }
        }

        // Empty dictionary reported once, on the first mapped read.
        if let Some(number) = own.mapped.take().filter(|_| sofar.dict_empty_pending) {
            rep.at = (number, 5);
            rep.add(
                ERROR,
                "MISSING_SEQUENCE_DICTIONARY",
                None,
                None,
                "Sequence dictionary is empty",
            );
            sofar.dict_empty_pending = false;
        }
        rep.tell(&mut sofar.report);
        // `MaxOutputExceededException` ends the run at the error that reaches the cap.
        !sofar.report.exceeded
    }
}

/// Which of the checks on a record these are, in htsjdk's order.
const MATES: u8 = 1;
const ORDER: u8 = 2;

/// `ValidateSamFile` over already-parsed records, with the tool's arguments; `nm_of`, when there is
/// a reference to count by, gives each thread what answers a mapped record's `NM` by it, or `None`
/// where it has not the record's contig.
pub fn validate_records<N: FnMut(&BamRecord) -> Option<i32> + Send>(
    header: &SamHeader,
    records: Records,
    nm_of: Option<impl Fn() -> N + Sync>,
    options: &Options,
) -> Validation {
    let checks = Checks::new(header, options);
    let begin = || checks.begin(nm_of.as_ref().map(|nm_of| nm_of()));
    let shared = records.keeping_tags(&[b"RG", b"MC", b"NM"]).fold_in_turn(
        begin,
        |own, read| {
            checks.look(own, read.record, read.number as i64 + 1);
            true
        },
        checks.first(),
        |own, sofar| checks.settle(own, sofar),
        |_| true,
    );
    let (all, sofar) = shared.unwrap_or_else(|records| {
        let (mut own, mut sofar) = (begin(), checks.first());
        let mut records = records.lend();
        let mut record_number = 0;
        while !sofar.report.exceeded {
            let Some(rec) = records.next_record() else {
                break;
            };
            record_number += 1;
            checks.look(&mut own, rec, record_number);
            checks.settle(&mut own, &mut sofar);
        }
        (vec![own], sofar)
    });
    validation(all, sofar)
}

/// What is said of the records once all have been looked at.
fn validation<N>(all: Vec<Stretch<N>>, sofar: Sofar) -> Validation {
    let mut rep = sofar.report;
    let options = rep.options;
    for own in all {
        rep.merge(own.findings.counted);
    }

    // validateUnmatchedPairs: reads marked paired whose mate never arrived. Skipped with the mate
    // checks, because none waits unless they run. htsjdk keeps them in an `InMemoryPairEndInfoMap`,
    // which is a `java.util.HashMap<String, PairEndInfo>` keyed on the read name alone -- its
    // `remove` takes a reference index and ignores it -- and reports the leftovers by ITERATING
    // that map. So the order of the `MATE_NOT_FOUND` lines is Java's bucket order, in a table as
    // wide as the most that waited at a time made it.
    let mut left: Vec<(String, Waiting)> = sofar.waiting.into_waiting().collect();
    left.sort_unstable_by_key(|(_, waits)| waits.end.record_number);
    let mut pending = JavaHashMap::grown_for(sofar.most);
    for (name, _) in &left {
        pending.put(name, ());
    }
    for (name, _) in pending.iter() {
        rep.add(
            ERROR,
            "MATE_NOT_FOUND",
            None,
            Some(name),
            "Mate not found for paired read",
        );
    }

    // A clean file prints `No errors found` in either mode. In verbose mode the per-error lines are
    // already in `out`; in summary mode the errors, if any, become the histogram.
    let (errors, warnings) = (rep.errors, rep.warnings);
    if rep.count == 0 {
        return Validation {
            report: "No errors found\n".to_string(),
            errors,
            warnings,
        };
    }
    if options.verbose {
        let mut report = rep.out;
        if rep.exceeded {
            // The catch in `validateSamFileVerbose`, which is where the run ends.
            report.push_str(&format!(
                "Maximum output of [{}] errors reached.\n",
                options.max_output
            ));
        }
        return Validation {
            report,
            errors,
            warnings,
        };
    }
    let mut metrics = htsjdk_metrics::file::MetricsFile::new();
    metrics.histograms.push(htsjdk_metrics::file::Histogram {
        bin_label: "Error Type".to_string(),
        value_label: "Count".to_string(),
        key_class: "java.lang.String".to_string(),
        bins: (rep.counts.into_iter())
            .map(|((severity, ty), n)| (format!("{severity}:{ty}"), n))
            .collect(),
    });
    Validation {
        report: metrics.write(),
        errors,
        warnings,
    }
}
/// `ValidateSamFile MODE=VERBOSE`, SAM text input, no reference: the raw verbose report.
pub fn validate_sam_file_verbose(input_sam: &str) -> Result<String, ValidateError> {
    validate(input_sam, None, true)
}

/// `ValidateSamFile MODE=VERBOSE REFERENCE_SEQUENCE=<fasta>`: as above, plus the reference-based
/// `NM` value check (`INVALID_TAG_NM`). `fasta` is the `REFERENCE_SEQUENCE` bytes.
pub fn validate_sam_file_verbose_with_reference(
    input_sam: &str,
    fasta: &[u8],
) -> Result<String, ValidateError> {
    validate(input_sam, Some(fasta), true)
}

/// `ValidateSamFile MODE=SUMMARY`, SAM text input, no reference: the summary histogram (or
/// `No errors found`).
pub fn validate_sam_file_summary(input_sam: &str) -> Result<String, ValidateError> {
    validate(input_sam, None, false)
}

/// `ValidateSamFile MODE=SUMMARY REFERENCE_SEQUENCE=<fasta>`: the summary histogram, with the
/// reference-based `NM` value check included in the counts.
pub fn validate_sam_file_summary_with_reference(
    input_sam: &str,
    fasta: &[u8],
) -> Result<String, ValidateError> {
    validate(input_sam, Some(fasta), false)
}

/// `SamFileValidator.validateSamFileVerbose` / `validateSamFileSummary`. When `fasta` is present,
/// each mapped read's `NM` tag is checked against the value recomputed from the reference
/// (`INVALID_TAG_NM`); otherwise only its presence is checked (`MISSING_TAG_NM`), exactly as htsjdk
/// skips the value check without a reference. `verbose` selects the per-error report vs the summary
/// histogram.
fn validate(input_sam: &str, fasta: Option<&[u8]>, verbose: bool) -> Result<String, ValidateError> {
    let (header, records) = read_sam_with(input_sam, ValidationStringency::Silent)?;
    let options = Options {
        verbose,
        ..Options::default()
    };
    let contigs = fasta.map(read_fasta).transpose()?.unwrap_or_default();
    let by_name: HashMap<&str, &[u8]> = contigs
        .iter()
        .map(|c| (c.name.as_str(), c.bases.as_slice()))
        .collect();
    let nm_of = |rec: &BamRecord| {
        let name = &header.sequences[rec.reference_index as usize].name;
        let bases = by_name.get(name.as_str())?;
        Some(md_and_nm(rec, (*bases).into()).1)
    };
    let nm_of = fasta.is_some().then_some(|| nm_of);
    let records = Records::Decoded(records.into_iter(), None);
    Ok(validate_records(&header, records, nm_of, &options).report)
}

#[cfg(test)]
mod tests {
    use super::*;
    use htsjdk_bam::cigar::{CigarElement, Op};

    #[test]
    fn a_clean_file_reports_no_errors() {
        let sam = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100\n\
            @RG\tID:rg1\tSM:s\tPL:illumina\n\
            a\t0\tchr1\t10\t60\t4M\t*\t0\t0\tACGT\tIIII\tRG:Z:rg1\tNM:i:0\n";
        assert_eq!(validate_sam_file_verbose(sam).unwrap(), "No errors found\n");
    }

    #[test]
    fn an_unpaired_read_with_a_pairing_flag_is_invalid() {
        let sam = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100\n\
            @RG\tID:rg1\tSM:s\tPL:illumina\n\
            a\t2\tchr1\t10\t60\t4M\t*\t0\t0\tACGT\tIIII\tRG:Z:rg1\tNM:i:0\n";
        assert_eq!(
            validate_sam_file_verbose(sam).unwrap(),
            "ERROR::INVALID_FLAG_PROPER_PAIR:Record 1, Read name a, Proper pair flag should not be set for unpaired read.\n"
        );
    }

    #[test]
    fn a_record_with_an_unknown_read_group_is_reported() {
        let sam = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100\n\
            @RG\tID:rg1\tSM:s\tPL:illumina\n\
            a\t0\tchr1\t10\t60\t4M\t*\t0\t0\tACGT\tIIII\tRG:Z:other\tNM:i:0\n";
        assert_eq!(
            validate_sam_file_verbose(sam).unwrap(),
            "ERROR::READ_GROUP_NOT_FOUND:Record 1, Read name a, RG ID on SAMRecord not found in header: other\n\
             WARNING::RECORD_MISSING_READ_GROUP:Read name a, A record is missing a read group\n"
        );
    }

    #[test]
    fn summary_mode_prints_a_histogram_of_error_types() {
        let sam = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100\n\
            @RG\tID:rg1\tSM:s\tPL:illumina\n\
            a\t2\tchr1\t10\t60\t4M\t*\t0\t0\tACGT\tIIII\tRG:Z:rg1\tNM:i:0\n";
        // One ERROR: the proper-pair flag on an unpaired read.
        let out = validate_sam_file_summary(sam).unwrap();
        assert_eq!(
            out,
            "\n\n## HISTOGRAM\tjava.lang.String\nError Type\tCount\n\
             ERROR:INVALID_FLAG_PROPER_PAIR\t1\n\n"
        );
        // A clean file prints the same line in either mode.
        let clean = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100\n\
            @RG\tID:rg1\tSM:s\tPL:illumina\n\
            a\t0\tchr1\t10\t60\t4M\t*\t0\t0\tACGT\tIIII\tRG:Z:rg1\tNM:i:0\n";
        assert_eq!(
            validate_sam_file_summary(clean).unwrap(),
            "No errors found\n"
        );
    }

    /// Stretches of the records on three threads are reported as the records one after the other.
    #[test]
    fn stretches_of_the_records_are_reported_as_each_in_turn() {
        let mut x = 7u64;
        let mut next = |n: usize| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x as usize % n
        };
        const READS: usize = 4000;
        for recurring in [false, true] {
            // Mates near and far, and some reads without.
            let mut names: Vec<usize> = (0..READS).map(|i| i / 2).collect();
            for i in 0..READS {
                names.swap(i, (i + next(600)).min(READS - 1));
            }
            for i in (0..READS).step_by(97) {
                names[i] = if recurring {
                    names[next(READS)]
                } else {
                    READS + i
                };
            }
            let mut sam = String::from("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:90000\n");
            sam += "@RG\tID:a\tSM:s\tPL:illumina\n";
            for (i, name) in names.iter().enumerate() {
                let rarely =
                    |one_in: usize, of: &[&'static str], next: &mut dyn FnMut(usize) -> usize| {
                        of[if next(one_in) == 0 {
                            1 + next(of.len() - 1)
                        } else {
                            0
                        }]
                    };
                let flag = rarely(
                    50,
                    &["99", "147", "65", "129", "1", "0", "2", "77"],
                    &mut next,
                );
                let group = rarely(100, &["\tRG:Z:a", "", "\tRG:Z:b"], &mut next);
                let nm = rarely(300, &["\tNM:i:0", ""], &mut next);
                let start = 10 * i + 1 - if next(900) == 0 { i } else { 0 };
                sam += &format!("n{name}\t{flag}\tchr1\t{start}\t60\t4M\t=\t{start}\t0\t");
                sam += &format!("ACGT\tIIII{group}{nm}\n");
            }
            let (header, records) = read_sam_with(&sam, ValidationStringency::Silent).unwrap();
            for (verbose, max_output) in [(false, 100), (true, 100), (true, 1 << 20)] {
                let options = Options {
                    verbose,
                    max_output,
                    ..Options::default()
                };
                let checks = Checks::new(&header, &options);
                type NoReference = fn(&BamRecord) -> Option<i32>;
                let in_stretches = |length: usize| {
                    let mut threads = [(); 3].map(|()| checks.begin(None::<NoReference>));
                    let mut sofar = checks.first();
                    for (n, stretch) in records.chunks(length).enumerate() {
                        let own = &mut threads[n * 7 % 3];
                        for (i, rec) in stretch.iter().enumerate() {
                            checks.look(own, rec, (n * length + i + 1) as i64);
                        }
                        if !checks.settle(own, &mut sofar) {
                            return sofar.report.exceeded.then_some(sofar.report.out);
                        }
                    }
                    Some(validation(threads.into(), sofar).report)
                };
                let each = in_stretches(1).expect("one after the other");
                if !(verbose && max_output == 100) {
                    for ty in [
                        "MATE_NOT_FOUND",
                        "RECORD_OUT_OF_ORDER",
                        "MATES_ARE_SAME_END",
                    ] {
                        assert!(each.contains(ty), "{ty}");
                    }
                }
                for length in [2, 100, 1000, READS] {
                    match in_stretches(length) {
                        Some(report) => assert_eq!(report, each, "{length}"),
                        None => assert!(recurring),
                    }
                }
            }
        }
    }

    #[test]
    fn a_coordinate_out_of_order_record_is_reported() {
        let sam = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100\n\
            @RG\tID:rg1\tSM:s\tPL:illumina\n\
            a\t0\tchr1\t50\t60\t4M\t*\t0\t0\tACGT\tIIII\tRG:Z:rg1\tNM:i:0\n\
            b\t0\tchr1\t20\t60\t4M\t*\t0\t0\tACGT\tIIII\tRG:Z:rg1\tNM:i:0\n";
        assert_eq!(
            validate_sam_file_verbose(sam).unwrap(),
            "ERROR::RECORD_OUT_OF_ORDER:Record 2, Read name b, The record is out of [coordinate] order, prior read name [a], prior coodinates [0:50]\n"
        );
    }

    #[test]
    fn a_wrong_nm_tag_is_reported_against_the_reference() {
        let fasta: &[u8] = b">chr1\nACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT\n";
        let sam = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:40\n\
            @RG\tID:rg1\tSM:s\tPL:illumina\n\
            a\t0\tchr1\t1\t60\t8M\t*\t0\t0\tACCTACGT\tIIIIIIII\tRG:Z:rg1\tNM:i:0\n";
        assert_eq!(
            validate_sam_file_verbose_with_reference(sam, fasta).unwrap(),
            "ERROR::INVALID_TAG_NM:Record 1, Read name a, NM tag (nucleotide differences) in file [0] does not match reality [1]\n"
        );
        // Without a reference the value check is skipped and the correct-presence read is clean.
        assert_eq!(validate_sam_file_verbose(sam).unwrap(), "No errors found\n");
    }

    #[test]
    fn a_cigar_is_known_by_its_text_alone() {
        let element = |length, op| CigarElement { length, op };
        let cigars = [
            vec![],
            vec![element(4, Op::M)],
            vec![element(40, Op::M)],
            vec![element(10, Op::M), element(2, Op::I), element(4, Op::M)],
        ];
        for cigar in cigars.map(Cigar::new) {
            for text in [
                "*", "4M", "10M2I4M", "04M", "4", "M", "4M ", "", "4S", "40M", "14M",
            ] {
                assert_eq!(is_text_of(text, &cigar), text == cigar.to_text(), "{text}");
            }
        }
    }

    #[test]
    fn an_absent_mate_is_reported() {
        let sam = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100\n\
            @RG\tID:rg1\tSM:s\tPL:illumina\n\
            p\t99\tchr1\t10\t60\t4M\t=\t20\t14\tACGT\tIIII\tRG:Z:rg1\tNM:i:0\n";
        assert_eq!(
            validate_sam_file_verbose(sam).unwrap(),
            "ERROR::MATE_NOT_FOUND:Read name p, Mate not found for paired read\n"
        );
    }

    #[test]
    fn a_mapped_read_without_nm_warns() {
        let sam = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100\n\
            @RG\tID:rg1\tSM:s\tPL:illumina\n\
            a\t0\tchr1\t10\t60\t4M\t*\t0\t0\tACGT\tIIII\tRG:Z:rg1\n";
        assert_eq!(
            validate_sam_file_verbose(sam).unwrap(),
            "WARNING::MISSING_TAG_NM:Record 1, Read name a, NM tag (nucleotide differences) is missing\n"
        );
    }
}
