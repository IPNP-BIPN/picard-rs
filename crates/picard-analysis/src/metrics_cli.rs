//! The command line and the input plumbing shared by the metrics binaries that take a BAM, a
//! reference and a handful of masks: `CollectSequencingArtifactMetrics`, `CollectOxoGMetrics`,
//! `CollectGcBiasMetrics` and `CollectRrbsMetrics`.
//!
//! What is here is what every one of them does before its own collector sees a read:
//!
//! * the arguments, as the `NAME=value` pairs the harness hands a port, under either the long or
//!   the short name, with Barclay's `null` meaning "not given" and a collection appending;
//! * the input, BAM or SAM, told apart by its first two bytes the way htsjdk does;
//! * `SinglePassSamProgram.makeItSo`'s sort-order refusal and `ReferenceSequenceFileWalker`'s
//!   refusal to rewind;
//! * `IntervalListReferenceSequenceMask` and `DbSnpBitSetUtil`, which both tools that take
//!   `INTERVALS` and `DB_SNP` consult per base.
//!
//! Ported from Picard 3.4.0 (`SinglePassSamProgram`, `CommandLineProgram.parseArgs`,
//! `DbSnpBitSetUtil`, `ByIntervalListVariantContextIterator`) and htsjdk 4.2.0
//! (`ReferenceSequenceFileWalker`, `IntervalListReferenceSequenceMask`).

use std::collections::HashMap;
use std::io::Read;

use htsjdk_bam::header::SamHeader;
use htsjdk_bam::interval::IntervalList;
use htsjdk_bam::record::BamRecord;
use htsjdk_bam::sam_file::read_sam;
use htsjdk_bam::tag::{Tag, TagValue};

/// The parsed command line: every `NAME=value` pair, names resolved to their long form.
pub struct Args {
    pairs: Vec<(String, String)>,
}

impl Args {
    /// `std::env::args()` with the short names in `aliases` (short, long) mapped to long ones.
    pub fn from_env(aliases: &[(&str, &str)]) -> Self {
        let mut pairs = Vec::new();
        for raw in crate::args::process().into_iter().skip(1) {
            let raw = raw.trim_start_matches('-').to_string();
            if let Some((name, value)) = raw.split_once('=') {
                let long = aliases
                    .iter()
                    .find(|(short, _)| *short == name)
                    .map(|(_, long)| long.to_string())
                    .unwrap_or_else(|| name.to_string());
                pairs.push((long, value.to_string()));
            }
        }
        Args { pairs }
    }

    /// The last value given for a scalar argument; `null` reads as not given.
    pub fn get(&self, name: &str) -> Option<&str> {
        self.pairs
            .iter()
            .rev()
            .find(|(n, _)| n == name)
            .map(|(_, v)| v.as_str())
            .filter(|v| *v != "null")
    }

    /// Whether the argument was given at all, `null` included: for a scalar whose default is not
    /// null, where `null` and absence differ.
    pub fn given(&self, name: &str) -> bool {
        self.pairs.iter().any(|(n, _)| n == name)
    }

    /// Every value of a collection argument. Barclay appends each one; `null` empties it.
    pub fn all(&self, name: &str) -> Vec<String> {
        let mut out = Vec::new();
        for (n, v) in &self.pairs {
            if n == name {
                if v == "null" {
                    out.clear();
                } else {
                    out.push(v.clone());
                }
            }
        }
        out
    }

    /// A collection argument with a default: each value is APPENDED to the default, the way
    /// Barclay treats a collection field that was initialised, and `null` empties it first.
    pub fn collection(&self, name: &str, default: &[&str]) -> Vec<String> {
        let mut out: Vec<String> = default.iter().map(|s| s.to_string()).collect();
        for (n, v) in &self.pairs {
            if n == name {
                if v == "null" {
                    out.clear();
                } else {
                    out.push(v.clone());
                }
            }
        }
        out
    }

    pub fn required(&self, name: &str) -> String {
        self.get(name)
            .map(str::to_string)
            .unwrap_or_else(|| fail(&format!("Argument '{name}' is required")))
    }

    pub fn int(&self, name: &str, default: i64) -> i64 {
        match self.get(name) {
            None => default,
            Some(v) => v.parse().unwrap_or_else(|_| {
                fail(&format!(
                    "Argument '{name}' cannot be set to '{v}': it is not a number"
                ))
            }),
        }
    }

    pub fn double(&self, name: &str, default: f64) -> f64 {
        match self.get(name) {
            None => default,
            Some(v) => v.parse().unwrap_or_else(|_| {
                fail(&format!(
                    "Argument '{name}' cannot be set to '{v}': it is not a number"
                ))
            }),
        }
    }

    pub fn bool(&self, name: &str, default: bool) -> bool {
        match self.get(name) {
            None => default,
            Some(v) => crate::args::is_true(v),
        }
    }
}

/// A refusal printed the way the harness reads one, and the run ended at one.
pub fn fail(message: &str) -> ! {
    eprintln!("{message}");
    std::process::exit(1);
}

/// An uncaught Java throwable: `Exception in thread "main" <class>: <message>`.
pub fn thrown(message: &str) -> ! {
    crate::stream_output::on_thrown();
    eprintln!("Exception in thread \"main\" {message}");
    std::process::exit(1);
}

/// `RExecutor.runningInGatkLiteDocker`, new in Picard 3.5.0: the `IN_GATKLITE_DOCKER` environment
/// variable, when it is not blank, read as `Boolean.parseBoolean` reads it. The system property of
/// the same name has no equivalent here.
pub fn running_in_gatk_lite_docker() -> bool {
    match std::env::var("IN_GATKLITE_DOCKER") {
        Ok(value) if !value.trim().is_empty() => value.eq_ignore_ascii_case("true"),
        _ => false,
    }
}

/// What the chart-writing tools refuse with, from Picard 3.5.0, when a chart is asked for in the
/// GATK Lite image, which has no R.
pub const NO_R_IN_GATK_LITE: &str = "The histogram file cannot be written because it requires R, which is not available in the GATK Lite Docker image.";

/// The chart argument became optional in Picard 3.5.0, and asking for one without R is refused.
pub fn refuse_chart_without_r(tool: &str, chart_requested: bool) {
    if chart_requested && running_in_gatk_lite_docker() {
        refuse_validation(tool, &[NO_R_IN_GATK_LITE.to_string()]);
    }
}

/// `customCommandLineValidation`'s messages: the usage, then one message per line.
///
/// The usage is the tool's whole one, as Picard prints it: the embedded `barclay_unknown` probe's
/// text, which is the same usage followed by one more blank line and its own message.
pub fn refuse_validation(tool: &str, messages: &[String]) -> ! {
    let usage = crate::argument_check::probe(tool, "barclay_unknown")
        .and_then(|answer| {
            let (usage, _) = answer
                .stderr
                .rsplit_once("PICARD_RS_PROBE is not a recognized option")?;
            Some(usage.strip_suffix('\n').unwrap_or(usage).to_string())
        })
        .unwrap_or_else(|| format!("USAGE: {tool} [arguments]\n\n"));
    eprint!("{usage}");
    for message in messages {
        eprintln!("{message}");
    }
    std::process::exit(1);
}

/// The whole input, decoded.
pub fn read_input(path: &str) -> (SamHeader, Vec<BamRecord>) {
    let mut raw = Vec::new();
    if let Err(e) = std::fs::File::open(path).and_then(|mut f| f.read_to_end(&mut raw)) {
        fail(&format!("{e}"));
    }
    let raw = crate::cram_input::uncram(raw);
    if raw.starts_with(&[0x1f, 0x8b]) {
        let plain = crate::bgzf::decompress_owned(raw).unwrap_or_else(|e| fail(&format!("{e:?}")));
        let reader =
            crate::record_validation::reader(&plain).unwrap_or_else(|e| fail(&format!("{e:?}")));
        let header = reader.header.text.clone();
        let records = reader
            .map(|r| r.unwrap_or_else(|e| fail(&format!("{e:?}"))))
            .collect();
        (header, records)
    } else {
        let text = String::from_utf8(raw).unwrap_or_else(|e| fail(&format!("{e}")));
        read_sam(&text).unwrap_or_else(|e| fail(&format!("{e:?}")))
    }
}

/// The input, checked as [`read_input`] checks it, its records decoded as they are taken.
pub fn open_input(path: &str) -> crate::bam_stream::Input {
    crate::bam_stream::Input::open(path).unwrap_or_else(|e| fail(&e.message()))
}

/// [`open_input`] for [`crate::single_pass_driver::tally`].
pub fn open_input_to_fold(path: &str) -> crate::bam_stream::Input {
    crate::bam_stream::Input::open_to_fold(path).unwrap_or_else(|e| fail(&e.message()))
}

/// `SAMFileHeader.getSortOrder().name()`: an absent or unrecognised `SO` reads as unsorted.
pub fn sort_order(header: &SamHeader) -> &str {
    match header.attributes.get("SO") {
        Some(so @ ("coordinate" | "queryname" | "duplicate" | "unsorted" | "unknown")) => so,
        _ => "unsorted",
    }
}

/// `SinglePassSamProgram.makeItSo`'s sort check: a warning when `ASSUME_SORTED`, else a refusal.
pub fn check_coordinate_sorted(input: &str, header: &SamHeader, assume_sorted: bool) {
    let sort = sort_order(header);
    if sort != "coordinate" && !assume_sorted {
        thrown(&format!(
            "picard.PicardException: File {} should be coordinate sorted but the header says the \
             sort order is {sort}. If you believe the file to be coordinate sorted you may pass \
             ASSUME_SORTED=true",
            absolute(input)
        ));
    }
}

/// `SinglePassSamProgram.makeItSo`'s dictionary check, made before the sort check: with a
/// reference whose `.dict` holds sequences, an input with any `@SQ` must have the same ones
/// (`SequenceUtil.assertSequenceDictionariesEqual`). No `.dict` means no check, as in htsjdk.
pub fn check_reference_dictionary(input: &str, header: &SamHeader, reference: Option<&str>) {
    let Some(reference) = reference else {
        return;
    };
    if header.sequences.is_empty() {
        return;
    }
    let Some(dictionary) = reference_dictionary(reference) else {
        return;
    };
    if !crate::merge_sam_files::dictionaries_equal(&header.sequences, &dictionary) {
        thrown(&format!(
            "picard.PicardException: Sequence dictionary for ({}) does not match sequence \
             dictionary for ({})",
            absolute(input),
            absolute(reference)
        ));
    }
}

/// `AbstractFastaSequenceFile.findSequenceDictionary` then `loadDictionary`: the `.dict` that
/// replaces the FASTA extension, else the one appended to the whole name; `None` when neither
/// exists or it has no `@SQ`.
fn reference_dictionary(reference: &str) -> Option<Vec<htsjdk_bam::header::SequenceRecord>> {
    const FASTA: [&str; 10] = [
        ".fasta.gz",
        ".fasta",
        ".fas.gz",
        ".fas",
        ".fa.gz",
        ".fa",
        ".fna.gz",
        ".fna",
        ".txt.gz",
        ".txt",
    ];
    let stem = FASTA
        .iter()
        .find_map(|extension| reference.strip_suffix(extension));
    let text = stem
        .and_then(|stem| std::fs::read_to_string(format!("{stem}.dict")).ok())
        .or_else(|| std::fs::read_to_string(format!("{reference}.dict")).ok())?;
    let (header, _) = read_sam(&text).unwrap_or_else(|e| fail(&format!("{e:?}")));
    (!header.sequences.is_empty()).then_some(header.sequences)
}

/// `File.getAbsolutePath()`.
pub fn absolute(path: &str) -> String {
    if path.starts_with('/') {
        return path.to_string();
    }
    let cwd = std::env::current_dir()
        .map(|p| p.display().to_string())
        .unwrap_or_default();
    format!("{cwd}/{path}")
}

/// `ReferenceSequenceFileWalker.get`: the walker keeps the contig it last served and refuses a
/// request for an earlier one.
#[derive(Default)]
pub struct ReferenceWalker {
    current: Option<i32>,
}

impl ReferenceWalker {
    /// Whether [`Self::get`] would refuse `index`.
    pub fn rewinds(&self, index: i32) -> bool {
        self.current.is_some_and(|current| index < current)
    }

    pub fn get(&mut self, index: i32) {
        if let Some(current) = self.current {
            if index < current {
                thrown(&format!(
                    "htsjdk.samtools.SAMException: Requesting earlier reference sequence: {index} < {current}"
                ));
            }
        }
        self.current = Some(index);
    }
}

/// The record's read group, from its `RG` tag, if the header declares it.
pub fn read_group<'h>(
    header: &'h SamHeader,
    record: &BamRecord,
) -> Option<&'h htsjdk_bam::header::ReadGroup> {
    record.tags.with_str(Tag::new(b"RG"), |id| {
        id.and_then(|id| group_place(&header.read_groups, id))
            .map(|place| &header.read_groups[place])
    })
}

/// The place in `groups`, a header's, of the first called `id`.
pub fn group_place(groups: &[htsjdk_bam::header::ReadGroup], id: &str) -> Option<usize> {
    // The ids of a file mostly begin alike and are as long: their ends tell most apart.
    let end = id.as_bytes().last();
    (groups.iter()).position(|group| group.id.as_bytes().last() == end && group.id == id)
}

/// `SAMRecord.getOriginalBaseQualities()`: the `OQ` string, FASTQ-decoded.
pub fn original_qualities(record: &BamRecord) -> Option<Vec<u8>> {
    match record.tags.find(Tag::new(b"OQ")).as_deref() {
        Some(TagValue::Str(text)) => Some(text.bytes().map(|b| b.wrapping_sub(33)).collect()),
        _ => None,
    }
}

/// The `@SQ` names of an interval list's own header, in order.
fn interval_list_dictionary(text: &str) -> Vec<String> {
    text.lines()
        .filter(|l| l.starts_with("@SQ"))
        .filter_map(|l| {
            l.split('\t')
                .find_map(|f| f.strip_prefix("SN:"))
                .map(str::to_string)
        })
        .collect()
}

/// `IntervalList.fromFile(file).uniqued()`.
pub fn read_interval_list(path: &str) -> IntervalList {
    let text = std::fs::read_to_string(path).unwrap_or_else(|e| fail(&format!("{e}")));
    let dictionary = interval_list_dictionary(&text);
    IntervalList::parse_body(dictionary, &text)
        .unwrap_or_else(|e| fail(&format!("{e:?}")))
        .uniqued(true)
}

/// `IntervalListReferenceSequenceMask`: which positions of each contig the intervals cover, keyed
/// by the contig's index in the interval list's own dictionary.
pub struct IntervalMask {
    by_index: Spans<i32>,
}

impl IntervalMask {
    pub fn new(list: &IntervalList) -> Self {
        let mut by_index = Spans::default();
        for interval in &list.intervals {
            let index = list
                .dictionary
                .iter()
                .position(|n| *n == interval.contig)
                .map(|i| i as i32)
                .unwrap_or(-1);
            by_index.add(&index, interval.start, interval.end);
        }
        IntervalMask {
            by_index: by_index.sorted(),
        }
    }

    pub fn get(&self, sequence_index: i32, position: i32) -> bool {
        self.by_index.overlaps(&sequence_index, position, position)
    }
}

/// Positions by contig, as spans in order and apart from each other.
struct Spans<K = String>(HashMap<K, Vec<(i32, i32)>>);

impl<K> Default for Spans<K> {
    fn default() -> Self {
        Spans(HashMap::new())
    }
}

impl<K: std::hash::Hash + Eq> Spans<K> {
    fn add<Q>(&mut self, contig: &Q, start: i32, end: i32)
    where
        K: std::borrow::Borrow<Q>,
        Q: std::hash::Hash + Eq + ToOwned<Owned = K> + ?Sized,
    {
        match self.0.get_mut(contig) {
            Some(spans) => match spans.last_mut() {
                Some(last) if (last.0..=last.1).contains(&start) => last.1 = last.1.max(end),
                _ => spans.push((start, end)),
            },
            None => {
                self.0.insert(contig.to_owned(), vec![(start, end)]);
            }
        }
    }

    /// Puts the spans in order, which [`Spans::overlaps`] needs once all are added.
    fn sorted(mut self) -> Self {
        for spans in self.0.values_mut() {
            spans.sort_unstable();
            spans.dedup_by(|next, last| {
                let within = next.0 <= last.1;
                if within {
                    last.1 = last.1.max(next.1);
                }
                within
            });
        }
        self
    }

    fn overlaps<Q>(&self, contig: &Q, start: i32, end: i32) -> bool
    where
        K: std::borrow::Borrow<Q>,
        Q: std::hash::Hash + Eq + ?Sized,
    {
        self.0.get(contig).is_some_and(|spans| {
            let next = spans.partition_point(|span| span.1 < start);
            spans.get(next).is_some_and(|span| span.0 <= end)
        })
    }
}

/// `DbSnpBitSetUtil` with no variant types named, which marks every variant's whole span.
pub struct DbSnpMask {
    sites: Spans,
}

impl DbSnpMask {
    /// Every record of the VCF, or with `intervals` only those overlapping one of them, which is
    /// what `ByIntervalListVariantContextIterator`'s per-interval queries return between them.
    pub fn load(path: &str, intervals: Option<&IntervalList>) -> Self {
        let within = intervals.map(|list| {
            let mut spans = Spans::default();
            for iv in &list.intervals {
                spans.add(&iv.contig, iv.start, iv.end);
            }
            spans.sorted()
        });
        Self::of(path, |f, start, end| {
            within
                .as_ref()
                .is_none_or(|within| within.overlaps(f[0], start, end))
        })
    }

    /// Every record that no filter took out.
    pub fn passing(path: &str) -> Self {
        Self::of(path, |f, _, _| f.len() > 6 && matches!(f[6], "." | "PASS"))
    }

    /// The records whose fields and span `keep` takes.
    fn of(path: &str, keep: impl Fn(&[&str], i32, i32) -> bool) -> Self {
        let mut sites = Spans::default();
        crate::vcf_io::each_line(path, |line| {
            if line.starts_with('#') || line.is_empty() {
                return;
            }
            // The fixed columns, of which the last asked for is FILTER.
            let f: Vec<&str> = crate::vcf_io::fields(line, b'\t').take(7).collect();
            if f.len() < 5 {
                return;
            }
            let start: i32 = f[1].parse().unwrap_or(0);
            let end = start + f[3].len() as i32 - 1;
            if keep(&f, start, end) {
                sites.add(f[0], start, end);
            }
        })
        .unwrap_or_else(|e| fail(&e.to_string()));
        DbSnpMask {
            sites: sites.sorted(),
        }
    }

    pub fn is_db_snp_site(&self, contig: &str, position: i32) -> bool {
        self.sites.overlaps(contig, position, position)
    }
}

/// A record's `Z` tag by its two-letter name; `None` for a name that is not two letters, or a
/// tag that is absent or of another type.
pub fn string_tag(record: &BamRecord, name: impl AsRef<[u8]>) -> Option<String> {
    let &[first, second] = name.as_ref() else {
        return None;
    };
    record
        .tags
        .with_str(Tag::new(&[first, second]), |s| s.map(str::to_string))
}

/// `std::path::absolute` as text: joined onto the working directory with `.` components dropped
/// (unlike [`absolute`]), or `path` itself when that fails.
pub fn normalized_absolute(path: &str) -> String {
    std::path::absolute(path)
        .map(|p| p.display().to_string())
        .unwrap_or_else(|_| path.to_string())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn spans_answer_as_a_scan_of_them_does() {
        let spans = [(8, 9), (1, 3), (3, 4), (6, 6), (20, 25), (21, 22), (12, 11)];
        let mut sites = Spans::default();
        for (start, end) in spans {
            sites.add("c", start, end);
        }
        let sites = sites.sorted();
        for start in 0..30 {
            for end in start..30 {
                let any = spans.iter().any(|&(s, e)| s <= end && start <= e);
                assert_eq!(sites.overlaps("c", start, end), any, "{start}-{end}");
            }
        }
        assert!(!sites.overlaps("d", 1, 9));
    }

    #[test]
    fn the_reference_dictionary_is_found_as_htsjdk_finds_it() {
        let dir = std::env::temp_dir().join(format!("refdict-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let fasta = dir.join("ref.fasta").display().to_string();
        let sq = |name: &str| format!("@HD\tVN:1.6\n@SQ\tSN:{name}\tLN:10\n");
        assert!(reference_dictionary(&fasta).is_none(), "no .dict, no check");
        std::fs::write(dir.join("ref.fasta.dict"), sq("appended")).unwrap();
        assert_eq!(reference_dictionary(&fasta).unwrap()[0].name, "appended");
        std::fs::write(dir.join("ref.dict"), sq("replaced")).unwrap();
        assert_eq!(reference_dictionary(&fasta).unwrap()[0].name, "replaced");
        std::fs::write(dir.join("ref.dict"), "@HD\tVN:1.6\n").unwrap();
        assert!(
            reference_dictionary(&fasta).is_none(),
            "an empty .dict is null"
        );
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn an_alternative_name_is_the_same_sequence() {
        use htsjdk_bam::header::SequenceRecord;
        let mut chr1 = SequenceRecord::new("chr1", 10);
        let one = SequenceRecord::new("1", 10);
        assert!(!crate::merge_sam_files::is_same_sequence(&chr1, &one));
        chr1.attributes.set("AN", "1,one");
        assert!(crate::merge_sam_files::is_same_sequence(&chr1, &one));
        assert!(crate::merge_sam_files::is_same_sequence(&one, &chr1));
    }
}
