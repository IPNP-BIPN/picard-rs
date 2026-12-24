//! `MarkIlluminaAdapters` as a runnable binary: the covering array's port side.
//!
//! Ports `picard.illumina.MarkIlluminaAdapters.doWork` at tag 3.4.0. The search itself, the
//! truncation and the paired rule live in `picard_analysis::mark_illumina_adapters`.
//!
//! Three things about this tool are easy to get wrong from its name.
//!
//! It MARKS: the record's bases are written out untouched and the answer is the `XT` tag, a
//! one-based position. It clears any `XT` the input carried before it searches, so a file marked
//! twice carries the second run's answer rather than the union of the two.
//!
//! It marks a PAIR as a pair. The paired path finds one index for both reads and writes it onto
//! both, so a pair where only one read carries an adapter comes back with two tags at the same
//! position -- or with none, when the one that matched does not survive the stricter re-check.
//!
//! And it never searches with the adapters it was given: `AdapterMarker` truncates them to
//! `ADAPTER_TRUNCATION_LENGTH` first, which is what makes `INDEXED` and `DUAL_INDEXED` the same
//! adapter.

use std::collections::BTreeMap;
use std::sync::{Mutex, OnceLock};

use htsjdk_bam::tag::{Tag, TagValue};
use htsjdk_metrics::file::{Histogram, MetricsFile};
use picard_analysis::args::{arg, every};
use picard_analysis::bam_pieces::{on_threads, or_stop, Lending, Piece, Pieces, Relay};
use picard_analysis::bam_stream::{cores, AsRead, Input, Kept};
use picard_analysis::mark_illumina_adapters::{
    read_bases_in_read_order, trim_paired_reads, trim_single_read, Adapter, ADAPTER_PAIRS,
    DEFAULT_ADAPTER_LENGTH, MAX_ERROR_RATE, MAX_PE_ERROR_RATE, MIN_MATCH_BASES, MIN_MATCH_PE_BASES,
};
use picard_analysis::rewrite::{Pen, Put, Thrown};
use picard_analysis::stream_output::Output;

const READ_PAIRED_FLAG: u16 = 0x1;
const READ_STRAND_FLAG: u16 = 0x10;
const FIRST_OF_PAIR_FLAG: u16 = 0x40;
const SECOND_OF_PAIR_FLAG: u16 = 0x80;

/// `AdapterMarker`'s pruning: once `threshold` adapter hits have been tallied, the list searched
/// from then on is the `keep` adapters seen most often, plus any tied with the last of them.
///
/// The ranking goes through a `TreeMap` keyed by COUNT, filled from a `HashMap` of adapter to count,
/// so two adapters seen equally often collide and the one the hash map yields last survives. The
/// reads already written keep their tags whatever the pruning decides; the pair that crossed the
/// threshold has not been written yet, and loses its tag if its adapter was not kept.
#[derive(Clone)]
struct Pruning {
    threshold: i64,
    keep: usize,
    reached: bool,
    seen: i64,
    /// `(adapter, count)` in the order each adapter was first tallied.
    counts: Vec<(Adapter, i64)>,
}

impl Pruning {
    fn new(threshold: i64, keep: usize) -> Self {
        Pruning {
            threshold,
            keep,
            reached: false,
            seen: 0,
            counts: Vec::new(),
        }
    }

    /// `TruncatedAdapterPair.hashCode`: the five prime sequence (not in read order) and then the
    /// three prime one, through `String.hashCode`.
    fn hash(adapter: &Adapter) -> i32 {
        let string = |s: &str| {
            s.encode_utf16()
                .fold(0i32, |h, c| h.wrapping_mul(31).wrapping_add(c as i32))
        };
        let five = picard_analysis::mark_illumina_adapters::reverse_complement(
            &adapter.five_prime_read_order,
        );
        string(&five)
            .wrapping_mul(31)
            .wrapping_add(string(&adapter.three_prime_read_order))
    }

    /// Tallies a hit for `adapters[position]` and prunes when the threshold is crossed. Returns
    /// whether the reads that hit it keep their tags.
    fn tally(&mut self, adapters: &mut Vec<Adapter>, position: usize) -> bool {
        if self.reached || self.threshold < 1 {
            return true;
        }
        let found = adapters[position].clone();
        let same = |a: &Adapter, b: &Adapter| {
            a.three_prime_read_order == b.three_prime_read_order
                && a.five_prime_read_order == b.five_prime_read_order
        };
        match self.counts.iter_mut().find(|(a, _)| same(a, &found)) {
            Some(entry) => entry.1 += 1,
            None => self.counts.push((found.clone(), 1)),
        }
        self.seen += 1;
        if self.seen < self.threshold {
            return true;
        }
        // A `HashMap` this small never resizes: its order is the bucket, then insertion.
        let mut ordered: Vec<(usize, &(Adapter, i64))> = self
            .counts
            .iter()
            .map(|entry| {
                let h = Self::hash(&entry.0) as u32;
                (((h ^ (h >> 16)) & 15) as usize, entry)
            })
            .collect();
        ordered.sort_by_key(|(bucket, _)| *bucket);
        let mut by_count: std::collections::BTreeMap<std::cmp::Reverse<i64>, Adapter> =
            std::collections::BTreeMap::new();
        for (_, (adapter, count)) in ordered {
            by_count.insert(std::cmp::Reverse(*count), adapter.clone());
        }
        let mut best: Vec<Adapter> = Vec::new();
        let mut last = i64::MAX;
        for (std::cmp::Reverse(count), adapter) in by_count {
            if best.len() >= self.keep {
                if count == last {
                    best.push(adapter);
                } else {
                    break;
                }
            } else {
                last = count;
                best.push(adapter);
            }
        }
        self.reached = true;
        let kept = best.iter().any(|a| same(a, &found));
        *adapters = best;
        kept
    }
}

fn thrown(message: String) -> Box<dyn std::error::Error> {
    Thrown(format!("picard.PicardException: {message}")).into()
}

/// What an adapter is found by, and whether the file says that its mates are together.
#[derive(Clone, Copy)]
struct Rules {
    min_match_se: usize,
    max_error_se: f64,
    min_match_pe: usize,
    max_error_pe: f64,
    queryname: bool,
}

/// `histo.increment(r.getReadLength() - clip + 1)`: the bases a read would lose if it were clipped
/// at the tag, counted for every marked record and for no other.
type Bins = BTreeMap<i64, f64>;

/// Goes through the records with the `adapters` in force. `tally` is told the place among them of
/// each one found, may change them, and says whether the reads keep their tags.
struct Marker<'a, T> {
    rules: Rules,
    adapters: Vec<Adapter>,
    tally: T,
    bins: Bins,
    out: Option<&'a mut dyn Put>,
}

impl<T: FnMut(&mut Vec<Adapter>, usize) -> bool> Marker<'_, T> {
    fn emit(
        &mut self,
        read: &mut AsRead,
        length: usize,
        tag: Option<i64>,
    ) -> Result<(), Box<dyn std::error::Error>> {
        if let Some(tag) = tag {
            *self.bins.entry(length as i64 - tag + 1).or_insert(0.0) += 1.0;
        }
        match &mut self.out {
            // Set or not, an `XT` read is removed.
            Some(out) => out.put_edited(read, &[(Tag::new(b"XT"), tag.map(TagValue::Int))]),
            None => Ok(()),
        }
    }

    fn mark(&mut self, records: &mut impl Lending) -> Result<(), Box<dyn std::error::Error>> {
        let rules = self.rules;
        let mut held = Kept::default();
        while let Some(mut read) = records.next_encoded() {
            let record = &*read.record;
            let flags = record.flags;
            let bases = read_bases_in_read_order(&record.read_bases, flags & READ_STRAND_FLAG != 0);
            if flags & READ_PAIRED_FLAG == 0 {
                let (least, rate) = (rules.min_match_se, rules.max_error_se);
                let trimmed = trim_single_read(&bases, &self.adapters, least, rate)
                    .filter(|(position, _)| (self.tally)(&mut self.adapters, *position));
                let length = bases.len();
                self.emit(
                    &mut read,
                    length,
                    trimmed.map(|(_, found)| (found + 1) as i64),
                )?;
                continue;
            }

            // `rec.getReadPairedFlag() && iterator.hasNext() ? iterator.next() : null`: the second
            // record is consumed BEFORE anything is checked, so a paired record at the end of the
            // file is a missing mate rather than a single-end read.
            let bases = bases.into_owned();
            read.keep(&mut held);
            let mate = records.next_encoded();
            // The order is asserted only once a paired read is seen, so a single-end file in any
            // order runs.
            if !rules.queryname {
                return Err(thrown("Input file must be sorted by queryname".to_string()));
            }
            let name = &held.record.read_name;
            let Some(mut second) = mate else {
                return Err(thrown(format!("Missing mate pair for paired read: {name}")));
            };
            if *name != second.record.read_name {
                return Err(thrown(format!(
                    "Adjacent reads expected to be mate-pairs have different names: {name}, {}",
                    second.record.read_name
                )));
            }
            let mate_flags = second.record.flags;
            let in_order =
                if flags & FIRST_OF_PAIR_FLAG != 0 && mate_flags & SECOND_OF_PAIR_FLAG != 0 {
                    true
                } else if flags & SECOND_OF_PAIR_FLAG != 0 && mate_flags & FIRST_OF_PAIR_FLAG != 0 {
                    false
                } else {
                    return Err(thrown(format!(
                    "Two reads with same name but not correctly marked as 1st/2nd of pair: {name}"
                )));
                };
            let mate_bases = read_bases_in_read_order(
                &second.record.read_bases,
                mate_flags & READ_STRAND_FLAG != 0,
            );
            let (first_bases, second_bases) = match in_order {
                true => (&bases[..], &mate_bases[..]),
                false => (&mate_bases[..], &bases[..]),
            };
            let trim = trim_paired_reads(
                first_bases,
                second_bases,
                &self.adapters,
                rules.min_match_pe,
                rules.max_error_pe,
            );
            let mut tags = [trim.first_tag, trim.second_tag].map(|tag| tag.map(|tag| tag as i64));
            if let Some(position) = trim.matched {
                if !(self.tally)(&mut self.adapters, position) {
                    tags = [None, None];
                }
            }
            if !in_order {
                tags.reverse();
            }
            let mate_length = mate_bases.len();
            self.emit(&mut held.as_read(), bases.len(), tags[0])?;
            self.emit(&mut second, mate_length, tags[1])?;
        }
        Ok(())
    }
}

/// Marks the pieces of a file on several threads, and answers with what is counted of them, or
/// `None` where that is for a read in turn to do, nothing written then.
///
/// The adapters in force at a piece hang on those found before it. It is searched with those in
/// force when it is taken; when its turn comes the pruning is told of what it found, and it is
/// searched again where they were not the right ones: one or two pieces, and those then in flight.
fn mark_pieces(
    pieces: Pieces,
    out: Option<&mut Output>,
    rules: Rules,
    adapters: &[Adapter],
    pruning: Pruning,
) -> Result<Option<Bins>, Box<dyn std::error::Error>> {
    let turns = Relay::new(cores(), (pruning, adapters.to_vec()));
    let pruned: OnceLock<Vec<Adapter>> = OnceLock::new();
    let bins = Mutex::new(Bins::new());
    let mark = |piece: &mut Piece, number: u64, mut pen: Option<&mut Pen>| -> Option<()> {
        // The hits of the piece, and after how many of them the adapters are pruned, with whether
        // the last of those keeps its tags.
        let (mut found, mut crossing) = (Vec::new(), None);
        let (mut settled, mut late) = (false, pruned.get().is_some());
        loop {
            pen.iter_mut().for_each(|pen| pen.clear());
            piece.rewind();
            let mut hits = 0;
            let mut marker = Marker {
                rules,
                adapters: match late {
                    true => pruned.get()?.clone(),
                    false => adapters.to_vec(),
                },
                tally: |adapters: &mut Vec<Adapter>, position| {
                    if !settled {
                        found.push(position);
                    }
                    hits += 1;
                    match (crossing, pruned.get()) {
                        (Some((last, kept)), Some(pruned)) if hits == last => {
                            adapters.clone_from(pruned);
                            kept
                        }
                        _ => true,
                    }
                },
                bins: Bins::new(),
                out: pen.as_deref_mut().map(|pen| pen as &mut dyn Put),
            };
            let mut reading = pieces.lend(piece);
            marker.mark(&mut reading).ok()?;
            if !reading.clean() {
                return None;
            }
            let counted = marker.bins;
            if !settled {
                let again = turns.pass(number, |(pruning, adapters)| {
                    if pruning.reached {
                        return !std::mem::replace(&mut late, true);
                    }
                    for (i, &position) in found.iter().enumerate() {
                        let kept = pruning.tally(adapters, position);
                        if pruning.reached {
                            crossing = Some((i + 1, kept));
                            return pruned.set(adapters.clone()).is_ok();
                        }
                    }
                    false
                })?;
                settled = true;
                if again {
                    continue;
                }
            }
            let mut bins = bins.lock().ok()?;
            for (key, count) in counted {
                *bins.entry(key).or_insert(0.0) += count;
            }
            return Some(());
        }
    };
    let next = |piece: &mut Piece| or_stop(|| turns.stop(), || pieces.next(piece));
    let mark = |piece: &mut Piece, number: u64, pen: Option<&mut Pen>| {
        or_stop(|| turns.stop(), || mark(piece, number, pen))
    };
    let written = match out {
        Some(out) => out.fill_pens(next, |piece, number, pen| mark(piece, number, Some(pen)))?,
        None => on_threads(cores(), || {
            let mut piece = Piece::default();
            while let Some(number) = next(&mut piece)? {
                mark(&mut piece, number, None)?;
            }
            Some(())
        })
        .is_some(),
    };
    let bins = bins.into_inner().ok().filter(|_| written && pieces.ended());
    Ok(bins)
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    picard_analysis::argument_check::check("MarkIlluminaAdapters");
    picard_analysis::output::install();
    let args: Vec<String> = picard_analysis::args::process().into_iter().collect();
    let input = arg(&args, "INPUT=").ok_or("INPUT= is required")?;
    // OUTPUT is optional: "If output is not specified, just the metrics are generated".
    let output = arg(&args, "OUTPUT=");
    let metrics = arg(&args, "METRICS=").ok_or("METRICS= is required")?;

    if let Some(stringency) = arg(&args, "VALIDATION_STRINGENCY=") {
        if !matches!(stringency.as_str(), "STRICT" | "LENIENT" | "SILENT") {
            return Err(format!("unknown VALIDATION_STRINGENCY: {stringency}").into());
        }
    }

    let number = |key: &str, default: usize| -> Result<usize, Box<dyn std::error::Error>> {
        match arg(&args, key) {
            None => Ok(default),
            Some(value) => Ok(value.parse()?),
        }
    };
    let rate = |key: &str, default: f64| -> Result<f64, Box<dyn std::error::Error>> {
        match arg(&args, key) {
            None => Ok(default),
            Some(value) => Ok(value.parse()?),
        }
    };
    let min_match_se = number("MIN_MATCH_BASES_SE=", MIN_MATCH_BASES)?;
    let min_match_pe = number("MIN_MATCH_BASES_PE=", MIN_MATCH_PE_BASES)?;
    let max_error_se = rate("MAX_ERROR_RATE_SE=", MAX_ERROR_RATE)?;
    let max_error_pe = rate("MAX_ERROR_RATE_PE=", MAX_PE_ERROR_RATE)?;
    let truncation = number("ADAPTER_TRUNCATION_LENGTH=", DEFAULT_ADAPTER_LENGTH)?;
    let num_adapters_to_keep: i64 = arg(&args, "NUM_ADAPTERS_TO_KEEP=")
        .map(|v| v.parse())
        .transpose()?
        .unwrap_or(1);
    let prune_after: i64 = arg(&args, "PRUNE_ADAPTER_LIST_AFTER_THIS_MANY_ADAPTERS_SEEN=")
        .map(|v| v.parse())
        .transpose()?
        .unwrap_or(100);

    // `customCommandLineValidation`: the two custom sequences are a pair, and half a pair is a
    // command line error rather than a run with a default filled in.
    let five_prime = arg(&args, "FIVE_PRIME_ADAPTER=");
    let three_prime = arg(&args, "THREE_PRIME_ADAPTER=");
    if five_prime.is_some() != three_prime.is_some() {
        let message =
            "THREE_PRIME_ADAPTER and FIVE_PRIME_ADAPTER must either both be null or both be set.";
        picard_analysis::metrics_cli::refuse_validation(
            "MarkIlluminaAdapters",
            &[message.to_string()],
        );
    }

    // Picard builds its Barclay parser with `APPEND_TO_COLLECTIONS`, so a list argument the caller
    // names is ADDED to its declared default rather than replacing it. Naming one adapter pair
    // therefore searches FOUR: the three defaults, and then the named one. It is the opposite of
    // GATK, whose parser clears the default the moment the argument is named at all, and it is
    // visible in the output: a row that asks for `INDEXED` alone still marks a `PAIRED_END`
    // adapter, because `PAIRED_END` is still in the list.
    //
    // A value of `null` clears what has been accumulated, which is the documented way to search
    // only the pairs the caller named.
    let mut names: Vec<String> = ["INDEXED", "DUAL_INDEXED", "PAIRED_END"]
        .iter()
        .map(|name| (*name).to_string())
        .collect();
    for value in every(&args, "ADAPTERS=") {
        if value == "null" {
            names.clear();
        } else {
            names.push(value);
        }
    }
    for name in &names {
        if !ADAPTER_PAIRS.iter().any(|(known, _, _)| known == name) {
            eprintln!("Argument ADAPTERS has bad value: '{name}' is not a valid value");
            std::process::exit(1);
        }
    }
    let borrowed: Vec<&str> = names.iter().map(String::as_str).collect();
    let mut adapters =
        picard_analysis::mark_illumina_adapters::truncated_adapters(&borrowed, truncation);
    if let (Some(five), Some(three)) = (five_prime.as_deref(), three_prime.as_deref()) {
        // The custom pair is appended after the named ones and truncated with them, so it is
        // searched last and can be collapsed into a named pair that truncates to the same bytes.
        let custom = Adapter {
            name: "truncated CustomAdapterPair".to_string(),
            three_prime_read_order:
                picard_analysis::mark_illumina_adapters::substring_and_remove_trailing_ns(
                    three, truncation,
                ),
            five_prime_read_order:
                picard_analysis::mark_illumina_adapters::substring_and_remove_trailing_ns(
                    &picard_analysis::mark_illumina_adapters::reverse_complement(five),
                    truncation,
                ),
        };
        match adapters.iter_mut().find(|existing| {
            existing.three_prime_read_order == custom.three_prime_read_order
                && existing.five_prime_read_order == custom.five_prime_read_order
        }) {
            Some(existing) => existing.name = format!("{}|CustomAdapterPair", existing.name),
            None => adapters.push(custom),
        }
    }

    let (header, records) = Input::open_to_fold(&input)?.into_parts();
    let rules = Rules {
        min_match_se,
        max_error_se,
        min_match_pe,
        max_error_pe,
        queryname: header.attributes.get("SO") == Some("queryname"),
    };

    // `AdapterMarker.setNumAdaptersToKeep`, called while the marker is built, before any read.
    if num_adapters_to_keep <= 0 {
        eprintln!(
            "Exception in thread \"main\" java.lang.IllegalArgumentException: numAdaptersToKeep should be positive: {num_adapters_to_keep}"
        );
        std::process::exit(1);
    }
    let mut pruning = Pruning::new(prune_after, num_adapters_to_keep as usize);

    // `CREATE_INDEX` is accepted and writes nothing: an index needs a coordinate-sorted file, and
    // this tool refuses anything but queryname order as soon as it sees a paired read. htsjdk logs
    // that it is not creating one and writes the file anyway, which is a line on stderr rather
    // than a difference in the answer. The output is a BAM whatever its name, opened before the
    // first record as `makeWriter` opens it, so a run that throws leaves it empty.
    let mut out = output
        .as_deref()
        .map(|output| Output::create(output, &header, true))
        .transpose()?;
    let to_bam = out.as_ref().is_none_or(Output::takes_encoded);
    let records = records.keeping_tags(&[]).by_name();
    let marked = match to_bam {
        true => records.in_pieces(true, false, |pieces| {
            mark_pieces(pieces, out.as_mut(), rules, &adapters, pruning.clone())
        })?,
        false => Err(records),
    };
    let bins = match marked {
        Ok(bins) => bins,
        Err(records) => {
            let mut marker = Marker {
                rules,
                adapters,
                tally: |adapters: &mut Vec<Adapter>, position| pruning.tally(adapters, position),
                bins: Bins::new(),
                out: out.as_mut().map(|out| out as &mut dyn Put),
            };
            Thrown::uncaught(marker.mark(&mut records.lend_encoded(to_bam)))?;
            marker.bins
        }
    };
    if let Some(out) = out {
        // `cram_output::write`: a CRAM takes `CREATE_INDEX` from the command line.
        out.finish_create_index()?;
    }

    let mut file = MetricsFile::new();
    for header in picard_analysis::command_line::default_headers("MarkIlluminaAdapters") {
        file.add_header(&header);
    }
    file.histograms.push(Histogram {
        bin_label: "clipped_bases".to_string(),
        value_label: "read_count".to_string(),
        key_class: "java.lang.Integer".to_string(),
        bins: bins
            .into_iter()
            .map(|(key, value)| (key.to_string(), value))
            .collect(),
    });
    std::fs::write(&metrics, file.write())?;
    Ok(())
}
