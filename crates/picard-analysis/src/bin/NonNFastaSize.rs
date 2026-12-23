//! `NonNFastaSize` as a runnable binary: the covering array's port side.
//!
//! Ports `picard.reference.NonNFastaSize.doWork` at tag 3.4.0. The whole-genome count is
//! `picard_analysis::non_n_fasta_size`; what this adds is the argument that turns it into a
//! different question.
//!
//! `INTERVALS` is optional in the tool and always present in the array, because the corpus declares
//! an interval list for it. With one, `doWork` builds an `IntervalListReferenceSequenceMask` and
//! asks it position by position:
//!
//! ```java
//! if (referenceSequenceMask.get(sequence.getContigIndex(), i + 1)) {
//!     nonNbases += bases[i] == SequenceUtil.N ? 0 : 1;
//! }
//! ```
//!
//! So the count is over masked positions only, the mask is a union of the list's intervals (they
//! are not uniqued first, and overlapping ones simply set the same bits), and positions are
//! 1-based. Without `INTERVALS` the mask admits everything, which is the module's case.
//!
//! Two details that decide bytes: the bases are uppercased before the comparison, so a soft-masked
//! `n` counts as an `N` and is not counted; and the output is `nonNbases + "\n"`, a decimal with a
//! trailing newline.

use std::io::Write;

use picard_analysis::args::arg;
use picard_analysis::fasta_records::{each_line, places, unreadable, Line};
use picard_analysis::fastq_to_sam::open_fastq;

/// One interval of a Picard interval list: 1-based, inclusive, on the contig at `index` in the
/// list's own dictionary (`None` for a contig the dictionary lacks).
struct Interval {
    index: Option<usize>,
    start: usize,
    end: usize,
}

fn read_intervals(path: &str) -> Result<Vec<Interval>, String> {
    let text = std::fs::read_to_string(path).map_err(|e| e.to_string())?;
    let dictionary: Vec<&str> = text
        .lines()
        .filter(|l| l.starts_with("@SQ"))
        .filter_map(|l| l.split('\t').find_map(|f| f.strip_prefix("SN:")))
        .collect();
    let places = places(&dictionary);
    let mut intervals = Vec::new();
    for line in text.lines() {
        if line.starts_with('@') || line.is_empty() {
            continue;
        }
        let fields: Vec<&str> = line.split('\t').collect();
        if fields.len() < 3 {
            continue;
        }
        intervals.push(Interval {
            index: places.get(fields[0]).copied(),
            start: fields[1].parse().map_err(|_| format!("start: {line}"))?,
            end: fields[2].parse().map_err(|_| format!("end: {line}"))?,
        });
    }
    Ok(intervals)
}

/// The positions of the contig at `index` that the list masks, as spans apart from each other, the
/// last first. The mask is a union of bits, so overlapping intervals count a position once. It is
/// keyed by INDEX: `IntervalListReferenceSequenceMask` asks the list's own dictionary for an
/// interval's contig index and compares it with the reference's, so a list on another dictionary
/// masks the reference's contigs by their position, whatever their names.
fn spans_on(intervals: &[Interval], index: usize) -> Vec<(usize, usize)> {
    let mut found: Vec<(usize, usize)> = intervals
        .iter()
        .filter(|i| i.index == Some(index) && i.start <= i.end)
        .map(|i| (i.start, i.end))
        .collect();
    found.sort_unstable();
    let mut spans: Vec<(usize, usize)> = Vec::new();
    for (start, end) in found {
        match spans.last_mut() {
            Some(last) if start <= last.1 => last.1 = last.1.max(end),
            _ => spans.push((start, end)),
        }
    }
    spans.reverse();
    spans
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    picard_analysis::argument_check::check("NonNFastaSize");
    picard_analysis::output::install();
    let args: Vec<String> = picard_analysis::args::process().into_iter().collect();
    let input = arg(&args, "INPUT=").ok_or("INPUT= is required")?;
    let output = arg(&args, "OUTPUT=").ok_or("OUTPUT= is required")?;
    let intervals = match arg(&args, "INTERVALS=") {
        Some(path) => Some(read_intervals(&path)?),
        None => None,
    };

    // `StringUtil.toUpperCase(bases)` before the comparison against `SequenceUtil.N`.
    let count = |bases: &[u8]| {
        bases
            .iter()
            .filter(|b| !b.eq_ignore_ascii_case(&b'N'))
            .count()
    };
    let mut non_n = 0;
    // The contig's place in the file, how many of its bases have gone by, and its masked spans.
    let (mut contigs, mut at) = (0, 0);
    let mut spans: Vec<(usize, usize)> = Vec::new();
    each_line(open_fastq(&input)?, true, |line| {
        match line {
            Line::Name(_) => {
                spans = spans_on(intervals.as_deref().unwrap_or_default(), contigs);
                contigs += 1;
                at = 0;
            }
            Line::Bases(bases, _) if intervals.is_none() => non_n += count(bases),
            Line::Bases(bases, _) => {
                let last = at + bases.len();
                while let Some(&(start, end)) = spans.last() {
                    if start <= last && end > at {
                        non_n += count(&bases[start.max(at + 1) - at - 1..end.min(last) - at]);
                    }
                    if end > last {
                        break;
                    }
                    spans.pop();
                }
                at = last;
            }
        }
        Ok::<_, htsjdk_bam::fasta::FastaError>(())
    })
    .map_err(|e| match unreadable(&input) {
        Some(io) => Box::<dyn std::error::Error>::from(io),
        None => format!("{e:?}").into(),
    })?;

    let mut out = std::fs::File::create(&output)?;
    writeln!(out, "{non_n}")?;
    out.flush()?;
    Ok(())
}
