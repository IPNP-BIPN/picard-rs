//! `SinglePassSamProgram.makeItSo` for the metrics tools that extend it and need nothing from the
//! reference but the walk: the input is read, the sort order is checked, the reference walker is
//! asked for every mapped record's contig, and the records are handed to the tool until
//! `STOP_AFTER` of them have been seen.
//!
//! The order is the reference's own: a sort order that is not coordinate is refused unless
//! `ASSUME_SORTED` (which defaults to TRUE for these tools), and taking that escape moves the
//! refusal to the walker when the input is not in contig order.
//!
//! Ported from `picard.analysis.SinglePassSamProgram` in Picard 3.4.0.

use htsjdk_bam::header::SamHeader;

use crate::bam_stream::{AsRead, Records};
use crate::metrics_cli::{check_coordinate_sorted, thrown, Args, ReferenceWalker};

/// What a tool makes of its records, which may be shared out among copies of it.
pub trait Tally: Clone + Send + Sync {
    /// An `Err` is a Java throwable, class and message, and ends the run the way an uncaught one
    /// does.
    fn accept(&mut self, header: &SamHeader, read: &AsRead) -> Result<(), String>;

    /// Adds what a copy, taken before the first record, made of other records.
    fn merge(&mut self, other: Self);

    /// Whether the read counts for the same wherever it is among the others. One that does not has
    /// the records go through one tally in their order.
    fn in_any_order(&self, _: &AsRead) -> bool {
        true
    }

    /// `usesNoRefReads()`: whether the loop goes past the first read that is on no reference.
    fn uses_no_ref_reads(&self) -> bool {
        true
    }
}

/// `makeItSo`.
pub fn run<T: Tally>(args: &Args, input: &str, header: &SamHeader, records: Records, new: T) -> T {
    let assume_sorted = args.bool("ASSUME_SORTED", true);
    let stop_after = args.int("STOP_AFTER", 0);
    let with_reference = args.get("REFERENCE_SEQUENCE").is_some();
    crate::metrics_cli::check_reference_dictionary(input, header, args.get("REFERENCE_SEQUENCE"));
    check_coordinate_sorted(input, header, assume_sorted);
    tally(header, records, with_reference, stop_after, new)
}

/// The loop of [`run`], after its checks: what the records make of a `new` tally, the first
/// `stop_after` of them where it is not zero.
pub fn tally<T: Tally>(
    header: &SamHeader,
    records: Records,
    with_reference: bool,
    stop_after: i64,
    new: T,
) -> T {
    let walk = Walk {
        with_reference,
        stop_after,
        uses_no_ref_reads: new.uses_no_ref_reads(),
    };
    let accept = |part: &mut T, read: &AsRead| part.accept(header, read);
    let mut parts = share_out(records, walk, new, T::in_any_order, accept).into_iter();
    let mut all = parts.next().expect("one part at least");
    parts.for_each(|part| all.merge(part));
    all
}

/// How far the loop of `makeItSo` goes, and through which references.
pub struct Walk {
    /// Whether a reference is walked along with the records, which are refused for going back in it.
    pub with_reference: bool,
    /// How many records are read, where it is not zero.
    pub stop_after: i64,
    /// Whether it goes past the first read that is on no reference.
    pub uses_no_ref_reads: bool,
}

/// Copies of `new`, each with what `accept` made it of some of the records, or one with all of them
/// where one does not count for the same `in_any_order`. An `Err` is a Java throwable, class and
/// message, and ends the run the way an uncaught one does.
pub fn share_out<T: Clone + Send + Sync>(
    records: Records,
    walk: Walk,
    new: T,
    in_any_order: impl Fn(&T, &AsRead) -> bool + Sync,
    accept: impl Fn(&mut T, &AsRead) -> Result<(), String> + Sync,
) -> Vec<T> {
    let parts = if walk.stop_after > 0 {
        Err(records)
    } else {
        // A read that is refused is met again below, in its turn.
        let accept = |part: &mut T, read: &mut AsRead| {
            in_any_order(part, read) && accept(part, read).is_ok()
        };
        let in_order = walk.with_reference || !walk.uses_no_ref_reads;
        records.fold(in_order, || new.clone(), accept)
    };
    let records = match parts {
        Ok(parts) => return parts,
        Err(records) => records,
    };

    let mut all = new;
    let mut walker = ReferenceWalker::default();
    let mut count = 0i64;
    let mut records = records.lend();
    while let Some(read) = records.next_encoded() {
        let reference_index = read.record.reference_index;
        if walk.with_reference && reference_index != -1 {
            walker.get(reference_index);
        }
        if let Err(message) = accept(&mut all, &read) {
            thrown(&message);
        }
        // Counted after the record is handed over, as `makeItSo` counts it.
        count += 1;
        if (walk.stop_after > 0 && count >= walk.stop_after)
            || (!walk.uses_no_ref_reads && reference_index == -1)
        {
            break;
        }
    }
    vec![all]
}
