//! `FixMateInformation` as a runnable binary: the covering array's port side.
//!
//! Ports `picard.sam.FixMateInformation.doWork` at tag 3.4.0. The mate fixing, the supplemental
//! records' mate info and the two sorts live in `picard_analysis::fix_mate_information`.
//!
//! `SORT_ORDER`'s default is the trap: it is `null`, not a sort order, and a null means "the input
//! header's order" rather than "coordinate". The tool sorts into queryname order to group
//! templates whatever the caller asked for, fixes each template, and re-sorts into the output
//! order.
//!
//! `ADD_MATE_CIGAR` decides whether `MC` is written on the primaries and copied onto the
//! supplementary records, or cleared on both. `IGNORE_MISSING_MATES` decides whether a template
//! with one end is passed through or refused.

use std::sync::Mutex;

use htsjdk_bam::record::BamRecord;
use htsjdk_bam::text_parse::ValidationStringency;
use picard_analysis::args::arg;
use picard_analysis::bam_stream::{AsRead, Input, Kept};
use picard_analysis::fix_mate_information::{
    fix_templates, needs_grouping, output_order, FixMateError, Options, SortOrder,
};
use picard_analysis::rewrite::Put;
use picard_analysis::sort_sam::{self, sorting_args, Sorting};
use picard_analysis::stream_output::Output;
use picard_analysis::templates::fix_each;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    picard_analysis::argument_check::check("FixMateInformation");
    picard_analysis::output::install();
    let args: Vec<String> = picard_analysis::args::process().into_iter().collect();
    let input = arg(&args, "INPUT=").ok_or("INPUT= is required")?;
    let output = arg(&args, "OUTPUT=").ok_or("OUTPUT= is required")?;

    let sort_order = match arg(&args, "SORT_ORDER=").as_deref() {
        None => None,
        Some("coordinate") => Some(SortOrder::Coordinate),
        Some("queryname") => Some(SortOrder::Queryname),
        Some(other) => return Err(format!("unknown SORT_ORDER: {other}").into()),
    };
    let flag = |key: &str, default: bool| {
        arg(&args, key)
            .map(|v| picard_analysis::args::is_true(&v))
            .unwrap_or(default)
    };
    let options = Options {
        sort_order,
        assume_sorted: flag("ASSUME_SORTED=", false),
        add_mate_cigar: flag("ADD_MATE_CIGAR=", true),
        ignore_missing_mates: flag("IGNORE_MISSING_MATES=", true),
        create_index: flag("CREATE_INDEX=", false),
    };

    // The reference throws rather than exiting, so its handler prints the class before the
    // message: a row that refuses is a row this has to refuse the same way, text included.
    // Whether this run created the output, which a refusal then removes: the queryname order
    // streams into it while the templates are fixed.
    let created = std::cell::Cell::new(false);
    let refuse = |error: FixMateError| -> ! {
        if created.get() {
            let _ = std::fs::remove_file(&output);
        }
        eprintln!(
            "Exception in thread \"main\" {}: {}",
            error.java_class(),
            error.message()
        );
        std::process::exit(1);
    };

    let (mut header, records) =
        Input::open_with(&input, ValidationStringency::Lenient)?.into_parts();
    let output_order = output_order(&header, &options).unwrap_or_else(|e| refuse(e));
    let sequences = header.clone();
    let sorting = |order| -> Result<Sorting, String> {
        Ok(Sorting::new(
            order,
            &output,
            &sequences,
            sorting_args(&args)?,
        ))
    };
    let by_name = sorting(sort_sam::SortOrder::Queryname)?;
    let records = records.keeping_tags(&[b"HI"]).without_sequences();
    let (grouped, mut records) = if needs_grouping(&header, &options) {
        let add = |_: &mut (), read: &mut AsRead, sorting: &mut dyn Put| sorting.put_as_read(read);
        (Some(by_name.pour(records, (), add)?.0), None)
    } else {
        (None, Some(records.lend_encoded(by_name.takes_encoded())))
    };
    let mut next = |kept: &mut Kept| -> std::io::Result<bool> {
        let read = records.as_mut().and_then(|records| records.next_encoded());
        Ok(read.map(|mut read| read.keep(kept)).is_some())
    };
    // Each run of records sharing a name is a template, fixed as a whole. One that is refused ends
    // the run, once the records have been gone through in turn up to it.
    let refused = Mutex::new(None);
    let fix = |next: &mut dyn FnMut(&mut Kept) -> std::io::Result<bool>, out: &mut dyn Put| {
        let fix = |template: &mut [BamRecord]| {
            fix_templates(
                template,
                options.add_mate_cigar,
                options.ignore_missing_mates,
            )
            .map_err(|e| {
                *refused.lock().expect("nothing panics with it") = Some(e);
                Box::<dyn std::error::Error>::from("the templates end there")
            })
        };
        fix_each(next, fix, |read, edits| out.put_edited(read, edits))
    };
    let check = || {
        if let Some(e) = refused.lock().expect("nothing panics with it").take() {
            refuse(e);
        }
    };
    header.set_sort_order(output_order.name());
    match output_order {
        // `createSamFileWriter` opens a queryname output presorted, so the fixed records are written
        // in the order they come, and the writer refuses one out of name order, as htsjdk's does.
        SortOrder::Queryname => {
            let mut out = Output::create(&output, &header, false)?;
            created.set(true);
            let fixed = match grouped {
                Some(sorted) => sorted.edit_into(&mut out, fix),
                None => fix(&mut next, &mut out),
            };
            check();
            fixed?;
            out.finish_create_index()?;
        }
        // Any other order is sorted by the writer, after every record is fixed, so a refusal
        // leaves no output.
        SortOrder::Coordinate => {
            let mut by_place = sorting(sort_sam::SortOrder::Coordinate)?;
            let sorted = match grouped {
                Some(sorted) => sorted.edit_into_order(by_place, fix),
                None => fix(&mut next, &mut by_place).and_then(|()| Ok(by_place.into_sorted()?)),
            };
            check();
            let sorted = sorted?;
            let mut out = Output::create(&output, &header, false)?;
            sorted.write_to(&mut out)?;
            out.finish_create_index()?;
        }
    }
    Ok(())
}
