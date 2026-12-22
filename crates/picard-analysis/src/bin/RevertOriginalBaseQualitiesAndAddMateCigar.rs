//! `RevertOriginalBaseQualitiesAndAddMateCigar` as a runnable binary: the covering array's port
//! side.
//!
//! Ports `picard.sam.RevertOriginalBaseQualitiesAndAddMateCigar.doWork` at tag 3.4.0. The revert,
//! the mate-info pass and the sort orders live in
//! `picard_analysis::revert_original_quals_add_mate_cigar`.
//!
//! The tool's first act is to decide whether to do nothing. It reads the input twice: once to ask
//! whether any record carries an `OQ` and whether the first mapped pair already has its `MC`, and
//! again to do the work. When the answer is that there is nothing to do it returns zero having
//! written NO output file, which is a different thing from writing an unchanged one.
//!
//! `SORT_ORDER` decides two things: the `SO` the output header carries, and the order the records
//! come out in -- the writer is built unsorted, so it sorts. Two of the five orders name no
//! comparator, and the records then keep the query-name order the mate-info pass left them in.

use htsjdk_bam::record::BamRecord;
use htsjdk_bam::tag::Tag;
use picard_analysis::args::arg;
use picard_analysis::bam_edit::edit;
use picard_analysis::bam_stream::{AsRead, Kept};
use picard_analysis::revert_original_quals_add_mate_cigar::{
    add_mate_info, restore_original_qualities, skip_answer, sort_by_duplicate_order, CanSkip,
    Options, SortOrder,
};
use picard_analysis::sort_sam::{self, sorting_args, Sorting};
use picard_analysis::stream_output::Output;
use picard_analysis::templates::fix_each;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    picard_analysis::argument_check::check("RevertOriginalBaseQualitiesAndAddMateCigar");
    picard_analysis::output::install();
    let args: Vec<String> = picard_analysis::args::process().into_iter().collect();
    let input = arg(&args, "INPUT=").ok_or("INPUT= is required")?;
    let output = arg(&args, "OUTPUT=").ok_or("OUTPUT= is required")?;
    let sort_order = match arg(&args, "SORT_ORDER=") {
        None => None,
        Some(value) => {
            Some(SortOrder::parse(&value).ok_or_else(|| format!("unknown SORT_ORDER: {value}"))?)
        }
    };
    let options = Options {
        restore_original_qualities: arg(&args, "RESTORE_ORIGINAL_QUALITIES=")
            .map(|value| picard_analysis::args::is_true(&value))
            .unwrap_or(true),
        sort_order,
        max_records_to_examine: arg(&args, "MAX_RECORDS_TO_EXAMINE=")
            .and_then(|value| value.parse().ok())
            .unwrap_or(10_000),
    };

    if let Some(stringency) = arg(&args, "VALIDATION_STRINGENCY=") {
        if !matches!(stringency.as_str(), "STRICT" | "LENIENT" | "SILENT") {
            return Err(format!("unknown VALIDATION_STRINGENCY: {stringency}").into());
        }
    }

    let (input_header, records) = picard_analysis::bam_stream::Input::open(&input)?.into_parts();
    // The header gives it the references' lengths, which are the input's.
    let sorting = |order| -> Result<Sorting, String> {
        Ok(Sorting::new(
            order,
            &output,
            &input_header,
            sorting_args(&args)?,
        ))
    };
    let mut by_name = sorting(sort_sam::SortOrder::Queryname)?;
    let mut records = records
        .keeping_tags(&[b"HI", b"MC", b"OQ"])
        .lend_encoded(by_name.takes_encoded());

    // `canSkipSAMFile`, on its own pass over the first records of the input, which are then read
    // again. When it skips, nothing is written: the output file does not exist, which is the
    // answer the reference gives too.
    let mut head = Vec::new();
    let mut answer = CanSkip::FoundNoEvidence;
    while head.len() < options.max_records_to_examine.max(0) as usize {
        let Some(mut read) = records.next_encoded() else {
            break;
        };
        let answered = skip_answer(read.record, &options);
        let mut record = Kept::default();
        read.keep(&mut record);
        head.push(record);
        if let Some(answered) = answered {
            answer = answered;
            break;
        }
    }
    if answer.skips() {
        return Ok(());
    }

    let output_order = options
        .sort_order
        .or_else(|| input_header.attributes.get("SO").and_then(SortOrder::parse));
    // `SO:unknown` names no comparator, and the writer -- built unsorted -- hands the records to a
    // `SortingCollection` that falls back to natural ordering. A SAM record is not `Comparable`,
    // so the run dies on a cast rather than on anything about the data. `unsorted` does NOT: the
    // writer has a case for it and never sorts.
    //
    // The class in the message is the record's, so it names `BAMRecord` for a BAM input and would
    // name `SAMRecord` for a text one.
    if output_order == Some(SortOrder::Unknown) {
        eprintln!(
            "Exception in thread \"main\" java.lang.ClassCastException: class \
             htsjdk.samtools.BAMRecord cannot be cast to class java.lang.Comparable \
             (htsjdk.samtools.BAMRecord is in unnamed module of loader 'app'; \
             java.lang.Comparable is in module java.base of loader 'bootstrap')"
        );
        std::process::exit(1);
    }
    let output_order = output_order.unwrap_or(SortOrder::Unsorted);
    let mut header = input_header.clone();
    header.set_sort_order(output_order.name());

    // The exception is thrown while the sorted records are walked, after the writer was built and
    // before it was handed a record (it sorts, so it holds them all until it is closed). A SAM
    // writer has flushed its header by then; a BAM writer has written only the blocks its header
    // filled. Neither is closed, so neither the index nor the MD5 file appears.
    let thrown = |thrown: String| -> Result<(), Box<dyn std::error::Error>> {
        let partial = if output.ends_with(".sam") {
            header.encode_replacing_version().into_bytes()
        } else {
            let writer = picard_analysis::output::bam_writer(Vec::new(), &header)
                .expect("in-memory BAM writer never fails");
            picard_analysis::java_writer::bam_on_disk(
                &writer.finish().expect("in-memory BAM writer never fails"),
            )
        };
        std::fs::write(&output, partial)?;
        eprintln!("Exception in thread \"main\" {thrown}");
        std::process::exit(1);
    };

    // Original qualities restored, then a query-name sort to group the templates.
    let mut buffer = Vec::new();
    let mut add = |mut read: AsRead| -> std::io::Result<()> {
        let tag = Tag::new(b"OQ");
        if options.restore_original_qualities && read.record.tags.contains(tag) {
            let original = read
                .record
                .tags
                .with_str(tag, |text| text.map(str::to_string));
            let restored = original.and_then(|text| read.with_qualities(&text, &mut buffer));
            if let Some(mut read) = restored {
                return by_name.add_edited(&mut read, &[(tag, None)]);
            }
            let mut record = read.take_whole();
            restore_original_qualities(&mut record);
            return by_name.add(record);
        }
        by_name.add_edited(&mut read, &[])
    };
    for mut record in head {
        add(record.as_read())?;
    }
    while let Some(read) = records.next_encoded() {
        add(read)?;
    }
    let mut by_name = by_name.into_sorted()?;
    // Each run of records sharing a name is a template, given its mate information as a whole.
    let failed = std::cell::Cell::new(None);
    let next = |kept: &mut Kept| by_name.next_over(kept);
    let fix = |template: &mut [BamRecord]| {
        add_mate_info(template).map_err(|e| {
            failed.set(Some(e));
            Box::<dyn std::error::Error>::from("the templates end there")
        })
    };

    // Then the output order: the writer sorts into the order the header names, and the two that
    // name no comparator leave the records in query-name order.
    match output_order {
        SortOrder::Coordinate => {
            let mut sorting = sorting(sort_sam::SortOrder::Coordinate)?;
            let added = fix_each(
                next,
                fix,
                |read, edits| Ok(sorting.add_edited(read, edits)?),
            );
            if let Some(e) = failed.take() {
                return thrown(e);
            }
            added?;
            let mut out = Output::create(&output, &header, false)?;
            sorting.into_sorted()?.write_to(&mut out)?;
            out.finish_create_index()
        }
        // shortcut: SO:duplicate is sorted in memory, as its comparator reads the header, which
        // the SortingCollection's comparator cannot carry; stream it if a duplicate-sorted output
        // of a large file turns up.
        SortOrder::Duplicate => {
            let mut all = Vec::new();
            let added = fix_each(next, fix, |read, edits| {
                let mut record = read.take_whole();
                edit(&mut record, edits);
                all.push(record);
                Ok(())
            });
            if let Some(e) = failed.take() {
                return thrown(e);
            }
            added?;
            sort_by_duplicate_order(&header, &mut all);
            let mut out = Output::create(&output, &header, false)?;
            for record in &all {
                out.write(record)?;
            }
            out.finish_create_index()
        }
        SortOrder::Queryname | SortOrder::Unsorted | SortOrder::Unknown => {
            let mut out = Output::create(&output, &header, false)?;
            let written = fix_each(next, fix, |read, edits| out.write_edited(read, edits));
            if let Some(e) = failed.take() {
                drop(out);
                return thrown(e);
            }
            written?;
            out.finish_create_index()
        }
    }
}
