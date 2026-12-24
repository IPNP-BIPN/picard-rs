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

use std::sync::Mutex;

use htsjdk_bam::record::BamRecord;
use htsjdk_bam::tag::Tag;
use picard_analysis::args::arg;
use picard_analysis::bam_edit::{edit, TagEdit};
use picard_analysis::bam_stream::{AsRead, Input, Kept};
use picard_analysis::revert_original_quals_add_mate_cigar::{
    add_mate_info, restore_original_qualities, skip_answer, sort_by_duplicate_order, CanSkip,
    Options, SortOrder,
};
use picard_analysis::rewrite::Put;
use picard_analysis::sort_sam::{self, sorting_args, Sorting};
use picard_analysis::stream_output::Output;
use picard_analysis::templates::fix_each;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    picard_analysis::argument_check::check("RevertOriginalBaseQualitiesAndAddMateCigar");
    // Its constructor sets both (RevertOriginalBaseQualitiesAndAddMateCigar.java:64).
    picard_analysis::cram_output::side_files_by_default();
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

    let opened = Input::open(&input)?;
    let streamed = opened.streams();
    let (input_header, records) = opened.into_parts();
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
    let kept: &'static [&'static [u8; 2]] = &[b"HI", b"MC", b"OQ"];
    let mut records = records
        .keeping_tags(kept)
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
    let restore = |buffer: &mut Vec<u8>, read: &mut AsRead, sorting: &mut dyn Put| {
        let tag = Tag::new(b"OQ");
        if !options.restore_original_qualities || !read.record.tags.contains(tag) {
            return sorting.put_as_read(read);
        }
        let original = read
            .record
            .tags
            .with_str(tag, |text| text.map(str::to_string));
        let restored = original.and_then(|text| read.with_qualities(&text, buffer));
        if let Some(mut read) = restored {
            return sorting.put_edited(&mut read, &[(tag, None)]);
        }
        let mut record = read.take_whole();
        restore_original_qualities(&mut record);
        sorting.put(&record)
    };
    let by_name = if streamed {
        // From the first record again, shared out among threads.
        drop(records);
        let records = Input::reopen(&input, true)?.into_parts().1;
        let records = records.keeping_tags(kept);
        by_name.pour(records, Vec::new(), restore)?.0
    } else {
        let mut buffer = Vec::new();
        for mut record in head {
            restore(&mut buffer, &mut record.as_read(), &mut by_name)?;
        }
        while let Some(mut read) = records.next_encoded() {
            restore(&mut buffer, &mut read, &mut by_name)?;
        }
        by_name.into_sorted()?
    };
    // Each run of records sharing a name is a template, given its mate information as a whole. One
    // that is refused ends the run, once the records have been gone through in turn up to it.
    let failed = Mutex::new(None);
    let fix = |next: &mut dyn FnMut(&mut Kept) -> std::io::Result<bool>, out: &mut dyn Put| {
        let fix = |template: &mut [BamRecord]| {
            add_mate_info(template).map_err(|e| {
                *failed.lock().expect("nothing panics with it") = Some(e);
                Box::<dyn std::error::Error>::from("the templates end there")
            })
        };
        fix_each(next, fix, |read, edits| out.put_edited(read, edits))
    };
    let failed = || failed.lock().expect("nothing panics with it").take();

    // Then the output order: the writer sorts into the order the header names, and the two that
    // name no comparator leave the records in query-name order.
    match output_order {
        SortOrder::Coordinate => {
            let sorted = by_name.edit_into_order(sorting(sort_sam::SortOrder::Coordinate)?, fix);
            if let Some(e) = failed() {
                return thrown(e);
            }
            let mut out = Output::create(&output, &header, false)?;
            sorted?.write_to(&mut out)?;
            out.finish_create_index()
        }
        // shortcut: SO:duplicate is sorted in memory, as its comparator reads the header, which
        // the SortingCollection's comparator cannot carry; stream it if a duplicate-sorted output
        // of a large file turns up.
        SortOrder::Duplicate => {
            let mut by_name = by_name;
            let mut all = All(Vec::new());
            let added = fix(&mut |kept| by_name.next_over(kept), &mut all);
            if let Some(e) = failed() {
                return thrown(e);
            }
            added?;
            let All(mut all) = all;
            sort_by_duplicate_order(&header, &mut all);
            let mut out = Output::create(&output, &header, false)?;
            for record in &all {
                out.write(record)?;
            }
            out.finish_create_index()
        }
        SortOrder::Queryname | SortOrder::Unsorted | SortOrder::Unknown => {
            let mut out = Output::create(&output, &header, false)?;
            let written = by_name.edit_into(&mut out, fix);
            if let Some(e) = failed() {
                drop(out);
                return thrown(e);
            }
            written?;
            out.finish_create_index()
        }
    }
}

/// Records held whole.
struct All(Vec<BamRecord>);

impl Put for All {
    fn put(&mut self, record: &BamRecord) -> Result<(), Box<dyn std::error::Error>> {
        self.0.push(record.clone());
        Ok(())
    }

    fn put_edited(
        &mut self,
        read: &mut AsRead,
        edits: &[TagEdit],
    ) -> Result<(), Box<dyn std::error::Error>> {
        let mut record = read.take_whole();
        edit(&mut record, edits);
        self.0.push(record);
        Ok(())
    }
}
