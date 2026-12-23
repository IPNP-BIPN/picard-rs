//! `FilterSamReads` as a runnable binary: the covering array's port side.
//!
//! Eight filters, and each one takes a different argument that the other seven refuse. A covering
//! array carries every argument its domain holds on every row, so this tool cannot have all eight
//! measured at once: the repository declares a `READ_LIST_FILE` and no `INTERVAL_LIST`, `TAG` or
//! `JAVASCRIPT_FILE`, which makes the two read-list filters run and the other six refuse. Six of
//! the twenty-five rows produce a file, four of them distinct; nineteen are the tool saying no in
//! six different ways, and the messages name both the argument and the filter that clashed with
//! it.
//!
//! The refusals are Barclay's, collected and printed after the usage block rather than thrown.

use std::io::Write;

use htsjdk_bam::header::SamHeader;
use htsjdk_bam::query_name;
use htsjdk_bam::record::BamRecord;
use picard_analysis::args::arg;
use picard_analysis::bam_stream::{AsRead, Kept};
use picard_analysis::filter_sam_reads::{
    aligned_pairwise_step, read_name_set, AlignedFilter, Step,
};
use picard_analysis::rewrite::Put;
use picard_analysis::sort_sam::{sorting_args, SortOrder, Sorting};
use picard_analysis::stream_output::Output;

/// `writeReadsFile`'s file: `<OUTPUT's directory>/<basename of the file>.reads`.
fn reads_file_path(output: &str, file: &str) -> std::path::PathBuf {
    let name = std::path::Path::new(file)
        .file_name()
        .map(|n| n.to_string_lossy().into_owned())
        .unwrap_or_default();
    let base = match name.rfind('.') {
        Some(index) if index > 0 => &name[..index],
        _ => name.as_str(),
    };
    std::path::Path::new(output)
        .parent()
        .unwrap_or(std::path::Path::new(""))
        .join(format!("{base}.reads"))
}

/// `writeReadsFile`'s lines, one `SAMRecord.toString()` each, written as the records go by. The
/// whole-file text was empty when any record could not be written as SAM, and so is the file.
struct ReadsFile {
    path: std::path::PathBuf,
    out: Option<std::io::BufWriter<std::fs::File>>,
}

impl ReadsFile {
    fn create(path: std::path::PathBuf) -> std::io::Result<ReadsFile> {
        let out = Some(std::io::BufWriter::new(std::fs::File::create(&path)?));
        Ok(ReadsFile { path, out })
    }

    fn write(&mut self, header: &SamHeader, record: &BamRecord) -> std::io::Result<()> {
        let Some(out) = &mut self.out else {
            return Ok(());
        };
        match picard_analysis::bam_stream::sam_line(header, record) {
            Some(line) => writeln!(out, "{line}"),
            None => {
                self.out = None;
                std::fs::File::create(&self.path).map(drop)
            }
        }
    }

    fn finish(self) -> std::io::Result<()> {
        self.out.map_or(Ok(()), |mut out| out.flush())
    }
}

/// `checkInputs`: an argument this filter does not take is a refusal, and so is one it needs and
/// has not been given. The wording is the reference's, list of filters included.
fn check_inputs(
    filters: &[&str],
    filter: &str,
    value: Option<&String>,
    name: &str,
) -> Option<String> {
    let listed = filters.contains(&filter);
    match (listed, value) {
        (true, None) => Some(format!(
            "{name} must be specified when using FILTER={filter}, but it was null."
        )),
        (false, Some(value)) => Some(format!(
            "{name} may only be specified when using FILTER from {}, FILTER value: {filter}, \
             {name} value: {value}",
            filters.join(", ")
        )),
        _ => None,
    }
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    picard_analysis::argument_check::check("FilterSamReads");
    picard_analysis::output::install();
    let args: Vec<String> = picard_analysis::args::process().into_iter().collect();
    let input = arg(&args, "INPUT=").ok_or("INPUT= is required")?;
    let output = arg(&args, "OUTPUT=").ok_or("OUTPUT= is required")?;
    let filter = arg(&args, "FILTER=").ok_or("FILTER= is required")?;
    let read_list = arg(&args, "READ_LIST_FILE=");
    let interval_list = arg(&args, "INTERVAL_LIST=");
    let javascript = arg(&args, "JAVASCRIPT_FILE=");
    let tag = arg(&args, "TAG=");
    let tag_values: Vec<String> = args
        .iter()
        .filter_map(|a| {
            a.strip_prefix("TAG_VALUE=")
                .or_else(|| a.strip_prefix("TV="))
        })
        .map(str::to_string)
        .collect();
    let write_reads_files = match arg(&args, "WRITE_READS_FILES=") {
        None => false,
        Some(value) => match value.to_ascii_lowercase().as_str() {
            "true" | "t" | "yes" | "y" => true,
            "false" | "f" | "no" | "n" => false,
            _ => return Err(format!("unknown WRITE_READS_FILES: {value}").into()),
        },
    };

    let mut errors: Vec<String> = Vec::new();
    if input == output {
        errors.push("INPUT file and OUTPUT file must differ!".to_string());
    }
    for (filters, value, name) in [
        (
            vec!["includeReadList", "excludeReadList"],
            read_list.as_ref(),
            "READ_LIST_FILE",
        ),
        (
            vec!["includePairedIntervals"],
            interval_list.as_ref(),
            "INTERVAL_LIST",
        ),
        (
            vec!["includeJavascript"],
            javascript.as_ref(),
            "JAVASCRIPT_FILE",
        ),
        (
            vec!["includeTagValues", "excludeTagValues"],
            tag.as_ref(),
            "TAG",
        ),
    ] {
        if let Some(message) = check_inputs(&filters, &filter, value, name) {
            errors.push(message);
        }
    }
    if !errors.is_empty() {
        for message in &errors {
            eprintln!("{message}");
        }
        std::process::exit(1);
    }

    if let Some(stringency) = arg(&args, "VALIDATION_STRINGENCY=") {
        if !matches!(stringency.as_str(), "STRICT" | "LENIENT" | "SILENT") {
            return Err(format!("unknown VALIDATION_STRINGENCY: {stringency}").into());
        }
    }

    // `doWork` catches every exception, logs it with the input's name, deletes the output and
    // returns 1.
    let input_name = std::path::Path::new(&input)
        .file_name()
        .map(|name| name.to_string_lossy().into_owned())
        .unwrap_or_default();
    // The output's reads file is written beside it, and only kept when the run succeeds.
    let reads_path = reads_file_path(&output, &output);
    let reads_temporary = reads_path.with_extension("reads.partial");
    let fail = |message: &str| -> ! {
        let _ = std::fs::remove_file(&reads_temporary);
        eprintln!("ERROR\tFilterSamReads\tFailed to filter {input_name}");
        if !message.is_empty() {
            eprintln!("{message}");
        }
        let _ = std::fs::remove_file(&output);
        std::process::exit(1);
    };

    let opened = picard_analysis::bam_stream::Input::open(&input)?;
    let streamed = opened.streams();
    let (mut header, records) = opened.into_parts();
    // The input's reads file holds every record, written before the filter looks at any: a pass of
    // its own.
    let records = if write_reads_files {
        let mut reads = ReadsFile::create(reads_file_path(&output, &input))
            .unwrap_or_else(|e| fail(&e.to_string()));
        for record in records {
            reads
                .write(&header, &record)
                .unwrap_or_else(|e| fail(&e.to_string()));
        }
        reads.finish().unwrap_or_else(|e| fail(&e.to_string()));
        picard_analysis::bam_stream::Input::reopen(&input, streamed)?
            .into_parts()
            .1
    } else {
        records
    };
    let sort_order = arg(&args, "SORT_ORDER=");

    let list_text = read_list
        .as_ref()
        .map(std::fs::read_to_string)
        .transpose()?;
    let names = list_text.as_deref().map(read_name_set);
    // The filters read the input's header, before SORT_ORDER rewrites it.
    let input_header = header.clone();
    let mut javascript_filter = None;
    let mut paired_intervals = None;
    match filter.as_str() {
        "includeReadList" | "excludeReadList" | "includeAligned" | "excludeAligned"
        | "includeTagValues" | "excludeTagValues" => {}
        // `JavascriptSamRecordFilter`: any failure, the script's included, is caught by `doWork`
        // and logged as a failed filter.
        "includeJavascript" => {
            let path = javascript.clone().unwrap_or_default();
            let text = std::fs::read_to_string(&path).unwrap_or_else(|e| fail(&e.to_string()));
            javascript_filter = Some(
                picard_analysis::javascript::JavascriptFilter::new(&text)
                    .unwrap_or_else(|_| fail("")),
            );
        }
        // `IntervalKeepPairFilter`. The list is read before the iterator is built, so a bad list
        // is the error a run reports first.
        "includePairedIntervals" => {
            let path = interval_list.clone().unwrap_or_default();
            if !std::path::Path::new(&path).is_file() {
                fail(&format!(
                    "htsjdk.samtools.SAMException: Cannot read non-existent file: file://{}",
                    picard_analysis::metrics_cli::absolute(&path)
                ));
            }
            let text = std::fs::read_to_string(&path).unwrap_or_else(|e| fail(&e.to_string()));
            paired_intervals = Some(
                picard_analysis::filter_sam_reads::PairedIntervals::parse(&text)
                    .unwrap_or_else(|e| fail(&e)),
            );
        }
        other => return Err(format!("unknown FILTER: {other}").into()),
    }

    // `filterReads`: SORT_ORDER overwrites the header's order, and the writer is presorted only
    // when the input already carried the order asked for -- otherwise it sorts. The paired
    // interval filter checks the order after the overwrite, so an unsorted input asked to be
    // sorted by coordinate is accepted.
    let input_order = header
        .attributes
        .get("SO")
        .unwrap_or("unsorted")
        .to_string();
    let order = sort_order.clone().unwrap_or_else(|| input_order.clone());
    if let Some(order) = &sort_order {
        header.set_sort_order(order);
    }
    let unsupported = filter == "includePairedIntervals" && order != "coordinate";
    let presorted = order == input_order;
    let sam_output = output.ends_with(".sam");
    let checked = presorted && matches!(order.as_str(), "coordinate" | "queryname");
    // A presorted writer checks each record against the one before by the order's
    // `fileOrderCompare`, and the message names the rejected record twice, because
    // `SAMSortOrderChecker.isSorted` has already made it the previous one.
    let check_order = |before: &BamRecord, here: &BamRecord| {
        let out_of_order = if order == "coordinate" {
            let reference = |r: &BamRecord| {
                if r.reference_index < 0 {
                    i64::MAX
                } else {
                    r.reference_index as i64
                }
            };
            (reference(before), before.alignment_start as i64)
                .cmp(&(reference(here), here.alignment_start as i64))
                .is_gt()
                && !(before.reference_index < 0 && here.reference_index < 0)
        } else {
            query_name::compare_read_names(&before.read_name, &here.read_name).is_gt()
        };
        if out_of_order {
            let key = if order == "coordinate" {
                let contig = usize::try_from(here.reference_index)
                    .ok()
                    .and_then(|i| header.sequences.get(i))
                    .map_or("*", |s| s.name.as_str());
                format!("{contig}:{}", here.alignment_start)
            } else {
                here.read_name.clone()
            };
            let file = if sam_output {
                "null".to_string()
            } else {
                format!("file://{}", picard_analysis::metrics_cli::absolute(&output))
            };
            fail(&format!(
                "java.lang.IllegalArgumentException: Alignments added out of order in \
                 SAMFileWriterImpl.addAlignment for {file}. Sort order is {order}. Offending \
                 records are at [{key}] and [{key}]"
            ));
        }
    };

    // The extension decides the format, and everything that is not `.sam` is a BAM (a `.cram` is
    // written as CRAM, as Picard writes it). Any failure removes it, as `doWork` deletes it.
    let mut out = Output::create(&output, &header, false)?;
    // Whether the records are written as they come.
    let straight = presorted || order == "unsorted";
    let mut reads = if write_reads_files && straight {
        Some(ReadsFile::create(reads_temporary.clone()).unwrap_or_else(|e| fail(&e.to_string())))
    } else {
        None
    };
    let sort = match order.as_str() {
        "coordinate" => Some(SortOrder::Coordinate),
        "queryname" => Some(SortOrder::Queryname),
        _ => None,
    };
    let mut sorting = match sort.filter(|_| !straight) {
        Some(sort) => Some(Sorting::new(sort, &output, &header, sorting_args(&args)?)),
        None => None,
    };
    // A line of the reads file takes the whole record.
    let to_bam = out.takes_encoded() && !write_reads_files;
    // What the filters and the sort read of a record's tags.
    let records = match filter.as_str() {
        // A script may ask for any of it.
        "includeJavascript" => records,
        "includeTagValues" | "excludeTagValues" => {
            match tag
                .as_deref()
                .and_then(|tag| tag.as_bytes().try_into().ok())
            {
                Some(tag) => {
                    let tag: &[u8; 2] = Box::leak(Box::new(tag));
                    records.keeping_tags(Box::leak(Box::new([b"HI", tag])))
                }
                None => records.keeping_tags(&[b"HI"]),
            }
        }
        "includePairedIntervals" => records.keeping_tags(&[b"HI", b"MC"]),
        _ => records.keeping_tags(&[b"HI"]),
    };
    let records = match filter.as_str() {
        "includeJavascript" => records,
        _ => records.without_sequences(),
    };
    // What a filter that looks at each record on its own says of one.
    let keeps = |record: &BamRecord| match filter.as_str() {
        "includeReadList" | "excludeReadList" => {
            let listed = names
                .as_ref()
                .is_some_and(|names| names.contains(record.read_name.as_str()));
            Ok(listed == (filter == "includeReadList"))
        }
        // `TagFilter`: a read is kept when whether its tag's value is one of TAG_VALUE agrees with
        // the filter's direction. The values are strings, so only a string tag can equal one.
        "includeTagValues" | "excludeTagValues" => {
            let tag = tag.as_deref().unwrap_or_default();
            let listed = <&[u8; 2]>::try_from(tag.as_bytes())
                .ok()
                .is_some_and(|name| {
                    matches!(record.tags.find(htsjdk_bam::tag::Tag::new(name)).as_deref(),
                    Some(htsjdk_bam::tag::TagValue::Str(value)) if tag_values.contains(value))
                });
            Ok(listed == (filter == "includeTagValues"))
        }
        _ => paired_intervals
            .as_ref()
            .expect("parsed above")
            .keeps(&input_header, record),
    };
    let alone = !matches!(
        filter.as_str(),
        "includeAligned" | "excludeAligned" | "includeJavascript"
    );
    // Such a filter goes over the records on every core, if there is nothing to throw at any.
    let records = if alone && to_bam && !unsupported {
        let pass = |_: &mut (), read: &mut AsRead, out: &mut dyn Put| match keeps(read.record)? {
            true => out.put_as_read(read),
            false => Ok(()),
        };
        let shared = match &sorting {
            Some(sorting) => match sorting.pour_shared(records, (), pass) {
                Ok(sorted) => {
                    sorted?.0.write_to(&mut out)?;
                    Ok(())
                }
                Err(records) => Err(records),
            },
            None if straight => out.pour_shared(records, (), pass)?.map(drop),
            None => Err(records),
        };
        match shared {
            Ok(()) => return out.finish_create_index(),
            Err(records) => records,
        }
    } else {
        records
    };
    let mut records = records.lend_encoded(to_bam);
    let mut last_written: Option<BamRecord> = None;
    let mut write = |kept: &mut Kept| -> Result<(), Box<dyn std::error::Error>> {
        if let Some(sorting) = &mut sorting {
            return Ok(sorting.add_edited(&mut kept.as_read(), &[])?);
        }
        if checked {
            if let Some(before) = &last_written {
                check_order(before, &kept.record);
            }
        }
        out.write_as_read(&mut kept.as_read())?;
        if let Some(reads) = &mut reads {
            reads
                .write(&header, &kept.record)
                .unwrap_or_else(|e| fail(&e.to_string()));
        }
        std::mem::swap(&mut kept.record, last_written.get_or_insert_default());
        Ok(())
    };

    // Each filter keeps records or throws on one, and nothing past that record is ever looked at.
    // The writer takes the records as the iterator hands them out, and the iterator runs one kept
    // record ahead: the record after the last kept one is where an error surfaces, so it surfaces
    // before the last kept record is written. `FilteringSamIterator` finds its first record when
    // it is built, so an error before the first kept record is thrown before `filterReads` has
    // looked at anything, and the paired interval filter's order check comes after that.
    let (mut pending, mut held) = (None::<Kept>, Kept::default());
    let mut error: Option<String> = None;
    // Whether there is a record after the one held, once it is looked for.
    let mut next = None;
    while next.take().unwrap_or_else(|| records.advance()) {
        records.current().keep(&mut held);
        if javascript_filter.is_some() {
            held.read_sequence();
        }
        let record = &held.record;
        let keep = match filter.as_str() {
            "includeAligned" | "excludeAligned" => {
                let which = if filter == "includeAligned" {
                    AlignedFilter::IncludeAligned
                } else {
                    AlignedFilter::ExcludeAligned
                };
                let ahead = records.advance();
                next = Some(ahead);
                let after = ahead.then(|| records.head());
                let step = aligned_pairwise_step(&input_header, record, after, which);
                match step {
                    Ok(Step::Keep) => Ok(true),
                    Ok(Step::Drop) => Ok(false),
                    Ok(Step::DropWithMate) => {
                        next = None;
                        Ok(false)
                    }
                    Err(message) => Err(match ahead.then(|| records.current().take_whole()) {
                        // It names the record after, all of it.
                        Some(after) => {
                            aligned_pairwise_step(&input_header, record, Some(&after), which)
                                .err()
                                .unwrap_or(message)
                        }
                        None => message,
                    }),
                }
            }
            "includeJavascript" => javascript_filter
                .as_mut()
                .expect("built above")
                .accept_read(record, &input_header)
                .map_err(|_| String::new()),
            // What it refuses it shows, all of it.
            _ => keeps(record).or_else(|_| keeps(&held.whole())),
        };
        match keep {
            Ok(true) => {
                if pending.is_none() && unsupported {
                    break;
                }
                match &mut pending {
                    Some(previous) => {
                        write(previous)?;
                        std::mem::swap(previous, &mut held);
                    }
                    None => pending = Some(std::mem::take(&mut held)),
                }
            }
            Ok(false) => {}
            Err(message) => {
                error = Some(message);
                break;
            }
        }
    }
    if let Some(message) = &error {
        fail(message);
    }
    if unsupported {
        fail(
            "java.lang.UnsupportedOperationException: Input must be coordinate sorted to use \
             includePairedIntervals",
        );
    }
    if let Some(mut last) = pending {
        write(&mut last)?;
    }

    if !straight {
        let Some(sorting) = sorting else {
            return Err(format!("unknown SORT_ORDER: {order}").into());
        };
        if write_reads_files {
            reads = Some(
                ReadsFile::create(reads_temporary.clone()).unwrap_or_else(|e| fail(&e.to_string())),
            );
        }
        let sorted = sorting.into_sorted()?;
        if let Some(reads) = &mut reads {
            for record in sorted {
                let record = record?;
                out.write(&record)?;
                reads
                    .write(&header, &record)
                    .unwrap_or_else(|e| fail(&e.to_string()));
            }
        } else {
            sorted.write_to(&mut out)?;
        }
    }
    // `cram_output::write`: a CRAM takes `CREATE_INDEX` from the command line, a BAM no index.
    out.finish_create_index()?;
    if let Some(reads) = reads {
        reads.finish().unwrap_or_else(|e| fail(&e.to_string()));
        std::fs::rename(&reads_temporary, &reads_path).unwrap_or_else(|e| fail(&e.to_string()));
    }
    Ok(())
}
