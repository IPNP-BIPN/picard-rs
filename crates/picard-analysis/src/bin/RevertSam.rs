//! `RevertSam` as a runnable binary: the covering array's port side.
//!
//! The library reverted on the default path only. This adds the binary and the arguments the array
//! varies, which for this tool are mostly refusals: four of its seventeen rows produce a file, and
//! the other thirteen are the tool saying no in four different ways. Reproducing a refusal is
//! reproducing the tool, so the messages matter as much as the bytes.
//!
//! Two of them come from Barclay's validation, which collects every failure and prints them after
//! the usage block rather than throwing; the other two are `PicardException`s thrown from
//! `doWork`, one before any record is read and one after the whole file has been written.

use std::collections::BTreeMap;
use std::sync::Mutex;

use htsjdk_bam::record::BamRecord;
use picard_analysis::args::arg;
use picard_analysis::bam_stream::AsRead;
use picard_analysis::revert_sam::{
    hard_clips_unreadable, revert_header, revert_primary, sort_before_writing, Options,
    RevertError, Sanitizer, SortOrder,
};
use picard_analysis::rewrite::Put;
use picard_analysis::sort_sam::{sorting_args, Sorting};
use picard_analysis::stream_output::{
    assert_directory_is_writable, check_file_is_readable, check_file_is_writable, Output,
};

/// A collection argument as Barclay builds it: the default, each value appended, `null` emptying it.
fn collection(args: &[String], keys: &[&str], default: Vec<String>, set: bool) -> Vec<String> {
    let mut out = default;
    for a in args {
        for key in keys {
            if let Some(value) = a.strip_prefix(key) {
                if value == "null" {
                    out.clear();
                } else if !set || !out.iter().any(|v| v == value) {
                    out.push(value.to_string());
                }
            }
        }
    }
    out
}

/// `customCommandLineValidation`: every message, in its order.
fn validation(
    options: &Options,
    by_read_group: bool,
    output: Option<&str>,
    output_map: Option<&str>,
) -> Vec<String> {
    let mut errors = Vec::new();
    if options.sanitize && options.sort_order != SortOrder::Queryname {
        errors.push(
            "SORT_ORDER must be queryname when sanitization is enabled with SANITIZE=true."
                .to_string(),
        );
    }
    if by_read_group {
        match (output, output_map) {
            (Some(output), _) => {
                if !std::path::Path::new(output).is_dir() {
                    errors.push(format!(
                        "When OUTPUT_BY_READGROUP=true and OUTPUT is provided, it must be a directory: {output}"
                    ));
                }
            }
            (None, None) => errors.push(
                "Must provide either OUTPUT or OUTPUT_MAP when OUTPUT_BY_READGROUP=true."
                    .to_string(),
            ),
            (None, Some(map)) => match std::fs::read_to_string(map) {
                Err(_) => errors.push(format!("Cannot read OUTPUT_MAP {map}")),
                Ok(text) => {
                    let labels: Vec<&str> = text.lines().next().unwrap_or("").split('\t').collect();
                    if labels.len() < 2 || labels[0] != "READ_GROUP_ID" || labels[1] != "OUTPUT" {
                        errors.push(format!("Invalid header: {map}. Must be a tab-separated file with READ_GROUP_ID as first column and OUTPUT as second column."));
                    }
                }
            },
        }
    } else {
        if output_map.is_some() {
            errors.push(
                "Cannot provide OUTPUT_MAP when OUTPUT_BY_READGROUP=false. Provide OUTPUT instead."
                    .to_string(),
            );
        }
        match output {
            None => errors.push("OUTPUT is required when OUTPUT_BY_READGROUP=false".to_string()),
            Some(output) if std::path::Path::new(output).is_dir() => errors.push(format!(
                "OUTPUT {output} should not be a directory when OUTPUT_BY_READGROUP=false"
            )),
            Some(_) => {}
        }
    }
    if !options.sanitize && options.keep_first_duplicate {
        errors.push("KEEP_FIRST_DUPLICATE cannot be used without SANITIZE".to_string());
    }
    errors
}

fn thrown(message: &str) -> ! {
    eprintln!("Exception in thread \"main\" picard.PicardException: {message}");
    std::process::exit(1);
}

/// `hardClippingWarnCounter`: the warnings of the hard clips that could not be read, which come in the
/// file's order once all of it is reverted, whatever thread met them and however the run ends.
#[derive(Default)]
struct Unreadable(Mutex<BTreeMap<u64, String>>);

impl Unreadable {
    const MOST: usize = 100;

    fn note(&self, number: u64, name: &str) {
        let mut names = self.0.lock().expect("no thread has failed");
        names.insert(number, name.to_string());
        if names.len() > Unreadable::MOST {
            names.pop_last();
        }
    }
}

impl Drop for Unreadable {
    fn drop(&mut self) {
        let names = self
            .0
            .get_mut()
            .unwrap_or_else(|failed| failed.into_inner());
        let warn = |said: &str| picard_analysis::vcf_io::log("WARNING", "RevertSam", said);
        for name in names.values() {
            warn(&format!("Problem with tag XB or XQ, in read {name}"));
        }
        if names.len() == Unreadable::MOST {
            warn("No more such warnings will be issued, even if problem persists.");
        }
    }
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    picard_analysis::argument_check::check("RevertSam");
    picard_analysis::output::install();
    let args: Vec<String> = picard_analysis::args::process().into_iter().collect();
    let input = arg(&args, "INPUT=").ok_or("INPUT= is required")?;
    let output = arg(&args, "OUTPUT=");
    let output_map = arg(&args, "OUTPUT_MAP=");
    let flag = |key: &str, default: bool| {
        arg(&args, key)
            .map(|v| picard_analysis::args::is_true(&v))
            .unwrap_or(default)
    };
    let by_read_group = flag("OUTPUT_BY_READGROUP=", false) || flag("OBR=", false);
    let sort_order = match arg(&args, "SORT_ORDER=").as_deref() {
        None | Some("queryname") => SortOrder::Queryname,
        Some("coordinate") => SortOrder::Coordinate,
        Some(other) => return Err(format!("unknown SORT_ORDER: {other}").into()),
    };
    let (clear, reverse, complement) = picard_analysis::revert_sam::default_tags();
    let options = Options {
        sort_order,
        restore_original_qualities: flag("RESTORE_ORIGINAL_QUALITIES=", true),
        remove_duplicate_information: flag("REMOVE_DUPLICATE_INFORMATION=", true),
        remove_alignment_information: flag("REMOVE_ALIGNMENT_INFORMATION=", true),
        restore_hardclips: flag("RESTORE_HARDCLIPS=", false),
        sanitize: flag("SANITIZE=", false),
        keep_first_duplicate: flag("KEEP_FIRST_DUPLICATE=", false),
        max_discard_fraction: arg(&args, "MAX_DISCARD_FRACTION=")
            .map(|v| v.parse::<f64>())
            .transpose()?
            .unwrap_or(0.01),
        attributes_to_clear: collection(&args, &["ATTRIBUTE_TO_CLEAR="], clear, false),
        attributes_to_reverse: collection(&args, &["ATTRIBUTE_TO_REVERSE=", "RV="], reverse, true),
        attributes_to_reverse_complement: collection(
            &args,
            &["ATTRIBUTE_TO_REVERSE_COMPLEMENT=", "RC="],
            complement,
            true,
        ),
    };

    // `customCommandLineValidation`.
    let errors = validation(
        &options,
        by_read_group,
        output.as_deref(),
        output_map.as_deref(),
    );
    if !errors.is_empty() {
        picard_analysis::metrics_cli::refuse_validation("RevertSam", &errors);
    }

    if let Some(stringency) = arg(&args, "VALIDATION_STRINGENCY=") {
        if !matches!(stringency.as_str(), "STRICT" | "LENIENT" | "SILENT") {
            return Err(format!("unknown VALIDATION_STRINGENCY: {stringency}").into());
        }
    }

    check_file_is_readable(&input).unwrap_or_else(|e| picard_analysis::metrics_cli::thrown(&e));
    if let Some(output) = &output {
        if by_read_group {
            assert_directory_is_writable(output);
        } else {
            check_file_is_writable(output)
                .unwrap_or_else(|e| picard_analysis::metrics_cli::thrown(&e));
        }
    }
    let (mut header, records) = picard_analysis::bam_stream::Input::open(&input)?.into_parts();

    // `validateHeaderOverrides`: an override needs every read group to agree on the field.
    let sample_alias = arg(&args, "SAMPLE_ALIAS=");
    let library_name = arg(&args, "LIBRARY_NAME=");
    let field = |group: &htsjdk_bam::header::ReadGroup, key: &str| {
        group.attributes.get(key).map(str::to_string)
    };
    if sample_alias.is_some() || library_name.is_some() {
        let groups = &header.read_groups;
        let same = |key: &str| {
            groups
                .iter()
                .skip(1)
                .all(|g| field(g, key) == field(&groups[0], key))
        };
        if sample_alias.is_some() && !same("SM") {
            thrown("Read groups have multiple values for sample.  A value for SAMPLE_ALIAS cannot be supplied.");
        }
        if library_name.is_some() && !same("LB") {
            thrown("Read groups have multiple values for library name.  A value for library name cannot be supplied.");
        }
    }
    for group in &mut header.read_groups {
        if let Some(sample) = &sample_alias {
            group.attributes.set("SM", sample);
        }
        if let Some(library) = &library_name {
            group.attributes.set("LB", library);
        }
    }

    // `OUTPUT_BY_READGROUP`: a writer per read group, at the path the map gives it.
    let mut outputs: Vec<(String, String)> = Vec::new();
    if by_read_group {
        if header.read_groups.is_empty() {
            thrown(&format!("{input} does not contain Read Groups"));
        }
        let extension = match arg(&args, "OUTPUT_BY_READGROUP_FILE_FORMAT=").as_deref() {
            None | Some("dynamic") => {
                if input.ends_with(".sam") {
                    ".sam".to_string()
                } else if input.ends_with(".cram") {
                    ".cram".to_string()
                } else {
                    ".bam".to_string()
                }
            }
            Some(format) => format!(".{format}"),
        };
        match &output_map {
            Some(map) => {
                let text = std::fs::read_to_string(map)?;
                for line in text.lines().skip(1).filter(|l| !l.is_empty()) {
                    let mut fields = line.split('\t');
                    let id = fields.next().unwrap_or("").to_string();
                    let path = fields.next().unwrap_or("");
                    outputs.push((id, picard_analysis::fingerprint::host_path(path)));
                }
            }
            None => {
                let directory = output.clone().unwrap_or_default();
                for group in &header.read_groups {
                    let path =
                        std::path::Path::new(&directory).join(format!("{}{extension}", group.id));
                    outputs.push((group.id.clone(), path.display().to_string()));
                }
            }
        }
    }

    // This one is a PicardException from doWork, thrown after the reader is opened and before any
    // record is written, so a refused row leaves no output behind.
    if options.restore_hardclips && !options.remove_alignment_information {
        thrown(&RevertError::HardclipsWithoutRemovingAlignment.message());
    }

    // The discard-fraction refusal happens after `out.close()`, so the output exists and then the
    // tool throws. Writing before the exit is not tidiness: a row that stopped short of the write
    // would differ from the reference on the file as well as on the message.
    let out_header = revert_header(&header, &options);
    let unreadable = Unreadable::default();
    let revert_one = |number: u64, record: BamRecord| {
        if hard_clips_unreadable(&record, &options) {
            unreadable.note(number, &record.read_name);
        }
        revert_primary(record, &options)
    };
    let revert = |_: &mut (), read: &mut AsRead, out: &mut dyn Put| {
        let reverted = revert_one(read.number, read.take_whole());
        reverted.map_or(Ok(()), |record| out.put(&record))
    };
    // The writer sorts what it is not handed presorted, through a SortingCollection, and every
    // record is read before the output is created.
    let path = output.as_deref().unwrap_or_default();
    let sorted: Box<dyn Iterator<Item = std::io::Result<BamRecord>>> =
        match sort_before_writing(&header, &options) {
            Some(order) => {
                // The outputs of a read group each are of one format.
                let first = outputs.first().map_or(path, |(_, path)| path);
                let sorting = Sorting::new(order, first, &out_header, sorting_args(&args)?);
                let records = records.keeping_tags(&[]).without_sequences();
                let (sorted, _) = sorting.pour(records, (), revert)?;
                if !by_read_group && !options.sanitize {
                    let mut out = Output::create(path, &out_header, false)?;
                    sorted.write_to(&mut out)?;
                    return out.finish_create_index();
                }
                Box::new(sorted)
            }
            None if !by_read_group => {
                let mut out = Output::create(path, &out_header, false)?;
                let records = records.keeping_tags(&[]).without_sequences();
                out.pour(records, true, (), revert)?;
                return out.finish_create_index();
            }
            None => {
                let mut numbers = 0..;
                let numbered = move |record| (numbers.next().expect("no end"), record);
                let reverted = records.map(numbered);
                Box::new(reverted.filter_map(|(number, record)| revert_one(number, record).map(Ok)))
            }
        };

    // `OUTPUT_BY_READGROUP`: a writer per read group, each with the single header's fields and its
    // own read group only (`createHeaderMap`), taking the records that name it.
    let mut outs: Vec<(Option<String>, Output)> = Vec::new();
    if by_read_group {
        for (id, path) in &outputs {
            let mut one = out_header.clone();
            one.read_groups.retain(|group| &group.id == id);
            outs.push((Some(id.clone()), Output::create(path, &one, false)?));
        }
    } else {
        outs.push((None, Output::create(path, &out_header, false)?));
    }
    let mut emit = |record: BamRecord| -> Result<(), Box<dyn std::error::Error>> {
        for (id, out) in &mut outs {
            let wanted = match id {
                None => true,
                Some(id) => matches!(record.tags.get(htsjdk_bam::tag::Tag::new(b"RG")),
                    Some(htsjdk_bam::tag::TagValue::Str(rg)) if rg == id),
            };
            if wanted {
                out.write(&record)?;
            }
        }
        Ok(())
    };
    // The discard-fraction refusal happens after `out.close()`, so the output exists and then the
    // tool throws. Writing before the exit is not tidiness: a row that stopped short of the write
    // would differ from the reference on the file as well as on the message.
    let error = if options.sanitize {
        let mut sanitizer = Sanitizer::new(options.keep_first_duplicate);
        for record in sorted {
            sanitizer.push(record?, &mut emit)?;
        }
        sanitizer.finish(&mut emit, options.max_discard_fraction)?
    } else {
        for record in sorted {
            emit(record?)?;
        }
        None
    };
    for (_, out) in outs {
        out.finish_create_index()?;
    }
    drop(unreadable);
    if let Some(error) = error {
        eprintln!(
            "Exception in thread \"main\" {}: {}",
            error.java_class(),
            error.message()
        );
        std::process::exit(1);
    }
    Ok(())
}
