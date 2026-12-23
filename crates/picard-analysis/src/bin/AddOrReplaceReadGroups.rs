//! `AddOrReplaceReadGroups` as a runnable binary: the covering array's port side.
//!
//! Ports `picard.sam.AddOrReplaceReadGroups.doWork` at tag 3.4.0. The reheader and the `RG` stamp
//! are `picard_analysis::add_or_replace_read_groups`; what this adds is the one line of `doWork`
//! that decides whether the output is sorted:
//!
//! ```java
//! final SAMFileWriter outWriter = new SAMFileWriterFactory().makeWriter(outHeader,
//!         outHeader.getSortOrder() == inHeader.getSortOrder(), OUTPUT, REFERENCE_SEQUENCE);
//! ```
//!
//! `presorted` is not a property of the records: it is whether `SORT_ORDER` asked for the order the
//! input already claims. So the same `SORT_ORDER=coordinate` writes the input's own order for a
//! coordinate-sorted file and re-sorts a queryname-sorted one, and `SORT_ORDER` unset is always
//! presorted because the output header keeps the input's `SO`.
//!
//! `SAMFileWriterImpl.setHeader` then decides what "not presorted" means:
//!
//! * `unsorted` never sorts, presorted or not: `addAlignment` writes straight through.
//! * any other order, not presorted, builds a `SortingCollection` on that order's comparator.
//! * `duplicate` is that comparator asking each record for its mate's unclipped end, which it reads
//!   from the `MC` tag. No fixture here carries one, so those rows are refusals rather than
//!   outputs, and the message names the record the sort asked first.
//!
//! `unknown` is the row worth having. `SortOrder.unknown.getComparatorInstance()` is null, and a
//! `SortingCollection` built without a comparator falls back to natural ordering: it casts the
//! first record to `Comparable`, which no `SAMRecord` implements. So the reference does not write
//! an output for that combination at all, it dies with a `ClassCastException` naming the record
//! class its reader produced (`BAMRecord` for a BAM, `SAMRecord` for SAM text). Reproducing a
//! crash is reproducing the tool.
//!
//! `CREATE_INDEX` follows `initializeBAMWriter`: an index only for a coordinate-sorted BAM, and
//! silence otherwise. `VALIDATION_STRINGENCY` reaches the reader, and the corpus is valid under all
//! three.

use std::io::Read;

use htsjdk_bam::tag::{Tag, TagValue};
use htsjdk_bam::text_parse::ValidationStringency;
use picard_analysis::add_or_replace_read_groups::{replace_and_stamp, stamp, Options};
use picard_analysis::args::arg;
use picard_analysis::sort_sam::{
    mate_cigar_check, mate_cigar_refusal, sorting_args, MateCigarCheck, RequestedOrder, Sorting,
};
use picard_analysis::stream_output::Output;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    picard_analysis::argument_check::check("AddOrReplaceReadGroups");
    picard_analysis::output::install();
    let args: Vec<String> = picard_analysis::args::process().into_iter().collect();
    let input = arg(&args, "INPUT=").ok_or("INPUT= is required")?;
    let output = arg(&args, "OUTPUT=").ok_or("OUTPUT= is required")?;
    let opts = Options {
        rgid: arg(&args, "RGID=").unwrap_or_else(|| "1".to_string()),
        rglb: arg(&args, "RGLB=").ok_or("RGLB= is required")?,
        rgpl: arg(&args, "RGPL=").ok_or("RGPL= is required")?,
        rgpu: arg(&args, "RGPU=").ok_or("RGPU= is required")?,
        rgsm: arg(&args, "RGSM=").ok_or("RGSM= is required")?,
        optional: Vec::new(),
    };
    let mut opts = opts;
    // `doWork`'s setter order, each set only when given.
    for (name, tag) in [
        ("RGCN", "CN"),
        ("RGDS", "DS"),
        ("RGDT", "DT"),
        ("RGPI", "PI"),
        ("RGPG", "PG"),
        ("RGPM", "PM"),
        ("RGKS", "KS"),
        ("RGFO", "FO"),
    ] {
        let Some(value) =
            arg(&args, &format!("{name}=")).or_else(|| arg(&args, &format!("{tag}=")))
        else {
            continue;
        };
        let value = match tag {
            "DT" => picard_analysis::add_or_replace_read_groups::iso8601(&value)
                .ok_or_else(|| format!("unreadable RGDT: {value}"))?,
            "PI" => value.parse::<i32>()?.to_string(),
            _ => value,
        };
        opts.optional.push((tag, value));
    }
    // `customCommandLineValidation`: `checkTagValue`, for every tag that holds free text.
    let refused: Vec<String> = [
        "RGID", "RGLB", "RGPL", "RGPU", "RGSM", "RGCN", "RGDS", "RGKS", "RGFO", "RGPG", "RGPM",
    ]
    .iter()
    .filter_map(|name| Some((name, arg(&args, &format!("{name}="))?)))
    .filter(|(_, value)| value.is_empty() || !value.bytes().all(|b| matches!(b, b' '..=b'~')))
    .map(|(name, value)| {
        format!(
            "The values of tags in a SAM header must adhere to the regular expression '^[ -~]+$',\
             but the value provided for {name}, '{value}', doesn't."
        )
    })
    .collect();
    if !refused.is_empty() {
        picard_analysis::metrics_cli::refuse_validation("AddOrReplaceReadGroups", &refused);
    }
    let create_index = arg(&args, "CREATE_INDEX=")
        .map(|value| picard_analysis::args::is_true(&value))
        .unwrap_or(false);
    let stringency = match arg(&args, "VALIDATION_STRINGENCY=").as_deref() {
        None | Some("STRICT") => ValidationStringency::Strict,
        Some("LENIENT") => ValidationStringency::Lenient,
        Some("SILENT") => ValidationStringency::Silent,
        Some(other) => return Err(format!("unknown VALIDATION_STRINGENCY: {other}").into()),
    };

    let mut magic = Vec::new();
    picard_analysis::bam_stream::open_file(&input)?
        .take(4)
        .read_to_end(&mut magic)?;
    // A CRAM's reader hands out plain `SAMRecord`s, as SAM text's does.
    let cram_input = picard_analysis::cram_input::is_cram(&magic);
    // Which reader htsjdk would have used, because a message below names its record class.
    let bam_input = cram_input || magic.starts_with(&[0x1f, 0x8b]);
    let (mut header, records) =
        picard_analysis::bam_stream::Input::open_with(&input, stringency)?.into_parts();

    // The input's own `SO`, read before the header is rewritten: it is half of the presorted test.
    let input_order = header
        .attributes
        .get("SO")
        .unwrap_or("unsorted")
        .to_string();
    replace_and_stamp(&mut header, &mut [], &opts);

    let requested = arg(&args, "SORT_ORDER=");
    if let Some(order) = requested.as_deref() {
        header.set_sort_order(order);
    }
    let output_order = requested.unwrap_or_else(|| input_order.clone());
    let presorted = output_order == input_order;

    // `unsorted` is written straight through whatever `presorted` says; every other order sorts
    // when the requested order is not the one the input already claims.
    // [`stamp`], on a record's bytes.
    let edits = [(Tag::new(b"RG"), Some(TagValue::Str(opts.rgid.clone())))];
    let sort =
        (!presorted && output_order != "unsorted").then(|| RequestedOrder::parse(&output_order));
    let out = match sort {
        Some(Some(RequestedOrder::Duplicate)) => {
            // The refusal shows the read as it is sorted, with its new group.
            let checks: Vec<MateCigarCheck> = records
                .map(|mut record| {
                    stamp(&mut record, &opts);
                    mate_cigar_check(&record, &header)
                })
                .collect();
            if let Some(message) = mate_cigar_refusal(&checks) {
                eprintln!("Exception in thread \"main\" htsjdk.samtools.SAMException: {message}");
                std::process::exit(1);
            }
            eprintln!("sorting by duplicate order is a separate surface");
            std::process::exit(1);
        }
        Some(Some(order)) => {
            let order = order
                .sort_order()
                .expect("coordinate and queryname both sort");
            // Stable, so records equal under the comparator keep input order (decision 0021).
            let sorting = Sorting::new(order, &output, &header, sorting_args(&args)?);
            let records = records.keeping_tags(&[b"HI"]).without_sequences();
            let (sorted, _) = sorting.pour(records, (), |_, read, sorting| {
                sorting.put_edited(read, &edits)
            })?;
            let mut out = Output::create(&output, &header, false)?;
            sorted.write_to(&mut out)?;
            out
        }
        Some(None) => {
            records.for_each(drop);
            // `unknown`. `SortOrder.unknown.getComparatorInstance()` is null, and
            // `SortingCollection` with no comparator falls back to natural ordering, so it
            // casts the first record to `Comparable` and fails. The reference therefore does
            // not write an output for this row at all: it dies with a ClassCastException whose
            // text names the record class the reader produced, `BAMRecord` for a BAM and
            // `SAMRecord` for SAM text. Reproducing a crash is reproducing the tool, so the
            // port names the same class its own input implies.
            let record_class = if bam_input && !cram_input {
                "BAMRecord"
            } else {
                "SAMRecord"
            };
            eprintln!(
                "Exception in thread \"main\" java.lang.ClassCastException: class \
                 htsjdk.samtools.{record_class} cannot be cast to class java.lang.Comparable \
                 (htsjdk.samtools.{record_class} is in unnamed module of loader 'app'; \
                 java.lang.Comparable is in module java.base of loader 'bootstrap')"
            );
            std::process::exit(1);
        }
        None => {
            // Written as it is read.
            let mut out = Output::create(&output, &header, false)?;
            let records = records.keeping_tags(&[]).without_sequences();
            out.pour(records, true, (), |_, read, out| {
                out.put_edited(read, &edits)
            })?;
            out
        }
    };
    let coordinate = header.attributes.get("SO") == Some("coordinate");
    out.finish(create_index, create_index && coordinate)?;
    Ok(())
}
