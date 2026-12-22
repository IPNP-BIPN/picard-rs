//! `SamFormatConverter` as a runnable binary: the covering array's port side.
//!
//! Ports `picard.sam.SamFormatConverter.convert` at tag 3.4.0. The tool applies no transform: the
//! records pass through in file order, and the header is the reader's own, so the conversion is a
//! decode and a re-encode. What the array varies around that is the refusal.
//!
//! `convert` creates the writer **before** it checks anything, then throws
//! `Can't CREATE_INDEX unless sort order is coordinate` when `CREATE_INDEX` was asked for and the
//! header does not say `coordinate`. So a queryname-sorted input with `CREATE_INDEX=true` is a
//! refusal here, where the same pair is silently accepted by `CleanSam`: `CleanSam` leaves the
//! decision to `SAMFileWriterFactory`, which simply does not enable the indexer, and this tool
//! makes it an error of its own. Two tools, one argument, opposite answers; the array is what
//! makes the difference visible.
//!
//! Two consequences of the order of operations that the port reproduces rather than tidies up:
//! the check happens after the output file has been created, so the refused row still leaves an
//! empty file behind, and it happens before any record is written, so nothing partial is in it.
//! The port therefore creates the file and then refuses.
//!
//! Input and output formats are the file's, not the argument's: the reader sniffs BAM by its gzip
//! magic, and `makeSAMOrBAMWriter` writes SAM only for a `.sam` name and BAM for anything else,
//! including the `output.txt` the arrays pass.

use htsjdk_bam::text_parse::ValidationStringency;
use picard_analysis::args::arg;
use picard_analysis::stream_output::Output;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    picard_analysis::argument_check::check("SamFormatConverter");
    picard_analysis::output::install();
    let args: Vec<String> = picard_analysis::args::process().into_iter().collect();
    let input = arg(&args, "INPUT=").ok_or("INPUT= is required")?;
    let output = arg(&args, "OUTPUT=").ok_or("OUTPUT= is required")?;
    let create_index = arg(&args, "CREATE_INDEX=")
        .map(|value| picard_analysis::args::is_true(&value))
        .unwrap_or(false);
    // `SamReaderFactory.setDefaultValidationStringency(VALIDATION_STRINGENCY)`, which
    // `CommandLineProgram` calls before `doWork`: this tool asks for no downgrade, unlike
    // `CleanSam`, so the value is honoured as given.
    let stringency = match arg(&args, "VALIDATION_STRINGENCY=").as_deref() {
        None | Some("STRICT") => ValidationStringency::Strict,
        Some("LENIENT") => ValidationStringency::Lenient,
        Some("SILENT") => ValidationStringency::Silent,
        Some(other) => return Err(format!("unknown VALIDATION_STRINGENCY: {other}").into()),
    };

    let (header, records) =
        picard_analysis::bam_stream::Input::open_with(&input, stringency)?.into_parts();

    // `new SAMFileWriterFactory().makeWriter(...)` opens the output before the check below runs,
    // which is why the refused row leaves an empty file rather than no file.
    std::fs::File::create(&output)?;

    if create_index && header.attributes.get("SO") != Some("coordinate") {
        // The reference's own line: an uncaught PicardException on stderr and a status of one.
        eprintln!(
            "Exception in thread \"main\" picard.PicardException: \
             Can't CREATE_INDEX unless sort order is coordinate"
        );
        std::process::exit(1);
    }

    // A failure leaves the empty file opened above.
    let mut out = Output::create(&output, &header, true)?;
    let mut records = records
        .keeping_tags(&[])
        .without_sequences()
        .lend_encoded(out.takes_encoded());
    while let Some(mut read) = records.next_encoded() {
        out.write_as_read(&mut read)?;
    }
    out.finish(create_index, create_index)
}
