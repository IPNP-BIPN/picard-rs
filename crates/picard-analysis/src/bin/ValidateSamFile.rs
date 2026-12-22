//! `ValidateSamFile` as a runnable binary: the covering array's port side.
//!
//! The tool's exit code is its answer, not a failure: 0 clean, 1 warnings only, 2 errors and
//! warnings, 3 errors only, and the report is written either way. The array records the code
//! together with the report for that reason (`--exit-code-is-a-result` in the runner).
//!
//! `MAX_OUTPUT` is what makes the verbose report finite. htsjdk throws
//! `MaxOutputExceededException` from inside `addError` as soon as the hundredth error is printed,
//! which ends the whole validation -- not just the printing -- and the catch prints one last line.
//! The corpus raises 421 errors and warnings, so every verbose row ends there.

use picard_analysis::args::{arg, every};
use picard_analysis::stream_output::check_file_is_readable;
use picard_analysis::validate_sam_file::{validate_records, Options};

/// `doWork` catches every exception, logs its message and returns -1.
fn failed(thrown: &str) -> ! {
    let message = thrown
        .split_once(": ")
        .map_or(thrown, |(_, message)| message);
    picard_analysis::vcf_io::log_error("ValidateSamFile", message);
    std::process::exit(255);
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    picard_analysis::argument_check::check("ValidateSamFile");
    picard_analysis::output::install();
    let args: Vec<String> = picard_analysis::args::process().into_iter().collect();
    let input = arg(&args, "INPUT=").ok_or("INPUT= is required")?;
    let output = arg(&args, "OUTPUT=");
    let flag = |key: &str, default: bool| {
        arg(&args, key)
            .map(|v| picard_analysis::args::is_true(&v))
            .unwrap_or(default)
    };
    let validate_index = flag("VALIDATE_INDEX=", true);
    let index_stringency =
        arg(&args, "INDEX_VALIDATION_STRINGENCY=").unwrap_or_else(|| "EXHAUSTIVE".to_string());

    // `customCommandLineValidation`.
    if (!validate_index && index_stringency != "NONE")
        || (validate_index && index_stringency == "NONE")
    {
        let message = format!(
            "VALIDATE_INDEX and INDEX_VALIDATION_STRINGENCY must be consistent: VALIDATE_INDEX is \
             {validate_index} and INDEX_VALIDATION_STRINGENCY is {index_stringency}"
        );
        picard_analysis::metrics_cli::refuse_validation("ValidateSamFile", &[message]);
    }

    let mode = arg(&args, "MODE=").unwrap_or_else(|| "VERBOSE".to_string());
    let options = Options {
        verbose: match mode.as_str() {
            "VERBOSE" => true,
            "SUMMARY" => false,
            other => return Err(format!("unknown MODE: {other}").into()),
        },
        ignore: every(&args, "IGNORE="),
        ignore_warnings: flag("IGNORE_WARNINGS=", false),
        skip_mate_validation: flag("SKIP_MATE_VALIDATION=", false),
        max_output: arg(&args, "MAX_OUTPUT=")
            .map(|v| v.parse::<usize>())
            .transpose()?
            .unwrap_or(100),
    };

    if let Some(stringency) = arg(&args, "VALIDATION_STRINGENCY=") {
        if !matches!(stringency.as_str(), "STRICT" | "LENIENT" | "SILENT") {
            return Err(format!("unknown VALIDATION_STRINGENCY: {stringency}").into());
        }
    }

    let reference = arg(&args, "REFERENCE_SEQUENCE=");
    for path in std::iter::once(&input).chain(&reference) {
        check_file_is_readable(path).unwrap_or_else(|e| failed(&e));
    }

    // The tool validates the records itself, so they are read as `BamReader` hands them over.
    let (header, records) = picard_analysis::bam_stream::Input::open(&input)?
        .unvalidated()
        .into_parts();

    // The reference is read only for the NM VALUE check; without an `NM` tag on a record there is
    // nothing to compare, which is the case for every read in this corpus.
    let reference = reference.map(std::fs::read).transpose()?;

    let validation = validate_records(&header, records, reference.as_deref(), &options)
        .map_err(|e| format!("{e:?}"))?;

    match &output {
        Some(path) => std::fs::write(path, &validation.report)?,
        None => print!("{}", validation.report),
    }
    std::process::exit(validation.exit_code());
}
