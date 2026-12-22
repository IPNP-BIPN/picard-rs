//! `SetNmMdAndUqTags` as a runnable binary: the covering array's port side.
//!
//! The library entry points took SAM text and the default options, which is one of the four
//! outputs this array's rows produce. The other three come from the two arguments the tool has:
//! `SET_ONLY_UQ` leaves `MD` and `NM` as the input had them, and `IS_BISULFITE_SEQUENCE` changes
//! `NM` and `UQ` (not `MD`, whose comparison has no bisulfite branch).
//!
//! The refusal is htsjdk's rather than Picard's, and it names the order it found:
//!
//! ```text
//! htsjdk.samtools.SAMException: Input must be coordinate-sorted for this program to run. Found: queryname
//! ```
//!
//! The output is a BAM, written presorted, with the input's header unchanged and no `@PG`.

use picard_analysis::args::arg;
use picard_analysis::fasta_records::{span, Reference};
use picard_analysis::set_nm_md_and_uq_tags::{fixed_tags, Options};
use picard_analysis::stream_output::Output;

// `pub` because `SetNmAndUqTags`, Picard's older name for the same tool, includes this file.
pub fn main() -> Result<(), Box<dyn std::error::Error>> {
    picard_analysis::argument_check::check("SetNmMdAndUqTags");
    picard_analysis::output::install();
    let args: Vec<String> = picard_analysis::args::process().into_iter().collect();
    let input = arg(&args, "INPUT=").ok_or("INPUT= is required")?;
    let output = arg(&args, "OUTPUT=").ok_or("OUTPUT= is required")?;
    let reference = arg(&args, "REFERENCE_SEQUENCE=").ok_or("REFERENCE_SEQUENCE= is required")?;
    let flag = |key: &str| {
        arg(&args, key)
            .map(|v| picard_analysis::args::is_true(&v))
            .unwrap_or(false)
    };
    let options = Options {
        is_bisulfite_sequence: flag("IS_BISULFITE_SEQUENCE="),
        set_only_uq: flag("SET_ONLY_UQ="),
    };

    if let Some(stringency) = arg(&args, "VALIDATION_STRINGENCY=") {
        if !matches!(stringency.as_str(), "STRICT" | "LENIENT" | "SILENT") {
            return Err(format!("unknown VALIDATION_STRINGENCY: {stringency}").into());
        }
    }

    let (header, records) = picard_analysis::bam_stream::Input::open(&input)?.into_parts();

    // The check is the tool's first act after opening the reader, before the writer exists, so a
    // refused row leaves no output file behind.
    let found = header.attributes.get("SO").unwrap_or("unsorted");
    if found != "coordinate" {
        eprintln!(
            "Exception in thread \"main\" htsjdk.samtools.SAMException: Input must be \
             coordinate-sorted for this program to run. Found: {found}"
        );
        std::process::exit(1);
    }

    let contigs = Reference::open(&reference).map_err(|e| format!("{e:?}"))?;
    // The FASTA's contig for each sequence of the header, by name.
    let named = contigs.places_of(header.sequences.iter().map(|s| &s.name[..]));
    let mut contigs = contigs.spots();

    // A BAM whatever the name, as the whole-file writer wrote it, and no file when a record fails.
    let mut out = Output::create(&output, &header, false)?;
    let mut records = records.keeping_tags(&[]).lend_encoded(out.takes_encoded());
    while let Some(mut read) = records.next_encoded() {
        let record = &*read.record;
        let mut tags = Vec::new();
        if record.reference_index >= 0 {
            let index = record.reference_index as usize;
            let reference_bases = named[index]
                .map(|contig| contigs.around(contig, span(record), 0))
                .ok_or_else(|| {
                    let name = &header.sequences[index].name;
                    format!("no reference bases for contig {name}")
                })?;
            tags = fixed_tags(record, reference_bases, options);
        }
        out.write_edited(&mut read, &tags)?;
    }
    // `cram_output::write`: a CRAM takes `CREATE_INDEX` from the command line, a BAM no index.
    out.finish_create_index()?;
    Ok(())
}
