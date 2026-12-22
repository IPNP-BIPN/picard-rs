//! `CleanSam` as a runnable binary: the covering array's port side.
//!
//! Ports `picard.sam.CleanSam.doWork` at tag 3.4.0 down to the two decisions the array varies
//! around the per-record cleaning, which lives in `picard_analysis::clean_sam`.
//!
//! * `VALIDATION_STRINGENCY`: `doWork` opens its reader at LENIENT when the caller asked for
//!   STRICT, because the records CleanSam exists to fix are exactly the ones STRICT refuses to
//!   read. LENIENT and SILENT are passed through as given. All three rows therefore read the same
//!   corpus, and the argument is covered rather than merely accepted.
//! * `CREATE_INDEX`: the writer indexes only a coordinate-sorted BAM. `initializeBAMWriter` calls
//!   `enableBamIndexConstruction` under `createIndex && sortOrder == coordinate`, so a
//!   queryname-sorted input with `CREATE_INDEX=true` is not an error and not an index: it is
//!   silently the same output as `CREATE_INDEX=false`, which is behaviour a port that threw would
//!   get wrong.
//!
//! The output format is `SAMFileWriterFactory.makeWriter`'s decision, not the tool's: `.sam` is
//! SAM text, `.cram` is CRAM (not ported), and *anything else* is a BAM, including the
//! `output.txt` the arrays pass. The index beside it is named as `createBamIndex` names it, which
//! drops only a `.bam` suffix, so `output.txt` is indexed as `output.txt.bai`.
//!
//! `REFERENCE_SEQUENCE` and `TMP_DIR` are accepted and unused: the reader needs a reference only
//! for CRAM, and nothing here spills to disk. Accepting them is what lets a row that names them
//! measure the tool rather than the argument parser.

use htsjdk_bam::record::BamRecord;
use htsjdk_bam::tag::Tag;
use htsjdk_bam::text_parse::ValidationStringency;
use picard_analysis::args::arg;
use picard_analysis::bam_edit::edit;
use picard_analysis::clean_sam::cleaned;
use picard_analysis::java_writer::{self, out_of_order};
use picard_analysis::stream_output::Output;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    picard_analysis::argument_check::check("CleanSam");
    picard_analysis::output::install();
    let args: Vec<String> = picard_analysis::args::process().into_iter().collect();
    let input = arg(&args, "INPUT=").ok_or("INPUT= is required")?;
    let output = arg(&args, "OUTPUT=").ok_or("OUTPUT= is required")?;
    let create_index = arg(&args, "CREATE_INDEX=")
        .map(|value| picard_analysis::args::is_true(&value))
        .unwrap_or(false);
    // `SamReaderFactory` at the stringency `doWork` asks for: STRICT becomes LENIENT, so that the
    // reader accepts the unmapped read with a nonzero MAPQ that the tool is there to zero.
    let stringency = match arg(&args, "VALIDATION_STRINGENCY=").as_deref() {
        None | Some("STRICT") | Some("LENIENT") => ValidationStringency::Lenient,
        Some("SILENT") => ValidationStringency::Silent,
        Some(other) => return Err(format!("unknown VALIDATION_STRINGENCY: {other}").into()),
    };
    picard_analysis::record_validation::set_stringency(
        if matches!(stringency, ValidationStringency::Silent) {
            picard_analysis::record_validation::Stringency::Silent
        } else {
            picard_analysis::record_validation::Stringency::Lenient
        },
    );

    let (header, records) =
        picard_analysis::bam_stream::Input::open_with(&input, stringency)?.into_parts();

    let filename = if output.ends_with(".sam") {
        "null".to_string()
    } else {
        java_writer::bam_filename(&output)
    };
    // The header is written back unchanged: CleanSam hands the reader's header straight to the
    // writer, adds no `@PG` of its own, and does not re-sort, so `SO` still describes the records.
    // Nothing reached the disk before every record had been read, so a reader that throws leaves
    // no file.
    let mut out = Output::create(&output, &header, false)?;
    let mut records = records
        .keeping_tags(&[b"MC"])
        .lend_encoded(out.takes_encoded());
    let mut previous: Option<BamRecord> = None;
    while let Some(mut read) = records.next_encoded() {
        // `doWork` cleans the record and then hands it to a presorted writer, which checks the
        // order: whichever of the two throws first ends the run. The records before it were
        // written, and what of them reached the disk is what the writer's buffers let through.
        let cleaned = cleaned(read.record, &header).and_then(|cleaned| {
            let before = previous.as_ref();
            before
                .and_then(|before| out_of_order(&header, before, read.record, &filename))
                .map_or(Ok(cleaned), Err)
        });
        let cleaned = match cleaned {
            Ok(cleaned) => cleaned,
            Err(thrown) => {
                out.abandon_unclosed()?;
                eprintln!("Exception in thread \"main\" {thrown}");
                std::process::exit(1);
            }
        };
        read.record.mapping_quality = cleaned.mapping_quality;
        let mate_cigar = cleaned.mate_cigar.map(|text| (Tag::new(b"MC"), Some(text)));
        if let Some(cigar) = cleaned.cigar {
            let mut whole = read.take_whole();
            whole.cigar = cigar;
            edit(&mut whole, mate_cigar.as_slice());
            out.write(&whole)?;
            previous = Some(whole);
        } else {
            out.write_edited(&mut read, mate_cigar.as_slice())?;
            std::mem::swap(read.record, previous.get_or_insert_default());
        }
    }
    // Only a coordinate-sorted file is indexed, and asking for an index on any other order is not
    // an error: `initializeBAMWriter` simply does not enable the indexer.
    let coordinate = header.attributes.get("SO") == Some("coordinate");
    out.finish(create_index, create_index && coordinate)?;
    Ok(())
}
