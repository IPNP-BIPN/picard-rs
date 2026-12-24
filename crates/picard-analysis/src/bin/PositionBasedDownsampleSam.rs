//! `PositionBasedDownsampleSam` as a runnable binary: the covering array's port side.
//!
//! The library held the selection and said so: "reading the file and parsing the read names are
//! not ported". This is the rest, and the read names are where the surprise is.
//!
//! The fixtures' names are `read0314`, which the default `READ_NAME_REGEX` does not parse, so
//! every read gets `PhysicalLocationInt`'s defaults: tile `-1`, x `-1`, y `-1`. That is not a
//! degenerate case that skips the selection. `Coord` starts at zero on all four sides, so a tile
//! of unparsed reads spans `-1..0` rather than nothing at all, the widening is `1 / count` and
//! therefore zero, and every read's normalized position is exactly `0`. The mask then keeps all
//! of them or none of them depending on which side of a half the fraction falls, which is what
//! the array's two fractions measure.
//!
//! Ten rows, ten accepted, ten distinct outputs.

use picard_analysis::args::arg;
use picard_analysis::bam_stream::AsRead;
use picard_analysis::position_based_downsample_sam::{
    fraction_out_of_range_message, widened, CircleSelector, Coord, PhysicalLocation,
    PG_PROGRAM_NAME,
};
use picard_analysis::stream_output::Output;
use picard_analysis::vcf_io::{die, log, log_error};
use std::collections::BTreeMap;

const DUPLICATE_READ: u16 = 0x400;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    picard_analysis::argument_check::check("PositionBasedDownsampleSam");
    picard_analysis::output::install();
    let args: Vec<String> = picard_analysis::args::process().into_iter().collect();
    let input = arg(&args, "INPUT=").ok_or("INPUT= is required")?;
    let output = arg(&args, "OUTPUT=").ok_or("OUTPUT= is required")?;
    let fraction: f64 = arg(&args, "FRACTION=")
        .ok_or("FRACTION= is required")?
        .parse()?;
    let flag = |key: &str, default: bool| {
        arg(&args, key)
            .map(|v| picard_analysis::args::is_true(&v))
            .unwrap_or(default)
    };
    // `public boolean REMOVE_DUPLICATE_INFORMATION = true`.
    let remove_duplicate_information = flag("REMOVE_DUPLICATE_INFORMATION=", true);
    let allow_multiple = flag("ALLOW_MULTIPLE_DOWNSAMPLING_DESPITE_WARNINGS=", false);
    let stop_after = arg(&args, "STOP_AFTER=")
        .map(|v| v.parse::<u64>())
        .transpose()?;

    // `customCommandLineValidation`, which lets a NaN through.
    if !(0.0..=1.0).contains(&fraction) && !fraction.is_nan() {
        let message = fraction_out_of_range_message(fraction);
        picard_analysis::metrics_cli::refuse_validation("PositionBasedDownsampleSam", &[message]);
    }
    // `READ_NAME_REGEX`, which a name has to match whole for its tile and position to be read.
    let read_name_regex = picard_analysis::mark_duplicates::ReadNameRegex::from_arg(
        picard_analysis::args::process()
            .into_iter()
            .find_map(|a| a.strip_prefix("READ_NAME_REGEX=").map(str::to_string))
            .as_deref(),
    )
    .unwrap_or_else(|thrown| {
        eprintln!("Exception in thread \"main\" {thrown}");
        std::process::exit(1);
    });

    if let Some(stringency) = arg(&args, "VALIDATION_STRINGENCY=") {
        if !matches!(stringency.as_str(), "STRICT" | "LENIENT" | "SILENT") {
            return Err(format!("unknown VALIDATION_STRINGENCY: {stringency}").into());
        }
    }

    // `getSamRecordLocation`: a name the regex does not parse leaves the location at its own
    // defaults, which are -1 and not zero.
    let locate = |read_name: &str| {
        let parsed = picard_analysis::mark_duplicates::location_with(read_name, &read_name_regex);
        if parsed.known {
            PhysicalLocation {
                tile: parsed.tile,
                x: parsed.x,
                y: parsed.y,
            }
        } else {
            PhysicalLocation {
                tile: -1,
                x: -1,
                y: -1,
            }
        }
    };
    // `STOP_AFTER` cuts both passes, the tile extents as well as the reads kept.
    let limit = stop_after.unwrap_or(u64::MAX);

    let opened = picard_analysis::bam_stream::Input::open(&input)?;
    let streamed = opened.streams();
    let (header, records) = opened.into_parts();
    // The first of the tool's two passes, which keeps only each tile's extent. Every record is
    // still read, as before, so one past STOP_AFTER fails the run as it did.
    let records = records.keeping_tags(&[]).without_sequences();
    let see = |tiles: &mut BTreeMap<i16, Coord>, read: &AsRead| {
        if read.number < limit {
            let location = locate(&read.record.read_name);
            tiles.entry(location.tile).or_default().add(&location);
        }
    };
    let parts = records.fold(false, BTreeMap::new, |tiles, read| {
        see(tiles, read);
        true
    });
    let tiles = parts.unwrap_or_else(|records| {
        let (mut records, mut tiles) = (records.lend(), BTreeMap::new());
        while let Some(read) = records.next_encoded() {
            see(&mut tiles, &read);
        }
        vec![tiles]
    });
    let mut all: BTreeMap<i16, Coord> = BTreeMap::new();
    for (tile, coord) in tiles.iter().flatten() {
        all.entry(*tile).or_default().merge(coord);
    }
    let tiles = widened(all);

    // `checkProgramRecords`, before either pass: a file this tool has already downsampled is
    // refused outright unless the caller has said to go ahead anyway.
    for previous in header
        .programs
        .iter()
        .filter(|pg| pg.attributes.get("PN") == Some(PG_PROGRAM_NAME))
    {
        let attributes: Vec<String> = previous
            .attributes
            .iter()
            .map(|(key, value)| format!("{key}={value}"))
            .collect();
        let text = format!(
            "Found previous Program Record that indicates that this file has been downsampled \
             already with this program. Operation not supported! Previous PG: \
             SAMProgramRecord{{{}}}",
            attributes.join(", ")
        );
        if allow_multiple {
            log("WARNING", PG_PROGRAM_NAME, &text);
        } else {
            log_error(PG_PROGRAM_NAME, &text);
            die(&format!("picard.PicardException: {text}"));
        }
    }

    // `outputSamRecords`: the tool's own `@PG`, id made unique against the input's.
    let mut header = header;
    let pg = picard_analysis::command_line::pg_record(&header, PG_PROGRAM_NAME);
    header.programs.push(pg);
    // The second pass, written as it is read: a BAM whatever the name, and no file when a record
    // fails.
    let records = picard_analysis::bam_stream::Input::reopen(&input, streamed)?
        .into_parts()
        .1;
    let mut out = Output::create(&output, &header, false)?;
    let selector = CircleSelector::new(fraction);
    let records = records.keeping_tags(&[]).without_sequences();
    out.pour(records, true, (), |_, read, out| {
        if read.number >= limit {
            return Ok(());
        }
        let location = locate(&read.record.read_name);
        let tile = tiles.get(&location.tile).copied().unwrap_or_default();
        if !selector.select(&location, &tile) {
            return Ok(());
        }
        if remove_duplicate_information {
            read.record.flags &= !DUPLICATE_READ;
        }
        out.put_as_read(read)
    })?;
    // `cram_output::write`: a CRAM takes `CREATE_INDEX` from the command line, a BAM no index.
    out.finish_create_index()?;
    Ok(())
}
