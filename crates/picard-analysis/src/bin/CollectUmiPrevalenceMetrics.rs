//! `CollectUmiPrevalenceMetrics` as a runnable binary: the covering array's port side.
//!
//! Ports `picard.analysis.CollectUmiPrevalenceMetrics.doWork` at tag 3.4.0. The six filters and
//! the counting live in `picard_analysis::collect_umi_prevalence_metrics`; the duplicate sets come
//! from `picard_analysis::duplicate_set`, which is the same iterator `MarkDuplicates` uses.
//!
//! The order is the whole tool: the filters run BEFORE the sets are cut, so a filtered read cannot
//! put two others in one set, and a set every one of whose reads was filtered is not a set at all.
//!
//! The barcode quality filter is the reverse of its name. It drops a read whose barcode has NO
//! base under the floor, so a file of well-formed barcodes reports nothing, and LOWERING the floor
//! drops more reads rather than fewer.

use htsjdk_bam::record::BamRecord;
use htsjdk_bam::tag::{Tag, TagValue};
use htsjdk_metrics::file::{Histogram, MetricsFile};
use picard_analysis::args::arg;
use picard_analysis::collect_umi_prevalence_metrics::{
    decode_barcode_qualities, filters_out, Arguments, Read, DEFAULT_BARCODE_QUALITY_TAG,
    DEFAULT_BARCODE_TAG, DEFAULT_MINIMUM_BARCODE_BASE_QUALITY, DEFAULT_MINIMUM_MAPPING_QUALITY,
};
use picard_analysis::duplicate_set::{cut_sets, read_coordinate, SetKey, PLACE};
use picard_analysis::liftover_vcf::LineSpool;
use picard_analysis::mark_duplicates::{Record as SetRecord, Span};
use picard_analysis::metrics_cli::string_tag;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    picard_analysis::argument_check::check("CollectUmiPrevalenceMetrics");
    picard_analysis::output::install();
    let args: Vec<String> = picard_analysis::args::process().into_iter().collect();
    let input = arg(&args, "INPUT=").ok_or("INPUT= is required")?;
    let output = arg(&args, "OUTPUT=").ok_or("OUTPUT= is required")?;
    let number = |key: &str, default: i32| -> i32 {
        arg(&args, key)
            .and_then(|value| value.parse().ok())
            .unwrap_or(default)
    };
    let arguments = Arguments {
        minimum_mapping_quality: number("MINIMUM_MQ=", DEFAULT_MINIMUM_MAPPING_QUALITY),
        minimum_barcode_base_quality: number(
            "MINIMUM_BARCODE_BQ=",
            DEFAULT_MINIMUM_BARCODE_BASE_QUALITY,
        ),
        filter_unpaired_reads: arg(&args, "FILTER_UNPAIRED_READS=")
            .map(|value| picard_analysis::args::is_true(&value))
            .unwrap_or(true),
    };
    let barcode_tag = arg(&args, "BARCODE_TAG=").unwrap_or_else(|| DEFAULT_BARCODE_TAG.to_string());
    let barcode_quality_tag =
        arg(&args, "BARCODE_BQ=").unwrap_or_else(|| DEFAULT_BARCODE_QUALITY_TAG.to_string());

    if let Some(stringency) = arg(&args, "VALIDATION_STRINGENCY=") {
        if !matches!(stringency.as_str(), "STRICT" | "LENIENT" | "SILENT") {
            return Err(format!("unknown VALIDATION_STRINGENCY: {stringency}").into());
        }
    }

    // Only the tags read below are decoded: the two barcode tags, MC and RG.
    let keep: Vec<&'static [u8; 2]> = [&barcode_tag[..], &barcode_quality_tag[..], "MC", "RG"]
        .iter()
        .filter_map(|name| <[u8; 2]>::try_from(name.as_bytes()).ok())
        .map(|tag| &*Box::leak(Box::new(tag)))
        .collect();
    let (header, records) = picard_analysis::bam_stream::Input::open(&input)?
        .keeping_tags(Vec::leak(keep))
        .into_parts();

    // The libraries by number, a record of none being of the first.
    let mut libraries = vec!["Unknown Library"];
    let library_of_group: Vec<u32> = header
        .read_groups
        .iter()
        .map(|group| {
            let name = group.attributes.get("LB").unwrap_or(libraries[0]);
            let at = libraries.iter().position(|library| *library == name);
            at.unwrap_or_else(|| {
                libraries.push(name);
                libraries.len() - 1
            }) as u32
        })
        .collect();
    let library_of = |record: &BamRecord| -> u32 {
        let group = record.tags.with_str(Tag::new(b"RG"), |id| {
            id.and_then(|id| header.read_groups.iter().position(|group| group.id == id))
        });
        group.map_or(0, |group| library_of_group[group])
    };

    // `FilteringSamIterator` around the aggregate filter, which runs before the sets are cut. Each
    // kept record leaves what the sets are cut on and its barcode, sorted outside memory as
    // `DuplicateSetIterator` sorts the records.
    let mut kept = LineSpool::from_args(true, &args)?;
    let mut records = records.lend();
    while let Some(record) = records.next_record() {
        let mut read = Read {
            unmapped: record.flags & 0x4 != 0,
            mapping_quality: i32::from(record.mapping_quality),
            secondary_or_supplementary: record.flags & 0x100 != 0 || record.flags & 0x800 != 0,
            paired: record.flags & 0x1 != 0,
            barcode: string_tag(record, &barcode_tag),
            barcode_qualities: string_tag(record, &barcode_quality_tag)
                .map(|tag| decode_barcode_qualities(&tag)),
        };
        if filters_out(&read, &arguments) {
            continue;
        }
        let set_record = SetRecord {
            flags: record.flags,
            reference_index: record.reference_index,
            alignment_start: record.alignment_start,
            span: Span::of(&record.cigar),
            mate_reference_index: record.mate_reference_index,
            mate_span: match record.tags.find(Tag::new(b"MC")).as_deref() {
                Some(TagValue::Str(text)) => htsjdk_bam::text_parse::parse_cigar(text)
                    .ok()
                    .as_ref()
                    .map(Span::of),
                _ => None,
            },
            mate_alignment_start: record.mate_alignment_start,
            ..Default::default()
        };
        let library = library_of(record);
        let mut line = SetKey::of(&set_record, library).0.to_vec();
        line.extend_from_slice(read.barcode.take().unwrap_or_default().as_bytes());
        let contig = library * header.sequences.len() as u32 + record.reference_index as u32;
        kept.add(contig, i64::from(read_coordinate(&set_record)), &line)?;
    }

    let mut bins: std::collections::BTreeMap<usize, f64> = std::collections::BTreeMap::new();
    // The lines of one place at a time, which no set reaches out of.
    let mut place: Vec<Box<[u8]>> = Vec::new();
    let mut count = |place: &mut Vec<Box<[u8]>>| {
        place.sort_unstable();
        for set in cut_sets(place) {
            // Every read in a set is already a survivor, so the count is the set's distinct barcodes.
            let mut barcodes: Vec<&[u8]> = set.iter().map(|line| &line[SetKey::LENGTH..]).collect();
            barcodes.sort_unstable();
            barcodes.dedup();
            *bins.entry(barcodes.len()).or_insert(0.0) += 1.0;
        }
        place.clear();
    };
    for line in kept.into_lines()? {
        let line = line?;
        if place
            .first()
            .is_some_and(|first| first[..PLACE] != line[..PLACE])
        {
            count(&mut place);
        }
        place.push(line);
    }
    count(&mut place);

    let mut file = MetricsFile::new();
    for header in picard_analysis::command_line::default_headers("CollectUmiPrevalenceMetrics") {
        file.add_header(&header);
    }
    file.histograms.push(Histogram {
        bin_label: "numUmis".to_string(),
        value_label: "duplicateSets".to_string(),
        key_class: "java.lang.Integer".to_string(),
        bins: bins
            .into_iter()
            .map(|(key, value)| (key.to_string(), value))
            .collect(),
    });
    std::fs::write(&output, file.write())?;
    Ok(())
}
