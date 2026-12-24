//! `CollectSequencingArtifactMetrics` as a runnable binary: the covering array's port side.
//!
//! Ports `picard.analysis.artifacts.CollectSequencingArtifactMetrics` at tag 3.4.0, around the
//! counters in `picard_analysis::collect_sequencing_artifact_metrics`:
//!
//! * `customCommandLineValidation`, every message at once, the context lengths in the `HashSet`
//!   order `CONTEXTS_TO_PRINT` iterates in;
//! * `SinglePassSamProgram.makeItSo`: the sort check, the reference walker that refuses to
//!   rewind, the stop at the first unmapped record (`usesNoRefReads` is false) or at `STOP_AFTER`;
//! * `setup`'s record filters, interval mask and dbSNP mask, and one counter per library, keyed
//!   in a `HashMap` whose iteration order is the order the libraries are written in;
//! * `finish`: four files from the counters, then the error summary folded from the pre-adapter
//!   details that were printed.

use picard_analysis::bam_stream::AsRead;
use picard_analysis::collect_sequencing_artifact_metrics::{
    error_summaries, file_names, ArtifactCounter, Contexts, CounterMetrics,
};
use picard_analysis::fasta_records::{Reference, Spots};
use picard_analysis::java_hash_map::JavaHashMap;
use picard_analysis::metrics_cli::{
    check_coordinate_sorted, open_input_to_fold, original_qualities, read_interval_list,
    refuse_validation, thrown, Args, DbSnpMask, IntervalMask,
};
use picard_analysis::single_pass_driver::{share_out, Walk};

use htsjdk_metrics::file::MetricsFile;

const TOOL: &str = "CollectSequencingArtifactMetrics";
const UNKNOWN_LIBRARY: &str = "UnknownLibrary";
const UNKNOWN_SAMPLE: &str = "UnknownSample";

const PAIRED: u16 = 0x1;
const UNMAPPED: u16 = 0x4;
const REVERSE: u16 = 0x10;
const SECOND: u16 = 0x80;
const SECONDARY: u16 = 0x100;
const QC_FAIL: u16 = 0x200;
const DUPLICATE: u16 = 0x400;

fn new_metrics_file() -> MetricsFile {
    let mut file = MetricsFile::new();
    for header in picard_analysis::command_line::default_headers(TOOL) {
        file.add_header(&header);
    }
    file
}

fn write(path: &str, file: &MetricsFile) {
    if let Err(e) = std::fs::write(path, file.write()) {
        thrown(&format!(
            "htsjdk.samtools.SAMException: Could not write to file {path}: {e}"
        ));
    }
}

/// What is counted of some of the reads, and what they are looked at with.
#[derive(Clone)]
struct Part<'r> {
    counters: Vec<(String, ArtifactCounter)>,
    bases: Spots<'r>,
    contexts: Contexts,
    /// Which bases of a block count, reused.
    taken: Vec<u8>,
}

fn main() {
    picard_analysis::argument_check::check("CollectSequencingArtifactMetrics");
    picard_analysis::output::install();
    let args = Args::from_env(&[
        ("I", "INPUT"),
        ("O", "OUTPUT"),
        ("R", "REFERENCE_SEQUENCE"),
        ("Q", "MINIMUM_QUALITY_SCORE"),
        ("MQ", "MINIMUM_MAPPING_QUALITY"),
        ("MIN_INS", "MINIMUM_INSERT_SIZE"),
        ("MAX_INS", "MAXIMUM_INSERT_SIZE"),
        ("UNPAIRED", "INCLUDE_UNPAIRED"),
        ("DUPES", "INCLUDE_DUPLICATES"),
        ("NON_PF", "INCLUDE_NON_PF_READS"),
        ("TANDEM", "TANDEM_READS"),
        ("EXT", "FILE_EXTENSION"),
        ("AS", "ASSUME_SORTED"),
    ]);
    let input = args.required("INPUT");
    let output = args.required("OUTPUT");
    let reference = args.required("REFERENCE_SEQUENCE");
    let intervals_path = args.get("INTERVALS").map(str::to_string);
    let db_snp_path = args.get("DB_SNP").map(str::to_string);
    let minimum_quality = args.int("MINIMUM_QUALITY_SCORE", 20);
    let minimum_mapping_quality = args.int("MINIMUM_MAPPING_QUALITY", 30);
    let minimum_insert = args.int("MINIMUM_INSERT_SIZE", 60);
    let maximum_insert = args.int("MAXIMUM_INSERT_SIZE", 600);
    let include_unpaired = args.bool("INCLUDE_UNPAIRED", false);
    let include_duplicates = args.bool("INCLUDE_DUPLICATES", false);
    let include_non_pf = args.bool("INCLUDE_NON_PF_READS", false);
    let tandem = args.bool("TANDEM_READS", false);
    let use_oq = args.bool("USE_OQ", true);
    let context_size = args.int("CONTEXT_SIZE", 1);
    let extension = args.get("FILE_EXTENSION").map(str::to_string);
    let assume_sorted = args.bool("ASSUME_SORTED", true);
    let stop_after = args.int("STOP_AFTER", 0);

    // `CONTEXTS_TO_PRINT` is a `HashSet<String>`: its validation messages and its membership
    // test both go through it, and only the first reaches an output in an order.
    let mut contexts_to_print: JavaHashMap<()> = JavaHashMap::new();
    for context in args.all("CONTEXTS_TO_PRINT") {
        contexts_to_print.put(&context, ());
    }

    // customCommandLineValidation.
    let mut messages = Vec::new();
    let full_length = 2 * context_size + 1;
    if context_size < 0 {
        messages.push("CONTEXT_SIZE cannot be negative".to_string());
    }
    for (context, _) in contexts_to_print.iter() {
        if context.chars().count() as i64 != full_length {
            messages.push(format!(
                "Context {context} is not the length implied by CONTEXT_SIZE: {full_length}"
            ));
        }
    }
    if minimum_insert < 0 {
        messages.push("MINIMUM_INSERT_SIZE cannot be negative".to_string());
    }
    if maximum_insert < 0 {
        messages.push("MAXIMUM_INSERT_SIZE cannot be negative".to_string());
    }
    if maximum_insert > 0 && maximum_insert < minimum_insert {
        messages.push(
            "MAXIMUM_INSERT_SIZE cannot be less than MINIMUM_INSERT_SIZE unless set to 0"
                .to_string(),
        );
    }
    if !messages.is_empty() {
        refuse_validation(TOOL, &messages);
    }
    let context_size = context_size as usize;

    // makeItSo.
    let (header, records) = open_input_to_fold(&input)
        .keeping_tags(&[b"OQ"])
        .into_parts();
    picard_analysis::metrics_cli::check_reference_dictionary(&input, &header, Some(&reference));
    let contigs = Reference::open(&reference)
        .unwrap_or_else(|e| picard_analysis::metrics_cli::fail(&format!("{e:?}")));
    check_coordinate_sorted(&input, &header, assume_sorted);

    // setup.
    let names = file_names(&output, extension.as_deref());
    for name in &names {
        picard_analysis::stream_output::check_file_is_writable(name).unwrap_or_else(|e| thrown(&e));
    }
    let mut samples: JavaHashMap<()> = JavaHashMap::new();
    let mut libraries: JavaHashMap<()> = JavaHashMap::new();
    for group in &header.read_groups {
        samples.put(group.attributes.get("SM").unwrap_or(UNKNOWN_SAMPLE), ());
        libraries.put(group.attributes.get("LB").unwrap_or(UNKNOWN_LIBRARY), ());
    }
    let intervals = intervals_path.as_deref().map(read_interval_list);
    let interval_mask = intervals.as_ref().map(IntervalMask::new);
    let db_snp = db_snp_path
        .as_deref()
        .map(|path| DbSnpMask::load(path, intervals.as_ref()));
    let maximum_insert = if maximum_insert == 0 {
        i64::from(i32::MAX)
    } else {
        maximum_insert
    };
    let sample_alias = samples
        .iter()
        .map(|(s, _)| s.to_string())
        .collect::<Vec<_>>()
        .join(",");
    let mut counters: JavaHashMap<ArtifactCounter> = JavaHashMap::new();
    for (library, _) in libraries.iter() {
        counters.put(
            library,
            ArtifactCounter::new(&sample_alias, library, context_size, tandem),
        );
    }
    let mut counters: Vec<(String, ArtifactCounter)> = {
        let order: Vec<String> = counters.iter().map(|(k, _)| k.to_string()).collect();
        let mut out = Vec::new();
        for key in order {
            let counter = counters.remove(&key).expect("counter");
            out.push((key, counter));
        }
        out
    };

    let filtered = |flags: u16, mapq: u8, insert: i32| -> bool {
        if !include_non_pf && flags & QC_FAIL != 0 {
            return true;
        }
        if flags & SECONDARY != 0 {
            return true;
        }
        if !include_duplicates && flags & DUPLICATE != 0 {
            return true;
        }
        if flags & UNMAPPED != 0 {
            return true;
        }
        if i64::from(mapq) < minimum_mapping_quality {
            return true;
        }
        if !include_unpaired {
            if flags & PAIRED == 0 {
                return true;
            }
            let ins = i64::from(insert.unsigned_abs());
            if ins < minimum_insert || ins > maximum_insert {
                return true;
            }
        }
        false
    };

    // Which counter takes the reads of each group, and which those of none.
    let library_of = |group: usize| {
        let library = header.read_groups[group].attributes.get("LB");
        library.unwrap_or(UNKNOWN_LIBRARY)
    };
    let counter_of = |library: &str| counters.iter().position(|(name, _)| name == library);
    let group_counters: Vec<Option<usize>> = (0..header.read_groups.len())
        .map(|group| counter_of(library_of(group)))
        .collect();
    let unknown_counter = counter_of(UNKNOWN_LIBRARY);

    // The least quality as a byte, and whether any is that good.
    let least = minimum_quality.clamp(-128, 127) as i8;
    let good = u8::from(minimum_quality <= 127);
    let accept = |part: &mut Part, read: &AsRead| {
        let record = &*read.record;
        if !filtered(
            record.flags,
            record.mapping_quality,
            record.inferred_insert_size,
        ) {
            let group = read.group_place(&header.read_groups);
            let Some(counter) = group.map_or(unknown_counter, |group| group_counters[group]) else {
                let library = group.map_or(UNKNOWN_LIBRARY, |group| library_of(group));
                return Err(format!(
                    "picard.PicardException: Record contains library that is missing from header: {library}"
                ));
            };
            let index = record.reference_index;
            let reference_bases = part
                .bases
                .under(record, context_size)
                .expect("a contig of the reference");
            let contig_name = &contigs.names()[index as usize];
            let original = if use_oq {
                original_qualities(record)
            } else {
                None
            };
            let quals = original.as_deref().unwrap_or(&record.base_qualities);
            let counter = &mut part.counters[counter].1;
            let negative = record.flags & REVERSE != 0;
            // An unpaired read counts as read ONE.
            let read_two = record.flags & (PAIRED | SECOND) == PAIRED | SECOND;
            for block in
                htsjdk_bam::alignment_block::alignment_blocks(&record.cigar, record.alignment_start)
            {
                // The bases with a whole context around them on the contig.
                let first = block.reference_start as usize - 1;
                let end = (first + block.length as usize)
                    .min(reference_bases.length.saturating_sub(context_size));
                let start = first.max(context_size);
                if start >= end {
                    continue;
                }
                let contexts = part
                    .contexts
                    .over(index, start..end, context_size, reference_bases);
                let read = block.read_start as usize - 1 + (start - first);
                let read = read..read + (end - start);
                let quals = &quals[read.clone()];
                let taken = &mut part.taken;
                taken.clear();
                taken.extend(quals.iter().map(|&q| good & u8::from(q as i8 >= least)));
                if interval_mask.is_some() || db_snp.is_some() {
                    for (at, taken) in taken
                        .iter_mut()
                        .enumerate()
                        .filter(|(_, taken)| **taken > 0)
                    {
                        let position = (start + 1 + at) as i32;
                        let kept = (interval_mask.as_ref())
                            .is_none_or(|mask| mask.get(index, position))
                            && !(db_snp.as_ref())
                                .is_some_and(|db| db.is_db_snp_site(contig_name, position));
                        *taken = u8::from(kept);
                    }
                }
                let called = &record.read_bases[read];
                counter.count(contexts, called, taken, negative, read_two);
            }
        }
        Ok(())
    };
    // The first read on no reference is the last that counts, but an unmapped one counts nowhere.
    let in_any_order = |_: &Part, read: &AsRead| {
        read.record.reference_index != -1 || read.record.flags & UNMAPPED != 0
    };
    let walk = Walk {
        with_reference: true,
        stop_after,
        uses_no_ref_reads: false,
    };
    let new = Part {
        counters: counters.clone(),
        bases: contigs.spots(),
        contexts: Contexts::default(),
        taken: Vec::new(),
    };
    for part in share_out(records, walk, new, in_any_order, accept) {
        for ((_, counter), (_, more)) in counters.iter_mut().zip(&part.counters) {
            counter.merge(more);
        }
    }

    // finish.
    let mut pre_summary = new_metrics_file();
    let mut pre_detail = new_metrics_file();
    let mut bait_summary = new_metrics_file();
    let mut bait_detail = new_metrics_file();
    let mut error_summary = new_metrics_file();
    let printed =
        |context: &str| contexts_to_print.is_empty() || contexts_to_print.contains_key(context);
    let mut printed_pre = Vec::new();
    for (_, counter) in counters {
        let CounterMetrics {
            pre_adapter_summary,
            pre_adapter_detail,
            bait_bias_summary,
            bait_bias_detail,
        } = counter.finish();
        for m in &pre_adapter_summary {
            pre_summary.add_metric(m);
        }
        for m in &bait_bias_summary {
            bait_summary.add_metric(m);
        }
        for m in pre_adapter_detail {
            if printed(&m.context) {
                pre_detail.add_metric(&m);
                printed_pre.push(m);
            }
        }
        for m in &bait_bias_detail {
            if printed(&m.context) {
                bait_detail.add_metric(m);
            }
        }
    }
    write(&names[1], &pre_detail);
    write(&names[0], &pre_summary);
    write(&names[3], &bait_detail);
    write(&names[2], &bait_summary);
    for m in error_summaries(&printed_pre) {
        error_summary.add_metric(&m);
    }
    write(&names[4], &error_summary);
}
