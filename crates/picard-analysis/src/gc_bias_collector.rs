//! `GcBiasMetricsCollector`: the counters `CollectGcBiasMetrics` keeps over one pass, built once
//! for the standalone tool and for `CollectMultipleMetrics`' shared pass alike.
//!
//! * `MultiLevelCollector`: the levels in the fixed order all reads, sample, library, read group,
//!   whatever order they were asked in, and each level's units in header order, keyed by sample,
//!   library and platform unit;
//! * one `GcObject` per unit, and a second one without duplicates under `ALSO_IGNORE_DUPLICATES`;
//!   a unit no aligned read reached writes nothing. Every record is counted: the collector has no
//!   filter, so secondary, supplementary and duplicate records all start a read;
//! * the per-contig GC array the collectors share, recomputed whenever the contig changes.
//!
//! Ported from `picard.analysis.GcBiasMetricsCollector` at tag 3.4.0.

use std::sync::Arc;

use htsjdk_bam::alignment_block::alignment_blocks;
use htsjdk_bam::header::SamHeader;
use htsjdk_bam::record::BamRecord;
use htsjdk_bam::sequence::{self, count_deleted_bases, count_inserted_bases};
use htsjdk_metrics::file::MetricsFile;

use crate::base_class::count_mismatches;
use crate::fasta_records::{Reference, Stretch};
use crate::gc::{
    calculate_ref_windows_by_gc, dropout_metrics, phred_score_from_obs_and_errors,
    GcBiasDetailMetrics, GcBiasSummaryMetrics, GcObject, WindowGcs, BINS,
};
use crate::metrics_cli::read_group;

const UNKNOWN: &str = "unknown";

const PAIRED: u16 = 0x1;
const UNMAPPED: u16 = 0x4;
const REVERSE: u16 = 0x10;
const FIRST: u16 = 0x40;
const DUPLICATE: u16 = 0x400;

/// `MetricAccumulationLevel`, in declaration order, which is the order `setup` builds them in.
#[derive(Clone, Copy, PartialEq, Eq)]
pub enum Level {
    AllReads,
    Sample,
    Library,
    ReadGroup,
}

impl Level {
    /// `ACCUMULATION_LEVEL_*`.
    fn group(self) -> &'static str {
        match self {
            Level::AllReads => "All Reads",
            Level::Sample => "Sample",
            Level::Library => "Library",
            Level::ReadGroup => "Read Group",
        }
    }
}

/// `PerUnitGcBiasMetricsCollector`: one unit's counters, with and without duplicates.
#[derive(Clone)]
struct Unit {
    level: Level,
    /// The `gcData` key: the read group's platform unit, library, sample, or `All_Reads`.
    name: String,
    all: GcObject,
    unique: Option<GcObject>,
    logged: usize,
}

#[derive(Clone)]
struct Distributor {
    level: Level,
    /// `LinkedHashMap<String, collector>`: insertion order is header order.
    units: Vec<(String, Unit)>,
}

/// What a mapped read adds to its bin, the same for every unit it counts in: the bin, and its
/// errors; `None` where its window has no bin.
fn binned(
    rec: &BamRecord,
    gcs: &WindowGcs,
    reference: Stretch,
    window: i32,
    bisulfite: bool,
) -> Option<(usize, i64)> {
    let pos = if rec.flags & REVERSE != 0 {
        rec.alignment_end() - window
    } else {
        rec.alignment_start
    };
    if pos <= 0 {
        return None;
    }
    let bin = usize::try_from(gcs.at(reference, pos as usize)).ok()?;
    let blocks = alignment_blocks(&rec.cigar, rec.alignment_start);
    let mismatches = if bisulfite {
        i64::from(sequence::count_mismatches(
            &rec.read_bases,
            &blocks,
            reference.bases,
            reference.start as i32,
            rec.flags & REVERSE != 0,
            bisulfite,
        ))
    } else {
        count_mismatches(&rec.read_bases, &blocks, reference)
    };
    let errors = mismatches
        + i64::from(count_inserted_bases(&rec.cigar))
        + i64::from(count_deleted_bases(&rec.cigar));
    Some((bin, errors))
}

fn add_read(object: &mut GcObject, rec: &BamRecord, binned: Option<(usize, i64)>) {
    clusters(object, rec);
    object.total_aligned_reads += 1;
    if let Some((bin, errors)) = binned {
        object.reads_by_gc[bin] += 1;
        object.bases_by_gc[bin] += rec.read_bases.len() as i64;
        object.errors_by_gc[bin] += errors;
    }
}

fn clusters(object: &mut GcObject, rec: &BamRecord) {
    if rec.flags & PAIRED == 0 || rec.flags & FIRST != 0 {
        object.total_clusters += 1;
    }
}

/// `addGcDataToFile`: 101 detail rows and a summary, or nothing when no read aligned.
fn rows(
    object: &GcObject,
    level: Level,
    name: &str,
    reads_used: &str,
    windows_by_gc: &[i32],
    window: i32,
) -> Option<(Vec<GcBiasDetailMetrics>, GcBiasSummaryMetrics)> {
    if object.total_aligned_reads <= 0 {
        return None;
    }
    let total_windows: f64 = windows_by_gc.iter().map(|&w| w as f64).sum();
    let total_reads: f64 = object.reads_by_gc.iter().map(|&r| r as f64).sum();
    let mean = total_reads / total_windows;
    let who = |l: Level| (level == l).then(|| name.to_string());
    let mut details = Vec::with_capacity(BINS);
    for (i, &windows) in windows_by_gc.iter().enumerate() {
        let read_starts = i64::from(object.reads_by_gc[i]);
        let mut detail = GcBiasDetailMetrics {
            accumulation_level: level.group().to_string(),
            reads_used: reads_used.to_string(),
            gc: i as i32,
            windows,
            read_starts,
            mean_base_quality: 0,
            normalized_coverage: 0.0,
            error_bar_width: 0.0,
            sample: who(Level::Sample),
            library: who(Level::Library),
            read_group: who(Level::ReadGroup),
        };
        if object.errors_by_gc[i] > 0 {
            detail.mean_base_quality = phred_score_from_obs_and_errors(
                object.bases_by_gc[i] as f64,
                object.errors_by_gc[i] as f64,
            );
        }
        if windows != 0 {
            detail.normalized_coverage = (read_starts as f64 / windows as f64) / mean;
            detail.error_bar_width = ((read_starts as f64).sqrt() / windows as f64) / mean;
        }
        details.push(detail);
    }
    // calculateGcNormCoverage, whose window total is an int.
    let norm = |start: usize, end: usize| {
        let mut windows_total = 0i32;
        let mut sum = 0.0;
        for (windows, &reads) in windows_by_gc[start..=end]
            .iter()
            .zip(&object.reads_by_gc[start..=end])
        {
            if *windows != 0 {
                sum += f64::from(reads);
                windows_total = windows_total.wrapping_add(*windows);
            }
        }
        if windows_total == 0 {
            0.0
        } else {
            sum / (f64::from(windows_total) * mean)
        }
    };
    let (at_dropout, gc_dropout) = dropout_metrics(&details);
    let summary = GcBiasSummaryMetrics {
        accumulation_level: level.group().to_string(),
        reads_used: reads_used.to_string(),
        window_size: window,
        total_clusters: object.total_clusters,
        aligned_reads: object.total_aligned_reads,
        at_dropout,
        gc_dropout,
        gc_nc_0_19: norm(0, 19),
        gc_nc_20_39: norm(20, 39),
        gc_nc_40_59: norm(40, 59),
        gc_nc_60_79: norm(60, 79),
        gc_nc_80_100: norm(80, 100),
        sample: who(Level::Sample),
        library: who(Level::Library),
        read_group: who(Level::ReadGroup),
    };
    Some((details, summary))
}

impl Level {
    /// A `METRIC_ACCUMULATION_LEVEL` value, or nothing.
    pub fn parse(value: &str) -> Option<Level> {
        Some(match value {
            "ALL_READS" => Level::AllReads,
            "SAMPLE" => Level::Sample,
            "LIBRARY" => Level::Library,
            "READ_GROUP" => Level::ReadGroup,
            _ => return None,
        })
    }
}

/// What a run was asked for.
pub struct Options {
    /// The levels asked for, each once, in any order.
    pub levels: Vec<Level>,
    pub window: i32,
    pub bisulfite: bool,
    pub ignore_duplicates: bool,
}

/// One run's collector: every level's units, and each contig's GC windows.
#[derive(Clone)]
pub struct GcBiasCollector {
    distributors: Vec<Distributor>,
    windows_by_gc: Vec<i32>,
    /// Of the reference, so the same in every copy.
    gcs: Arc<Vec<WindowGcs>>,
    window: i32,
    bisulfite: bool,
    ignore_duplicates: bool,
}

fn key_of(level: Level, group: &htsjdk_bam::header::ReadGroup) -> Option<String> {
    let attribute = match level {
        Level::AllReads => return None,
        Level::Sample => "SM",
        Level::Library => "LB",
        Level::ReadGroup => "PU",
    };
    group.attributes.get(attribute).map(str::to_string)
}

impl GcBiasCollector {
    /// `setup`: the units of every level, and the reference's windows by GC.
    pub fn new(
        options: &Options,
        header: &SamHeader,
        reference: Option<&Reference>,
    ) -> GcBiasCollector {
        let window = options.window.max(0) as usize;
        let mut windows_by_gc = vec![0; BINS];
        let gcs = reference.map_or(Vec::new(), |reference| {
            let mut spots = reference.spots();
            let mut of = |index| {
                let read = |range, bases: &mut Vec<u8>| {
                    bases.clear();
                    bases.extend_from_slice(spots.get(index, range).expect("bases of the contig"));
                };
                let length = reference.length(index);
                calculate_ref_windows_by_gc(&mut windows_by_gc, length, read, window)
            };
            (0..reference.names().len()).map(&mut of).collect()
        });
        let ignore_duplicates = options.ignore_duplicates;
        let new_unit = |level: Level, name: &str| Unit {
            level,
            name: name.to_string(),
            all: GcObject::default(),
            unique: ignore_duplicates.then(GcObject::default),
            logged: 0,
        };
        let mut distributors: Vec<Distributor> = Vec::new();
        for level in [
            Level::AllReads,
            Level::Sample,
            Level::Library,
            Level::ReadGroup,
        ] {
            if !options.levels.contains(&level) {
                continue;
            }
            let mut units: Vec<(String, Unit)> = Vec::new();
            if level == Level::AllReads {
                units.push((String::new(), new_unit(level, "All_Reads")));
            } else {
                for group in &header.read_groups {
                    let key = key_of(level, group).unwrap_or_else(|| "null".to_string());
                    if !units.iter().any(|(k, _)| *k == key) {
                        units.push((key.clone(), new_unit(level, &key)));
                    }
                }
            }
            distributors.push(Distributor { level, units });
        }
        GcBiasCollector {
            distributors,
            windows_by_gc,
            gcs: Arc::new(gcs),
            window: options.window,
            bisulfite: options.bisulfite,
            ignore_duplicates,
        }
    }

    /// One record, with its contig's bases when it has one; `Err` is the exception thrown.
    pub fn accept(
        &mut self,
        header: &SamHeader,
        record: &BamRecord,
        reference_bases: Option<Stretch>,
    ) -> Result<(), String> {
        let (window, bisulfite, ignore_duplicates) =
            (self.window, self.bisulfite, self.ignore_duplicates);
        let group = read_group(header, record);
        // Worked out for the first unit that counts the read.
        let mut found = None;
        for distributor in self.distributors.iter_mut() {
            let index = if distributor.level == Level::AllReads {
                0
            } else {
                let key = group
                    .and_then(|g| key_of(distributor.level, g))
                    .unwrap_or_else(|| UNKNOWN.to_string());
                match distributor.units.iter().position(|(k, _)| *k == key) {
                    Some(i) => i,
                    None => {
                        if key != UNKNOWN {
                            return Err(format!(
                                "picard.PicardException: Could not find collector for {key}"
                            ));
                        }
                        let unit = Unit {
                            level: distributor.level,
                            name: UNKNOWN.to_string(),
                            all: GcObject::default(),
                            unique: ignore_duplicates.then(GcObject::default),
                            logged: 0,
                        };
                        distributor.units.push((key, unit));
                        distributor.units.len() - 1
                    }
                }
            };
            let unit = &mut distributor.units[index].1;
            if record.read_bases.is_empty() && unit.logged < 100 {
                unit.logged += 1;
                continue;
            }
            if record.flags & UNMAPPED == 0 {
                let binned = match found {
                    Some(binned) => binned,
                    None => {
                        let Some(reference) = reference_bases else {
                            return Err("java.lang.NullPointerException".to_string());
                        };
                        let gcs = &self.gcs[record.reference_index as usize];
                        *found.insert(binned(record, gcs, reference, window, bisulfite))
                    }
                };
                add_read(&mut unit.all, record, binned);
                if let Some(unique) = unit.unique.as_mut() {
                    if record.flags & DUPLICATE == 0 {
                        add_read(unique, record, binned);
                    }
                }
            } else {
                clusters(&mut unit.all, record);
                if let Some(unique) = unit.unique.as_mut() {
                    if record.flags & DUPLICATE == 0 {
                        clusters(unique, record);
                    }
                }
            }
        }
        Ok(())
    }

    /// Whether the read counts for the same wherever it is: of those without bases, the first
    /// hundred of each unit do not count.
    pub fn in_any_order(record: &BamRecord) -> bool {
        !record.read_bases.is_empty()
    }

    /// Adds what a copy, taken before the first record, collected of other records.
    pub fn merge(&mut self, other: GcBiasCollector) {
        for (distributor, more) in self.distributors.iter_mut().zip(other.distributors) {
            for (key, unit) in more.units {
                // The unit of no name may have been met by one of the two only.
                match distributor.units.iter_mut().find(|(k, _)| *k == key) {
                    Some((_, all)) => {
                        all.all.merge(&unit.all);
                        if let (Some(all), Some(more)) = (&mut all.unique, &unit.unique) {
                            all.merge(more);
                        }
                    }
                    None => distributor.units.push((key, unit)),
                }
            }
        }
    }

    /// `finish`: every level's units, each with its ALL rows and then its UNIQUE ones, as the
    /// detail and the summary files under `headers`.
    pub fn files(&self, headers: &[String]) -> (MetricsFile, MetricsFile) {
        let mut details_file = MetricsFile::new();
        let mut summary_file = MetricsFile::new();
        for file in [&mut details_file, &mut summary_file] {
            for header in headers {
                file.add_header(header);
            }
        }
        for distributor in &self.distributors {
            for (_, unit) in &distributor.units {
                let mut objects = vec![(&unit.all, "ALL")];
                if let Some(unique) = &unit.unique {
                    objects.push((unique, "UNIQUE"));
                }
                for (object, used) in objects {
                    if let Some((details, summary)) = rows(
                        object,
                        unit.level,
                        &unit.name,
                        used,
                        &self.windows_by_gc,
                        self.window,
                    ) {
                        for d in &details {
                            details_file.add_metric(d);
                        }
                        summary_file.add_metric(&summary);
                    }
                }
            }
        }
        (details_file, summary_file)
    }
}
