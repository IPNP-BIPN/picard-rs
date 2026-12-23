//! `GtcToVcf`: a chip's genotype calls as a VCF.
//!
//! Four files decide one record: the calls themselves, the bead pool manifest that says what each
//! locus is, the cluster file that says how the call was made, and the extended manifest that says
//! where the locus sits on build 37 and which alleles it has there.
//!
//! A call is a letter pair on the chip, `AA`, `AB` or `BB`, and it becomes a genotype against the
//! BUILD's alleles rather than the chip's. Where the reference base is neither of the chip's two
//! alleles, the record is written with both of them as alternates and filtered `TRIALLELIC`.
//!
//! Ported from `picard.arrays.GtcToVcf`, `picard.arrays.illumina.InfiniumGTCFile`,
//! `picard.arrays.illumina.InfiniumTransformation`,
//! `picard.arrays.illumina.Build37ExtendedIlluminaManifestRecord` and
//! `picard.arrays.illumina.InfiniumVcfFields` in Picard 3.4.0.

use crate::liftover_vcf::format_vcf_double;
use crate::vcf_io::push_int;

/// A call file's genotype codes.
pub const NO_CALL: u8 = 0;
pub const AA_CALL: u8 = 1;
pub const AB_CALL: u8 = 2;
pub const BB_CALL: u8 = 3;

/// The filters the tool can add.
pub const DUPE: &str = "DUPE";
pub const TRIALLELIC: &str = "TRIALLELIC";
pub const ZEROED_OUT_ASSAY: &str = "ZEROED_OUT_ASSAY";

/// What the extended manifest says happened to a locus when it was built.
///
/// The two that survive are `PASS` and `DUPE`: a duplicate is written out with a filter, and every
/// other flag drops the locus from the file entirely.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Flag {
    Pass,
    Dupe,
    IlluminaFlagged,
    LiftoverFailed,
    UnsupportedGenomeBuild,
    ProbeSequenceMismatch,
    MissingAlleleBProbeseq,
    SourceSequenceInvalid,
    IndelNotFound,
    IndelConflict,
}

impl Flag {
    pub fn parse(name: &str) -> Option<Flag> {
        Some(match name {
            "PASS" => Flag::Pass,
            "DUPE" => Flag::Dupe,
            "ILLUMINA_FLAGGED" => Flag::IlluminaFlagged,
            "LIFTOVER_FAILED" => Flag::LiftoverFailed,
            "UNSUPPORTED_GENOME_BUILD" => Flag::UnsupportedGenomeBuild,
            "PROBE_SEQUENCE_MISMATCH" => Flag::ProbeSequenceMismatch,
            "MISSING_ALLELE_B_PROBESEQ" => Flag::MissingAlleleBProbeseq,
            "SOURCE_SEQUENCE_INVALID" => Flag::SourceSequenceInvalid,
            "INDEL_NOT_FOUND" => Flag::IndelNotFound,
            "INDEL_CONFLICT" => Flag::IndelConflict,
            _ => return None,
        })
    }

    /// A flagged locus is one that failed, and a duplicate did not.
    pub fn is_fail(&self) -> bool {
        !matches!(self, Flag::Pass | Flag::Dupe)
    }

    pub fn is_dupe(&self) -> bool {
        matches!(self, Flag::Dupe)
    }
}

/// One row of the extended manifest, as far as the VCF needs it.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ManifestRecord {
    pub name: String,
    /// The chip's own contig and position, which are written to the record as they were.
    pub chr: String,
    pub position: i32,
    pub genome_build: String,
    pub b37_chr: String,
    pub b37_pos: i32,
    pub ref_allele: String,
    pub allele_a: String,
    pub allele_b: String,
    pub rs_id: String,
    pub ilmn_strand: String,
    pub probe_a: String,
    pub probe_b: String,
    pub bead_set_id: i32,
    pub source: String,
    pub flag: Flag,
}

/// One locus's cluster, from the `.egt`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Cluster {
    pub total_score: f32,
    /// The counts of the three genotypes in the training set.
    pub n: [i32; 3],
    pub dev_r: [f32; 3],
    pub mean_r: [f32; 3],
    pub dev_theta: [f32; 3],
    pub mean_theta: [f32; 3],
}

/// One locus's call, from the `.gtc`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Call {
    pub genotype: u8,
    pub score: f32,
    pub raw_x: i32,
    pub raw_y: i32,
    pub b_allele_freq: f32,
    pub log_r_ratio: f32,
}

/// The normalization one locus's intensities go through.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Transformation {
    pub offset_x: f32,
    pub offset_y: f32,
    pub scale_x: f32,
    pub scale_y: f32,
    pub shear: f32,
    pub theta: f32,
}

/// The intensities the record reports, which are not the ones the chip measured.
///
/// The offsets come off first, then the rotation, then the shear, and a negative result is taken
/// to nought before either is scaled.
pub fn normalize(raw_x: i32, raw_y: i32, transformation: &Transformation) -> (f32, f32) {
    let temp_x = raw_x as f32 - transformation.offset_x;
    let temp_y = raw_y as f32 - transformation.offset_y;
    let theta = f64::from(transformation.theta);
    let temp_x2 = theta.cos() * f64::from(temp_x) + theta.sin() * f64::from(temp_y);
    let temp_y2 = -theta.sin() * f64::from(temp_x) + theta.cos() * f64::from(temp_y);
    let mut temp_x3 = temp_x2 - f64::from(transformation.shear) * temp_y2;
    let temp_y2 = temp_y2.max(0.0);
    if temp_x3 < 0.0 {
        temp_x3 = 0.0;
    }
    (
        (temp_x3 / f64::from(transformation.scale_x)) as f32,
        (temp_y2 / f64::from(transformation.scale_y)) as f32,
    )
}

/// The chip's two summary numbers: the total signal, and how it is split between the two alleles.
///
/// The distance is Manhattan rather than Euclidean, which is why the total is the sum of the two
/// intensities and not the hypotenuse.
pub fn r_and_theta(normalized_x: f32, normalized_y: f32) -> (f32, f32) {
    let x = f64::from(normalized_x);
    let y = f64::from(normalized_y);
    let theta = 2.0 * ((y / x).atan() / std::f64::consts::PI);
    ((x + y) as f32, theta as f32)
}

/// A cluster's position in the intensity plane, converted from the polar form the file holds.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct EuclideanValues {
    pub mean_x: f32,
    pub mean_y: f32,
    pub dev_x: f32,
    pub dev_y: f32,
}

/// `polarToEuclidean`, the same Manhattan conversion with the deviations propagated through it.
pub fn polar_to_euclidean(r: f32, dev_r: f32, theta: f32, dev_theta: f32) -> EuclideanValues {
    let theta_variance = jmath::strict_math::pow(f64::from(dev_theta), 2.0);
    let r_variance = jmath::strict_math::pow(f64::from(dev_r), 2.0);
    let half_pi = std::f64::consts::PI / 2.0;
    let normalized_theta = half_pi * f64::from(theta);
    let r_over_x = 1.0 + normalized_theta.tan();

    let theta_variance_factor_x = -(half_pi * f64::from(r))
        * jmath::strict_math::pow(r_over_x * normalized_theta.cos(), -2.0);
    let r_variance_factor_x = 1.0 / r_over_x;
    let variance_x = (jmath::strict_math::pow(theta_variance_factor_x, 2.0) * theta_variance)
        + (jmath::strict_math::pow(r_variance_factor_x, 2.0) * r_variance);
    let theta_variance_factor_y = -theta_variance_factor_x;
    let r_variance_factor_y = 1.0 - r_variance_factor_x;
    let variance_y = (jmath::strict_math::pow(theta_variance_factor_y, 2.0) * theta_variance)
        + (jmath::strict_math::pow(r_variance_factor_y, 2.0) * r_variance);

    let mean_x = f64::from(r) / r_over_x;
    let mean_y = f64::from(r) - mean_x;
    EuclideanValues {
        mean_x: mean_x as f32,
        mean_y: mean_y as f32,
        dev_x: jmath::strict_math::pow(variance_x, 0.5) as f32,
        dev_y: jmath::strict_math::pow(variance_y, 0.5) as f32,
    }
}

/// `formatFloatForVcf`: three decimal places at most, no grouping, and a dot for anything that is
/// not a number.
pub fn format_float_for_vcf(value: f32) -> String {
    let mut text = String::new();
    push_float(&mut text, value);
    text
}

/// [`format_float_for_vcf`], appended.
fn push_float(out: &mut String, value: f32) {
    if value.is_nan() || value.is_infinite() {
        out.push('.');
        return;
    }
    // Java's DecimalFormat rounds half to even.
    let thousandths = round_half_even(f64::from(value) * 1000.0);
    // A double this far below 2^53 thousandths is nearer to its own number of them than to any
    // other, so its three decimals are theirs.
    if thousandths.abs() < 1e12 {
        if thousandths.is_sign_negative() {
            out.push('-');
        }
        let thousandths = thousandths.abs() as i64;
        push_int(out, thousandths / 1000);
        let mut decimals = thousandths % 1000;
        if decimals != 0 {
            out.push('.');
        }
        for unit in [100, 10, 1] {
            if decimals != 0 {
                out.push(char::from(b'0' + (decimals / unit) as u8));
                decimals %= unit;
            }
        }
        return;
    }
    let text = format!("{:.3}", thousandths / 1000.0);
    out.push_str(text.trim_end_matches('0').trim_end_matches('.'));
}

fn round_half_even(value: f64) -> f64 {
    let rounded = value.round();
    if (value - value.trunc()).abs() == 0.5 && rounded % 2.0 != 0.0 {
        rounded - value.signum()
    } else {
        rounded
    }
}

/// The alleles of one record: the reference first, then whichever of the chip's two differ from
/// it.
pub fn assay_alleles(record: &ManifestRecord) -> Vec<String> {
    alleles_of(record).into_iter().map(str::to_string).collect()
}

fn alleles_of(record: &ManifestRecord) -> Vec<&str> {
    let mut alleles = vec![record.ref_allele.as_str()];
    if record.allele_a != record.ref_allele {
        alleles.push(&record.allele_a);
    }
    if record.allele_b != record.ref_allele {
        alleles.push(&record.allele_b);
    }
    alleles
}

/// The sample's two alleles, from the chip's call, by their place among the record's own.
fn called(record: &ManifestRecord, call: &Call) -> Option<[usize; 2]> {
    let called = match call.genotype {
        AA_CALL => [&record.allele_a, &record.allele_a],
        AB_CALL => [&record.allele_a, &record.allele_b],
        BB_CALL => [&record.allele_b, &record.allele_b],
        _ => return None,
    };
    let alleles = alleles_of(record);
    Some(called.map(|allele| {
        let at = alleles.iter().position(|candidate| candidate == allele);
        at.expect("a called allele is one of the record's")
    }))
}

/// The genotype as the file writes it: the indices of the called alleles among the record's own.
pub fn genotype_field(record: &ManifestRecord, call: &Call) -> String {
    match called(record, call) {
        Some([first, second]) => format!("{first}/{second}"),
        None => "./.".to_string(),
    }
}

/// The three genotypes' suffixes, in the order the cluster file holds them.
pub const GENOTYPE_VALUES: [&str; 3] = ["AA", "AB", "BB"];

/// The whole INFO field of one record, its keys sorted the way the encoder sorts them.
fn push_info(out: &mut String, record: &ManifestRecord, call: &Call, cluster: &Cluster) {
    // How many of each alternate were called, and how many alleles were called at all.
    let called = called(record, call);
    let total = if called.is_some() { 2 } else { 0 };
    let alternates = 1..alleles_of(record).len();
    if !alternates.is_empty() {
        let counts = || {
            let called = called.as_slice().as_flattened();
            alternates
                .clone()
                .map(|at| called.iter().filter(|&&allele| allele == at).count())
        };
        for (n, count) in counts().enumerate() {
            out.push_str(if n == 0 { "AC=" } else { "," });
            push_int(out, count as i64);
        }
        for (n, count) in counts().enumerate() {
            out.push_str(if n == 0 { ";AF=" } else { "," });
            let frequency = count as f64 / f64::from(total.max(1));
            out.push_str(&format_vcf_double(frequency));
        }
        out.push(';');
    }
    // `VCFEncoder.formatVCFField` writes an empty string as the missing value: a manifest row with
    // no B probe (an assay of type 0) is `PROBE_B=.`.
    let text = |out: &mut String, key: &str, value: &str| {
        out.push_str(key);
        out.push_str(if value.is_empty() { "." } else { value });
    };
    // The allele that is the reference is written with a star, which is how the file says which of
    // the chip's two the build agrees with.
    let allele = |out: &mut String, key: &str, allele: &str| {
        if allele == record.ref_allele {
            out.push_str(key);
            out.push_str(allele);
            out.push('*');
        } else {
            text(out, key, allele);
        }
    };
    let int = |out: &mut String, key: &str, value: i32| {
        out.push_str(key);
        push_int(out, i64::from(value));
    };
    allele(out, "ALLELE_A=", &record.allele_a);
    allele(out, ";ALLELE_B=", &record.allele_b);
    int(out, ";AN=", total);
    int(out, ";BEADSET_ID=", record.bead_set_id);
    out.push_str(";GC_SCORE=");
    push_float(out, cluster.total_score);
    text(out, ";ILLUMINA_BUILD=", &record.genome_build);
    text(out, ";ILLUMINA_CHR=", &record.chr);
    int(out, ";ILLUMINA_POS=", record.position);
    text(out, ";ILLUMINA_STRAND=", &record.ilmn_strand);
    let triple = |out: &mut String, key: &str, push: &dyn Fn(&mut String, usize)| {
        for (ordinal, suffix) in GENOTYPE_VALUES.iter().enumerate() {
            for part in [";", key, "_", suffix, "="] {
                out.push_str(part);
            }
            push(out, ordinal);
        }
    };
    triple(out, "N", &|out, n| push_int(out, i64::from(cluster.n[n])));
    text(out, ";PROBE_A=", &record.probe_a);
    text(out, ";PROBE_B=", &record.probe_b);
    // A source with semicolons in it would end the INFO field early, so they become commas and
    // spaces become underscores.
    let source = record.source.replace(';', ",").replace(' ', "_");
    text(out, ";SOURCE=", &source);
    let euclidean = [0, 1, 2].map(|n| {
        polar_to_euclidean(
            cluster.mean_r[n],
            cluster.dev_r[n],
            cluster.mean_theta[n],
            cluster.dev_theta[n],
        )
    });
    for (key, values) in [
        ("devR", cluster.dev_r),
        ("devTHETA", cluster.dev_theta),
        ("devX", euclidean.map(|e| e.dev_x)),
        ("devY", euclidean.map(|e| e.dev_y)),
        ("meanR", cluster.mean_r),
        ("meanTHETA", cluster.mean_theta),
        ("meanX", euclidean.map(|e| e.mean_x)),
        ("meanY", euclidean.map(|e| e.mean_y)),
    ] {
        triple(out, key, &|out, n| push_float(out, values[n]));
    }
    if !record.rs_id.is_empty() {
        text(out, ";refSNP=", &record.rs_id);
    }
}

/// The FORMAT keys a record carries, in the order they are written.
pub const FORMAT: &str = "GT:BAF:IGC:LRR:NORMX:NORMY:R:THETA:X:Y";

/// The sample's column.
fn push_sample(
    out: &mut String,
    record: &ManifestRecord,
    call: &Call,
    transformation: &Transformation,
) {
    let (normalized_x, normalized_y) = normalize(call.raw_x, call.raw_y, transformation);
    let (r, theta) = r_and_theta(normalized_x, normalized_y);
    out.push_str(&genotype_field(record, call));
    for value in [
        call.b_allele_freq,
        call.score,
        call.log_r_ratio,
        normalized_x,
        normalized_y,
        r,
        theta,
    ] {
        out.push(':');
        push_float(out, value);
    }
    for value in [call.raw_x, call.raw_y] {
        out.push(':');
        push_int(out, i64::from(value));
    }
}

/// The filters one record carries.
///
/// The triallelic filter is added when the record is written rather than when it is built, which
/// is why it is decided by the alternates and not by the manifest.
fn filters(record: &ManifestRecord, cluster: &Cluster) -> Vec<&'static str> {
    let mut filters = Vec::new();
    if cluster.total_score == 0.0 {
        filters.push(ZEROED_OUT_ASSAY);
    }
    if record.flag.is_dupe() {
        filters.push(DUPE);
    }
    if alleles_of(record).len() > 2 {
        filters.push(TRIALLELIC);
    }
    filters
}

/// One variant line.
pub fn variant_line(
    record: &ManifestRecord,
    call: &Call,
    cluster: &Cluster,
    transformation: &Transformation,
) -> String {
    let alleles = alleles_of(record);
    let mut line = String::with_capacity(1024);
    line.push_str(&record.b37_chr);
    line.push('\t');
    push_int(&mut line, i64::from(record.b37_pos));
    for column in [record.name.as_str(), alleles[0]] {
        line.push('\t');
        line.push_str(column);
    }
    line.push('\t');
    line.push_str(&alleles[1..].join(","));
    line.push_str("\t.\t");
    let filters = filters(record, cluster);
    line.push_str(if filters.is_empty() { "." } else { "" });
    line.push_str(&filters.join(";"));
    line.push('\t');
    push_info(&mut line, record, call, cluster);
    line.push('\t');
    line.push_str(FORMAT);
    line.push('\t');
    push_sample(&mut line, record, call, transformation);
    line
}

/// Every record of one run, in the order the file writes them.
///
/// A locus the manifest flagged is not written at all; a duplicate is, with a filter. The output
/// is sorted by the TARGET build's coordinates, which is not the order the chip lists its loci in.
pub fn records(
    manifest: &[ManifestRecord],
    calls: &[Call],
    clusters: &[Cluster],
    transformations: &[Transformation],
) -> Vec<String> {
    let mut rows: Vec<(String, i32, String)> = manifest
        .iter()
        .enumerate()
        .filter(|(_, record)| !record.flag.is_fail())
        .map(|(index, record)| {
            (
                record.b37_chr.clone(),
                record.b37_pos,
                variant_line(
                    record,
                    &calls[index],
                    &clusters[index],
                    &transformations[index],
                ),
            )
        })
        .collect();
    rows.sort_by(|left, right| left.0.cmp(&right.0).then(left.1.cmp(&right.1)));
    rows.into_iter().map(|(_, _, line)| line).collect()
}

/// The header lines the command line decides, in the order the file sorts them.
pub fn header_lines(
    analysis_version_number: Option<i32>,
    pipeline_version: Option<&str>,
    sample_alias: &str,
    sample_column: &str,
) -> Vec<String> {
    let mut lines = vec!["##fileformat=VCFv4.2".to_string()];
    let mut declared = Vec::new();
    if let Some(version) = analysis_version_number {
        declared.push(format!("##analysisVersionNumber={version}"));
    }
    if let Some(version) = pipeline_version {
        declared.push(format!("##pipelineVersion={version}"));
    }
    declared.push(format!("##sampleAlias={sample_alias}"));
    declared.sort();
    lines.extend(declared);
    lines.push(format!(
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample_column}"
    ));
    lines
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_float_is_written_as_its_three_decimals_are() {
        let plain = |value: f32| {
            let rounded = round_half_even(f64::from(value) * 1000.0) / 1000.0;
            let text = format!("{rounded:.3}");
            text.trim_end_matches('0').trim_end_matches('.').to_string()
        };
        let mut random = 3u32;
        for n in 0..400_000u32 {
            random = random.wrapping_mul(1664525).wrapping_add(1013904223);
            let value = match n % 4 {
                0 => f32::from_bits(random),
                1 => (random >> 12) as f32 / 1000.0 - 500.0,
                2 => (random >> 16) as f32 / 65536.0,
                _ => ((random >> 24) as f32 - 128.0) / 2000.0,
            };
            if value.is_finite() {
                assert_eq!(format_float_for_vcf(value), plain(value), "{value:e}");
            }
        }
        for (value, text) in [(0.0, "0"), (-0.0, "-0"), (-0.0001, "-0"), (0.0625, "0.062")] {
            assert_eq!(format_float_for_vcf(value), text);
            assert_eq!(plain(value), text);
        }
        assert_eq!(format_float_for_vcf(f32::INFINITY), ".");
    }
}
