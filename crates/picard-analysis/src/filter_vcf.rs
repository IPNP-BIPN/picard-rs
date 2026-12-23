//! `FilterVcf`.
//!
//! Ports `picard.vcf.filter.FilterVcf.doWork` and `FilterApplyingVariantIterator` at tag 3.4.0,
//! with the three site filters (`AlleleBalanceFilter`, `FisherStrandFilter`, `QdFilter`) and the
//! two genotype filters (`GenotypeQualityFilter`, `DepthFilter`) it builds.
//!
//! # Every record is rebuilt
//!
//! The iterator replaces each record's filters (`passFilters()` or `filters(set)`, so an input
//! filter such as `q10` is dropped and `.` becomes `PASS`) and rebuilds every genotype with a
//! filter of its own, `PASS` when none fired. A genotype filter set to `PASS` is no filter at all
//! (`GenotypeBuilder.filter` stores null), so a record whose genotypes all pass has no FT key and
//! the column is not written, while one filtered genotype brings FT into every column.
//!
//! # A missing GQ or DP is -1, and -1 is below a threshold of 0
//!
//! `Genotype.getGQ()` and `getDP()` return -1 when the field is absent, and the filters compare
//! with `<`, so at the default thresholds of 0 a genotype without GQ is `LowGQ` and one without DP
//! is `LowDP`. A no-call usually has neither and is filtered twice.

use crate::vcf_io::{cut, fields};
use htsjdk_vcf::header::{Cardinality, HeaderLine, LineType, VcfHeader};
use htsjdk_vcf::variant::{Genotype, Value, VariantContext};

/// The thresholds `FilterVcf` passes to its filters.
#[derive(Debug, Clone, Copy)]
pub struct Thresholds {
    pub min_ab: f64,
    pub min_dp: i32,
    pub min_gq: i32,
    pub max_fs: f64,
    pub min_qd: f64,
}

impl Default for Thresholds {
    fn default() -> Self {
        Self {
            min_ab: 0.0,
            min_dp: 0,
            min_gq: 0,
            max_fs: f64::MAX,
            min_qd: 0.0,
        }
    }
}

/// `CommonInfo.getAttributeAsDouble`: the default when absent, the number as it is, a string
/// parsed. `None` stands for the `NumberFormatException` a string that is not a number throws.
fn attribute_as_double(vc: &VariantContext, key: &str, default: f64) -> Option<f64> {
    match vc.attributes.iter().find(|(k, _)| k == key).map(|(_, v)| v) {
        None => Some(default),
        Some(Value::Double(d)) => Some(*d),
        Some(Value::Int(i)) => Some(*i as f64),
        Some(Value::Str(s)) => s.trim().parse::<f64>().ok(),
        Some(_) => None,
    }
}

/// What the filters read of a genotype.
#[derive(Default)]
struct Call {
    /// Each allele's place among the record's, a no-call being [`NO_CALL`].
    alleles: Vec<usize>,
    ad: Option<Vec<i32>>,
    dp: i32,
    gq: i32,
}

const NO_CALL: usize = usize::MAX;

impl Call {
    fn of(genotype: &Genotype, vc: &VariantContext) -> Call {
        let place = |allele| vc.alleles.iter().position(|a| a == allele);
        Call {
            alleles: genotype
                .alleles
                .iter()
                .map(|allele| place(allele).unwrap_or(NO_CALL))
                .collect(),
            ad: genotype.ad.clone(),
            dp: genotype.dp.unwrap_or(-1),
            gq: genotype.gq.unwrap_or(-1),
        }
    }

    /// `isHet()`: called throughout, and not one allele throughout.
    fn is_het(&self) -> bool {
        !self.alleles.contains(&NO_CALL) && self.alleles.iter().any(|a| *a != self.alleles[0])
    }

    /// `isCalled() && !isHomRef()`: some allele is called, and not every one is the reference.
    fn is_variant(&self) -> bool {
        self.alleles.iter().any(|a| *a != NO_CALL) && self.alleles.iter().any(|a| *a != 0)
    }

    /// `GenotypeBuilder.filters(List)`: one filter as it is, several sorted and joined.
    fn filter(&self, t: &Thresholds) -> Option<&'static str> {
        match (self.gq < t.min_gq, self.dp < t.min_dp) {
            (true, true) => Some("LowDP;LowGQ"),
            (true, false) => Some("LowGQ"),
            (false, true) => Some("LowDP"),
            (false, false) => None,
        }
    }
}

/// `AlleleBalanceFilter.filter`: per het allele pair, the smaller AD share over the pair's total.
fn is_unbalanced(calls: &[Call], min_ab: f64) -> bool {
    // `HashMap<List<Allele>, Counts>`, visited in an order that cannot matter: any pair below the
    // limit filters the site.
    let mut counts: Vec<(&[usize], i64, i64)> = Vec::new();
    for call in calls.iter().filter(|call| call.is_het()) {
        let Some(ad) = &call.ad else { continue };
        let at = match counts.iter().position(|(key, _, _)| *key == call.alleles) {
            Some(at) => at,
            None => {
                counts.push((&call.alleles, 0, 0));
                counts.len() - 1
            }
        };
        let depth = |allele: usize| i64::from(ad.get(allele).copied().unwrap_or(0));
        counts[at].1 += depth(call.alleles[0]);
        counts[at].2 += depth(call.alleles[1]);
    }
    counts.iter().any(|&(_, one, two)| {
        let total = one + two;
        total > 0 && (one.min(two) as f64 / total as f64) < min_ab
    })
}

/// The site's filters, sorted, `fs` and `qd` being `None` for a value that is not a number.
fn site_filters(
    calls: &[Call],
    fs: Option<f64>,
    qd: Option<f64>,
    t: &Thresholds,
) -> Result<Vec<&'static str>, String> {
    let mut site = Vec::new();
    let mut variants = calls.iter().filter(|call| call.is_variant()).peekable();
    if variants.peek().is_some() && variants.all(|call| call.filter(t).is_some()) {
        site.push("AllGtsFiltered");
    }
    if is_unbalanced(calls, t.min_ab) {
        site.push("AlleleBalance");
    }
    let fs = fs.ok_or("FS is not a number")?;
    let qd = qd.ok_or("QD is not a number")?;
    if qd >= 0.0 && qd < t.min_qd {
        site.push("LowQD");
    }
    if fs > t.max_fs {
        site.push("StrandBias");
    }
    site.sort_unstable();
    Ok(site)
}

/// `FilterApplyingVariantIterator.next`, with the filters `FilterVcf` builds.
pub fn filter_record(vc: &mut VariantContext, t: &Thresholds) -> Result<(), String> {
    let calls: Vec<Call> = vc.genotypes.iter().map(|g| Call::of(g, vc)).collect();
    let fs = attribute_as_double(vc, "FS", 0.0);
    let qd = attribute_as_double(vc, "QD", -1.0);
    let site = site_filters(&calls, fs, qd, t)?;
    for (genotype, call) in vc.genotypes.iter_mut().zip(&calls) {
        genotype.filters = call.filter(t).map(str::to_string);
    }
    vc.filters = Some(site.into_iter().map(str::to_string).collect());
    Ok(())
}

/// [`filter_record`] on a record's [`Record::raw`](crate::vcf_io::Record::raw) line, whose text is
/// what the encoder writes: the line it would write for the record filtered.
pub fn filter_line(line: &str, t: &Thresholds) -> Result<String, String> {
    let mut columns = fields(line, b'\t');
    let mut out = String::with_capacity(line.len() + 32);
    for column in columns.by_ref().take(6) {
        out.push_str(column);
        out.push('\t');
    }
    let info = columns.nth(1).unwrap_or(".");
    let number = |key: &str, default: f64| {
        let value = fields(info, b';').find_map(|field| match cut(field, b'=') {
            Some((k, value)) => (k == key).then_some(Some(value)),
            None => (field == key).then_some(None),
        });
        match value {
            None => Some(default),
            Some(value) => value?.trim().parse::<f64>().ok(),
        }
    };
    let format = columns.next();
    let place = |key: &str| fields(format?, b':').position(|k| k == key);
    let (ad, dp, gq) = (place("AD"), place("DP"), place("GQ"));
    let samples: Vec<&str> = columns.collect();
    // The values are known to be numbers, or `.` for none.
    let whole = |value: Option<&&str>| value.and_then(|v| v.parse().ok()).unwrap_or(-1);
    let mut values: Vec<&str> = Vec::new();
    let calls: Vec<Call> = samples
        .iter()
        .map(|sample| {
            values.clear();
            values.extend(fields(sample, b':'));
            Call {
                alleles: values[0]
                    .split(['/', '|'])
                    .map(|allele| allele.parse().unwrap_or(NO_CALL))
                    .collect(),
                ad: ad.and_then(|at| values.get(at)).and_then(|depths| {
                    let depths = fields(depths, b',').map(|depth| depth.parse().ok());
                    depths.collect()
                }),
                dp: whole(dp.and_then(|at| values.get(at))),
                gq: whole(gq.and_then(|at| values.get(at))),
            }
        })
        .collect();
    let site = site_filters(&calls, number("FS", 0.0), number("QD", -1.0), t)?;
    if site.is_empty() {
        out.push_str("PASS");
    }
    for (i, filter) in site.iter().enumerate() {
        if i > 0 {
            out.push(';');
        }
        out.push_str(filter);
    }
    out.push('\t');
    out.push_str(info);
    let Some(format) = format else {
        return Ok(out);
    };
    if calls.iter().all(|call| call.filter(t).is_none()) {
        for column in std::iter::once(&format).chain(&samples) {
            out.push('\t');
            out.push_str(column);
        }
        return Ok(out);
    }
    // FT goes where it sorts among the keys after GT. A sample's values end at its last known
    // one, so one that stops short of FT is filled up to it.
    let at = 1 + fields(format, b':')
        .skip(1)
        .take_while(|key| *key < "FT")
        .count();
    let filters = calls.iter().map(|call| call.filter(t).unwrap_or("PASS"));
    for (column, filter) in std::iter::once(&format)
        .chain(&samples)
        .zip(std::iter::once("FT").chain(filters))
    {
        out.push('\t');
        let mut values = fields(column, b':');
        for i in 0..at {
            if i > 0 {
                out.push(':');
            }
            out.push_str(values.next().unwrap_or("."));
        }
        out.push(':');
        out.push_str(filter);
        for value in values {
            out.push(':');
            out.push_str(value);
        }
    }
    Ok(out)
}

/// `VCFHeader.addMetaDataLine` for each line `FilterVcf` adds: a line whose key and ID the header
/// already has is not added again, so an input's own `FT` description is the one written.
pub fn add_header_lines(header: &mut VcfHeader) {
    let filters = [
        (
            "AllGtsFiltered",
            "Site filtered out because all genotypes are filtered out.",
        ),
        (
            "AlleleBalance",
            "Heterozygote allele balance below required threshold.",
        ),
        (
            "StrandBias",
            "Site exhibits excessive allele/strand correlation.",
        ),
        ("LowQD", "Site exhibits QD value below a hard limit."),
    ];
    let has_format_ft = header.lines.iter().any(
        |line| matches!(line, HeaderLine::Compound { key, id, .. } if key == "FORMAT" && id == "FT"),
    );
    if !has_format_ft {
        header.lines.push(HeaderLine::format(
            "FT",
            Cardinality::Unbounded,
            LineType::String,
            "Genotype filters.",
        ));
    }
    for (id, description) in filters {
        let present = header
            .lines
            .iter()
            .any(|line| matches!(line, HeaderLine::Filter { id: have, .. } if have == id));
        if !present {
            header.lines.push(HeaderLine::filter(id, description));
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::vcf_io::{raw_record, read_lazy, write_records, RawTypes};

    #[test]
    fn a_line_is_filtered_as_its_record_is() {
        let formats: String = ["GT", "AB", "AD", "DP", "GQ", "PL"]
            .map(|id| format!("##FORMAT=<ID={id},Number=.,Type=String,Description=\"x\">\n"))
            .concat();
        let infos: String = ["FS", "QD"]
            .map(|id| format!("##INFO=<ID={id},Number=1,Type=Float,Description=\"x\">\n"))
            .concat();
        let lines = [
            "50\t.\tFS=1.5;QD=30\tGT:AD:DP:GQ\t0/1:10,10:20:50\t0/0:20,0:20:60",
            "50\tLowQD\tQD=1\tGT:AD:DP:GQ:PL\t0/1:10,10:20:5:1,0,2\t0/0:20,0:2:3:0,1,2",
            "50\tPASS\tFS=99\tGT:AB:DP\t0/1:0.5:3\t0/1",
            ".\t.\t.\tGT:AD\t0/1:1,19\t1/0:19,1",
            ".\t.\t.\tGT:AD:DP:GQ\t1/2:1,9,1:20:50\t1|2:0,1,9:.:50",
            ".\t.\t.\tGT:DP:GQ\t./.\t0/.:30:30",
            ".\t.\t.\tGT:DP:GQ\t1:9:9\t0/0/1:30:30",
            ".\t.\tFS=x\tGT:DP:GQ\t0/1:9:9\t0/1:30:30",
        ];
        let text = format!(
            "##fileformat=VCFv4.2\n{formats}{infos}##contig=<ID=chr1,length=2000>\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tb\ta\n{}",
            lines
                .map(|line| format!("chr1\t9\t.\tA\tC,G\t{line}\n"))
                .concat()
        );
        let vcf = read_lazy(&text).unwrap();
        let mut header = vcf.file.header.clone();
        add_header_lines(&mut header);
        let head = header.write().len();
        let types = RawTypes::new(&vcf.file.header, &header, true).unwrap();
        for t in [
            Thresholds::default(),
            Thresholds {
                min_ab: 0.2,
                min_dp: 10,
                min_gq: 20,
                max_fs: 60.0,
                min_qd: 2.0,
            },
        ] {
            let body = text.lines().filter(|line| !line.starts_with('#'));
            for (record, line) in vcf.records.iter().zip(body) {
                let mut record = record.clone();
                record.decode();
                let filtered = filter_record(&mut record.variant, &t)
                    .map(|()| write_records(&header, &[record]).unwrap()[head..].to_string());
                let raw = raw_record(line, &vcf.file.header, &types).expect(line);
                let raw = filter_line(&raw.raw.unwrap(), &t).map(|line| line + "\n");
                assert_eq!(raw, filtered, "{line}");
            }
        }
    }
}
