//! `CombineGenotypingArrayVcfs` as a runnable binary: the covering array's port side.
//!
//! Ports `picard.arrays.CombineGenotypingArrayVcfs.doWork` and `merge` at tag 3.4.0. The checks
//! a step makes are `picard_analysis::combine_genotyping_array_vcfs`; this is the lockstep walk,
//! the merged header and the merged record.
//!
//! The headers are merged by `smartMergeHeaders`, the first line of a key winning, and every line
//! naming one sample's run is dropped: the list is 3.4.0's, which adds the control intensities,
//! the dates, the scanner, the sample alias and `fileDate` to the older one. A record's counts are
//! recomputed over the merged genotypes; its other attributes are the first file's.

use htsjdk_vcf::chromosome_counts::calculate_chromosome_counts;
use htsjdk_vcf::encoder::MissingFields;
use htsjdk_vcf::header::{HeaderLine, VcfHeader};
use htsjdk_vcf::merge::{smart_merge_headers, Source};
use htsjdk_vcf::variant::{Value, VariantContext};
use picard_analysis::combine_genotyping_array_vcfs::{
    attribute_must_agree, check_attributes, check_step, sample_list, Refusal, Site, DEPTH_KEY,
};
use picard_analysis::fingerprint::reference_path;
use picard_analysis::metrics_cli::{thrown, Args};
use picard_analysis::vcf_io::{
    allele_indices, chromosome_counts, cut, die, fields, header_dictionary, is_compressed_vcf,
    raw_columns, unroll_paths, with_info, Record, VcfReader, VcfWriter, VCF_LIST,
};

/// `sampleSpecificHeaders` at 3.4.0.
const SAMPLE_SPECIFIC: &[&str] = &[
    "pipelineVersion",
    "analysisVersionNumber",
    "autocallDate",
    "autocallGender",
    "chipWellBarcode",
    "expectedGender",
    "fingerprintGender",
    "gtcCallRate",
    "imagingDate",
    "p95Green",
    "p95Red",
    "sampleAlias",
    "scannerName",
    "Biotin(Bgnd)",
    "Biotin(High)",
    "DNP(Bgnd)",
    "DNP(High)",
    "Extension(A)",
    "Extension(C)",
    "Extension(G)",
    "Extension(T)",
    "Hyb(High)",
    "Hyb(Low)",
    "Hyb(Medium)",
    "NP(A)",
    "NP(C)",
    "NP(G)",
    "NP(T)",
    "NSB(Bgnd)Blue",
    "NSB(Bgnd)Green",
    "NSB(Bgnd)Purple",
    "NSB(Bgnd)Red",
    "Restore",
    "String(MM)",
    "String(PM)",
    "TargetRemoval",
    "fileDate",
];

fn text(value: &Value) -> String {
    match value {
        Value::Str(s) => s.clone(),
        Value::Int(i) => i.to_string(),
        Value::Double(d) => d.to_string(),
        Value::Bool(b) => b.to_string(),
        Value::List(l) => l.iter().map(text).collect::<Vec<_>>().join(","),
        Value::Missing => ".".to_string(),
    }
}

fn site(vc: &VariantContext) -> Site {
    Site {
        contig: vc.contig.clone(),
        start: vc.start,
        id: vc.id.clone(),
        reference: vc.alleles[0].display_string(),
        alternates: vc.alleles[1..].iter().map(|a| a.display_string()).collect(),
        attributes: vc
            .attributes
            .iter()
            .map(|(k, v)| (k.clone(), text(v)))
            .collect(),
    }
}

fn refuse(r: &Refusal) -> String {
    format!("{}: {}", r.class(), r.message())
}

/// Whether `other` is plainly at the site of `first` with the same attributes, which the checks of
/// the two [`Site`]s then have nothing to say against.
fn agrees(first: &VariantContext, other: &VariantContext) -> bool {
    /// Whether two values are one text; `false` where only their texts can tell.
    fn same(a: &Value, b: &Value) -> bool {
        match (a, b) {
            (Value::List(a), Value::List(b)) => {
                a.len() == b.len() && a.iter().zip(b).all(|(a, b)| same(a, b))
            }
            (Value::Double(_), _) => false,
            _ => a == b,
        }
    }
    let attributes = |(first, other): (&(String, Value), &(String, Value))| {
        first.0 == other.0
            && (same(&first.1, &other.1) || !attribute_must_agree(&first.0))
            && first.0 != DEPTH_KEY
    };
    first.start == other.start
        && first.contig == other.contig
        && first.id == other.id
        && first.alleles == other.alleles
        && first.attributes.len() == other.attributes.len()
        && (first.attributes.iter().zip(&other.attributes)).all(attributes)
}

/// The line [`merge`]'s record is written as, off the inputs' own lines where they plainly agree;
/// `None` where only the records can tell. `order` has each output sample's input, and its place
/// among that input's samples.
fn merged_line(step: &[Record], order: &[(usize, usize)]) -> Option<String> {
    let lines: Vec<([&str; 9], Vec<&str>)> = (step.iter())
        .map(|record| {
            let (columns, samples) = raw_columns(record.raw.as_deref()?)?;
            Some((columns, fields(samples, b'\t').collect()))
        })
        .collect::<Option<_>>()?;
    let [contig, start, id, reference, alternates, .., info, format] = lines[0].0;
    fn key(field: &str) -> &str {
        cut(field, b'=').map_or(field, |(key, _)| key)
    }
    let agree = |other: &[&str; 9]| {
        other[..5] == [contig, start, id, reference, alternates]
            && other[8] == format
            && fields(info, b';').count() == fields(other[7], b';').count()
            && fields(info, b';')
                .zip(fields(other[7], b';'))
                .all(|(first, second)| {
                    key(first) == key(second)
                        && key(first) != DEPTH_KEY
                        && (first == second || !attribute_must_agree(key(first)))
                })
    };
    if alternates == "." || !lines.iter().all(|(columns, _)| agree(columns)) {
        return None;
    }
    let mut qualities = lines.iter().map(|(columns, _)| columns[5]);
    let quality = qualities.find(|quality| *quality != ".").unwrap_or(".");
    let applied: Vec<&str> = (lines.iter().map(|(columns, _)| columns[6]))
        .filter(|filter| *filter != ".")
        .collect();
    let mut filters: Vec<&str> = (applied.iter().flat_map(|filter| filter.split(';')))
        .filter(|filter| *filter != "PASS")
        .collect();
    filters.sort_unstable();
    filters.dedup();
    let filter = match (applied.is_empty(), filters.is_empty()) {
        (true, _) => ".".to_string(),
        (false, true) => "PASS".to_string(),
        (false, false) => filters.join(";"),
    };
    let samples = order.iter().map(|&(file, at)| lines[file].1[at]);
    let genotypes = samples
        .clone()
        .map(|sample| cut(sample, b':').map_or(sample, |(gt, _)| gt));
    let counts = chromosome_counts(
        step[0].variant.alleles.len() - 1,
        genotypes.flat_map(allele_indices).flatten(),
    );
    let info = with_info(info, &counts);
    let mut line = [
        contig, start, id, reference, alternates, quality, &filter, &info, format,
    ]
    .join("\t");
    for sample in samples {
        line.push('\t');
        line.push_str(sample);
    }
    Some(line)
}

/// `merge`.
fn merge(step: Vec<Record>) -> Result<VariantContext, String> {
    let mut step: Vec<VariantContext> = step.into_iter().map(|record| record.variant).collect();
    let mut genotypes = Vec::new();
    let mut filters: Vec<String> = Vec::new();
    let mut applied = false;
    let mut log10 = None;
    for at in 0..step.len() {
        let sites = (!agrees(&step[0], &step[at])).then(|| (site(&step[0]), site(&step[at])));
        if let Some((first, other)) = &sites {
            check_step(first, other).map_err(|r| refuse(&r))?;
        }
        genotypes.extend(std::mem::take(&mut step[at].genotypes));
        let vc = &step[at];
        if log10.is_none() && vc.has_log10_p_error() {
            log10 = Some(vc.log10_p_error);
        }
        if let Some(f) = &vc.filters {
            applied = true;
            for name in f {
                if !filters.contains(name) {
                    filters.push(name.clone());
                }
            }
        }
        if let Some((first, other)) = &sites {
            check_attributes(first, other).map_err(|r| refuse(&r))?;
        }
    }
    let mut out = step.swap_remove(0);
    out.genotypes = genotypes.into();
    out.log10_p_error = log10.unwrap_or(out.log10_p_error);
    filters.sort();
    out.filters = if applied { Some(filters) } else { None };
    let counts = calculate_chromosome_counts(&out, false, &[]);
    for (key, value) in counts.attributes() {
        match out.attributes.iter_mut().find(|(k, _)| *k == key) {
            Some(slot) => slot.1 = value,
            None => out.attributes.push((key, value)),
        }
    }
    out.attributes.sort_by(|a, b| a.0.cmp(&b.0));
    Ok(out)
}

fn main() {
    picard_analysis::argument_check::check("CombineGenotypingArrayVcfs");
    picard_analysis::output::install();
    let args = Args::from_env(&[("I", "INPUT"), ("O", "OUTPUT")]);
    let inputs =
        unroll_paths(&args.collection("INPUT", &[]), &VCF_LIST).unwrap_or_else(|e| thrown(&e));
    let output = args.required("OUTPUT");
    // The constructor sets `CREATE_INDEX = true`, so that is the default here.
    let create_index = args.bool("CREATE_INDEX", true);
    let mut files: Vec<VcfReader> = Vec::with_capacity(inputs.len());
    for path in &inputs {
        let file = VcfReader::open(path).unwrap_or_else(|e| die(&e));
        files.push(file);
    }
    let dictionary = files
        .first()
        .and_then(|f| header_dictionary(&f.file.header));
    let named: Vec<(String, Vec<String>)> = inputs
        .iter()
        .zip(&files)
        .map(|(p, f)| (reference_path(p), f.file.header.samples.clone()))
        .collect();
    let samples = sample_list(&named).unwrap_or_else(|r| die(&refuse(&r)));
    if create_index && dictionary.is_none() {
        die(&refuse(&Refusal::NoSequenceDictionary));
    }
    // `CREATE_INDEX=false` adds nothing, but the builder's default options already hold
    // `INDEX_ON_THE_FLY`, so `build()` still asks for the dictionary and the `.vcf` is indexed.
    let lower = output.to_ascii_lowercase();
    let plain = ![".gz", ".bgz", ".bcf"]
        .iter()
        .any(|ext| lower.ends_with(ext));
    if dictionary.is_none() && plain {
        die("java.lang.IllegalArgumentException: A reference dictionary is required for creating Tribble indices on the fly");
    }
    let sources: Vec<Source> = files
        .iter()
        .map(|f| Source {
            header: &f.file.header,
            version: Some("VCFv4.2"),
        })
        .collect();
    let merged = smart_merge_headers(&sources, false);
    let (mut lines, _) = merged.unwrap_or_else(|e| die(&format!("{}: {}", e.class(), e.message())));
    lines.retain(|l| match l {
        HeaderLine::Unstructured { key, .. } | HeaderLine::Structured { key, .. } => {
            !SAMPLE_SPECIFIC.contains(&key.as_str())
        }
        _ => true,
    });
    // `new VCFHeader(lines, samples)` puts the lines in a `TreeSet`, where two contig lines compare
    // by their index alone: a second file's contig at an index the first file's already holds is
    // equal to it, and is dropped.
    let mut indices: Vec<i32> = Vec::new();
    lines.retain(|l| match l {
        HeaderLine::Contig { index, .. } => {
            if indices.contains(index) {
                false
            } else {
                indices.push(*index);
                true
            }
        }
        _ => true,
    });
    let header = VcfHeader { lines, samples };

    // `DEFAULT_OPTIONS` already holds `INDEX_ON_THE_FLY`, so a `.vcf` and a `.vcf.gz` are indexed
    // whatever `CREATE_INDEX` says, the `.vcf.gz` with or without a dictionary.
    let index = if is_compressed_vcf(&output) {
        Some(dictionary.as_deref().unwrap_or_default())
    } else if plain || create_index {
        dictionary.as_deref()
    } else {
        None
    };
    // The whole walk is written before its own failure is thrown, and a write failure wins.
    let written = |error| format!("htsjdk.samtools.SAMException: {error}");
    let mut writer = VcfWriter::create(&output, &header, index, MissingFields::default())
        .unwrap_or_else(|e| die(&written(e)));
    // Lines are merged as text where the output is, and has the counts' ids.
    let mut order = Vec::new();
    let counted = ["AC", "AF", "AN"].iter().all(|id| header.has_info_line(id));
    if counted && !lower.ends_with(".bcf") {
        for file in &mut files {
            let samples = file.file.header.samples.clone();
            file.raw_lines(&VcfHeader {
                lines: header.lines.clone(),
                samples,
            });
        }
        let place = |name: &String| {
            let places = files.iter().map(|file| {
                let samples = &file.file.header.samples;
                samples.iter().position(|sample| sample == name)
            });
            places.enumerate().find_map(|(file, at)| Some((file, at?)))
        };
        order = header.samples.iter().filter_map(place).collect();
    }
    // The inputs are read in step, a record from each in turn, and whatever throws inside the
    // writer's try-with-resources is thrown after the writer is closed.
    let mut failure: Option<String> = None;
    'records: loop {
        let mut current: Vec<Option<Record>> = Vec::with_capacity(files.len());
        for file in files.iter_mut() {
            match file.try_next() {
                Some(Err(e)) => {
                    failure = Some(e);
                    break 'records;
                }
                record => current.push(record.map(|r| r.expect("not an error"))),
            }
        }
        let closed = current.iter().filter(|c| c.is_none()).count();
        if closed > 0 {
            if closed != files.len() {
                failure = Some(refuse(&Refusal::VariantCount));
            }
            break;
        }
        let mut step: Vec<Record> = current.into_iter().flatten().collect();
        let line = merged_line(&step, &order);
        let merged = if line.is_some() {
            Ok(step.swap_remove(0).variant)
        } else {
            let decoded = step.into_iter().zip(&files);
            merge(decoded.map(|(record, file)| file.decoded(record)).collect())
        };
        match merged {
            Ok(vc) => {
                let record = Record {
                    variant: vc,
                    lazy_genotypes: None,
                    fully_decoded: false,
                    raw: line,
                    calls: None,
                };
                if let Err(e) = writer.add(&record) {
                    failure = Some(written(e));
                    break;
                }
            }
            Err(e) => {
                failure = Some(e);
                break;
            }
        }
    }
    // A close that fails after the body threw is suppressed by the body's exception.
    let finished = writer.finish();
    if let Some(e) = failure {
        die(&e);
    }
    if let Err(e) = finished {
        die(&written(e));
    }
}
