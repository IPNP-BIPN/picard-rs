//! `VcfToAdpc` as a runnable binary: the covering array's port side.
//!
//! Ports `picard.arrays.VcfToAdpc.doWork` at tag 3.4.0. The record layout is
//! `picard_analysis::vcf_to_adpc`; this reads each sample of each VCF in turn.
//!
//! Every failure inside the run is caught, logged as the exception's `toString` and answered with
//! exit code 1, and the `.adpc.bin` keeps whatever records were written before it: the writer is
//! closed on the way out. Each sample's records go to it once that sample is read, so one sample
//! is in memory at a time. The samples and markers files are written only at the end.

use htsjdk_vcf::allele::Allele;
use htsjdk_vcf::variant::Value;
use picard_analysis::fingerprint::reference_path;
use picard_analysis::metrics_cli::Args;
use picard_analysis::vcf_io::{self, allele_indices, log_error, unroll_paths, VcfReader, VCF_LIST};
use picard_analysis::vcf_to_adpc::{
    illumina_genotype, markers_file, samples_file, write_record, IlluminaGenotype, Record, HEADER,
};
use std::borrow::Cow;
use std::io::Write;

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

/// `Float.parseFloat`, with the exception it throws.
fn float(s: &str) -> Result<f32, String> {
    s.trim()
        .parse()
        .map_err(|_| format!("java.lang.NumberFormatException: For input string: \"{s}\""))
}

/// One sample of `path`'s records, each through a fresh iterator as `vcfFileReader.iterator()` is,
/// written to `out` once the pass is over: a read failure leaves none of them, as the whole-file
/// read did, and so does a refusal the rest of the file outranks.
fn sample_records(path: &str, n: usize, out: &mut impl Write) -> Result<usize, String> {
    let mut vcf = VcfReader::open(path)?;
    vcf.raw_calls();
    let mut records = Vec::new();
    let mut count = 0;
    while let Some(record) = vcf.try_next() {
        let record = record?;
        if let Err(refused) = sample_record(&record, n, &mut records) {
            return Err(vcf.check().err().unwrap_or(refused));
        }
        count += 1;
    }
    out.write_all(&records).map_err(|e| e.to_string())?;
    Ok(count)
}

fn sample_record(read: &vcf_io::Record, n: usize, out: &mut Vec<u8>) -> Result<(), String> {
    let ctx = &read.variant;
    let raw = read.calls();
    let info = |key: &str| -> Result<Cow<str>, String> {
        let found = match &raw {
            Some(raw) => raw.info(key).map(Cow::Borrowed),
            None => (ctx.attributes.iter().find(|(k, _)| k == key)).map(|(_, v)| text(v).into()),
        };
        found.ok_or_else(|| {
            format!("picard.PicardException: Unable to find attribute {key} in VCF.  Is this an Arrays VCF file?")
        })
    };
    let gc = float(&info("GC_SCORE")?)?;
    let raw = raw.map(|raw| raw.samples().nth(n).expect("a column per sample"));
    let format = |key: &str| -> Option<Cow<str>> {
        match raw {
            Some(raw) => (raw.fields().find(|(k, _)| *k == key)).map(|(_, value)| value.into()),
            None => ctx.genotypes[n].get(key).map(|value| text(value).into()),
        }
    };
    // Called, as a genotype is with one allele that is.
    let called: Option<Vec<Allele>> = match raw {
        Some(_) => {
            let gt = format("GT").unwrap_or_default();
            let alleles = allele_indices(&gt).map(|at| match at {
                Some(at) => ctx.alleles[at].clone(),
                None => Allele::no_call(),
            });
            Some(alleles.collect()).filter(|all: &Vec<_>| all.iter().any(|a| !a.is_no_call()))
        }
        None => Some(&ctx.genotypes[n])
            .filter(|genotype| genotype.is_called())
            .map(|genotype| genotype.alleles.clone()),
    };
    let genotype = if let Some(alleles) = called {
        let a = info("ALLELE_A")?;
        let b = info("ALLELE_B")?;
        if alleles.len() != 2 {
            return Err(format!("picard.PicardException: Unexpected number of called alleles in variant context {} found alleles", ctx.contig));
        }
        let first = alleles[0].base_string();
        let second = alleles[1].base_string();
        illumina_genotype(Some((&first, &second)), &a, &b).ok_or_else(|| {
            "picard.PicardException: Error matching called alleles to Illumina alleles.".to_string()
        })?
    } else {
        IlluminaGenotype::Nn
    };
    let unsigned = |key: &str| -> Result<u16, String> {
        let v = format(key).ok_or_else(|| format!("picard.PicardException: Unable to find attribute {key} in VCF Genotype field.  Is this an Arrays VCF file?"))?;
        let n: i32 = v
            .trim()
            .parse()
            .map_err(|_| format!("java.lang.NumberFormatException: For input string: \"{v}\""))?;
        if n < 0 {
            return Err(format!("picard.PicardException: Value for key {key} ({n}) is <= 0!  Invalid value for unsigned int"));
        }
        Ok(n.min(65535) as u16)
    };
    let optional = |key: &str| -> Result<f32, String> {
        match format(key) {
            Some(v) if v != "?" => float(&v),
            _ => Ok(f32::NAN),
        }
    };
    let rec = Record {
        a_intensity: unsigned("X")?,
        b_intensity: unsigned("Y")?,
        a_normalized: optional("NORMX")?,
        b_normalized: optional("NORMY")?,
        gc_score: gc,
        genotype,
    };
    out.extend(write_record(&rec));
    Ok(())
}

fn run(vcfs: &[String], out: &mut impl Write) -> Result<(Vec<String>, usize), String> {
    let mut samples: Vec<String> = Vec::new();
    let mut loci: Option<usize> = None;
    for path in vcfs {
        let names = VcfReader::open(path)?.file.header.samples;
        for (n, sample) in names.into_iter().enumerate() {
            samples.push(sample);
            let count = sample_records(path, n, out)?;
            if count == 0 {
                return Err(format!(
                    "picard.PicardException: Found no records in VCF' {}'",
                    reference_path(path)
                ));
            }
            match loci {
                None => loci = Some(count),
                Some(l) if l != count => {
                    return Err(
                        "picard.PicardException: VCFs have differing number of loci".to_string()
                    )
                }
                _ => {}
            }
        }
    }
    Ok((samples, loci.unwrap_or(0)))
}

fn main() {
    picard_analysis::argument_check::check("VcfToAdpc");
    picard_analysis::output::install();
    let args = Args::from_env(&[("O", "OUTPUT")]);
    let vcfs = unroll_paths(&args.collection("VCF", &[]), &VCF_LIST).unwrap_or_default();
    let output = args.required("OUTPUT");
    let samples_path = args.required("SAMPLES_FILE");
    let markers_path = args.required("NUM_MARKERS_FILE");
    let result = std::fs::File::create(&output)
        .map_err(|e| e.to_string())
        .and_then(|file| {
            let mut out = std::io::BufWriter::new(file);
            out.write_all(HEADER).map_err(|e| e.to_string())?;
            let result = run(&vcfs, &mut out);
            let written = out.flush();
            let result = result?;
            written.map_err(|e| e.to_string())?;
            Ok(result)
        });
    let result = result.and_then(|(samples, loci)| {
        let names: Vec<&str> = samples.iter().map(String::as_str).collect();
        std::fs::write(&samples_path, samples_file(&names)).map_err(|e| e.to_string())?;
        std::fs::write(&markers_path, markers_file(loci)).map_err(|e| e.to_string())
    });
    match result {
        Ok(()) => {}
        Err(e) => {
            log_error("VcfToAdpc", &e);
            std::process::exit(1);
        }
    }
}
