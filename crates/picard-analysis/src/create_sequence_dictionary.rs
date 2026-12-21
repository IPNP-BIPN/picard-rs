//! `CreateSequenceDictionary`.
//!
//! Ports `picard.sam.CreateSequenceDictionary.makeSequenceDictionary` at tag 3.4.0, for the default
//! path: read a reference FASTA and write a `.dict` (a headerless SAM header) with one `@SQ` line per
//! contig. Opens the **reference** archetype.
//!
//! Each `@SQ` line carries the contig name (`SN`, the FASTA header up to the first whitespace), its
//! length (`LN`), an `M5` checksum, and the reference URI (`UR`). The `M5` is
//! `SequenceUtil.calculateMD5`: the MD5 of the contig's bases **uppercased**, as lower-case hex. The
//! `UR` is the reference's `file:` URI, which is path-dependent and therefore canonicalized away in
//! comparison; everything else (`@HD VN:1.6`, and each `SN`/`LN`/`M5`) is exact. No `@PG` and no
//! timestamp are written.
//!
//! # The optional attributes, and the order they are written in
//!
//! `makeSequenceRecord` sets `M5`, then `AS` when `GENOME_ASSEMBLY` was given, then `UR`
//! unconditionally, then `SP` when `SPECIES` was given. A `SAMSequenceRecord`'s attributes keep
//! insertion order (htsjdk-rs decision 0009), so that IS the order they appear in, and a port that
//! sorted them or that wrote `AS` after `UR` would produce a different file for the same inputs.
//!
//! `URI` overrides the reference's own `file:` URI when it is given, which is why the `UR` value is
//! a parameter here rather than derived: the tool has an argument for it.
//!
//! `NUM_SEQUENCES` truncates the dictionary to its first N contigs.
//!
//! `TRUNCATE_NAMES_AT_WHITESPACE=false` is answered by the binary before this runs: the whole
//! header becomes the name, and a header with a description in it is an illegal `@SQ` name, so
//! that path either refuses or names every contig exactly as this does. `ALT_NAMES` and the alias
//! handling are a separate surface.

use crate::fasta_records::{each_line, Line};
use htsjdk_bam::fasta::FastaError;
use md5::{Digest, Md5};
use std::io::Read;

/// `CreateSequenceDictionary.makeSequenceDictionary` for a FASTA input. `fasta` is the reference
/// bytes; `reference_uri` is the `UR` value (its `file:` URI).
pub fn create_sequence_dictionary(
    fasta: impl Read,
    reference_uri: &str,
) -> Result<String, FastaError> {
    create_sequence_dictionary_with(fasta, reference_uri, &Options::default())
}

/// `CreateSequenceDictionary`'s optional arguments, defaulting to Picard's defaults.
#[derive(Debug, Clone, Default)]
pub struct Options {
    /// `GENOME_ASSEMBLY`, written as `AS` when present.
    pub genome_assembly: Option<String>,
    /// `SPECIES`, written as `SP` when present.
    pub species: Option<String>,
    /// `NUM_SEQUENCES`: keep only the first N contigs. Picard's default is `Integer.MAX_VALUE`.
    pub num_sequences: Option<usize>,
}

/// `makeSequenceDictionary` with the optional attributes the tool accepts.
pub fn create_sequence_dictionary_with(
    fasta: impl Read,
    reference_uri: &str,
    options: &Options,
) -> Result<String, FastaError> {
    let mut out = String::from("@HD\tVN:1.6\n");
    let keep = options.num_sequences.unwrap_or(usize::MAX);
    // `SamSequenceRecordsIterator.makeSequenceRecord`'s order: M5, then AS when given, then UR,
    // then SP when given. The attributes keep insertion order, so this is the file's.
    let mut rest = String::new();
    if let Some(assembly) = &options.genome_assembly {
        rest.push_str(&format!("\tAS:{assembly}"));
    }
    rest.push_str(&format!("\tUR:{reference_uri}"));
    if let Some(species) = &options.species {
        rest.push_str(&format!("\tSP:{species}"));
    }
    // `SequenceUtil.calculateMD5` as the contig goes by: the MD5 of the bases uppercased, so a
    // soft-masked (lower-case) reference hashes the same as its upper-case form.
    let end = |out: &mut String, digest: &mut Md5, length: usize| {
        out.push_str(&format!("\tLN:{length}\tM5:"));
        for byte in digest.finalize_reset() {
            out.push_str(&format!("{byte:02x}"));
        }
        out.push_str(&rest);
        out.push('\n');
    };
    let (mut digest, mut upper) = (Md5::new(), Vec::new());
    let (mut contigs, mut length) = (0, 0);
    // Every contig is read, as the whole-file parse did, so a bad one past the limit still refuses.
    each_line(fasta, true, |line| {
        match line {
            Line::Name(name) => {
                if (1..=keep).contains(&contigs) {
                    end(&mut out, &mut digest, length);
                }
                contigs += 1;
                length = 0;
                if contigs <= keep {
                    out.push_str(&format!("@SQ\tSN:{name}"));
                }
            }
            Line::Bases(bases, _) if contigs <= keep => {
                length += bases.len();
                upper.clear();
                upper.extend_from_slice(bases);
                upper.make_ascii_uppercase();
                digest.update(&upper);
            }
            Line::Bases(..) => {}
        }
        Ok::<_, FastaError>(())
    })?;
    if (1..=keep).contains(&contigs) {
        end(&mut out, &mut digest, length);
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    const FASTA: &[u8] = b">chr1 desc\nACGTacgtNNNN\nACGT\n>chr2\nTTTTGGGGCCCC\n";

    fn sq(dict: &str, sn: &str) -> String {
        dict.lines()
            .find(|l| l.contains(&format!("SN:{sn}\t")) || l.contains(&format!("SN:{sn}")))
            .unwrap()
            .to_string()
    }

    #[test]
    fn the_header_leads_with_hd_and_no_pg() {
        let dict = create_sequence_dictionary(FASTA, "file:///ref.fasta").unwrap();
        assert!(dict.starts_with("@HD\tVN:1.6\n"));
        assert!(!dict.contains("@PG"));
    }

    #[test]
    fn a_contig_reports_its_name_length_and_uppercased_md5() {
        let dict = create_sequence_dictionary(FASTA, "file:///ref.fasta").unwrap();
        // chr1 = ACGTacgtNNNN + ACGT = 16 bases; the description after the space is dropped from SN.
        let line = sq(&dict, "chr1");
        assert!(line.contains("SN:chr1\t"), "got {line}");
        assert!(line.contains("LN:16\t"), "got {line}");
        // M5 is the MD5 of the uppercased bases ACGTACGTNNNNACGT.
        assert!(
            line.contains("M5:6fe448fd331944d9de0964282ec020dd\t"),
            "got {line}"
        );
        assert!(line.ends_with("UR:file:///ref.fasta"), "got {line}");
    }

    #[test]
    fn the_md5_uppercases_so_soft_masking_does_not_change_it() {
        let dict = |fasta: &[u8]| create_sequence_dictionary(fasta, "u").unwrap();
        assert_eq!(dict(b">c\nacgt\n"), dict(b">c\nACGT\n"));
        assert_ne!(dict(b">c\nacgt\n"), dict(b">c\nACGA\n"));
    }
}
