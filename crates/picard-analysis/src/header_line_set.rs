//! The order a `HashSet<VCFHeaderLine>` gives the lines of a header in, for the tools that gather
//! one's lines in such a set.
//!
//! `VCFHeader` keeps the lines in the order it is given them, and that shows in its contigs: they
//! make its dictionary in that order, and of two that lie at one index the writer, which sorts
//! them, keeps the first. Every other line is written by its text whatever came first.
//!
//! A contig hashes its own text and index. The other lines hash the identity of an enum too, which
//! is another number in each JVM, so here theirs only has to be spread as well as it is there.
//!
//! Ported from `htsjdk.variant.vcf.VCFHeaderLine`, `VCFSimpleHeaderLine` and `VCFContigHeaderLine`
//! in htsjdk 5.0.0: their `hashCode`.

use std::collections::HashSet;

use htsjdk_vcf::header::HeaderLine;

use crate::java_hash_map::string_hash_code;
use crate::java_hash_table::order_of_puts;

/// `VCFContigHeaderLine.hashCode`.
fn contig_hash_code(index: i32, fields: &[(String, String)]) -> i32 {
    let name = fields.iter().find(|(key, _)| key == "ID");
    let generic_fields = fields.iter().fold(0i32, |sum, (key, value)| {
        sum.wrapping_add(string_hash_code(key) ^ string_hash_code(value))
    });
    // The line's own value is empty, and its hash code zero.
    [
        0,
        name.map_or(0, |(_, name)| string_hash_code(name)),
        generic_fields,
        index,
    ]
    .into_iter()
    .fold(string_hash_code("contig"), |hash, part| {
        hash.wrapping_mul(31).wrapping_add(part)
    })
}

/// The lines, less those already there, in the order the set gives them back. The first
/// `made_from` of them are the collection it is made from, which its table is sized for, and it
/// holds the version line that `getMetaDataInInputOrder` begins with.
pub fn in_hash_set_order(lines: Vec<HeaderLine>, made_from: usize) -> Vec<HeaderLine> {
    let version = HeaderLine::Unstructured {
        key: "fileformat".to_string(),
        value: "VCFv4.2".to_string(),
    };
    let buckets = match made_from {
        0 => 16,
        // `new HashSet<>(collection)`.
        lines => (((lines + 1) as f32 / 0.75) as usize + 1).max(16),
    };
    let mut seen = HashSet::new();
    let hashed = std::iter::once(version).chain(lines).filter_map(|line| {
        let text = line.render();
        let (hash_code, index) = match &line {
            HeaderLine::Contig { index, fields } => (contig_hash_code(*index, fields), *index),
            _ => (string_hash_code(&text), -1),
        };
        seen.insert((index, text)).then_some((hash_code, line))
    });
    order_of_puts(hashed, buckets.next_power_of_two())
}
