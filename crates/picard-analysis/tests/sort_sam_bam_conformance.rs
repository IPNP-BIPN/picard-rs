//! Conformance for `SortSam` (SAM -> BAM, coordinate) against Picard 3.4.0.
//!
//! The corpus carries an unsorted SAM and the coordinate-sorted BAM Picard produced with
//! `USE_JDK_DEFLATER=true`. The port sorts the same input and writes a BAM that must inflate to the
//! bytes Picard's BAM inflates to (header with SO:coordinate, sorted records) and end with the BGZF
//! end-of-file block. The deflate bytes are not compared (htsjdk-rs decision 0055).

use std::io::Read;

use picard_analysis::sort_sam::{sort_sam_to_bam, SortOrder};

fn corpus() -> String {
    let p = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/sort_sam_bam.txt.gz");
    let f = std::fs::File::open(&p).expect("corpus");
    let mut s = String::new();
    flate2::read::GzDecoder::new(f)
        .read_to_string(&mut s)
        .expect("corpus is gzip");
    s
}

fn unescape(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    let mut chars = s.chars();
    while let Some(c) = chars.next() {
        if c != '\\' {
            out.push(c);
            continue;
        }
        match chars.next() {
            Some('n') => out.push('\n'),
            Some('t') => out.push('\t'),
            Some('\\') => out.push('\\'),
            Some(other) => {
                out.push('\\');
                out.push(other);
            }
            None => out.push('\\'),
        }
    }
    out
}

fn from_hex(hex: &str) -> Vec<u8> {
    (0..hex.len())
        .step_by(2)
        .map(|i| u8::from_str_radix(&hex[i..i + 2], 16).unwrap())
        .collect()
}

fn payload(kind: &str) -> String {
    corpus()
        .lines()
        .filter(|l| !l.starts_with('#') && !l.trim().is_empty())
        .find_map(|l| {
            let mut it = l.splitn(3, '\t');
            let k = it.next()?;
            let _case = it.next()?;
            let p = it.next().unwrap_or("");
            (k == kind).then(|| p.to_string())
        })
        .unwrap_or_else(|| panic!("no {kind} row"))
}

#[test]
fn the_coordinate_sorted_bam_inflates_to_picards() {
    let ours = sort_sam_to_bam(&unescape(&payload("sam")), SortOrder::Coordinate).unwrap();
    let theirs = from_hex(&payload("bam"));
    assert!(
        ours.ends_with(&BGZF_EOF),
        "the BAM has no BGZF end-of-file block"
    );
    let (ours, theirs) = (inflate(&ours), inflate(&theirs));
    assert_eq!(
        ours.len(),
        theirs.len(),
        "inflated length differs: ours={} picard={}",
        ours.len(),
        theirs.len()
    );
    if let Some(at) = ours.iter().zip(&theirs).position(|(a, b)| a != b) {
        panic!(
            "first inflated byte differs at offset {at}: ours={:#04x} picard={:#04x}",
            ours[at], theirs[at]
        );
    }
}

/// The BAM as it inflates: header and records, whatever deflater made the blocks.
fn inflate(bgzf: &[u8]) -> Vec<u8> {
    let mut out = Vec::new();
    noodles_bgzf::io::Reader::new(bgzf)
        .read_to_end(&mut out)
        .expect("a BGZF stream");
    out
}

/// The 28-byte empty block the SAM specification ends every BGZF file with.
const BGZF_EOF: [u8; 28] = [
    0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43, 0x02, 0x00,
    0x1b, 0x00, 0x03, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
];
