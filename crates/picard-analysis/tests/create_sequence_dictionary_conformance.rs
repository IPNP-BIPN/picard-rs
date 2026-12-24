//! Conformance for `CreateSequenceDictionary` against Picard 3.4.0.
//!
//! The corpus carries a reference FASTA and the `.dict` Picard wrote for it. The port builds the
//! dictionary from the same FASTA and must reproduce it, apart from the `UR` field (the reference's
//! `file:` URI, which is path-dependent). Both sides strip `UR` and compare `@HD` and each
//! `SN`/`LN`/`M5` raw.

mod common;

use std::io::Read;

use picard_analysis::create_sequence_dictionary::create_sequence_dictionary;

fn corpus() -> String {
    let p = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/data/create_sequence_dictionary.txt.gz");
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

fn payload(kind: &str) -> String {
    corpus()
        .lines()
        .filter(|l| !l.starts_with('#') && !l.trim().is_empty())
        .find_map(|l| {
            let mut it = l.splitn(3, '\t');
            let k = it.next()?;
            let _case = it.next()?;
            let p = it.next().unwrap_or("");
            (k == kind).then(|| unescape(p))
        })
        .unwrap_or_else(|| panic!("no {kind} row"))
}

/// Drop the `UR:` field (the path-dependent reference URI) from each line.
fn strip_ur(dict: &str) -> String {
    dict.lines()
        .map(|l| {
            let kept: Vec<&str> = l.split('\t').filter(|f| !f.starts_with("UR:")).collect();
            format!("{}\n", kept.join("\t"))
        })
        .collect()
}

#[test]
fn the_dictionary_is_byte_identical_apart_from_the_ur_field() {
    let ours =
        create_sequence_dictionary(payload("fasta").as_bytes(), "file:///placeholder").unwrap();
    let ours = strip_ur(&ours);
    let theirs = strip_ur(&payload("dict"));
    if ours != theirs {
        let at = ours
            .lines()
            .zip(theirs.lines())
            .position(|(a, b)| a != b)
            .unwrap_or(0);
        panic!(
            "first difference at line {at}\n  picard: {:?}\n  ours  : {:?}",
            theirs.lines().nth(at),
            ours.lines().nth(at)
        );
    }
}

/// `CreateSequenceDictionaryTest.testSequenceMD5sRespectLineEndings` (:221): a gzipped FASTA with
/// Windows line ends has the dictionary of the plain one. The digest beside it is
/// `makeWriter`'s (CreateSequenceDictionary.java:276).
#[test]
fn a_gzipped_reference_is_read_and_the_digest_asked_for_is_written() {
    use std::io::Write;
    let dir = std::env::temp_dir().join(format!("dictionary-gz-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let file = |name: &str| dir.join(name).display().to_string();
    let fasta = std::fs::File::create(file("r.fasta.gz")).unwrap();
    let mut fasta = flate2::write::GzEncoder::new(fasta, Default::default());
    fasta.write_all(b">chr1 first\r\nAC\r\nGT\r\n").unwrap();
    fasta.finish().unwrap();
    let argv = [
        format!("REFERENCE={}", file("r.fasta.gz")),
        format!("OUTPUT={}", file("r.dict")),
        "URI=u".to_string(),
        "CREATE_MD5_FILE=true".to_string(),
    ];
    let ran = common::run(env!("CARGO_BIN_EXE_CreateSequenceDictionary"), &argv);
    assert_eq!(ran.code, 0, "{}", ran.said);
    let sequence = "@SQ\tSN:chr1\tLN:4\tM5:f1f8f4bf413b16ad135722aa4591043e\tUR:u\n";
    let dictionary = std::fs::read_to_string(file("r.dict")).unwrap();
    assert_eq!(dictionary, format!("@HD\tVN:1.6\n{sequence}"));
    let digest = std::fs::read_to_string(file("r.dict.md5")).unwrap();
    assert_eq!(digest, "84f39845361906b95e76a88ff3e136d0");
    std::fs::remove_dir_all(&dir).unwrap();
}
