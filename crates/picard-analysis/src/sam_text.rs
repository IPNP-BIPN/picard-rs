//! A record's SAM line from the bytes it was read from: what `SAMTextWriter.writeAlignment` writes
//! of it, without a string or a list of its tags on the way.

use std::ffi::CStr;

use htsjdk_bam::header::SamHeader;
use htsjdk_bam::record::BamRecord;

use crate::bam_stream::{unpack_bases, AsRead};

/// The fixed fields' size, with the length before them.
const FIXED: usize = 36;

/// Appends the line of a record to `out`, with its newline. `false`, with `out` as it was, for one
/// SAM text cannot carry.
pub fn push_line(out: &mut Vec<u8>, header: &SamHeader, read: &mut AsRead) -> bool {
    let start = out.len();
    let mut whole = None;
    if let Some(bytes) = read.bytes {
        let (packed, quals, tags) = after_cigar(bytes);
        push_fields(out, header, read.record);
        if push_sequence(out, packed, quals).is_some() && push_tags(out, tags).is_some() {
            out.push(b'\n');
            return true;
        }
        out.truncate(start);
        whole = Some(read.take_whole());
    }
    let record = whole.as_ref().unwrap_or(read.record);
    let Some(line) = crate::bam_stream::sam_line(header, record) else {
        return false;
    };
    out.extend_from_slice(line.as_bytes());
    out.push(b'\n');
    true
}

/// The packed bases, the qualities and the tags in a record's bytes.
fn after_cigar(bytes: &[u8]) -> (&[u8], &[u8], &[u8]) {
    let cigar = usize::from(u16::from_le_bytes([bytes[16], bytes[17]]));
    let read = u32::from_le_bytes([bytes[20], bytes[21], bytes[22], bytes[23]]) as usize;
    let rest = &bytes[FIXED + usize::from(bytes[12]) + 4 * cigar..];
    let (packed, rest) = rest.split_at(read.div_ceil(2));
    let (quals, tags) = rest.split_at(read);
    (packed, quals, tags)
}

/// All before the bases, with the tab after it.
fn push_fields(out: &mut Vec<u8>, header: &SamHeader, record: &BamRecord) {
    let name_of = |index: i32| {
        let index = usize::try_from(index).ok();
        let sequence = index.and_then(|index| header.sequences.get(index));
        sequence.map_or("*", |sequence| &sequence.name)
    };
    let reference = name_of(record.reference_index);
    let mate_reference = name_of(record.mate_reference_index);

    out.extend_from_slice(record.read_name.as_bytes());
    out.push(b'\t');
    push_int(out, i64::from(record.flags));
    out.push(b'\t');
    out.extend_from_slice(reference.as_bytes());
    out.push(b'\t');
    push_int(out, i64::from(record.alignment_start));
    out.push(b'\t');
    push_int(out, i64::from(record.mapping_quality));
    out.push(b'\t');
    if record.cigar.elements.is_empty() {
        out.push(b'*');
    }
    for element in &record.cigar.elements {
        push_int(out, i64::from(element.length));
        out.push(element.op.to_char());
    }
    out.push(b'\t');
    if reference == mate_reference && reference != "*" {
        out.push(b'=');
    } else {
        out.extend_from_slice(mate_reference.as_bytes());
    }
    out.push(b'\t');
    push_int(out, i64::from(record.mate_alignment_start));
    out.push(b'\t');
    push_int(out, i64::from(record.inferred_insert_size));
    out.push(b'\t');
}

/// The bases and the qualities, from the bytes: the record may have been lent without them. `None`
/// for a quality that does not print, which takes the string.
fn push_sequence(out: &mut Vec<u8>, packed: &[u8], quals: &[u8]) -> Option<()> {
    if quals.is_empty() {
        out.extend_from_slice(b"*\t*");
        return Some(());
    }
    let start = out.len();
    out.resize(start + 2 * packed.len(), 0);
    unpack_bases(packed, &mut out[start..]);
    out.truncate(start + quals.len());
    out.push(b'\t');
    // All 0xFF is how a BAM spells no qualities.
    if !quals.iter().any(|&quality| quality != 0xFF) {
        out.push(b'*');
    } else if !crate::base_class::any(quals, |quality| quality >= 95) {
        out.extend(quals.iter().map(|&quality| quality + 33));
    } else {
        return None;
    }
    Some(())
}

/// The tags of a record's bytes, in the order `SAMBinaryTagAndValue` keeps. `None` where it takes
/// the list of them: a repeated one, more than 32, an `H`, an array, a float, or text that is not
/// ASCII.
fn push_tags(out: &mut Vec<u8>, tags: &[u8]) -> Option<()> {
    // Each with where it starts, kept in order as they are met.
    let mut order = [(0, 0); 32];
    let (mut at, mut count) = (0, 0);
    while at < tags.len() {
        let head = tags[at..].first_chunk::<3>()?;
        let tag = i16::from_le_bytes([head[0], head[1]]);
        let before = order[..count].iter().rposition(|&(other, _)| other <= tag);
        let place = before.map_or(0, |before| before + 1);
        if count == order.len() || (place > 0 && order[place - 1].0 == tag) {
            return None;
        }
        order.copy_within(place..count, place + 1);
        order[place] = (tag, at);
        count += 1;
        let value = &tags[at + 3..];
        at += 3 + match head[2] {
            b'c' | b'C' | b'A' => 1,
            b's' | b'S' => 2,
            b'i' | b'I' => 4,
            b'Z' => value.iter().position(|&byte| byte == 0)? + 1,
            _ => return None,
        };
    }
    for &(_, at) in &order[..count] {
        let (head, value) = tags[at..].split_first_chunk::<3>()?;
        let [first, second, ty] = *head;
        out.extend_from_slice(&[b'\t', first, second, b':']);
        let mut push = |size: usize, of: fn(u32) -> i64| {
            let mut word = [0; 4];
            word[..size].copy_from_slice(value.get(..size)?);
            out.extend_from_slice(b"i:");
            push_int(out, of(u32::from_le_bytes(word)));
            Some(())
        };
        match ty {
            b'c' => push(1, |word| i64::from(word as i8))?,
            b'C' => push(1, i64::from)?,
            b's' => push(2, |word| i64::from(word as i16))?,
            b'S' => push(2, i64::from)?,
            b'i' => push(4, |word| i64::from(word as i32))?,
            b'I' => push(4, i64::from)?,
            b'Z' => {
                let text = CStr::from_bytes_until_nul(value).ok()?.to_bytes();
                if !text.is_ascii() {
                    return None;
                }
                out.extend_from_slice(b"Z:");
                out.extend_from_slice(text);
            }
            b'A' if value.first()?.is_ascii() => {
                out.extend_from_slice(&[b'A', b':', value[0]]);
            }
            _ => return None,
        }
    }
    Some(())
}

fn push_int(out: &mut Vec<u8>, value: i64) {
    if value < 0 {
        out.push(b'-');
    }
    let (mut digits, mut at, mut rest) = ([0; 20], 20, value.unsigned_abs());
    loop {
        at -= 1;
        digits[at] = b'0' + (rest % 10) as u8;
        rest /= 10;
        if rest == 0 {
            break;
        }
    }
    out.extend_from_slice(&digits[at..]);
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The line written from the bytes is the one written from the record, for every type of tag,
    /// in any order.
    #[test]
    fn a_line_from_the_bytes_is_the_line_of_the_record() {
        let mut state = 7u32;
        let mut any = |of: usize| {
            state = state.wrapping_mul(1_103_515_245).wrapping_add(12_345);
            (state >> 16) as usize % of
        };
        let values: [&[u8]; 16] = [
            b"Zgroup 1\0",
            b"Z\0",
            b"A!",
            b"c\xff",
            b"C\xf0",
            b"s\xff\xff",
            b"S\xff\xff",
            b"i\x05\0\0\0",
            b"i\0\0\0\x80",
            b"I\xff\xff\xff\xff",
            b"Z\xe9t\xe9\0",
            b"A\xe9",
            b"f\0\0\x80\x3f",
            b"Bs\x02\0\0\0\x01\0\x02\0",
            b"BF\x01\0\0\0\0\0\x80\x3f",
            b"H0A\0",
        ];
        let names = [b"RG", b"NM", b"MD", b"XA", b"AS", b"PG"];
        let mut header = SamHeader::new();
        for name in ["chr1", "chr2"] {
            let sequence = htsjdk_bam::header::SequenceRecord::new(name, 1000);
            header.sequences.push(sequence);
        }
        let mut from_bytes = 0;
        for _ in 0..4000 {
            let length = any(4);
            let record = BamRecord {
                read_name: ["read", "r\u{e9}"][usize::from(any(9) == 0)].into(),
                flags: any(4096) as u16,
                reference_index: any(4) as i32 - 1,
                alignment_start: any(3) as i32 * 20_000,
                mapping_quality: any(256) as u8,
                cigar: htsjdk_bam::text_parse::parse_cigar(["*", "5S1M2D3I4N6H7P8=9X"][any(2)])
                    .unwrap(),
                mate_reference_index: any(4) as i32 - 1,
                mate_alignment_start: any(200) as i32,
                inferred_insert_size: any(1000) as i32 - 500,
                read_bases: b"ACGTN"[..length].to_vec(),
                base_qualities: match any(4) {
                    0 => vec![],
                    1 => vec![any(256) as u8; length],
                    _ => vec![any(60) as u8; length],
                },
                ..Default::default()
            };
            let mut raw = record.encode().unwrap();
            for _ in 0..any(6) {
                raw.extend_from_slice(names[any(names.len())]);
                // The last six, which take the record, now and then only.
                let types = if any(9) == 0 { 16 } else { 10 };
                raw.extend_from_slice(values[any(types)]);
            }
            let length = (raw.len() - 4) as i32;
            raw[..4].copy_from_slice(&length.to_le_bytes());

            let mut whole = BamRecord::decode(&raw).unwrap().unwrap().0;
            let line = crate::bam_stream::sam_line(&header, &whole).unwrap() + "\n";
            // What a record may be lent without.
            whole.tags = Default::default();
            whole.read_bases.clear();
            whole.base_qualities.clear();
            let mut ours = b"before".to_vec();
            from_bytes += usize::from(push_tags(&mut Vec::new(), after_cigar(&raw).2).is_some());
            assert!(push_line(
                &mut ours,
                &header,
                &mut AsRead {
                    record: &mut whole,
                    bytes: Some(&raw),
                    group: None,
                    number: 0,
                },
            ));
            assert_eq!(ours[6..], *line.as_bytes(), "{raw:?}");
        }
        assert!(from_bytes > 1500, "{from_bytes}");
    }
}
