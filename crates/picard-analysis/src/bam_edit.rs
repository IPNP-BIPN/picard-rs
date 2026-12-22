//! A record written with other tags or fixed fields than it was read with, from the bytes it was
//! read from: what decoding it, changing it and encoding it writes, without making the list of its
//! tags or packing its bases again.

use htsjdk_bam::record::{BamRecord, EncodeError};
use htsjdk_bam::tag::{integer_type, write_tag, Tag, TagValue, Tags};

/// The fixed fields' size, with the length before them.
const FIXED: usize = 36;

/// Appends `record` to `out` as [`BamRecord::encode_into`] does, or with a bin of 0 where
/// `bin_zero` says its reference is too long for one. Its bases are packed many at a time; what
/// has more to it, or is refused, is left to that.
pub fn encode(record: &BamRecord, bin_zero: bool, out: &mut Vec<u8>) -> Result<(), EncodeError> {
    let start = out.len();
    if append_whole(record, bin_zero, out).is_some() {
        return Ok(());
    }
    out.truncate(start);
    if bin_zero {
        record.encode_with_bin_into(0, out)
    } else {
        record.encode_into(out)
    }
}

fn append_whole(record: &BamRecord, bin_zero: bool, out: &mut Vec<u8>) -> Option<()> {
    let (name, cigar) = (record.read_name.as_bytes(), &record.cigar.elements);
    let (bases, qualities) = (&record.read_bases, &record.base_qualities);
    if !name.is_ascii()
        || !(qualities.is_empty() || qualities.len() == bases.len())
        // The tags as they were read, which go out so where nothing before them has changed.
        || record.tags.holds_raw()
    {
        return None;
    }
    let bin = if bin_zero {
        0
    } else {
        crate::bam_stream::indexing_bin(record)?
    };
    let start = out.len();
    // The tags are a few dozen bytes, as a rule.
    out.reserve(FIXED + name.len() + 1 + 4 * cigar.len() + 2 * bases.len() + 256);
    out.extend_from_slice(&[0; 4]);
    out.extend_from_slice(&record.reference_index.to_le_bytes());
    out.extend_from_slice(&(record.alignment_start - 1).to_le_bytes());
    out.extend_from_slice(&[u8::try_from(name.len() + 1).ok()?, record.mapping_quality]);
    out.extend_from_slice(&bin.to_le_bytes());
    out.extend_from_slice(&u16::try_from(cigar.len()).ok()?.to_le_bytes());
    out.extend_from_slice(&record.flags.to_le_bytes());
    out.extend_from_slice(&i32::try_from(bases.len()).ok()?.to_le_bytes());
    out.extend_from_slice(&record.mate_reference_index.to_le_bytes());
    out.extend_from_slice(&(record.mate_alignment_start - 1).to_le_bytes());
    out.extend_from_slice(&record.inferred_insert_size.to_le_bytes());
    out.extend_from_slice(name);
    out.push(0);
    for element in cigar {
        let packed = element.length << 4 | element.op.to_binary();
        out.extend_from_slice(&packed.to_le_bytes());
    }
    pack_bases(bases, out)?;
    if qualities.is_empty() {
        out.resize(out.len() + bases.len(), 0xFF);
    } else {
        out.extend_from_slice(qualities);
    }
    record.tags.write(out).ok()?;
    let length = i32::try_from(out.len() - start - 4).ok()?;
    out[start..start + 4].copy_from_slice(&length.to_le_bytes());
    Some(())
}

/// Appends the bases two to a byte, unless one of them is not an `A`, `C`, `G`, `T` or `N`.
fn pack_bases(bases: &[u8], out: &mut Vec<u8>) -> Option<()> {
    const AT_ONCE: usize = 32;
    let pack = |bases: &[u8; AT_ONCE]| {
        let code = |base: u8| {
            u8::from(base == b'A')
                + 2 * u8::from(base == b'C')
                + 4 * u8::from(base == b'G')
                + 8 * u8::from(base == b'T')
                + 15 * u8::from(base == b'N')
        };
        let mut packed = [0; AT_ONCE / 2];
        let mut others = 0;
        for (byte, pair) in packed.iter_mut().zip(bases.as_chunks::<2>().0) {
            let (high, low) = (code(pair[0]), code(pair[1]));
            others |= u8::from(high == 0) | u8::from(low == 0);
            *byte = high << 4 | low;
        }
        (others == 0).then_some(packed)
    };
    let (whole, rest) = bases.as_chunks();
    for bases in whole {
        out.extend_from_slice(&pack(bases)?);
    }
    if !rest.is_empty() {
        let mut last = [b'A'; AT_ONCE];
        last[..rest.len()].copy_from_slice(rest);
        out.extend_from_slice(&pack(&last)?[..rest.len().div_ceil(2)]);
        if rest.len() % 2 == 1 {
            *out.last_mut()? &= 0xF0;
        }
    }
    Some(())
}

/// A `setAttribute` on a record: a value, or `None` to take the tag away.
pub type TagEdit = (Tag, Option<TagValue>);

/// A record with an empty name and nothing else, but for its length and its tags.
const NO_MORE_THAN_TAGS: [u8; FIXED + 1] = {
    let mut bytes = [0; FIXED + 1];
    bytes[12] = 1;
    bytes
};

/// Where the tags of the record in `bytes` begin.
fn tags_at(bytes: &[u8]) -> Option<usize> {
    let cigar = usize::from(u16::from_le_bytes([bytes[16], bytes[17]]));
    let read_len = u32::from_le_bytes(bytes[20..24].try_into().ok()?) as usize;
    Some(FIXED + usize::from(bytes[12]) + 4 * cigar + read_len.div_ceil(2) + read_len)
}

/// Where a tag of the record going out is written from.
#[derive(Clone, Copy)]
enum Source {
    /// Its bytes among those read, its value in the type it is written in.
    Read(usize, usize),
    /// An integer read in a wider type than `getIntegerType` picks.
    Narrowed(i64),
    /// The value of an edit.
    Edit(usize),
}

/// What [`Editor::write`] reuses from one record to the next.
#[derive(Default)]
pub struct Editor {
    tags: Vec<(Tag, Source)>,
    /// A record of no more than tags.
    block: Vec<u8>,
}

impl Editor {
    /// Appends to `out` the record `bytes` holds, with the fixed fields of `record` and `edits`
    /// made in turn, as `BAMRecordCodec` writes it once they are: with an edit, even one that
    /// changes nothing, the tags in order and the integers in their narrowest type; with none, the
    /// tags as read. `false`, with `out` as it was, where it takes the list of the tags to say:
    /// an `H`, an `F` array, a value that cannot be written, or a place with no indexing bin.
    ///
    /// `bytes` are [`crate::bam_stream::AsRead`]'s, and `record` was read from them.
    pub fn write(
        &mut self,
        bytes: &[u8],
        record: &BamRecord,
        edits: &[TagEdit],
        out: &mut Vec<u8>,
    ) -> bool {
        let start = out.len();
        let written = self.append(bytes, record, edits, out).is_some();
        if !written {
            out.truncate(start);
        }
        written
    }

    fn append(
        &mut self,
        bytes: &[u8],
        record: &BamRecord,
        edits: &[TagEdit],
        out: &mut Vec<u8>,
    ) -> Option<()> {
        let start = out.len();
        let bin = crate::bam_stream::indexing_bin(record)?;
        out.extend_from_slice(&bytes[..4]);
        out.extend_from_slice(&record.reference_index.to_le_bytes());
        out.extend_from_slice(&(record.alignment_start - 1).to_le_bytes());
        out.extend_from_slice(&[bytes[12], record.mapping_quality]);
        out.extend_from_slice(&bin.to_le_bytes());
        out.extend_from_slice(&bytes[16..18]);
        out.extend_from_slice(&record.flags.to_le_bytes());
        out.extend_from_slice(&bytes[20..24]);
        out.extend_from_slice(&record.mate_reference_index.to_le_bytes());
        out.extend_from_slice(&(record.mate_alignment_start - 1).to_le_bytes());
        out.extend_from_slice(&record.inferred_insert_size.to_le_bytes());
        if edits.is_empty() {
            out.extend_from_slice(&bytes[FIXED..]);
            return Some(());
        }

        let tags = tags_at(bytes)?;
        out.extend_from_slice(&bytes[FIXED..tags]);
        self.find_tags(bytes, tags)?;
        for (edit, (tag, value)) in edits.iter().enumerate() {
            match value {
                Some(_) => self.put(*tag, Source::Edit(edit)),
                None => self.tags.retain(|(other, _)| other != tag),
            }
        }
        for (tag, source) in &self.tags {
            match *source {
                Source::Read(from, to) => out.extend_from_slice(&bytes[from..to]),
                Source::Narrowed(value) => write_tag(out, *tag, &TagValue::Int(value)).ok()?,
                Source::Edit(edit) => write_tag(out, *tag, edits[edit].1.as_ref()?).ok()?,
            }
        }
        let length = i32::try_from(out.len() - start - 4).ok()?;
        out[start..start + 4].copy_from_slice(&length.to_le_bytes());
        Some(())
    }

    /// The tags of the record in `bytes` that are `wanted`, as a list of them would be written and
    /// is read again. `None` where it takes the list to say.
    pub fn tags(&mut self, bytes: &[u8], wanted: impl Fn([u8; 2]) -> bool) -> Option<Tags> {
        self.find_tags(bytes, tags_at(bytes)?)?;
        self.block.clear();
        self.block.extend_from_slice(&NO_MORE_THAN_TAGS);
        for (tag, source) in &self.tags {
            if !wanted(tag.name()) {
                continue;
            }
            match *source {
                Source::Read(from, to) => self.block.extend_from_slice(&bytes[from..to]),
                Source::Narrowed(value) => {
                    write_tag(&mut self.block, *tag, &TagValue::Int(value)).ok()?;
                }
                Source::Edit(_) => return None,
            }
        }
        self.held()
    }

    /// The tags `onto` has once each of `from` that is `wanted` is set on it. `None` unless both are
    /// held as [`Self::tags`] gives them.
    pub fn merged(
        &mut self,
        onto: &Tags,
        from: &Tags,
        wanted: impl Fn([u8; 2]) -> bool,
    ) -> Option<Tags> {
        if onto.holds_raw() || from.holds_raw() {
            return None;
        }
        let (onto, mut from) = (onto.in_block_order()?, from.in_block_order()?);
        from.retain(|(tag, ..)| wanted(tag.name()));
        self.block.clear();
        self.block.extend_from_slice(&NO_MORE_THAN_TAGS);
        let (mut onto, mut from) = (onto.iter().peekable(), from.iter().peekable());
        while let Some(next) = onto.peek().or(from.peek()).map(|(tag, ..)| *tag) {
            let next = from.peek().map_or(next, |(tag, ..)| next.min(*tag));
            let old = onto.next_if(|(tag, ..)| *tag == next);
            let (tag, ty, value) = from.next_if(|(tag, ..)| *tag == next).or(old)?;
            self.block.extend_from_slice(&tag.name());
            self.block.push(*ty);
            self.block.extend_from_slice(value);
            if *ty == b'Z' {
                self.block.push(0);
            }
        }
        self.held()
    }

    /// The tags in `block`.
    fn held(&mut self) -> Option<Tags> {
        let length = i32::try_from(self.block.len() - 4).ok()?;
        self.block[..4].copy_from_slice(&length.to_le_bytes());
        Some(BamRecord::decode(&self.block).ok()??.0.tags)
    }

    /// The tags of `bytes`, which begin at `at`, in the order a list of them has: by the tag, the
    /// last of each name.
    fn find_tags(&mut self, bytes: &[u8], mut at: usize) -> Option<()> {
        self.tags.clear();
        while at < bytes.len() {
            let head: [u8; 3] = bytes.get(at..at + 3)?.try_into().ok()?;
            let value = &bytes[at + 3..];
            let width = |ty: u8| match ty {
                b'A' | b'c' | b'C' => Some(1),
                b's' | b'S' => Some(2),
                b'i' | b'I' | b'f' => Some(4),
                _ => None,
            };
            let size = match head[2] {
                b'Z' => crate::bam_stream::nul_at(value)? + 1,
                b'B' => {
                    let count = i32::from_le_bytes(value.get(1..5)?.try_into().ok()?);
                    5 + width(value[0])? * usize::try_from(count).ok()?
                }
                ty => width(ty)?,
            };
            let mut word = [0; 4];
            if size <= 4 {
                word[..size].copy_from_slice(value.get(..size)?);
            }
            let int = match head[2] {
                b'c' => Some(i64::from(word[0] as i8)),
                b's' => Some(i64::from(i16::from_le_bytes([word[0], word[1]]))),
                b'i' => Some(i64::from(i32::from_le_bytes(word))),
                b'C' | b'S' | b'I' => Some(i64::from(u32::from_le_bytes(word))),
                _ => None,
            };
            let end = at + 3 + size;
            if end > bytes.len() {
                return None;
            }
            let source = match int {
                Some(value) if integer_type(value).ok()? != head[2] => Source::Narrowed(value),
                _ => Source::Read(at, end),
            };
            self.put(Tag::new(&[head[0], head[1]]), source);
            at = end;
        }
        Some(())
    }

    /// `SAMBinaryTagAndValue.insert`.
    fn put(&mut self, tag: Tag, source: Source) {
        let at = self.tags.iter().rposition(|(other, _)| *other <= tag);
        match at {
            Some(at) if self.tags[at].0 == tag => self.tags[at].1 = source,
            at => self.tags.insert(at.map_or(0, |at| at + 1), (tag, source)),
        }
    }
}

/// Makes `edits` on a record read whole.
pub fn edit(record: &mut BamRecord, edits: &[TagEdit]) {
    for (tag, value) in edits {
        match value {
            Some(value) => record.tags.insert(*tag, value.clone()),
            None => record.tags.remove(*tag),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Records of every length, with and without what the quick way leaves to the other.
    #[test]
    fn a_record_is_encoded_as_the_library_encodes_it() {
        let name = "n".repeat(300);
        for length in 0..100 {
            for other in 0..12 {
                let mut record = BamRecord {
                    read_name: name[..length % 7].into(),
                    flags: 0x63,
                    reference_index: 1,
                    alignment_start: length as i32,
                    mapping_quality: 60,
                    cigar: htsjdk_bam::text_parse::parse_cigar("3S40M2D7I").unwrap(),
                    mate_reference_index: 2,
                    mate_alignment_start: 5,
                    inferred_insert_size: -70,
                    read_bases: (0..length).map(|i| b"ACGTN"[i * i % 5]).collect(),
                    base_qualities: (0..length).map(|i| i as u8 % 60).collect(),
                    ..Default::default()
                };
                record
                    .tags
                    .insert(Tag::new(b"RG"), TagValue::Str("g".into()));
                record.tags.insert(Tag::new(b"NM"), TagValue::Int(3));
                match other {
                    0 => record.base_qualities.clear(),
                    1 => record.base_qualities.push(3),
                    2 => record
                        .read_bases
                        .iter_mut()
                        .skip(70)
                        .for_each(|b| *b = b'a'),
                    3 => record
                        .read_bases
                        .iter_mut()
                        .skip(33)
                        .for_each(|b| *b = b'='),
                    4 => record
                        .read_bases
                        .iter_mut()
                        .skip(33)
                        .for_each(|b| *b = b'!'),
                    5 => record.read_name = "\u{e9}t\u{e9}".into(),
                    6 => record.read_name = name[..254].into(),
                    7 => record.read_name = name[..255].into(),
                    8 => record.alignment_start = i32::MAX - 9,
                    9 => record.cigar.elements = vec![record.cigar.elements[0]; 0x1_0000],
                    10 => record.tags = Default::default(),
                    _ => {}
                }
                for bin_zero in [false, true] {
                    let (mut ours, mut whole) = (vec![7], vec![7]);
                    let encoded = encode(&record, bin_zero, &mut ours);
                    let expected = if bin_zero {
                        record.encode_with_bin_into(0, &mut whole)
                    } else {
                        record.encode_into(&mut whole)
                    };
                    assert_eq!(format!("{encoded:?}"), format!("{expected:?}"));
                    assert!(expected.is_err() || ours == whole, "{length} {other}");
                }
            }
        }
    }

    /// Records with tags in any order, of every type and width, repeated: each is written from its
    /// bytes as it is from the record read whole, whatever is changed.
    #[test]
    fn an_edited_record_is_the_one_decoding_and_encoding_writes() {
        let mut state = 3u32;
        let mut any = |of: usize| {
            state = state.wrapping_mul(1_103_515_245).wrapping_add(12_345);
            (state >> 16) as usize % of
        };
        let values: [&[u8]; 17] = [
            b"Zgroup\0",
            b"Z\0",
            b"Z\xe9t\xe9\0",
            b"A!",
            b"c\xff",
            b"C\x07",
            b"C\xf0",
            b"s\x05\0",
            b"S\xff\xff",
            b"i\x05\0\0\0",
            b"i\0\0\x01\0",
            b"I\xff\xff\xff\xff",
            b"f\0\0\x80\x3f",
            b"Bs\x02\0\0\0\x01\0\x02\0",
            b"BC\0\0\0\0",
            b"BF\x01\0\0\0\0\0\x80\x3f",
            b"H0A\0",
        ];
        let names = [b"RG", b"NM", b"MD", b"XA", b"AS", b"PG"];
        let new = [
            Some(TagValue::Str("other".into())),
            Some(TagValue::Int(-3)),
            Some(TagValue::Int(70_000)),
            None,
            None,
        ];
        let (mut editor, mut from_bytes) = (Editor::default(), 0);
        // The tags of the record before, as bytes and as a list.
        let (mut previous, mut others) = (Tags::default(), Tags::default());
        let mut merged = 0;
        for _ in 0..4000 {
            let read = BamRecord {
                read_name: "read".into(),
                reference_index: any(3) as i32 - 1,
                alignment_start: any(3) as i32 * 20_000,
                cigar: htsjdk_bam::text_parse::parse_cigar("5M").unwrap(),
                read_bases: b"ACGTN".to_vec(),
                base_qualities: if any(4) == 0 { vec![] } else { vec![30; 5] },
                ..Default::default()
            };
            let mut raw = read.encode().unwrap();
            for _ in 0..any(6) {
                raw.extend_from_slice(names[any(names.len())]);
                // The last two, which take the list, now and then only.
                let types = if any(9) == 0 { 17 } else { 15 };
                raw.extend_from_slice(values[any(types)]);
            }
            let length = (raw.len() - 4) as i32;
            raw[..4].copy_from_slice(&length.to_le_bytes());

            let mut whole = BamRecord::decode(&raw).unwrap().unwrap().0;
            whole.flags = [0, 4, 0x400][any(3)];
            whole.mate_alignment_start = any(100) as i32;
            let wanted = |name: [u8; 2]| name[1] != b'G';
            if let Some(tags) = editor.tags(&raw, |_| true) {
                let mut listed = whole.tags.clone();
                let _ = listed.len();
                listed.forget_raw();
                assert!(!tags.holds_raw());
                // Of a copy, as comparing makes the list.
                assert!(tags.clone() == listed, "{raw:?}");
                let some = editor.tags(&raw, wanted).unwrap();
                for (tag, value) in listed.iter().filter(|(tag, _)| wanted(tag.name())) {
                    assert_eq!(some.find(*tag).as_deref(), Some(value));
                    others.insert(*tag, value.clone());
                }
                if let Some(tags) = editor.merged(&previous, &tags, wanted) {
                    assert!(tags == others, "{raw:?}");
                    merged += 1;
                }
                (previous, others) = (tags, listed);
                let _ = others.len();
            }
            let mut lent = whole.clone();
            lent.tags = Default::default();
            let edits: Vec<TagEdit> = (0..any(4))
                .map(|_| {
                    (
                        Tag::new(names[any(names.len())]),
                        new[any(new.len())].clone(),
                    )
                })
                .collect();
            let mut ours = vec![1, 2];
            edit(&mut whole, &edits);
            if editor.write(&raw, &lent, &edits, &mut ours) {
                assert_eq!(ours[2..], whole.encode().unwrap(), "{raw:?} {edits:?}");
                from_bytes += 1;
            } else {
                assert_eq!(ours, [1, 2]);
            }
        }
        assert!(from_bytes > 3000 && merged > 2000, "{from_bytes} {merged}");
    }
}
