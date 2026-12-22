//! Mate information set on the records of each template, for the tools that group records by name
//! to do it and write them again.

use std::io;

use htsjdk_bam::record::BamRecord;
use htsjdk_bam::tag::{Tag, TagValue};

use crate::bam_edit::TagEdit;
use crate::bam_stream::{AsRead, Kept};

/// What setting mate information writes besides the fixed fields.
const SET: [&[u8; 2]; 2] = [b"MC", b"MQ"];

/// Hands `emit` the records `next` gives, in their order, once `fix` has gone over those that share
/// a name together. `next` reads each over the one it is given, and answers `false` at the end.
///
/// `fix` changes the fixed fields of a record, sets or clears its `MC` and `MQ`, and reads nothing
/// but the fixed fields, the name and the CIGAR: a record given with its bytes has no others, and
/// goes on as those bytes and the edits made.
pub fn fix_each<E: From<io::Error>>(
    mut next: impl FnMut(&mut Kept) -> io::Result<bool>,
    mut fix: impl FnMut(&mut [BamRecord]) -> Result<(), E>,
    mut emit: impl FnMut(&mut AsRead, &[TagEdit]) -> Result<(), E>,
) -> Result<(), E> {
    // What a tag says until `fix` sets or clears it: no value that one of them is given.
    let untouched = TagValue::Char(b'?');
    let (mut records, mut bytes) = (Vec::new(), Vec::new());
    let (mut edits, mut spare) = (Vec::new(), Vec::new());
    let mut head = Kept::default();
    let mut more = next(&mut head)?;
    while more {
        while more
            && records
                .first()
                .is_none_or(|first: &BamRecord| first.read_name == head.record.read_name)
        {
            let after = spare.pop().unwrap_or_default();
            let mut read = std::mem::replace(&mut head, after);
            if !read.bytes.is_empty() {
                for tag in SET {
                    read.record.tags.insert(Tag::new(tag), untouched.clone());
                }
            }
            records.push(read.record);
            bytes.push(read.bytes);
            more = next(&mut head)?;
        }
        fix(&mut records)?;
        for (record, bytes) in records.drain(..).zip(bytes.drain(..)) {
            let mut fixed = Kept::from(record);
            fixed.bytes = bytes;
            edits.clear();
            if !fixed.bytes.is_empty() {
                for tag in SET.map(Tag::new) {
                    let value = fixed.record.tags.find(tag).map(|value| value.into_owned());
                    if value.as_ref() != Some(&untouched) {
                        edits.push((tag, value));
                    }
                }
            }
            emit(&mut fixed.as_read(), &edits)?;
            spare.push(fixed);
        }
    }
    Ok(())
}
