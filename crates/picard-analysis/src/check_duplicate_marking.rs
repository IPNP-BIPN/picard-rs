//! `CheckDuplicateMarking`: whether every record of a query name agrees about its duplicate flag.
//!
//! The tool sorts the input itself when it is not already query-name sorted, and then walks it
//! once. What is ported is that walk, which is the whole verdict. A name whose records all agree
//! adds nothing to it wherever it sorts, so [`Names`] finds the others first and only they are
//! sorted.
//!
//! Ported from `picard.sam.markduplicates.CheckDuplicateMarking` in Picard 3.4.0.

use std::collections::hash_map::Entry;
use std::fs::File;
use std::io::{self, Read, Seek, SeekFrom, Write};
use std::path::PathBuf;

/// `CheckDuplicateMarking.Mode`, which decides what is skipped before anything is compared.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Mode {
    All,
    PrimaryOnly,
    PrimaryMappedOnly,
    PrimaryProperPairOnly,
}

/// One record, reduced to what the walk reads.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Record {
    pub name: String,
    pub duplicate: bool,
    pub secondary_or_supplementary: bool,
    pub unmapped: bool,
    pub proper_pair: bool,
}

/// The three `continue`s at the top of `checkDuplicateMarkingsInIterator`, in their own order.
///
/// Every mode but `ALL` skips the secondary and supplementary records, `PRIMARY_MAPPED_ONLY`
/// skips the unmapped ones as well, and `PRIMARY_PROPER_PAIR_ONLY` skips everything that is not a
/// proper pair, which includes every unpaired read. `PRIMARY_PROPER_PAIR_ONLY` does NOT test the
/// unmapped flag: an unmapped record that is somehow flagged a proper pair is kept.
pub fn is_skipped(record: &Record, mode: Mode) -> bool {
    if mode != Mode::All && record.secondary_or_supplementary {
        return true;
    }
    if mode == Mode::PrimaryMappedOnly && record.unmapped {
        return true;
    }
    if mode == Mode::PrimaryProperPairOnly && !record.proper_pair {
        return true;
    }
    false
}

/// What one walk found: the bad records' names in the order they were met, one line each.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Verdict {
    pub bad_names: Vec<String>,
}

impl Verdict {
    /// `numBadRecords > 0 ? 1 : 0`, which is the count's SIGN and never the count.
    pub fn exit_code(&self) -> i32 {
        i32::from(!self.bad_names.is_empty())
    }
}

/// `checkDuplicateMarkingsInIterator` over records already in query-name order.
///
/// The comparison is against the FIRST record of each name and not against the record before it,
/// because a disagreeing record returns early WITHOUT updating the remembered flag. A name whose
/// flags go true, false, false therefore reports two bad records and writes its name twice.
///
/// The mode's skip happens before the tally, so a skipped record does not become the name's first
/// one either: what is remembered is the first record the mode KEPT.
pub fn check(records: &[Record], mode: Mode) -> Verdict {
    let mut walk = Walk::default();
    for record in records {
        if !is_skipped(record, mode) {
            walk.see(&record.name, record.duplicate);
        }
    }
    walk.verdict
}

/// [`check`] a record at a time, on those the mode keeps.
#[derive(Default)]
pub struct Walk {
    /// The name the walk is in and the flag of its first record.
    current: Option<(String, bool)>,
    pub verdict: Verdict,
}

impl Walk {
    pub fn see(&mut self, name: &str, duplicate: bool) {
        match &mut self.current {
            Some((current, first)) if current == name => {
                if *first != duplicate {
                    self.verdict.bad_names.push(name.to_string());
                }
            }
            Some((current, first)) => {
                current.clear();
                current.push_str(name);
                *first = duplicate;
            }
            None => self.current = Some((name.to_string(), duplicate)),
        }
    }
}

/// How many parts [`Names`] sets the records into, and how many bytes of each it holds.
const PARTS: usize = 512;
const PART_BYTES: usize = 8 << 10;

/// The records the mode keeps of a file in any order, on disk in parts by a hash of the name, so
/// that a part has every record of its names and is small enough to look through in RAM.
pub struct Names {
    tmp_dir: PathBuf,
    /// The end of each part, still to be written.
    ends: Vec<Vec<u8>>,
    /// Where in the file the rest of each part is, and how long each piece is.
    pieces: Vec<Vec<(u64, usize)>>,
    file: Option<File>,
    written: u64,
}

/// A record as [`Names`] gives it back: its name, its flags, and its `HI` if that is a number.
pub type Named = (String, u16, Option<i64>);

impl Names {
    pub fn new(tmp_dir: PathBuf) -> Self {
        Names {
            tmp_dir,
            ends: vec![Vec::new(); PARTS],
            pieces: vec![Vec::new(); PARTS],
            file: None,
            written: 0,
        }
    }

    pub fn add(&mut self, name: &str, flags: u16, hit_index: Option<i64>) -> io::Result<()> {
        use std::hash::BuildHasher;
        let hash = foldhash::fast::FixedState::default().hash_one(name);
        let part = hash as usize % PARTS;
        let end = &mut self.ends[part];
        end.extend_from_slice(&(name.len() as u32).to_le_bytes());
        end.extend_from_slice(&flags.to_le_bytes());
        end.push(u8::from(hit_index.is_some()));
        if let Some(hit_index) = hit_index {
            end.extend_from_slice(&hit_index.to_le_bytes());
        }
        end.extend_from_slice(name.as_bytes());
        if end.len() >= PART_BYTES {
            let file = match &mut self.file {
                Some(file) => file,
                None => self
                    .file
                    .insert(crate::liftover_vcf::unlinked_file(&self.tmp_dir)?),
            };
            file.write_all(end)?;
            self.pieces[part].push((self.written, end.len()));
            self.written += end.len() as u64;
            end.clear();
        }
        Ok(())
    }

    /// The records of every name whose records do not all have the same duplicate flag; those of a
    /// name in the order they were added.
    // shortcut: these are held in RAM, where Picard's sort is on disk; a marking with hundreds of
    // millions of them would need the same of them.
    pub fn disagreeing(mut self) -> io::Result<Vec<Named>> {
        let mut disagreeing = Vec::new();
        let mut part = Vec::new();
        for (end, pieces) in self.ends.iter().zip(&self.pieces) {
            part.clear();
            if let Some(file) = &mut self.file {
                for &(at, length) in pieces {
                    file.seek(SeekFrom::Start(at))?;
                    let from = part.len();
                    part.resize(from + length, 0);
                    file.read_exact(&mut part[from..])?;
                }
            }
            part.extend_from_slice(end);
            // Each name's first flag, and whether another record has the other one.
            let mut names: foldhash::HashMap<&[u8], (bool, bool)> = Default::default();
            for (name, flags, _) in records_of(&part) {
                let duplicate = flags & DUPLICATE != 0;
                match names.entry(name) {
                    Entry::Occupied(mut seen) => {
                        let (first, mixed) = seen.get_mut();
                        *mixed |= *first != duplicate;
                    }
                    Entry::Vacant(new) => {
                        new.insert((duplicate, false));
                    }
                }
            }
            if names.values().any(|(_, mixed)| *mixed) {
                let mixed = records_of(&part).filter(|(name, ..)| names[name].1);
                disagreeing.extend(mixed.map(|(name, flags, hit_index)| {
                    let name = std::str::from_utf8(name).expect("a name as it was added");
                    (name.to_string(), flags, hit_index)
                }));
            }
        }
        Ok(disagreeing)
    }
}

const DUPLICATE: u16 = 0x400;

/// The records [`Names::add`] put in a part.
fn records_of(mut part: &[u8]) -> impl Iterator<Item = (&[u8], u16, Option<i64>)> {
    std::iter::from_fn(move || {
        let (length, rest) = part.split_first_chunk()?;
        let (flags, rest) = rest.split_first_chunk()?;
        let (has_hit_index, mut rest) = rest.split_first()?;
        let mut hit_index = None;
        if *has_hit_index != 0 {
            let (value, after) = rest.split_first_chunk()?;
            hit_index = Some(i64::from_le_bytes(*value));
            rest = after;
        }
        let (name, rest) = rest.split_at(u32::from_le_bytes(*length) as usize);
        part = rest;
        Some((name, u16::from_le_bytes(*flags), hit_index))
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Enough records for each part to go to disk, a third of them alone, a third in agreement.
    #[test]
    fn the_names_that_disagree_come_back_with_all_their_records() {
        let mut names = Names::new(std::env::temp_dir());
        let count = 200_000;
        let mut expected = Vec::new();
        for round in 0..3 {
            for n in 0..count {
                let flags = match (n % 3, round) {
                    (0, 1..) => continue,
                    (2, 2) => DUPLICATE | 1,
                    _ => 1,
                };
                let hit_index = (n % 2 == 0).then_some(round - 1);
                let name = format!("a:read:{n}");
                names.add(&name, flags, hit_index).unwrap();
                if n % 3 == 2 {
                    expected.push((name, flags, hit_index));
                }
            }
        }
        assert!(names.pieces.iter().all(|pieces| pieces.len() > 1));
        let mut found = names.disagreeing().unwrap();
        found.sort_by(|a, b| a.0.cmp(&b.0));
        expected.sort_by(|a, b| a.0.cmp(&b.0));
        assert!(found == expected);
    }
}
