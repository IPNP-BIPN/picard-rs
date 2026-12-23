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
use std::io;
use std::os::unix::fs::FileExt;
use std::path::PathBuf;
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::{Mutex, OnceLock, PoisonError};

use rayon::prelude::*;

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
    parts: Vec<Mutex<Part>>,
    file: OnceLock<File>,
    written: AtomicU64,
}

#[derive(Default)]
struct Part {
    /// The end of the part, still to be written.
    end: Vec<u8>,
    /// Where in the file the rest of it is, and how long each piece is.
    pieces: Vec<(u64, usize)>,
}

/// A record as [`Names`] gives it back: its name, its flags, and its `HI` if that is a number.
pub type Named = (String, u16, Option<i64>);

impl Names {
    pub fn new(tmp_dir: PathBuf) -> Self {
        Names {
            tmp_dir,
            parts: (0..PARTS).map(|_| Mutex::default()).collect(),
            file: OnceLock::new(),
            written: AtomicU64::new(0),
        }
    }

    /// The record that is at `number` in the file.
    pub fn add(
        &self,
        number: u64,
        name: &str,
        flags: u16,
        hit_index: Option<i64>,
    ) -> io::Result<()> {
        use std::hash::BuildHasher;
        let hash = foldhash::fast::FixedState::default().hash_one(name);
        let part = &self.parts[hash as usize % PARTS];
        let mut part = part.lock().unwrap_or_else(PoisonError::into_inner);
        let Part { end, pieces } = &mut *part;
        end.extend_from_slice(&number.to_le_bytes());
        end.extend_from_slice(&(name.len() as u32).to_le_bytes());
        end.extend_from_slice(&flags.to_le_bytes());
        end.push(u8::from(hit_index.is_some()));
        if let Some(hit_index) = hit_index {
            end.extend_from_slice(&hit_index.to_le_bytes());
        }
        end.extend_from_slice(name.as_bytes());
        if end.len() >= PART_BYTES {
            let file = match self.file.get() {
                Some(file) => file,
                None => {
                    let new = crate::liftover_vcf::unlinked_file(&self.tmp_dir)?;
                    self.file.get_or_init(|| new)
                }
            };
            let at = self.written.fetch_add(end.len() as u64, Ordering::Relaxed);
            file.write_all_at(end, at)?;
            pieces.push((at, end.len()));
            end.clear();
        }
        Ok(())
    }

    /// The records of every name whose records do not all have the same duplicate flag, in the order
    /// of the file.
    // shortcut: these are held in RAM, where Picard's sort is on disk; a marking with hundreds of
    // millions of them would need the same of them.
    pub fn disagreeing(self) -> io::Result<Vec<Named>> {
        let file = self.file.get();
        let disagreeing = self.parts.into_par_iter().map(|part| {
            let Part { end, pieces } = part.into_inner().unwrap_or_else(PoisonError::into_inner);
            let mut part = vec![0; pieces.iter().map(|(_, length)| length).sum()];
            let mut rest = &mut part[..];
            for (at, length) in pieces {
                let (piece, after) = rest.split_at_mut(length);
                let file = file.expect("written to");
                file.read_exact_at(piece, at)?;
                rest = after;
            }
            part.extend_from_slice(&end);
            Ok(disagreeing_of(&part))
        });
        let disagreeing: io::Result<Vec<Vec<(u64, Named)>>> = disagreeing.collect();
        let mut disagreeing: Vec<_> = disagreeing?.into_iter().flatten().collect();
        disagreeing.sort_unstable_by_key(|(number, _)| *number);
        Ok(disagreeing.into_iter().map(|(_, named)| named).collect())
    }
}

/// [`Names::disagreeing`] of one part, with the place of each record in the file.
fn disagreeing_of(part: &[u8]) -> Vec<(u64, Named)> {
    // Each name's first flag, and whether another record has the other one.
    let mut names: foldhash::HashMap<&[u8], (bool, bool)> = Default::default();
    for (_, name, flags, _) in records_of(part) {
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
    if !names.values().any(|(_, mixed)| *mixed) {
        return Vec::new();
    }
    let mixed = records_of(part).filter(|(_, name, ..)| names[name].1);
    let named = mixed.map(|(number, name, flags, hit_index)| {
        let name = std::str::from_utf8(name).expect("a name as it was added");
        (number, (name.to_string(), flags, hit_index))
    });
    named.collect()
}

const DUPLICATE: u16 = 0x400;

/// The records [`Names::add`] put in a part.
fn records_of(mut part: &[u8]) -> impl Iterator<Item = (u64, &[u8], u16, Option<i64>)> {
    std::iter::from_fn(move || {
        let (number, rest) = part.split_first_chunk()?;
        let (length, rest) = rest.split_first_chunk()?;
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
        let number = u64::from_le_bytes(*number);
        Some((number, name, u16::from_le_bytes(*flags), hit_index))
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Enough records for each part to go to disk, a third of them alone, a third in agreement.
    #[test]
    fn the_names_that_disagree_come_back_with_all_their_records() {
        let names = Names::new(std::env::temp_dir());
        let count = 200_000;
        let mut expected = Vec::new();
        let mut number = 0;
        for round in 0..3 {
            for n in 0..count {
                let flags = match (n % 3, round) {
                    (0, 1..) => continue,
                    (2, 2) => DUPLICATE | 1,
                    _ => 1,
                };
                let hit_index = (n % 2 == 0).then_some(round - 1);
                let name = format!("a:read:{n}");
                names.add(number, &name, flags, hit_index).unwrap();
                number += 1;
                if n % 3 == 2 {
                    expected.push((name, flags, hit_index));
                }
            }
        }
        let written = |part: &Mutex<Part>| part.lock().unwrap().pieces.len() > 1;
        assert!(names.parts.iter().all(written));
        assert!(names.disagreeing().unwrap() == expected);
    }
}
