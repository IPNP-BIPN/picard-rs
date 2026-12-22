//! `buildSortedReadEndLists` on several threads: MarkDuplicates' first pass over a clean BAM that is
//! not sorted by name.
//!
//! Each thread builds the read ends of its pieces of the file. The mates are found in the order of
//! the file, as which of two reads comes first counts: the reads that wait for theirs are in shards
//! by name, and each shard goes from piece to piece, so that as many threads look at once.

use std::sync::atomic::{AtomicU64, Ordering::Relaxed};

use htsjdk_bam::tag::Tag;
use picard_markduplicates::{Batch, Gathering, Record, Waiting, SHARDS};

use crate::bam_pieces::{Relay, Work};
use crate::bam_stream::{cores, AsRead, Records};

struct Gather<'a, F> {
    ends: &'a Gathering<'a>,
    coordinate: bool,
    summarize: F,
    shards: Vec<Relay<Waiting>>,
    /// The number of the first unplaced read of a coordinate-sorted file, which ends the pass.
    last: AtomicU64,
}

#[derive(Default)]
struct Part {
    batch: Batch,
    record: Record,
    /// The program ids met, and in which record first.
    programs: Vec<(Option<String>, u64)>,
}

impl<F: Fn(&AsRead, &mut Record) + Sync> Work for Gather<'_, F> {
    type Part = Part;

    fn begin(&self) -> Part {
        Part::default()
    }

    fn accept(&self, part: &mut Part, read: &mut AsRead) -> bool {
        let record = &*read.record;
        record.tags.with_str(Tag::new(b"PG"), |id| {
            if !part.programs.iter().any(|(held, _)| held.as_deref() == id) {
                part.programs.push((id.map(str::to_string), read.number));
            }
        });
        let unmapped = record.flags & 0x4 != 0;
        if self.coordinate && record.reference_index == -1 {
            self.last.fetch_min(read.number, Relaxed);
            // The records are held to be in order: none that follows is placed, and one that says
            // it is mapped all the same is for the reader of the whole file.
            return unmapped;
        }
        (self.summarize)(read, &mut part.record);
        if record.flags & (0x1 | 0x4 | 0x8 | 0x100 | 0x800) == 0x1 && part.record.read_group == -1 {
            return false;
        }
        (self.ends).push(&mut part.batch, &part.record, read.number as usize);
        true
    }

    fn end(&self, part: &mut Part, number: u64) -> bool {
        let batch = &mut part.batch;
        let found = self.shards.iter().enumerate().all(|(shard, waiting)| {
            let pair = |waiting: &mut Waiting| self.ends.pair(batch, shard, waiting);
            waiting.pass(number, pair).is_some()
        });
        found && self.ends.put(batch).is_ok()
    }

    fn done(&self) -> bool {
        self.last.load(Relaxed) != u64::MAX
    }

    fn stop(&self) {
        self.shards.iter().for_each(Relay::stop);
    }
}

/// Gathers the ends of `records`, each made a [`Record`] by `summarize`, and gives the program ids of
/// those that the pass goes through, in the order they are met in (`None` being no id). `Err` has the
/// records back where only a read from first to last can answer; what `ends` has is then of no use.
pub fn gather(
    records: Records,
    ends: &Gathering,
    coordinate: bool,
    summarize: impl Fn(&AsRead, &mut Record) + Sync,
) -> Result<Vec<Option<String>>, Records> {
    let shard = || Relay::new(cores(), Waiting::default());
    let work = Gather {
        ends,
        coordinate,
        summarize,
        shards: std::iter::repeat_with(shard).take(SHARDS).collect(),
        last: AtomicU64::new(u64::MAX),
    };
    let parts = records.share(false, coordinate, &work)?;
    let last = work.last.into_inner();
    let programs = parts.into_iter().flat_map(|part| part.programs);
    let mut programs: Vec<_> = programs.filter(|(_, number)| *number <= last).collect();
    programs.sort_by_key(|(_, number)| *number);
    let mut seen = Vec::new();
    for (id, _) in programs {
        if !seen.contains(&id) {
            seen.push(id);
        }
    }
    Ok(seen)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bam_stream::Input;
    use picard_markduplicates::{base_quality_score, Options, ReadEndsBuilder, Span, Spill};

    /// The sets and the program ids are the same gathered by several threads as record by record,
    /// up to the first unplaced read.
    #[test]
    fn what_is_gathered_is_the_same_on_several_threads() {
        let dir = std::env::temp_dir();
        let bam = dir.join(format!("gather-{}.bam", std::process::id()));
        let bam = bam.display().to_string();
        let head = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:900000\n@RG\tID:g\tSM:s\n";
        // Blocks of a hundred first reads and their mates, four pairs at each two places.
        crate::bam_pieces::tests::write_bam(&bam, head, |i, bases, qualities| {
            let (block, within) = (i / 200, i % 200);
            let (pair, second) = (block * 100 + within % 100, within / 100);
            let start = |second: usize| block * 1000 + 1 + second * 500 + within % 100 / 4 * 5;
            let (length, name) = (bases.len(), format!("A:1:1101:{pair}:{pair}"));
            let placed = format!(
                "{name}\t{}\tchr1\t{}\t60\t{length}M\t=\t{}\t0",
                [65, 129][second],
                start(second),
                start(1 - second)
            );
            let (place, program) = match i {
                0..29_000 => (placed, i % 2),
                _ => (format!("r{i}\t4\t*\t0\t0\t*\t*\t0\t0"), i - 29_000 + 2),
            };
            format!("{place}\t{bases}\t{qualities}\tRG:Z:g\tPG:Z:p{program}\n")
        });
        let options = Options::default();
        let gathering = || {
            Gathering::new(&options).on(3).spilling(Spill {
                max_in_ram: 5000,
                tmp_dir: dir.clone(),
            })
        };
        let summarize = |read: &AsRead, marked: &mut Record| {
            let record = &*read.record;
            marked.name = record.read_name.to_string();
            marked.flags = record.flags;
            marked.reference_index = record.reference_index;
            marked.alignment_start = record.alignment_start;
            marked.mate_reference_index = record.mate_reference_index;
            marked.mate_alignment_start = record.mate_alignment_start;
            marked.base_quality_score = base_quality_score(&record.base_qualities);
            marked.span = Span::of(&record.cigar);
        };
        let open = || Input::open(&bam).unwrap().into_parts().1;

        let ends = gathering();
        let programs = gather(open(), &ends, true, summarize);
        let programs = programs.ok().expect("a clean file");
        assert_eq!(programs, ["p0", "p1", "p2"].map(|id| Some(id.to_string())));
        let shared = ends.decide().unwrap();

        let (mut ends, mut record) = (ReadEndsBuilder::new(gathering(), false), Record::default());
        let mut records = open().lend();
        while let Some(read) = records.next_encoded() {
            if read.record.reference_index == -1 {
                break;
            }
            summarize(&read, &mut record);
            ends.push(&record).unwrap();
        }
        let alone = ends.decide().unwrap();
        assert!(!alone.duplicate_indexes.is_empty() && !alone.optical_indexes.is_empty());
        assert_eq!(format!("{shared:?}"), format!("{alone:?}"));
        std::fs::remove_file(&bam).ok();
    }
}
