# 0017. A clean BAM is shared out by the piece

**Status:** proposed, in the pull request that brings it (#574)
**Date:** 2026-12-22

## Why this exists

After [0014](0014-sortsam-reads-and-sorts-on-every-core.md) and
[0015](0015-the-reader-holds-little-and-reads-once.md) one thread still took every record of most
tools: from the threads that decode, through the tool's own work, to the threads that deflate. The
wall time could not go below that thread's, and what a record cost beside its inflating and its
deflating was mostly its way from one thread to the next. And the tools that mark duplicates, or
count them, held something of every read.

## What changed

* **A thread keeps what it reads** (`bam_pieces.rs`). It takes the next 192 KiB of the file, whole
  blocks of it, or as many as inflate to 2 MiB if that is less, inflates them, learns from the thread
  that has the blocks before where the first record begins, and decodes the records for the tool's
  work on the same thread. A tool that only counts has one accumulator for each thread, added up at
  the end; one whose records matter in their order has a short turn for each piece.
* **It writes what it made of it** (`rewrite.rs`). The bytes left of a block, the place of the next
  block in the file and the index go from piece to piece, so the blocks are cut where one writer
  cuts them, and the file and its index are those of one writer, byte for byte.
* **A sort fills, spills and merges on every thread** (`sort_sam/runs.rs`). A run holds the records
  as the BAM does, so that they are neither decoded nor encoded again. A run no longer leaves out
  the part of a read name that the name before it has (0015): the temporary files are 15 to 20%
  larger.
* **What waits for a later record is a window** (`window.rs`, `gather_ends.rs`, `mates.rs`): what a
  piece leaves open goes to the next one. The read ends of MarkDuplicates go to sorted runs on disk,
  as Picard's do, and the tools of the table below hold nothing of every read any more.

A file that is not clean is read in turn, as before: one with a damaged block, a record that does
not decode or does not pass validation in silence, or records out of the order the tool needs. The
threads give up, what they wrote is taken back, and the file is read again from the start by the
code that was there, which gives the message, and leaves the files, that it always did.

MergeBamAlignment reads its two files in turn and merges the reads on every thread. That pass is
silent: at a record that validation has something to say of, or a read that is refused, the merge
begins again in turn, with all the tags of each read. An output that goes to a pipe as the reads are
merged cannot be begun again, so there the merge is in turn from the start.

## What it relies on

Sums that do not depend on their order. Counts are integers. Where Picard adds up doubles that are
not whole, the tool adds them in the order of the file (`fold_in_turn`), or keeps what it adds until
the end.

`tests/shared_out.rs` holds all of it to account: each tool runs on a BAM and on the text of the same
records, which is read in turn, and has to make the same files. On its first run it found that this
work had left DownsampleSam counting no bases in its METRICS_FILE, which no golden had shown.

A tool decodes only the tags and the bases it looks at, but a refusal shows a read whole, and as the
tool has changed it by then. `tests/what_is_said.rs` has the tools that show one. The covering arrays in
CI found two of them that did not, AddOrReplaceReadGroups and MergeBamAlignment.

## The measurement

`docs/speed.md` has every tool. Times depend on what else the machine does; the instructions retired
and the peak memory do not, so those were compared first, on the whole of the bench BAM (17 million
reads), for the 110 rows of `tools/speed/rows.txt` that both sides ran at e3801e9c, half way through
this work: 24,288 billion instructions before, 12,915 after.

| peak RSS, MiB | before | after |
|---|---:|---:|
| MarkDuplicates | 4128 | 112 |
| SimpleMarkDuplicatesWithMateCigar | 7844 | 61 |
| CollectUmiPrevalenceMetrics | 6343 | 60 |
| CheckDuplicateMarking | 3701 | 42 |
| EstimateLibraryComplexity | 1028 | 80 |

These are of an Apple M4 Max. The Throughput job in CI has the x86-64 figures.

## Where the floor is

For a tool that writes a BAM, libdeflate at level 5, whose bytes CI's deflater job pins: 40 to 60% of
its CPU. For one that only reads, libdeflate's inflater: 30 to 57%. MarkDuplicates still holds the reads
whose mate has not come, which grows with the pairs that lie far apart, as Picard's map does.

What is still read in turn: MergeSamFiles, MarkDuplicatesWithMateCigar, SplitSamByNumberOfReads,
SplitSamByLibrary, ViewSam, RevertSam with SANITIZE, MarkDuplicates and FixMateInformation on a file
in the order of the names, and every tool that reads VCF text.
