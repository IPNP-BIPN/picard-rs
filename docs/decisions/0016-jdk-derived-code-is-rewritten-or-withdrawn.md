# 0016: Code taken from the JDK's implementation is rewritten from behaviour, or withdrawn

Status: accepted, 2026-12-08. The withdrawal of the queryname order below changes what SortSam and
MergeSamFiles do on malformed input; Benjamin accepted it on 2026-12-08.

## Context

OpenJDK source is GPL2 and is not portable into this MIT program (htsjdk-rs decision 0014). A
provenance audit (2026-12-07) found three things here that reproduced it:

- `java_sort.rs` was `java.util.TimSort`, "comparison for comparison, down to the exception", used
  to order queryname-sorted records that `SAMRecordQueryNameComparator` cannot order consistently.
- `merge_vcfs.rs` carried `java.util.PriorityQueue`'s `offer` and `poll` "step for step", under
  the JDK's private method names; `merge_sam_files.rs` had its own copy of the same heap.
- `umi_aware.rs` summed with the JDK's `Collectors.summingDouble` loop, local names included.

## Decision

### The heap and the sum are rewritten from behaviour

Written by an implementer given this record and the callers, and not the old bodies or any JDK
source (a search showed it four lines of one old body; none of them was reused). Outside the repository, the new heap was run against the JDK-derived heap it replaces
(20,000 random runs, heavy in ties) and the new sum against the old one (200,000
lists with NaN, infinities and random bit patterns): identical every time.

**The heap** is the textbook array-backed binary min-heap (Williams 1964; Cormen et al.,
*Introduction to Algorithms*, chapter 6), which is what the Java class documents itself to be, with
these tie rules, which reach the output:

- The children of index `i` are `2i + 1` and `2i + 2`.
- Push appends and, while the element is strictly less than its parent, swaps it upward. It stops
  at a parent it is equal to.
- Pop takes the root, removes the last element and, if any remain, puts it at the root and moves
  it down: the smaller child is the left one unless the left is strictly greater than the right;
  if the moving element is strictly greater than that child, swap and continue, otherwise stop.

**The sum** is compensated (Kahan) summation, as the Javadoc of `Collectors.summingDouble` says,
with two details measured on JDK 17 (gatk-rs, traced in the GATK oracle container): the textbook
loop (Higham, algorithm 4.2: `y = x - c`, `t = s + y`, `c = (t - s) - y`, `s = t`) with a plain sum
kept beside it; the result is `s - c`, the compensation subtracted; and if that is NaN while the
plain sum is infinite, the answer is the plain sum.

### The queryname order of malformed records is withdrawn

Over records that are each exactly one of first and second of pair, the queryname comparator is a
total preorder, every stable sort gives the one answer, and picard-rs keeps Rust's. A paired record
flagged both or neither makes the comparator intransitive, and then Picard's order is whatever
TimSort's sequence of comparisons makes of it, or an `IllegalArgumentException("Comparison method
violates its general contract!")`. That sequence is the implementation, not a specification, so it
cannot be rewritten from behaviour.

picard-rs now refuses such input by name instead of producing a different order. What Picard 3.5.0
does on the test inputs, measured in its oracle container (`SortSam SORT_ORDER=queryname`, FNV-1a
over the records' `XI` in output order), stays recorded here and in the test that asserts the
refusal:

| records | Picard 3.5.0 |
|---|---|
| 600 | order hash `0x86a4751ccb9c398d` |
| 5000 | order hash `0xedd22057bbe5cac1` |
| 8000 | `IllegalArgumentException: Comparison method violates its general contract!` |

The alternative, Rust's stable sort, would produce a deterministic order Picard does not, without
saying so.

## Consequences

- SortSam and MergeSamFiles with `SORT_ORDER=queryname` refuse records flagged both or neither
  first and second of pair. Picard sorts them, or throws.
  [known-limits.md](../known-limits.md) lists it.
- Java PR: does not apply to the rewrite. A candidate for Picard, not prepared: reject paired
  records flagged both or neither first and second of pair before a queryname sort, since the
  comparator cannot order them.
