# Known limits

Where picard-rs does not give Picard 3.5.0's output, and why. Anything not listed here that
differs from Picard's output is a bug (see [Reporting a difference](../README.md#reporting-a-difference)).

## Refusals

A refusal stops with a non-zero status and a message naming the reason; picard-rs never answers
with a different output instead.

- **Queryname sort of paired records flagged both or neither first and second of pair.**
  `SortSam` and `MergeSamFiles` with `SORT_ORDER=queryname` refuse such input
  (`UnorderableRecords`). Picard's queryname comparator cannot order these records consistently,
  so Picard's output is whatever its sort's internal sequence of comparisons makes of them, or an
  `IllegalArgumentException("Comparison method violates its general contract!")`. That is an
  implementation detail rather than a specification, and reproducing it would mean copying
  GPL2 JDK code. Well-formed input, and every coordinate sort, is unaffected.
  [Decision 0016](decisions/0016-jdk-derived-code-is-rewritten-or-withdrawn.md) records Picard's
  measured outputs on the test inputs.
