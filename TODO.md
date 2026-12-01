# To do

## Next release

- **Transcript overlap of indels at transcript boundaries.**
  [`add_transcript_strand()`](https://steverozen.github.io/mSigSpectra/reference/add_transcript_strand.md)
  decides whether a variant is in a transcript from `POS` alone. For an
  indel, `POS` is the unmutated context base before the inserted or
  deleted bases, so:
  - a deletion whose `POS` is a transcript’s last base counts as in the
    transcript, although all its deleted bases are outside it, and
  - a deletion whose `POS` is the base before a transcript’s first base
    counts as not in the transcript, although all its deleted bases are
    inside it.

  Fix: test the deleted bases (`POS + 1` to `POS + nchar(REF) - 1`) for
  deletions, and decide on a rule for insertions (between `POS` and
  `POS + 1`) and for deletions that cross a boundary. Update the
  documentation of
  [`add_transcript_strand()`](https://steverozen.github.io/mSigSpectra/reference/add_transcript_strand.md)
  and add tests for both edge cases on both strands. ICAMS has the same
  behavior, so note the change in NEWS.md as a difference from ICAMS.
  Found 2026-12-01.
