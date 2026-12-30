# Changelog

## mSigSpectra 0.1.4

### Bug fixes

- [`annot_vcf_to_476_catalog()`](https://steverozen.github.io/mSigSpectra/reference/annot_vcf_to_476_catalog.md),
  [`annot_vcf_to_89_catalog()`](https://steverozen.github.io/mSigSpectra/reference/annot_vcf_to_89_catalog.md)
  and
  [`annot_vcf_to_83_catalog()`](https://steverozen.github.io/mSigSpectra/reference/annot_vcf_to_83_catalog.md)
  no longer discard variants without saying so. Each tallied its
  mutation class labels and then joined the tally against
  [`catalog_row_order()`](https://steverozen.github.io/mSigSpectra/reference/catalog_row_order.md).
  This was previously a programming error, and it kept only the
  canonical class labels, so mutation counts that did not have one of
  the canonical class labels were silently lost. The problem was
  concentrated in the multi-base repeat channels. The functions now
  stop, naming the offending mutation class labels, and distinguish two
  cases: strings written under the closed-interval convention, such as
  `"Del2:U1:R(5,9)"` where the class label (row order) has
  `"Del2:U1:R(5,)"`, which convert cleanly with
  [`change_476_type_ids_to_open_intervals()`](https://steverozen.github.io/mSigSpectra/reference/change_476_type_ids_to_open_intervals.md)
  or
  [`change_89_type_ids_to_open_intervals()`](https://steverozen.github.io/mSigSpectra/reference/change_89_type_ids_to_open_intervals.md);
  and strings that match no category under either convention, which
  cannot be categorized. An input holding both spellings of one class is
  reported separately, because converting it would merge the counts of
  the two mutational classes silently.

- The spectra now count every variant when two variants are at one
  position. A variant is identified by `CHROM`, `POS`, `REF` and `ALT`,
  and only VCF rows that agree on all four are counted once.
  [`vcf_to_sbs_catalog()`](https://steverozen.github.io/mSigSpectra/reference/vcf_to_sbs_catalog.md)
  already counted two substitutions at one position that were on two
  rows. Three cases changed:

  - Two indel rows in a VCF with the same `CHROM` and `POS` but
    different `REF`. A VCF writes an indel in a repeat at the base to
    the left of the repeat, so a tract of 9 A can have a 1 bp insertion
    and a 1 bp deletion at one position in the same tumor. Previously
    only the first row was counted, with a warning that one `ALT` had
    been chosen arbitrarily. Now each is counted in its own category,
    and a message lists the positions.
  - Two indel rows in a VCF with the same `CHROM`, `POS` and `REF` but
    different `ALT`, such as two different insertions. Previously
    [`check_and_remove_discarded_variants()`](https://steverozen.github.io/mSigSpectra/reference/check_and_remove_discarded_variants.md),
    which
    [`annotate_id_vcf()`](https://steverozen.github.io/mSigSpectra/reference/annotate_id_vcf.md)
    calls, discarded both. It discarded two substitution rows of this
    kind as well.
  - One VCF row that lists several `ALT` alleles separated by commas,
    such as `REF = "G"`, `ALT = "A,C"`.
    [`split_vcf()`](https://steverozen.github.io/mSigSpectra/reference/split_vcf.md)
    and
    [`check_and_remove_discarded_variants()`](https://steverozen.github.io/mSigSpectra/reference/check_and_remove_discarded_variants.md)
    now split it into one row per allele, with a message, so it gives
    the same spectrum as the same alleles on separate rows. Previously
    the row was discarded. This applies to substitutions as well as
    indels. Each allele of a split row is rewritten as it would be on a
    row of its own, without the bases it shares with `REF`: the row
    `REF = "GCCCTCTC"`, `ALT = "GCTCTC,G"` becomes `GCC` to `G` and
    `GCCCTCTC` to `G`. A row with several alleles has one `REF`, long
    enough for its longest deletion, so a shorter deletion or an
    insertion on the same row would otherwise not be a plain indel and
    would be rejected.

  Two indels at one position are rare. In the 560 breast cancer genomes
  of Nik-Zainal et al. (2016, <https://doi.org/10.1038/nature17676>)
  there are 558 such positions among 369,342 annotated indels, in 13
  tumors, and 562 indels (0.15%) were not counted before this change. Of
  those, 554 were deletions, because that data set lists an insertion
  before a deletion at the same position. The new section “Two variants
  at one position” in
  [`?vcf_to_id_catalog`](https://steverozen.github.io/mSigSpectra/reference/vcf_to_id_catalog.md)
  has the details.

- A VCF row that is written with bases that `REF` and `ALT` share is now
  rewritten in its shortest form when that makes it a single base
  substitution, a doublet substitution or a plain insertion or deletion.
  Platypus, for example, writes the deletion of one A as `REF = "CAA"`,
  `ALT = "CA"`, and in one set of Platypus calls about one indel row in
  six is written this way. The row becomes `REF = "CA"`, `ALT = "C"`,
  and `REF = "ATG"`, `ALT = "AT"` becomes `REF = "TG"`, `ALT = "T"` one
  position to the right. Shared bases are removed at the end first and
  then at the start, and `POS` moves right by the number removed at the
  start. Previously
  [`annotate_id_vcf()`](https://steverozen.github.io/mSigSpectra/reference/annotate_id_vcf.md)
  rejected such a row as a complex indel.
  [`check_and_remove_discarded_variants()`](https://steverozen.github.io/mSigSpectra/reference/check_and_remove_discarded_variants.md)
  discarded `REF = "TA"`, `ALT = "TT"` as a wrong doublet substitution,
  and
  [`split_vcf()`](https://steverozen.github.io/mSigSpectra/reference/split_vcf.md)
  without that step classified it as a doublet. It is now the single
  base substitution A to T. A row that does not become one of these,
  such as `REF = "ACG"`, `ALT = "ATTTT"`, is left as written and
  rejected as before.

- [`annotate_id_vcf()`](https://steverozen.github.io/mSigSpectra/reference/annotate_id_vcf.md)
  no longer stops with an error when it is given a plain data frame (as
  oppolsed to a `data.table`) as a VCF and has to discard a row.

- [`annotate_id_vcf()`](https://steverozen.github.io/mSigSpectra/reference/annotate_id_vcf.md)
  no longer stops with an error when the VCF has a variant on the
  mitochondrial chromosome or on an unplaced contig such as
  `GL000220.1`. Such variants are discarded with a recorded reason, as
  was intended. The error was in
  [`check_and_remove_discarded_variants()`](https://steverozen.github.io/mSigSpectra/reference/check_and_remove_discarded_variants.md).

- [`annotate_sbs_or_dbs_vcf()`](https://steverozen.github.io/mSigSpectra/reference/annotate_sbs_or_dbs_vcf.md)
  no longer stops with an error when the VCF has a substitution on the
  mitochondrial chromosome or on an unplaced sequence. It removes such
  VCF rows with a warning and returns them in `discarded.variants`, as
  [`annotate_id_vcf()`](https://steverozen.github.io/mSigSpectra/reference/annotate_id_vcf.md)
  does for indels. Previously `discarded.variants` was always `NULL`,
  and the rows had to be removed with
  [`check_and_remove_discarded_variants()`](https://steverozen.github.io/mSigSpectra/reference/check_and_remove_discarded_variants.md)
  first.

- [`annotate_id_vcf()`](https://steverozen.github.io/mSigSpectra/reference/annotate_id_vcf.md)
  and
  [`annotate_sbs_or_dbs_vcf()`](https://steverozen.github.io/mSigSpectra/reference/annotate_sbs_or_dbs_vcf.md)
  no longer stop with an error when a GRCh37 VCF has a row on the
  Epstein-Barr virus sequence `NC_007605` or on the decoy sequence
  `hs37d5`. Both sequences are part of
  `BSgenome.Hsapiens.1000genomes.hs37d5` but are not in the transcript
  table. Such rows are now removed and returned in `discarded.variants`,
  as rows on the mitochondrial chromosome are. See “Backward
  compatibility” for the rule that now decides which rows are removed.

- The `count` column that
  [`add_transcript_strand()`](https://steverozen.github.io/mSigSpectra/reference/add_transcript_strand.md)
  adds, the number of transcripts a variant is in, was twice that number
  for two deletions of different lengths at one position. Such deletions
  have the same `ALT`, and the column was computed without `REF`. None
  of the spectra use the column.

- Warnings and errors about chromosome names now give the species as
  that of the reference genome. They used to read as if the species of
  the VCF were known. A message for a VCF without a name no longer has a
  gap where the name would be.

- [`annotate_sbs_or_dbs_vcf()`](https://steverozen.github.io/mSigSpectra/reference/annotate_sbs_or_dbs_vcf.md)
  no longer stops with an error when a substitution is within
  `seq_context_width` bases (10 unless changed) of the first or last
  base of its chromosome, so that its sequence context does not fit. The
  VCF row is returned in `discarded.variants` with the reason
  `"Sequence context extends beyond the end of the chromosome"`, and the
  other substitutions are annotated.

- [`annotate_id_vcf()`](https://steverozen.github.io/mSigSpectra/reference/annotate_id_vcf.md)
  gives an accurate reason when it rejects an indel whose `REF` and
  `ALT` share the first base but both have more than one base, such as
  `REF = "ACG"`, `ALT = "ATTTT"`:
  `"Complex indel: shorter allele has more than one base"`. Previously
  the reason said that `REF` did not match the reference genome,
  although it did. The same VCF rows are rejected as before.

- `gen_89_type_string()` now returns `"Del(C):R(6,)"` rather than
  `"Del(C):R(6,9)"` for a single-base C deletion in a repeat of 6 or
  more. Koh et al. spell this one class with a closed interval, but we
  decided this package and mSigPlot should standardize on the open
  convention to avoid having to add new mutational classes,
  e.g. `Del(C):R(10, )`.

- `gen_89_type_string()` raises an error for a single-base insertion of
  A or G, which must be reverse complemented to T or C first, as
  [`categorize_1_justified_indel()`](https://steverozen.github.io/mSigSpectra/reference/categorize_1_justified_indel.md)
  does. This branch held a
  [`browser()`](https://rdrr.io/r/base/browser.html) call, which does
  not stop a non-interactive run: execution fell through the whole
  if-chain and returned the final `"Del(3,):U(3,):R(3,)"`, classifying
  an insertion as a deletion. The branch is not reachable through
  [`annotate_id_vcf()`](https://steverozen.github.io/mSigSpectra/reference/annotate_id_vcf.md).

- Variants the categorizer could not classify, which carry a sentinel
  class string such as `"Context_too_short"`, are now excluded from the
  spectrum with a message saying how many and which. Previously the join
  discarded them in silence.

- [`vcf_to_sbs_catalog()`](https://steverozen.github.io/mSigSpectra/reference/vcf_to_sbs_catalog.md)
  and
  [`vcf_to_dbs_catalog()`](https://steverozen.github.io/mSigSpectra/reference/vcf_to_dbs_catalog.md)
  no longer count a substitution once per transcript when they are given
  a plain `data.frame` or a tibble.
  [`annotate_sbs_or_dbs_vcf()`](https://steverozen.github.io/mSigSpectra/reference/annotate_sbs_or_dbs_vcf.md)
  writes one VCF row per transcript, so a substitution in two
  overlapping genes has two rows, and the two functions remove the extra
  rows with `unique(vcf, by = ...)`. For a table that is not a
  `data.table`, [`unique()`](https://rdrr.io/r/base/unique.html) ignores
  `by`, so the substitution was counted twice. On one whole genome this
  raised the SBS96 total from 7,913 to 8,012. The counts were correct
  when the two functions were given the return value of
  [`annotate_sbs_or_dbs_vcf()`](https://steverozen.github.io/mSigSpectra/reference/annotate_sbs_or_dbs_vcf.md)
  unchanged, which is a `data.table`. The two functions now convert
  their input to a `data.table`.

- [`annotate_id_vcf()`](https://steverozen.github.io/mSigSpectra/reference/annotate_id_vcf.md)
  no longer stops with an error when an indel is so close to the end of
  its chromosome that its sequence context does not fit. The indel is
  returned in `discarded.variants` with the reason
  `"Sequence context extends beyond the end of the chromosome"`, and the
  other indels are annotated.

- An indel whose inserted or deleted bases include a base other than A,
  C, G or T, such as `REF = "A"`, `ALT = "AN"` or `ALT = "ANN"`, is now
  discarded by
  [`annotate_id_vcf()`](https://steverozen.github.io/mSigSpectra/reference/annotate_id_vcf.md)
  with the reason
  `"Inserted or deleted sequence has a base other than A, C, G or T"`.
  Its repeat count and its microhomology cannot be determined. Before, a
  single-base indel of this kind stopped
  `vcf_to_id_catalog(type = "ID83")` with an error, because the 83-type
  classifier labeled it `"INS:N:1:0"`, which is not valid indel class
  label. A longer one, such as the insertion of `NN`, was counted as an
  ordinary insertion. Both are rare: the PCAWG consensus indel calls of
  2,783 tumors have 6 of them. The 83-type classifier itself now returns
  `"Cannot categorize indel of N"` for a single undetermined base, as
  the 89-type and 476-type classifiers do.

- `utils` is declared in `Imports`. The namespace already imported
  [`head()`](https://rdrr.io/r/utils/head.html) and
  [`write.csv()`](https://rdrr.io/r/utils/write.table.html) from it.

### Backward compatibility

- [`annotate_id_vcf()`](https://steverozen.github.io/mSigSpectra/reference/annotate_id_vcf.md),
  [`annotate_sbs_or_dbs_vcf()`](https://steverozen.github.io/mSigSpectra/reference/annotate_sbs_or_dbs_vcf.md)
  and
  [`justify_id_vcf()`](https://steverozen.github.io/mSigSpectra/reference/justify_id_vcf.md)
  now decide which VCF rows to annotate by comparing the chromosome of
  each row with the reference genome and with the transcript table.
  Until now they removed rows by a list of name patterns (`GL`, `KI`,
  `random`, `M`, `JH`, `fix`, `alt`, `Hs`). Two new arguments control
  the two tests:

  - `not_in_genome`, for a chromosome that is not a sequence of the
    reference genome: `"stop"` stops with an error, as before, and
    `"drop"` removes the rows. `"drop"` makes it possible to annotate a
    VCF with rows on sequences that the genome package lacks, such as
    `chrEBV`. It still stops when the genome has none of the chromosomes
    of the VCF.
  - `not_in_transcripts`, for a chromosome that is in the genome but not
    in the transcript table: `"drop"` removes the rows, and `"stop"`
    stops with an error.

  For `"GRCh37"`, `"GRCh38"` and `"GRCm38"` the transcript tables of the
  package have the autosomes, X and Y, and the same VCF rows are
  annotated as before. This was checked on the chromosome names of 8,858
  VCFs of eight data sets. Three things do change:

  - The reason in `discarded.variants` is now
    `Chromosome is not in the transcript table` or
    `Chromosome is not in the reference genome`. It was
    `Chromosome name contains "M"` and the like.
  - For a BSgenome object of a genome package without a transcript
    table, and without `trans_ranges`, only the first test is made.
    Variants on every sequence of the genome are annotated, the
    mitochondrial chromosome included, and a message says so. The name
    patterns removed some of those VCF rows and missed others. For
    `BSgenome.Hsapiens.UCSC.hg19` they left 48 sequences that are not an
    autosome, X or Y.
  - `M` and `MT`, with or without `chr`, are both read as the
    mitochondrial chromosome when the genome is looked up.

  [`check_and_remove_discarded_variants()`](https://steverozen.github.io/mSigSpectra/reference/check_and_remove_discarded_variants.md),
  which is not given a reference genome, is unchanged and still uses the
  name patterns, now with `NC_007605` and `hs37d5` added.

- Every exported function that takes a VCF as a `data.frame`, a
  `data.table` or a tibble now converts it to a `data.table` first. A
  `data.table` is copied. The three classes therefore give the same
  results, every VCF table that is returned is a `data.table`, and the
  table of the caller is not changed. Four return values changed class.
  [`add_seq_context()`](https://steverozen.github.io/mSigSpectra/reference/add_seq_context.md)
  returned a table of the class it was given.
  [`check_and_remove_discarded_variants()`](https://steverozen.github.io/mSigSpectra/reference/check_and_remove_discarded_variants.md),
  [`add_transcript_strand()`](https://steverozen.github.io/mSigSpectra/reference/add_transcript_strand.md)
  and
  [`justify_id_vcf()`](https://steverozen.github.io/mSigSpectra/reference/justify_id_vcf.md)
  returned a table without rows as it was given. The new tests in
  `test_vcf_table_class.R` run every step on a `data.frame` and on a
  `data.table` and compare the results.

- New exported functions
  [`change_476_type_ids_to_closed_intervals()`](https://steverozen.github.io/mSigSpectra/reference/change_476_type_ids_to_closed_intervals.md)
  and
  [`change_89_type_ids_to_closed_intervals()`](https://steverozen.github.io/mSigSpectra/reference/change_89_type_ids_to_closed_intervals.md),
  the exact inverses of
  [`change_476_type_ids_to_open_intervals()`](https://steverozen.github.io/mSigSpectra/reference/change_476_type_ids_to_open_intervals.md)
  and
  [`change_89_type_ids_to_open_intervals()`](https://steverozen.github.io/mSigSpectra/reference/change_89_type_ids_to_open_intervals.md).
  They rewrite the canonical open-ended repeat bins, such as
  `"Del(C):R(6,)"` and `"Del2:U1:R(5,)"`, in the bounded spelling.
  Applied to `catalog_row_order()$ID476` the 476 version changes 23 of
  the 476 names and reproduces the row names (mutation class labels) of
  `liu_et_al_476_spectra.tsv`, a set of spectra built before 0.1.4,
  exactly. The 89 version changes 23 of the 89 names. Its result is not
  the set of mutation class labels of a spectrum built before 0.1.4, in
  which only `"Del(C):R(6,9)"` was bounded. To compare with such a
  spectrum, convert its row names with
  [`change_89_type_ids_to_open_intervals()`](https://steverozen.github.io/mSigSpectra/reference/change_89_type_ids_to_open_intervals.md).
  Relabeling is one to one, so the counts are not merged or lost. The
  open-interval spelling remains canonical: it is what
  [`catalog_row_order()`](https://steverozen.github.io/mSigSpectra/reference/catalog_row_order.md)
  holds and what the functions that build spectra require.

- [`vcf_to_id_catalog()`](https://steverozen.github.io/mSigSpectra/reference/vcf_to_id_catalog.md)
  now returns the attributes `n_uncategorized` and
  `uncategorized_types`, which
  [`annot_vcf_to_83_catalog()`](https://steverozen.github.io/mSigSpectra/reference/annot_vcf_to_83_catalog.md),
  [`annot_vcf_to_89_catalog()`](https://steverozen.github.io/mSigSpectra/reference/annot_vcf_to_89_catalog.md)
  and
  [`annot_vcf_to_476_catalog()`](https://steverozen.github.io/mSigSpectra/reference/annot_vcf_to_476_catalog.md)
  already set. They give the number of variants that were left out of
  the spectrum because the classifier could not classify them, and their
  labels. Until now
  [`vcf_to_id_catalog()`](https://steverozen.github.io/mSigSpectra/reference/vcf_to_id_catalog.md)
  dropped the two attributes, and the message was the only sign of such
  variants.

- The help for `clip_le_9` now says that the row names are the same for
  both values. With `clip_le_9 = TRUE` a row with an open-ended repeat
  count, such as `Del(C):R(6,)`, holds only the indels in repeats of up
  to 9 units, a few other rows lose indels too, and the spectrum does
  not record which value was used.

- `gen_89_type_string()` takes `open_interval_format`, defaulting to
  `TRUE`, matching `gen_476_type_string()`. Note that neither function
  is exported and that
  [`categorize_1_justified_indel()`](https://steverozen.github.io/mSigSpectra/reference/categorize_1_justified_indel.md)
  calls both with the default, so annotating a VCF in the old convention
  is not supported. Use the `change_*_to_closed_intervals()` functions
  above to relabel output instead.

### Other changes

- [`split_vcf()`](https://steverozen.github.io/mSigSpectra/reference/split_vcf.md)
  gives a message when a VCF has single base substitutions at adjacent
  positions and no doublet substitution row, with the number of such
  pairs. Some variant callers write a doublet as two single base
  substitutions, and the doublet spectrum of such a VCF is empty.
  [`split_vcf()`](https://steverozen.github.io/mSigSpectra/reference/split_vcf.md)
  still does not merge the rows.

- `FILTER_PASS = TRUE` warns when it keeps no rows at all, listing the
  `FILTER` values that are present and suggesting the caller check
  whether the VCF uses that convention. Some VCFs write `"."` for every
  variant, so the setting returned an empty spectrum for them. Its
  documentation now says that it tests for the literal `"PASS"`, which
  is stricter than
  [`read_vcf()`](https://steverozen.github.io/mSigSpectra/reference/read_vcf.md),
  whose `filter = TRUE` also accepts `"."` and `""`.

- New tests in `test_catalog_no_silent_drop.R` assert that the total of
  a spectrum equals the number of variants it was given, that the three
  classifications of a packaged sample have equal totals, and that every
  mutation class label the annotator emits is a row of the matching row
  order. The suite did not check the total of a spectrum before, which
  is why the silent drop went unnoticed. The three totals of a sample
  can still differ by a rare kind of indel: one in a repeat run that has
  an undetermined base (`N`) of the reference genome right before or
  after it is counted in the ID83 spectrum and left out of the ID89 and
  ID476 spectra (see the section “When the three schemes count different
  indels” in
  [`?vcf_to_id_catalog`](https://steverozen.github.io/mSigSpectra/reference/vcf_to_id_catalog.md)).

- The compiled routine is registered with `R_forceSymbols()`, which
  `R CMD check` in R-devel now asks for.
  [`.Call()`](https://rdrr.io/r/base/CallExternal.html) reaches it only
  through its registered symbol, as the package already did.

### New features and documentation

- New function
  [`build_one_file_rosetta()`](https://steverozen.github.io/mSigSpectra/reference/build_one_file_rosetta.md),
  which writes an xlsx “Rosetta stone” for one indel VCF: each indel
  class in the ID476, ID89 and ID83 schemes, the number of indels in it,
  and example indels in their sequence context. Needs the suggested
  package ‘openxlsx2’.
- New function
  [`add_dna_region()`](https://steverozen.github.io/mSigSpectra/reference/add_dna_region.md),
  which labels each variant genic (`"G"`) or intergenic (`"I"`) from
  `trans.strand`, as ICAMS does.
  [`annotate_id_vcf()`](https://steverozen.github.io/mSigSpectra/reference/annotate_id_vcf.md)
  does not call it.
- New example file `inst/extdata/annotated-ID-GRCh37/`
  `HepG2_Duo_100pM_2mth_cl2.annotated.indel.vcf.gz`: annotated indels
  from a HepG2 clone exposed to 100 pM duocarmycin SA for 2 months, used
  in the tests of
  [`build_one_file_rosetta()`](https://steverozen.github.io/mSigSpectra/reference/build_one_file_rosetta.md).
  The data are from Boot et al., 2020, “Characterization of
  colibactin-associated mutational signature in an Asian oral squamous
  cell carcinoma and in other mucosal tumor types”, *Genome Research*,
  <https://doi.org/10.1101/gr.255620.119> (sequencing reads in ENA,
  accession ERP116345).
- Documentation:
  - The Source section of `trans.ranges` now links the GENCODE release
    pages and names each annotation file, in place of direct links to
    the files on the EBI file server, which often failed the link check
    in `R CMD check`.
  - [`add_transcript_strand()`](https://steverozen.github.io/mSigSpectra/reference/add_transcript_strand.md),
    [`annotate_id_vcf()`](https://steverozen.github.io/mSigSpectra/reference/annotate_id_vcf.md)
    and
    [`annotate_sbs_or_dbs_vcf()`](https://steverozen.github.io/mSigSpectra/reference/annotate_sbs_or_dbs_vcf.md)
    now say that a variant in more than one transcript gets one row per
    transcript, so the annotated VCF can have more rows than the input.
    The vignette shows how to count variants rather than rows.
  - [`add_transcript_strand()`](https://steverozen.github.io/mSigSpectra/reference/add_transcript_strand.md)
    now says that only `POS` is tested against the transcripts, and
    describes two known problems for indels at transcript boundaries.
    The behavior is unchanged, and the same as in ICAMS. A fix is
    planned for the next release.
  - [`annotate_id_vcf()`](https://steverozen.github.io/mSigSpectra/reference/annotate_id_vcf.md),
    [`justify_id_vcf()`](https://steverozen.github.io/mSigSpectra/reference/justify_id_vcf.md)
    and the vignette now explain that the position of an indel in a
    repeat or microhomology is not well defined, and that
    left-justification gives each indel one canonical `POS` (the
    original position is `POS + pos_shift`).
  - [`vcf_to_id_catalog()`](https://steverozen.github.io/mSigSpectra/reference/vcf_to_id_catalog.md)
    and the README now say that complex indels are not counted, so the
    `Complex` rows of ID89 and ID476 spectra are always 0.
  - [`vcf_to_id_catalog()`](https://steverozen.github.io/mSigSpectra/reference/vcf_to_id_catalog.md)
    and the README now say that a single-base indel next to an `N` in
    the reference genome is counted in the ID83 spectrum and left out of
    the ID89 and ID476 spectra, so the three totals of one tumor can
    differ by such indels.

## mSigSpectra 0.1.3

CRAN release: 2026-09-27

- Changes requested in the CRAN review of 0.1.2:
  - `License` field is now `GPL-3` and the redundant `LICENSE` file has
    been removed.
  - Acronyms (VCF, SBS, DBS, ID, PDF) are spelled out in DESCRIPTION and
    software names are single-quoted.
  - Added `\value` sections to the documentation of
    [`check_and_remove_discarded_variants()`](https://steverozen.github.io/mSigSpectra/reference/check_and_remove_discarded_variants.md),
    [`is_catalog()`](https://steverozen.github.io/mSigSpectra/reference/is_catalog.md),
    and
    [`subset_catalog()`](https://steverozen.github.io/mSigSpectra/reference/subset_catalog.md),
    and to all internal helper documentation.
  - [`quick_check_vcf()`](https://steverozen.github.io/mSigSpectra/reference/quick_check_vcf.md)
    no longer uses [`print()`](https://rdrr.io/r/base/print.html) to
    format the multiple-ALT warning.

## mSigSpectra 0.1.2

- Initial CRAN submission.
- Provides a four-step pipeline for building mutational-spectrum
  catalogs from VCF files:
  [`read_vcf()`](https://steverozen.github.io/mSigSpectra/reference/read_vcf.md),
  [`split_vcf()`](https://steverozen.github.io/mSigSpectra/reference/split_vcf.md),
  [`annotate_sbs_or_dbs_vcf()`](https://steverozen.github.io/mSigSpectra/reference/annotate_sbs_or_dbs_vcf.md)
  /
  [`annotate_id_vcf()`](https://steverozen.github.io/mSigSpectra/reference/annotate_id_vcf.md),
  and
  [`vcf_to_sbs_catalog()`](https://steverozen.github.io/mSigSpectra/reference/vcf_to_sbs_catalog.md)
  /
  [`vcf_to_dbs_catalog()`](https://steverozen.github.io/mSigSpectra/reference/vcf_to_dbs_catalog.md)
  /
  [`vcf_to_id_catalog()`](https://steverozen.github.io/mSigSpectra/reference/vcf_to_id_catalog.md).
- Supports SBS, DBS, and indel (ID) catalogs for GRCh37, GRCh38, and
  GRCm38 reference genomes or any BSgenome genome. Adds
  transcript-strand annotation where transcript-ranges info is
  available.
- Ships example Strelka and Mutect VCFs in `inst/extdata/` and a
  vignette demonstrating the full pipeline.
