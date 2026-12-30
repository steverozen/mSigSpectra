# mSigSpectra

Build mutational-spectrum catalogs from VCF files.

mSigSpectra is the **lean, variant-caller-agnostic successor to
[ICAMS](https://github.com/steverozen/ICAMS)** — it keeps the numerical
core (VCF reading, annotation, indel justification, and SBS / DBS / ID
spectrum construction) and drops everything else. **Plotting is now handled
by the separate [`mSigPlot`](https://github.com/steverozen/mSigPlot)
package.** Shiny, PDF / zip reporting, and per-caller VAF extraction are
intentionally out of scope.

## What it does

```
read_vcf()  →  split_vcf()  →  annotate_vcf()  →  vcf_to_catalog()
```

* `read_vcf()` — reads any VCF file body. **Variant-caller-agnostic:** it does
  not parse `FORMAT` / sample columns or extract VAF.
* `split_vcf()` — partitions a VCF into SBS / DBS / ID sub-tables by
  `REF`/`ALT` length alone.
* `annotate_vcf()` — adds flanking sequence context
  (`BSgenome::getSeq`), transcript strand
  (`GenomicRanges::findOverlaps` against shipped GENCODE tables), and —
  for indels — left-justifies and categorizes them
  (COSMIC-83 / Koh-89 / Koh-476).
* `vcf_to_catalog()` produces a single spectrum of one of these types:
  `SBS96`, `SBS192`, `SBS1536`, `DBS78`, `DBS136`, `DBS144`, `ID83`,
  `ID89`, `ID166`, `ID476`.

The output is a plain numeric matrix with attributes (`type`,
`counts_or_density`, `ref_genome`, `region`, `abundance`). **No S3
classes.** Functions key off `attr(x, "type")` via explicit checks.

## Installation

```r
# install.packages("remotes")
remotes::install_github("steverozen/mSigSpectra")
```

You also need the BSgenome package(s) for your reference genome(s):

```r
BiocManager::install(c(
  "BSgenome.Hsapiens.1000genomes.hs37d5",   # GRCh37 / hg19
  "BSgenome.Hsapiens.UCSC.hg38",            # GRCh38 / hg38
  "BSgenome.Mmusculus.UCSC.mm10"            # GRCm38 / mm10
))
```

For plotting, install mSigPlot:

```r
remotes::install_github("steverozen/mSigPlot")
```

## Quick example

```r
library(mSigSpectra)
library(mSigPlot)

vcf <- read_vcf("my_sample.vcf", filter = "PASS")
parts <- split_vcf(vcf)

ann_sbs <- annotate_vcf(parts$SBS, ref_genome = "GRCh38",
                        variant_type = "SBS")
sbs96 <- vcf_to_catalog(ann_sbs, type = "SBS96",
                        ref_genome = "GRCh38", region = "genome",
                        sample_name = "my_sample")

plot_SBS96(sbs96)
```

See [`vignettes/mSigSpectra.Rmd`](vignettes/mSigSpectra.Rmd) for a full
walk-through that reads a real VCF, generates SBS / DBS / ID spectra,
writes them to disk, and plots each one with mSigPlot.

A VCF can be passed to these functions as a `data.frame`, a `data.table` or
a tibble. Each function converts it to a `data.table`, leaves the table of
the caller unchanged, and returns its VCF tables as `data.table`s.

## Migrating from ICAMS

| ICAMS                              | mSigSpectra                                          |
| ---------------------------------- | ---------------------------------------------------- |
| `ReadVCFs()` / `SimpleReadVCF()`   | `read_vcf()`, `read_vcfs()`                          |
| `SplitListOfVCFs()`                | `split_vcf()`                                        |
| `AnnotateSBSVCF()` / `AnnotateDBSVCF()` / `AnnotateIDVCF()` | `annotate_vcf(variant_type = ...)` |
| `VCFsToCatalogs()`                 | `vcfs_to_catalogs()`                                 |
| `as.catalog()`                     | `as_catalog()`                                       |
| `TransformCatalog()`               | `transform_catalog()`                                |
| `ReadCatalog()` / `WriteCatalog()` | `read_catalog()` / `write_catalog()`                 |
| `PlotCatalog()`                    | (now in `mSigPlot::plot_SBS96()` etc.)               |

UpperCamelCase is gone. S3 spectrum classes (`SBS96Catalog`,
`IndelCatalog`, …) are gone. Spectra are plain matrices with
attributes. The `variant.caller` argument and the per-caller VAF
extractors (`GetStrelkaVAF`, `GetMutectVAF`, etc.) are gone.

## Gotchas you have to handle yourself

mSigSpectra deliberately stays out of several judgment calls that ICAMS
made for you. **The reader returns the rows the VCF actually contains.**
You are responsible for sanitizing them before downstream analysis if
the caller / VCF source has any of the following quirks:

### 1. Adjacent SBSs are *not* merged into DBSs

Some callers (notably Strelka) emit a real DBS as two adjacent SBSs at
positions *p* and *p+1*. ICAMS's Strelka-specific code path tried to
detect these by VAF similarity and merged them into a single DBS row.
**mSigSpectra never does this** — the result is one fewer DBS and two
extra SBSs per pair. If your VCFs come from such a caller and you need
DBSs, merge adjacent SBSs yourself (using your own VAF column) **before
calling `split_vcf()`**.

### 2. Multi-allelic sites: `ALT = "G,T"` style

A site with two or more alternative alleles can be written as one VCF row
with comma-separated alleles in `ALT` (`A → G,T`), or as one row per
allele at the same `(CHROM, POS)`, which is what `bcftools norm -m -`
produces. The two forms describe the same calls, and mSigSpectra counts
every allele in both, so they give the same spectra:

* **One row with several alleles.** `split_vcf()` and
  `check_and_remove_discarded_variants()` split the row into one row per
  allele, with a message, and each allele is then classified on its own.
  The other columns are copied to each new row unchanged, so a per-allele
  field in `INFO` still lists all the alleles. An allele that is not a
  nucleotide sequence, such as `*`, is discarded with a recorded reason.
* **Several rows at one position** are all kept and counted. A variant is
  identified by `CHROM`, `POS`, `REF` and `ALT`, and only rows that agree
  on all four are counted once.

Each allele of a split row is rewritten as it would be on a row of its
own. A row with several alleles has one `REF`, long enough for its longest
deletion, so a shorter deletion, an insertion or a substitution on the same
row ends with bases that it shares with `REF`. mSigSpectra removes the
bases that `REF` and `ALT` share at the end, then those they share at the
start, and moves `POS` right by the number removed at the start:

| Row | Allele | Rewritten as | What it is |
|---|---|---|---|
| `REF = "TGA"`, `ALT = "TA,T"` | `TGA → TA` | `TG → T` | deletion of G |
| | `TGA → T` | `TGA → T` | deletion of GA |
| `REF = "GA"`, `ALT = "G,TA"` | `GA → G` | `GA → G` | deletion of A |
| | `GA → TA` | `G → T` | single base substitution, not a doublet |

Without this, `annotate_id_vcf()` would reject `TGA → TA`, which is not a
plain deletion as written.

A row that lists one allele can be written with shared bases too. Platypus,
for example, writes the deletion of one A as `REF = "CAA"`, `ALT = "CA"`.
Such a row is rewritten in the same way, with a message, when that makes it
a single base substitution, a doublet substitution or a plain indel:

| Row | Rewritten as | What it is |
|---|---|---|
| `CAA → CA` | `CA → C` | deletion of A |
| `ATCT → ATT` | `TC → T`, one position to the right | deletion of C |
| `TA → TT` | `A → T`, one position to the right | single base substitution |
| `ACG → ATTTT` | not changed | deletion and insertion at once |

A row that does not become one of these is left as it was written, and is
discarded as described in section 3 below.

This applies to substitutions and to indels. The cases below are from
published data, with GRCh37 positions. The base in square brackets is the
base at `POS`.

| Case | Tumor | Position | Sequence | Rows (`REF → ALT`) | Counted as |
|---|---|---|---|---|---|
| Insertion and deletion next to each other | PD23564a | 1:63691439 | `CCAGAAAA[G]AAAAAAAAATGGGG` | `G → GA` and `GA → G` | `INS:T:1:5+` and `DEL:T:1:5+` |
| Two deletions | PD23564a | 3:53050172 | `GGACAAAG[T]GAAAAAAAAAAACAAAA` | `TG → T` and `TGA → T` | `DEL:C:1:0` and `DEL:repeats:2:0` |
| Two insertions | PD10011a, PD13602a, PD8660a2 | 7:122618109 | `TACCTAAT[G]TAAATGATGA` | `G → GC` and `G → GT` | `INS:C:1:0` and `INS:T:1:1` |
| Two substitutions | one PCAWG tumor | not given | `G[C]T` | `C → G` and `C → A` | `G[C>G]T` and `G[C>A]T` |

The first three are from the 560 breast cancer genomes of Nik-Zainal et al.
(2016, <https://doi.org/10.1038/nature17676>). An indel in a repeat is
written at the base to the left of the repeat, so an insertion into a run
of A and a deletion from the same run are both written at the base before
the run. The fourth is from the consensus calls of the ICGC/TCGA Pan-Cancer
Analysis of Whole Genomes (PCAWG) Consortium (2020,
<https://doi.org/10.1038/s41586-020-1969-6>). It is in an immunoglobulin
heavy chain gene in a chronic lymphocytic leukemia.

All of these are rare:

| Data | Variants | Positions with two or more variants |
|---|---|---|
| 560 breast cancer genomes, indels | 369,342 | 558 (0.15%): 546 insertion and deletion, 8 two deletions, 4 two insertions |
| PCAWG consensus calls, indels, 2,783 tumors | 3,965,248 | 7,502 (0.19%): 6,005 insertion and deletion, 1,082 two insertions, 394 two deletions, 21 three indels |
| PCAWG consensus calls, substitutions, 2,709 tumors | 45,179,461 | 10 |

Those two data sets write one row per allele and have no row with several
alleles. The whole genome sequences of metastatic tumors of the Hartwig
Medical Foundation (Priestley et al. 2019,
<https://doi.org/10.1038/s41586-019-1689-y>) do the opposite. In 300 of
those tumors, 714 of 11,264,425 rows listed two or three alleles (564 rows
of indels and 150 rows of substitutions), and none of the tumors had two
indel rows at one position.

mSigSpectra cannot tell whether two variants at one position are two
alleles in the tumor or one event that the variant caller reported twice.
It counts what the caller reported. The two insertions at 7:122618109,
which three tumors share, show why the rows alone do not settle this. See
the sections "Two variants at one position" and "Several ALT alleles on one
row" in `?vcf_to_id_catalog`, and "Two substitutions at one position" in
`?vcf_to_sbs_catalog`.

Before version 0.1.4 a row with several alleles was discarded, two indel
rows with the same `CHROM`, `POS` and `REF` were both discarded, and of two
indel rows with the same `CHROM` and `POS` but different `REF` only the
first was counted.

### 3. "Complex" indels and equivalent-length substitutions

A complex change like `REF = "AG"`, `ALT = "TC"` (two-base substitution
where neither base matches) can equally well be represented as two
adjacent SBSs (`A → T` and `G → C`), or as a single DBS, or as one
deletion plus one insertion. There is **no community standard.**
mSigSpectra:

* **`REF[1] != ALT[1]` and lengths differ**, like `AG → T`. Discarded by
  `check_and_remove_discarded_variants()` as "Complex indel". The bare
  `read_vcf()` + `split_vcf()` path leaves it in place, where
  `nchar(REF) != nchar(ALT)` flags it as ID even though it does not
  conform to the ICAMS / COSMIC indel convention of a shared first base.
  `annotate_id_vcf()` then discards it.
* **`REF[1] == ALT[1]`, lengths differ, and both alleles have more than
  one base**, like `ACG → ATTTT`. This is a deletion and an insertion at
  once. `annotate_id_vcf()` discards it as "Complex indel: shorter allele
  has more than one base". Before version 0.1.4 the recorded reason said
  that `REF` did not match the reference genome, although it did. A plain
  indel that is only written with extra shared bases, like `CAA → CA`, is
  not discarded. It is rewritten in its shortest form first.
* **3-bp+ same-length substitutions** like `ACT → TGA`. Discarded by
  `check_and_remove_discarded_variants()` as "Variant involves three or
  more nucleotides", and classified into `split_vcf()$discarded` by the
  `split_vcf()` path. If you have a curated convention for these, apply
  it before spectrum construction.

Complex indels are therefore not counted in a spectrum. The `Complex` row
of an ID89 spectrum and the five `Complex` rows of an ID476 spectrum are
always 0. A 0 in one of these rows does not mean that the tumor has no
complex indel. To count complex indels, tally the rows of
`discarded.variants` whose `discarded.reason` starts with `Complex indel`.

### 4. Invalid DBSs sharing a base

Some callers emit `REF = "TA"`, `ALT = "TT"` (the `T` at position 1 is
unchanged). This is a single base substitution written with one extra
base. `split_vcf()` and `check_and_remove_discarded_variants()` rewrite it
as `A → T` one position to the right, and it is counted as an SBS. Before
version 0.1.4 `check_and_remove_discarded_variants()` discarded it as
"Wrong DBS variant", and `split_vcf()` without that step classified it as a
DBS.

### 5. Ambiguous reference bases

Variants with non-`{A,C,G,T}` REF bases (e.g. `N`) cannot be
canonicalized.  `check_and_remove_discarded_variants()` removes them;
`vcf_to_catalog()` ultimately drops them when the pentanucleotide
context contains `N` and warns.

An indel whose inserted or deleted bases include an undetermined base,
such as `REF = "A"`, `ALT = "AN"` or `ALT = "ANN"`, is not annotated.
`annotate_id_vcf()` returns it in `discarded.variants` with the reason
"Inserted or deleted sequence has a base other than A, C, G or T",
because its repeat count and its microhomology cannot be determined.

A single-base indel next to an `N` in the reference genome is different.
It is counted in the ID83 spectrum and left out of the ID89 and ID476
spectra, which use the neighboring bases, so the three totals of one tumor
can differ by such indels. See the section "When the three schemes count
different indels" in `?vcf_to_id_catalog`.

### 6. FILTER conventions vary by caller

The default `read_vcf(filter = TRUE)` keeps rows where `FILTER` is in
`{"PASS", ".", ""}` — the union of common caller defaults. **This is
not bit-exact compatible with any single caller** — Strelka and Mutect
keep only `"PASS"`, Freebayes uses `"."`. If you need parity with one
specific caller, pass `filter = "PASS"` (or your caller's exact
status string) explicitly.

### 7. Chromosome names

**Mitochondrial and unplaced sequences are not annotated.**
`annotate_id_vcf()`, `annotate_sbs_or_dbs_vcf()` and
`check_and_remove_discarded_variants()` remove a
row when its `CHROM` contains `GL`, `KI`, `random`, `M`, `JH`, `fix` or
`alt`, or starts with `Hs`. The test is case sensitive and looks at part of
the name, so all of these are removed:

| `CHROM` | What it is |
|---|---|
| `MT`, `chrM` | mitochondrial chromosome |
| `GL000220.1`, `chrUn_KI270742v1` | unplaced sequence |
| `chr1_KI270706v1_random` | unlocalized sequence |
| `chr1_KI270762v1_alt`, `chr1_KN196472v1_fix` | alternate and fix sequences of GRCh38 |

The removed rows are returned in `discarded.variants` with a reason such as
`Chromosome name contains "M"`. For `BSgenome.Hsapiens.UCSC.hg38` and
`BSgenome.Mmusculus.UCSC.mm10` this leaves the autosomes, X and Y. For
`BSgenome.Hsapiens.1000genomes.hs37d5` it also leaves the Epstein-Barr
virus sequence `NC_007605` and the decoy sequence `hs37d5`, and an indel on
one of them is annotated like the others. Remove those rows yourself if
your VCFs have them. Before version 0.1.4 `annotate_sbs_or_dbs_vcf()` did
not remove these rows and stopped with an error when the VCF had one.

**`chr1` and `1` are both accepted.** The annotators add or remove a
lowercase `chr` prefix when they look up the reference genome and the
transcript table, so the VCF and the genome do not have to agree. `CHROM`
is returned as it was given. Three things are not handled:

* A VCF that mixes the two forms, such as `chr1` and `2`, stops with an
  error saying that the naming of chromosomes in the VCF is not consistent.
* A prefix that is not lowercase, such as `Chr1` or `CHR1`, stops with an
  error saying that the chromosome names in the VCF are not in the
  reference genome. Rename the chromosomes first.
* A name that is neither removed nor a sequence of the reference genome
  stops with the same error.

For a human genome `23` and `24` are read as X and Y, and for a mouse
genome `20` and `21`.

**An indel at the very end of a chromosome is not annotated.**
`annotate_id_vcf()` reads the reference sequence on both sides of an indel,
20 times the length of the indel and 21 bases at least. When that window
runs past the first or last base of the chromosome, the indel is returned in
`discarded.variants` with the reason `Sequence context extends beyond the
end of the chromosome`. In GRCh37 this can happen at the end of chromosome
17, which has no run of `N` there.

`annotate_sbs_or_dbs_vcf()` does the same for a substitution within
`seq_context_width` bases (10 unless changed) of the first or last base of
its chromosome. Before version 0.1.4 such a row stopped the function with
an error.

### Suggested defensive pipeline

```r
vcf <- read_vcf(file, filter = "PASS")
clean <- check_and_remove_discarded_variants(vcf, name_of_vcf = file)
parts <- split_vcf(clean$df, name_of_vcf = file)
# Inspect clean$discarded.variants and parts$discarded for anything you
# want to recover or re-encode before the annotate / spectrum step.
```

## Status

* Version 0.0.1.
* `R CMD check`: 0 errors, 0 warnings.
* 235 testthat assertions across 13 test files.
* SBS96 spectrum construction is bit-exact against ICAMS for Mutect VCFs.
  It diverges from ICAMS's Strelka path by the documented
  no-adjacency-merge design choice.
* DBS spectrum construction passes structural / shape tests. Full numeric
  parity vs ICAMS is not yet verified (planned).
* ID83 / ID89 / ID476 spectra are wired through end-to-end on real
  Strelka ID VCFs.
* `transform_catalog()` (counts ↔ density) and `collapse_catalog()`
  (SBS1536 → SBS96, SBS192 → SBS96, DBS144 → DBS78) implemented.
* `read_catalog()` / `write_catalog()` round-trip ICAMS-native CSV
  losslessly; SigProfiler input formats parse for SBS96, SBS1536, ID83.

## License

GPL-3.

## Citation

If you use mSigSpectra in published work, please cite the original ICAMS
papers:

* Boot et al., *Genome Research* 2018,
  [doi:10.1101/gr.230219.117](https://doi.org/10.1101/gr.230219.117).
* Boot et al., *Genome Research* 2020,
  [doi:10.1101/gr.255620.119](https://doi.org/10.1101/gr.255620.119).
