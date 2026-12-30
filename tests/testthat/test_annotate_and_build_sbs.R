test_that("end-to-end: Strelka SBS VCF -> SBS96 spectrum (caller-agnostic)", {
  skip_if("" == system.file(package = "BSgenome.Hsapiens.1000genomes.hs37d5"))

  # ICAMS's Strelka-specific path reports 770 SBS (its adjacency-merge step
  # folds ~28 adjacent SBS pairs into ~14 DBS rows). mSigSpectra drops that
  # caller-specific merge in favor of a single caller-agnostic path, so the
  # SBS count here is 798 = 770 + 28. That is the correct mSigSpectra
  # output; it is not a bug vs the ICAMS oracle.
  vcf <- read_vcf(extdata("Strelka-SBS-GRCh37", "Strelka.SBS.GRCh37.s1.vcf"),
                  filter = "PASS")
  sp <- suppressWarnings(split_vcf(vcf))
  ann <- annotate_sbs_or_dbs_vcf(sp$SBS, ref_genome = "GRCh37")
  cat96 <- vcf_to_sbs_catalog(
    ann, type = "SBS96", ref_genome = "GRCh37",
    region = "genome", sample_name = "s1"
  )

  expect_true(is_catalog(cat96))
  expect_equal(attr(cat96, "type"), "SBS96")
  expect_equal(nrow(cat96), 96L)
  expect_equal(ncol(cat96), 1L)
  expect_equal(sum(cat96[, 1L]), 798)   # 770 ICAMS + 28 un-merged adjacencies
})

test_that("end-to-end: Mutect VCF (Mutect.GRCh37.s1) -> SBS96 = 1738 mutations", {
  skip_if("" == system.file(package = "BSgenome.Hsapiens.1000genomes.hs37d5"))

  vcf <- read_vcf(extdata("Mutect-GRCh37", "Mutect.GRCh37.s1.vcf"),
                  filter = "PASS")
  sp <- suppressWarnings(split_vcf(vcf))
  ann <- annotate_sbs_or_dbs_vcf(sp$SBS, ref_genome = "GRCh37")
  cat96 <- vcf_to_sbs_catalog(
    ann, type = "SBS96", ref_genome = "GRCh37",
    region = "genome", sample_name = "s1"
  )
  expect_equal(sum(cat96[, 1L]), 1738)
})

test_that("empty SBS VCF -> empty SBS96 spectrum with correct shape", {
  skip_if("" == system.file(package = "BSgenome.Hsapiens.1000genomes.hs37d5"))
  vcf <- data.frame(
    CHROM = character(), POS = integer(),
    REF = character(), ALT = character(),
    stringsAsFactors = FALSE
  )
  ann <- annotate_sbs_or_dbs_vcf(vcf, ref_genome = "GRCh37")
  # Empty input: vcf_to_sbs_catalog should return a zero-count matrix,
  # but it needs an input VCF with the seq.<N>bases column, so construct
  # an empty properly-shaped data.table manually:
  empty_ann <- data.table::data.table(
    CHROM = character(), POS = integer(),
    REF = character(), ALT = character(),
    seq.21bases = character()
  )
  cat96 <- vcf_to_sbs_catalog(
    empty_ann, type = "SBS96", ref_genome = "GRCh37",
    region = "genome", sample_name = "s1"
  )
  expect_equal(sum(cat96[, 1L]), 0)
  expect_equal(nrow(cat96), 96L)
})

test_that("pyr_penta canonicalizes A/G-centered pentanucleotides", {
  # ATGCT> T should NOT be reverse-complemented (center C is a pyrimidine)
  # but actually center is G -> flip. Expected: revc("ATGCT") + revc("T") =
  # "AGCAT" + "A" = "AGCATA"
  expect_equal(pyr_penta("ATGCTT"), "AGCATA")
  # ATCGT -> center is C (pyrimidine), unchanged; input "ATCGTA"
  expect_equal(pyr_penta("ATCGTA"), "ATCGTA")
  # Vector
  expect_equal(
    pyr_penta(c("ATGCTT", "ATCGTA", "AAAAAA")),
    c("AGCATA", "ATCGTA", "TTTTTT")
  )
})

test_that("revc_sbs96 reverse-complements a 4-char SBS96 class string", {
  # For "AATC": context="AAT" -> revc="ATT"; target="C" -> revc="G"; "ATT"+"G"
  expect_equal(revc_sbs96("AATC"), "ATTG")
  # For "CCGA": context="CCG" -> revc="CGG"; target="A" -> revc="T"; "CGG"+"T"
  expect_equal(revc_sbs96(c("AATC", "CCGA")), c("ATTG", "CGGT"))
})

test_that("fastrc::fast_rc returns empty character() for empty input", {
  expect_equal(fastrc::fast_rc(character(0)), character(0))
})


# annotate_sbs_or_dbs_vcf() writes one row per transcript, so a substitution
# in two overlapping genes has two rows, and the functions that build spectra
# remove the extra rows with unique(vcf, by = c("CHROM", "ALT", "POS")). For
# a plain data.frame or a tibble, unique() ignores `by` and compares whole
# rows, which differ in the transcript columns, so the substitution was
# counted twice.
# On an ovarian cancer genome this inflated SBS96 from 7,913 to 8,012 (found
# 2026-12-29). The builders received a data.table only when they were given
# the annotator's return value unchanged.
# A tibble is a data.frame that is not a data.table, so the data.frame case
# covers it. It is not tested directly, to keep tibble out of Suggests.
as_each_class <- function(dt) {
  list(data.table = dt, data.frame = as.data.frame(dt))
}

test_that("a substitution in two transcripts is counted once, for every input class", {
  ctx <- function(ref) paste0("ACGTACGTAC", ref, "GTACGTACGT")
  # 1:100 is in two genes on opposite strands, 1:200 in two genes on the same
  # strand, 2:300 in one gene.
  ann <- data.table::data.table(
    CHROM = c("1", "1", "1", "1", "2"),
    POS = c(100L, 100L, 200L, 200L, 300L),
    REF = c("C", "C", "G", "G", "T"),
    ALT = c("T", "T", "A", "A", "C"),
    seq.21bases = c(ctx("C"), ctx("C"), ctx("G"), ctx("G"), ctx("T")),
    trans.strand = c("-", "+", "-", "-", "+"),
    trans.gene.symbol = c("G1", "G2", "G3", "G4", "G5"),
    bothstrand = c(TRUE, TRUE, FALSE, FALSE, FALSE)
  )
  for (cls in names(as_each_class(ann))) {
    x <- as_each_class(ann)[[cls]]
    expect_equal(sum(vcf_to_sbs_catalog(x, type = "SBS96")), 3, info = cls)
    expect_equal(sum(vcf_to_sbs_catalog(x, type = "SBS1536")), 3, info = cls)
    # The substitution on both strands is left out of the stranded spectrum.
    expect_equal(sum(vcf_to_sbs_catalog(x, type = "SBS192")), 2, info = cls)
  }
})

test_that("a doublet in two transcripts is counted once, for every input class", {
  ctx <- function(ref) paste0("ACGTACGTAC", ref, "TACGTACGT")
  ann <- data.table::data.table(
    CHROM = c("1", "1", "2"),
    POS = c(100L, 100L, 300L),
    REF = c("AC", "AC", "CC"),
    ALT = c("CA", "CA", "AA"),
    seq.21bases = c(ctx("AC"), ctx("AC"), ctx("CC")),
    trans.strand = c("-", "-", "+"),
    trans.gene.symbol = c("G1", "G2", "G3"),
    bothstrand = c(FALSE, FALSE, FALSE)
  )
  for (cls in names(as_each_class(ann))) {
    x <- as_each_class(ann)[[cls]]
    for (type in c("DBS78", "DBS136", "DBS144")) {
      expect_equal(sum(vcf_to_dbs_catalog(x, type = type)), 2,
                   info = paste(cls, type))
    }
  }
})
