# Regression tests for indels that share a position (Steve, 2026-12-28).
#
# A VCF writes an indel in a repeat at the base to the left of the repeat, so
# two different indels in one repeat tract have the same CHROM and POS. For
# example a tract of 9 A can have a 1 bp insertion (G>GA) and a 1 bp deletion
# (GA>G) in the same tumor, both written at the G. Until 0.1.4
# quick_check_vcf() kept one row per CHROM and POS, so the second indel was
# left out of the spectrum. In the 560 breast cancer genomes of Nik-Zainal et
# al. (2016) this left out 554 indels, in 9 tumors.

shared_position_df <- function() {
  data.frame(
    CHROM     = c("1", "1", "6", "6", "2"),
    POS       = c(63691439L, 63691439L, 150255545L, 150255545L, 5000L),
    REF       = c("G", "GA", "ACAT", "ACATCATGGCGGATGAGACAATTGTGACAT", "AT"),
    ALT       = c("GA", "G", "A", "A", "A"),
    FILTER    = "PASS",
    R         = c(9L, 9L, 2L, 1L, 1L),
    COSMIC_83 = c("INS:T:1:5+", "DEL:T:1:5+", "DEL:repeats:3:1",
                  "DEL:MH:5+:3", "DEL:T:1:0"),
    Koh_89    = c("A[Ins(T):R(8,)]C", "A[Del(T):R(8,)]C", "Del(3,):U(3,):R2",
                  "Del(6,):M3", "A[Del(T):R(1,4)]A"),
    Koh_476   = c("A[Ins(T):R(9,)]C", "A[Del(T):R(9,)]C", "Del3:U3:R2",
                  "Del(7,):M3", "A[Del(T):R1]A"),
    stringsAsFactors = FALSE
  )
}

test_that("quick_check_vcf keeps two different indels at one position", {
  df <- shared_position_df()
  out <- suppressMessages(quick_check_vcf(df, FILTER_PASS = FALSE))
  expect_equal(nrow(out), nrow(df))
  # An insertion and a deletion at 1:63691439, and two deletions at
  # 6:150255545, are all still there.
  expect_setequal(paste(out$CHROM, out$POS, out$REF, out$ALT),
                  paste(df$CHROM, df$POS, df$REF, df$ALT))
})

test_that("quick_check_vcf says which positions carry more than one variant", {
  df <- shared_position_df()
  expect_message(
    quick_check_vcf(df, FILTER_PASS = FALSE),
    "2 positions have more than one distinct variant"
  )
  # A VCF with one variant per position gets no such message, and no warning.
  expect_no_message(quick_check_vcf(df[c(1, 3, 5), ], FILTER_PASS = FALSE))
  expect_no_warning(suppressMessages(quick_check_vcf(df, FILTER_PASS = FALSE)))
})

test_that("quick_check_vcf still removes repeated rows of one variant", {
  # annotate_id_vcf() gives a variant in two transcripts two rows that differ
  # only in the transcript columns. Those are one variant and count once.
  df <- shared_position_df()[c(1, 1, 2, 5, 5, 5), ]
  df$trans.gene.symbol <- c("GENE1", "GENE2", "GENE1", "GENE3", "GENE4", "GENE5")
  out <- suppressMessages(quick_check_vcf(df, FILTER_PASS = FALSE))
  expect_equal(nrow(out), 3L)
  expect_setequal(paste(out$POS, out$REF, out$ALT),
                  c("63691439 G GA", "63691439 GA G", "5000 AT A"))
})

test_that("quick_check_vcf works without a REF column", {
  # REF is not a required column. Without it, variants are told apart by ALT.
  df <- shared_position_df()
  df$REF <- NULL
  out <- suppressMessages(quick_check_vcf(df, FILTER_PASS = FALSE))
  # The two deletions at 6:150255545 both have ALT "A", so they cannot be
  # told apart without REF and count once.
  expect_equal(nrow(out), 4L)
})

test_that("the spectra count every indel at a shared position", {
  df <- shared_position_df()
  for (spec in list(
    list(f = annot_vcf_to_83_catalog,  col = "COSMIC_83"),
    list(f = annot_vcf_to_89_catalog,  col = "Koh_89"),
    list(f = annot_vcf_to_476_catalog, col = "Koh_476")
  )) {
    cat_out <- suppressMessages(
      spec$f(df, sample_id = "t", FILTER_PASS = TRUE, clip_le_9 = TRUE)
    )
    expect_equal(sum(cat_out[[1]]), nrow(df))
    # Each indel is in its own channel, so the insertion and the deletion in
    # the A tract do not cancel or merge.
    expect_true(all(cat_out[df[[spec$col]], 1] == 1L))
  }
})
