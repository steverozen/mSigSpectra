test_that("split_vcf classifies rows by REF/ALT length alone", {
  vcf <- data.frame(
    CHROM = rep("1", 6),
    POS   = 1:6,
    REF   = c("A", "AT", "ATG", "A", "ATC", "A"),
    ALT   = c("G", "GC", "CCC", "ATG", "AT", "GC")
  )
  # ATC>AT is rewritten as TC>T, with a message. It is an indel either way.
  out <- suppressMessages(suppressWarnings(split_vcf(vcf)))
  expect_equal(nrow(out$SBS), 1L)           # A>G
  expect_equal(nrow(out$DBS), 1L)           # AT>GC
  expect_equal(nrow(out$ID),  3L)           # A>ATG, ATC>AT, A>GC (all unequal)
  expect_equal(nrow(out$discarded), 1L)     # ATG>CCC (3/3 substitution)
  expect_true("discarded.reason" %in% colnames(out$discarded))
})

test_that("split_vcf returns empty tables + NULL discarded for an empty VCF", {
  vcf <- data.frame(CHROM = character(), POS = integer(),
                    REF = character(), ALT = character())
  out <- split_vcf(vcf)
  expect_equal(nrow(out$SBS), 0L)
  expect_equal(nrow(out$DBS), 0L)
  expect_equal(nrow(out$ID),  0L)
  expect_null(out$discarded)
})

test_that("split_vcf returns NULL discarded when no rows are discarded", {
  vcf <- data.frame(CHROM = "1", POS = 1L, REF = "A", ALT = "G")
  out <- split_vcf(vcf)
  expect_equal(nrow(out$SBS), 1L)
  expect_null(out$discarded)
})

test_that("split_vcf works on a real Strelka ID VCF (all rows classified as ID)", {
  vcf <- read_vcf(extdata("Strelka-ID-GRCh37", "Strelka.ID.GRCh37.s1.vcf"))
  out <- suppressWarnings(split_vcf(vcf))
  expect_equal(nrow(out$SBS), 0L)
  expect_equal(nrow(out$DBS), 0L)
  expect_gt(nrow(out$ID),  0L)
  # All rows have unequal REF/ALT lengths
  expect_true(all(nchar(out$ID$REF) != nchar(out$ID$ALT)))
})

test_that("split_vcf works on a real Strelka SBS VCF (all rows classified as SBS)", {
  vcf <- read_vcf(extdata("Strelka-SBS-GRCh37", "Strelka.SBS.GRCh37.s1.vcf"))
  out <- suppressWarnings(split_vcf(vcf))
  expect_gt(nrow(out$SBS), 0L)
  expect_equal(nrow(out$ID), 0L)
})

test_that("split_vcf gives a message for adjacent SBSs when there is no DBS", {
  # Some callers write a doublet as two single base substitutions at
  # adjacent positions. Rows 1 and 2 are such a pair, and so are 2 and 3.
  # Row 4 is next to row 3 in position but on another chromosome. Rows 5
  # and 6 are two substitutions at one position, which is one position.
  vcf <- data.frame(
    CHROM = c("1", "1", "1", "2", "3", "3", "3"),
    POS = c(100L, 101L, 102L, 103L, 500L, 500L, 502L),
    REF = c("A", "C", "G", "T", "A", "A", "C"),
    ALT = c("C", "G", "T", "A", "C", "G", "T"),
    stringsAsFactors = FALSE
  )
  expect_message(
    parts <- split_vcf(vcf, name_of_vcf = "s1"),
    "2 pair(s) of single base substitutions are at adjacent positions",
    fixed = TRUE
  )
  # The rows are not changed.
  expect_equal(nrow(parts$SBS), 7L)
  expect_equal(nrow(parts$DBS), 0L)
  expect_equal(count_adjacent_sbs_pairs(data.table::as.data.table(vcf)), 2L)

  # A VCF with a doublet row does not give the message.
  with_dbs <- rbind(vcf, data.frame(CHROM = "4", POS = 10L, REF = "AC",
                                    ALT = "GT"))
  expect_no_message(split_vcf(with_dbs))

  # Neither does a VCF without adjacent substitutions, or without POS.
  expect_no_message(split_vcf(vcf[c(1, 3, 4), ]))
  expect_no_message(split_vcf(vcf[, c("REF", "ALT")]))
})
