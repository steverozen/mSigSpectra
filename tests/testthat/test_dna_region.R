test_that("add_dna_region labels transcript variants G and others I", {
  vcf <- data.frame(
    CHROM = "1",
    POS = 1:4,
    trans.strand = c("+", "-", NA, "+")
  )
  out <- add_dna_region(vcf)
  expect_equal(out$dna.region, c("G", "G", "I", "G"))
  expect_equal(colnames(out)[ncol(out)], "dna.region")
})

test_that("add_dna_region leaves a VCF without trans.strand unchanged", {
  vcf <- data.frame(CHROM = "1", POS = 1:2)
  expect_message(out <- add_dna_region(vcf), "No trans.strand column")
  expect_false("dna.region" %in% colnames(out))
})

test_that("add_dna_region renames an existing dna.region column", {
  vcf <- data.frame(CHROM = "1", POS = 1:2, trans.strand = c("+", NA),
                    dna.region = c("x", "y"))
  expect_warning(out <- add_dna_region(vcf), "dna.region_old")
  expect_equal(out$dna.region_old, c("x", "y"))
  expect_equal(out$dna.region, c("G", "I"))
})
