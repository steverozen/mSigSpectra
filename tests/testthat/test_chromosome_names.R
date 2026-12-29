test_that("standard_chrom_name strips chr prefix and drops non-canonical chromosomes", {
  df <- data.frame(
    chrom = c("chr1", "2", "GL000001", "KI270711", "chrM", "chrX", "JH001"),
    pos = 1:7
  )
  out <- standard_chrom_name(df)
  expect_equal(out$chrom, c("1", "2", "X"))
})

test_that("standard_chrom_name_new returns a list with df + discarded.variants", {
  df <- data.frame(
    CHROM = c("1", "2", "GL000001", "KI270711", "random1", "Hs37d5", "chrM", "JH001"),
    POS = 1:8
  )
  warnings <- testthat::capture_warnings(
    out <- standard_chrom_name_new(df)
  )
  expect_length(warnings, 6)
  expect_match(warnings, "GL",     all = FALSE)
  expect_match(warnings, "KI",     all = FALSE)
  expect_match(warnings, "random", all = FALSE)
  expect_match(warnings, "Hs",     all = FALSE)
  expect_match(warnings, "M",      all = FALSE)
  expect_match(warnings, "JH",     all = FALSE)
  expect_equal(nrow(out$df), 2)  # "1" and "2"
  expect_equal(nrow(out$discarded.variants), 6)
  expect_true("discarded.reason" %in% names(out$discarded.variants))
})

test_that("standard_chrom_name_new accepts a data.table", {
  # check_and_remove_discarded_variants() always passes a data.table. Until
  # 0.1.4 this stopped with an error at the first non-standard chromosome,
  # so annotate_id_vcf() failed on a VCF with a variant on MT or on an
  # unplaced contig.
  dt <- data.table::data.table(
    CHROM = c("1", "MT", "GL000220.1", "2"),
    POS = 1:4
  )
  out <- suppressWarnings(standard_chrom_name_new(dt))
  expect_equal(out$df$CHROM, c("1", "2"))
  expect_equal(out$discarded.variants$CHROM, c("GL000220.1", "MT"))
  expect_equal(
    out$discarded.variants$discarded.reason,
    c("Chromosome name contains \"GL\"", "Chromosome name contains \"M\"")
  )
})

test_that("check_and_remove_discarded_variants discards non-standard chromosomes", {
  vcf <- data.frame(
    CHROM = c("1", "MT", "GL000220.1"),
    POS = c(100L, 200L, 300L),
    REF = c("AT", "CA", "G"),
    ALT = c("A", "C", "GT"),
    stringsAsFactors = FALSE
  )
  for (input in list(vcf, data.table::as.data.table(vcf))) {
    out <- suppressWarnings(check_and_remove_discarded_variants(input))
    expect_equal(out$df$CHROM, "1")
    expect_equal(nrow(out$discarded.variants), 2L)
    expect_true(all(grepl("^Chromosome name contains",
                          out$discarded.variants$discarded.reason)))
  }
})

test_that("annotate_id_vcf discards an indel on MT and annotates the rest", {
  skip_if("" == system.file(package = "BSgenome.Hsapiens.1000genomes.hs37d5"))
  g <- normalize_genome_arg("GRCh37")
  ref <- as.character(BSgenome::getSeq(g, "1", start = 1000200L, end = 1000200L))
  vcf <- data.frame(
    CHROM = c("1", "MT"),
    POS = c(1000200L, 310L),
    REF = c(ref, "T"),
    ALT = c(paste0(ref, "T"), "TC"),
    FILTER = "PASS",
    stringsAsFactors = FALSE
  )
  a <- suppressMessages(annotate_id_vcf(
    vcf, ref_genome = "GRCh37", name_of_vcf = "t",
    add_transcript_ranges = FALSE
  ))
  expect_equal(a$annotated.vcf$CHROM, "1")
  expect_equal(a$discarded.variants$CHROM, "MT")
  expect_equal(a$discarded.variants$discarded.reason,
               "Chromosome name contains \"M\"")
})

test_that("standard_chrom_name_new returns no discarded element when all rows are standard", {
  df <- data.frame(CHROM = c("1", "2", "X", "Y"), POS = 1:4)
  out <- standard_chrom_name_new(df)
  expect_equal(nrow(out$df), 4)
  expect_null(out$discarded.variants)
})

test_that("select_variants_by_chrom_name filters rows and reports discards", {
  df <- data.frame(CHROM = c("1", "2", "3", "1", "X"), POS = 1:5)
  out <- suppressWarnings(select_variants_by_chrom_name(df, c("1", "2")))
  expect_equal(nrow(out$df), 3)
  expect_equal(nrow(out$discarded.variants), 2)
  expect_equal(
    unique(out$discarded.variants$discarded.reason),
    "Chromosome names not selected by user"
  )
})

test_that("select_variants_by_chrom_name returns no discards when all rows pass", {
  df <- data.frame(CHROM = c("1", "2"), POS = 1:2)
  out <- select_variants_by_chrom_name(df, c("1", "2", "3"))
  expect_equal(nrow(out$df), 2)
  expect_null(out$discarded.variants)
})

test_that("check_and_fix_chrom_names adds chr prefix when ref has prefix and VCF does not", {
  skip_if("" == system.file(package = "BSgenome.Hsapiens.UCSC.hg38"))
  ref <- BSgenome::getBSgenome("BSgenome.Hsapiens.UCSC.hg38")
  vcf.df <- data.frame(CHROM = c("1", "2", "X"), POS = 1:3)
  out <- check_and_fix_chrom_names(vcf.df, ref)
  expect_equal(out, c("chr1", "chr2", "chrX"))
})

test_that("check_and_fix_chrom_names strips chr prefix when ref lacks it", {
  skip_if("" == system.file(package = "BSgenome.Hsapiens.1000genomes.hs37d5"))
  ref <- BSgenome::getBSgenome("BSgenome.Hsapiens.1000genomes.hs37d5")
  vcf.df <- data.frame(CHROM = c("chr1", "chr2", "chrX"), POS = 1:3)
  out <- check_and_fix_chrom_names(vcf.df, ref)
  expect_equal(out, c("1", "2", "X"))
})

test_that("check_and_fix_chrom_names errors on inconsistent naming", {
  skip_if("" == system.file(package = "BSgenome.Hsapiens.UCSC.hg38"))
  ref <- BSgenome::getBSgenome("BSgenome.Hsapiens.UCSC.hg38")
  vcf.df <- data.frame(CHROM = c("chr1", "2"), POS = 1:2)
  expect_error(check_and_fix_chrom_names(vcf.df, ref), "not consistent")
})
