# A VCF can write two ALT alleles at one position in two ways: on one row,
# with ALT = "A,C", or on two rows. Both describe the same calls, so both
# must give the same variants and the same catalogs (Steve, 2026-12-28).
# Before 0.1.4 a row with ALT = "A,C" was discarded, and two indel rows with
# the same CHROM, POS and REF but different ALT were both discarded.

same_variants <- function(a, b) {
  key <- function(x) sort(paste(x$CHROM, x$POS, x$REF, x$ALT))
  identical(key(a), key(b))
}

test_that("split_vcf splits a multi-allele row into one row per allele", {
  vcf <- data.frame(
    CHROM = c("1", "1"), POS = c(100L, 200L),
    REF = c("G", "T"), ALT = c("A,C", "A"),
    QUAL = c("50", "60"),
    stringsAsFactors = FALSE
  )
  expect_message(out <- split_vcf(vcf), "1 row .* more than one ALT allele")
  expect_equal(nrow(out$SBS), 3L)
  expect_setequal(paste(out$SBS$POS, out$SBS$REF, out$SBS$ALT),
                  c("100 G A", "100 G C", "200 T A"))
  # The other columns are copied to each new row.
  expect_equal(out$SBS$QUAL[out$SBS$POS == 100L], c("50", "50"))
  expect_null(out$discarded)
})

test_that("one row with two alleles equals two rows with one allele each", {
  one_row <- data.frame(
    CHROM = c("1", "1", "1"), POS = c(100L, 300L, 500L),
    REF = c("G", "GA", "AT"), ALT = c("A,C", "G,GAA", "GC,TA"),
    stringsAsFactors = FALSE
  )
  two_rows <- data.frame(
    CHROM = rep("1", 6), POS = c(100L, 100L, 300L, 300L, 500L, 500L),
    REF = c("G", "G", "GA", "GA", "AT", "AT"),
    ALT = c("A", "C", "G", "GAA", "GC", "TA"),
    stringsAsFactors = FALSE
  )
  a <- suppressMessages(split_vcf(one_row))
  b <- split_vcf(two_rows)
  expect_equal(c(nrow(a$SBS), nrow(a$DBS), nrow(a$ID)), c(2L, 2L, 2L))
  expect_true(same_variants(a$SBS, b$SBS))
  expect_true(same_variants(a$DBS, b$DBS))
  expect_true(same_variants(a$ID, b$ID))
})

test_that("each allele of a multi-allele row is classified on its own", {
  # A substitution and an insertion on one row.
  vcf <- data.frame(CHROM = "1", POS = 100L, REF = "A", ALT = "C,AT",
                    stringsAsFactors = FALSE)
  out <- suppressMessages(split_vcf(vcf))
  expect_equal(out$SBS$ALT, "C")
  expect_equal(out$ID$ALT, "AT")
})

test_that("an allele that is not a nucleotide sequence is discarded", {
  # "*" marks a deletion that spans the position. It is not a mutation at
  # this position, so it is not counted.
  vcf <- data.frame(CHROM = "1", POS = 100L, REF = "A", ALT = "G,*",
                    stringsAsFactors = FALSE)
  out <- suppressWarnings(suppressMessages(split_vcf(vcf)))
  expect_equal(out$SBS$ALT, "G")
  expect_equal(out$discarded$ALT, "*")
  expect_match(out$discarded$discarded.reason, "not a nucleotide sequence")
})

test_that("check_and_remove_discarded_variants splits multi-allele rows", {
  vcf <- data.frame(
    CHROM = c("1", "1"), POS = c(100L, 200L),
    REF   = c("G", "C"), ALT = c("GC,GT", "CA"),
    stringsAsFactors = FALSE
  )
  out <- suppressMessages(check_and_remove_discarded_variants(vcf))
  expect_null(out$discarded.variants)
  expect_setequal(paste(out$df$POS, out$df$REF, out$df$ALT),
                  c("100 G GC", "100 G GT", "200 C CA"))
})

test_that("two rows with one CHROM, POS and REF but different ALT are kept", {
  # Two insertions at one position, as at 7:122618109 in three tumors of the
  # 560 breast cancer genomes of Nik-Zainal et al. (2016).
  vcf <- data.frame(
    CHROM = c("7", "7", "2"),
    POS   = c(122618109L, 122618109L, 200L),
    REF   = c("G", "G", "C"),
    ALT   = c("GC", "GT", "CA"),
    stringsAsFactors = FALSE
  )
  expect_no_warning(out <- check_and_remove_discarded_variants(vcf))
  expect_equal(nrow(out$df), 3L)
  expect_null(out$discarded.variants)
})

test_that("two insertions at one position are both in the indel catalogs", {
  skip_if("" == system.file(package = "BSgenome.Hsapiens.1000genomes.hs37d5"))
  two_rows <- data.frame(
    CHROM = c("7", "7"), POS = c(122618109L, 122618109L),
    REF = c("G", "G"), ALT = c("GC", "GT"), FILTER = "PASS",
    stringsAsFactors = FALSE
  )
  one_row <- data.frame(
    CHROM = "7", POS = 122618109L, REF = "G", ALT = "GC,GT", FILTER = "PASS",
    stringsAsFactors = FALSE
  )
  catalogs <- lapply(list(two_rows, one_row), function(vcf) {
    a <- suppressWarnings(suppressMessages(annotate_id_vcf(
      vcf, ref_genome = "GRCh37", name_of_vcf = "t",
      add_transcript_ranges = FALSE
    )))
    expect_equal(nrow(a$annotated.vcf), 2L)
    lapply(c("ID83", "ID89", "ID476"), function(type) {
      suppressMessages(vcf_to_id_catalog(a, type = type, clip_le_9 = FALSE))
    })
  })
  for (i in 1:3) {
    expect_equal(sum(catalogs[[1]][[i]]), 2)
    expect_equal(catalogs[[1]][[i]], catalogs[[2]][[i]])
  }
})

test_that("the indel annotator keeps the indel allele of a mixed row", {
  # A substitution and an insertion on one row, given to annotate_id_vcf()
  # without split_vcf(). The insertion is annotated and the substitution is
  # returned in discarded.variants. A plain data frame must work too.
  skip_if("" == system.file(package = "BSgenome.Hsapiens.1000genomes.hs37d5"))
  g <- normalize_genome_arg("GRCh37")
  ref <- as.character(BSgenome::getSeq(g, "1", start = 1000200L, end = 1000200L))
  sub <- setdiff(c("A", "C", "G", "T"), ref)[1]
  vcf <- data.frame(CHROM = "1", POS = 1000200L, REF = ref,
                    ALT = paste0(sub, ",", ref, "T"), FILTER = "PASS",
                    stringsAsFactors = FALSE)
  for (input in list(vcf, data.table::as.data.table(vcf))) {
    a <- suppressWarnings(suppressMessages(annotate_id_vcf(
      input, ref_genome = "GRCh37", name_of_vcf = "t",
      add_transcript_ranges = FALSE
    )))
    expect_equal(a$annotated.vcf$ALT, paste0(ref, "T"))
    expect_equal(a$discarded.variants$ALT, sub)
  }
})

test_that("two substitutions on one row are both in the SBS catalog", {
  skip_if("" == system.file(package = "BSgenome.Hsapiens.1000genomes.hs37d5"))
  g <- normalize_genome_arg("GRCh37")
  ref <- as.character(BSgenome::getSeq(g, "1", start = 1000200L, end = 1000200L))
  alts <- setdiff(c("A", "C", "G", "T"), ref)[1:2]
  one_row <- data.frame(CHROM = "1", POS = 1000200L, REF = ref,
                        ALT = paste(alts, collapse = ","),
                        stringsAsFactors = FALSE)
  two_rows <- data.frame(CHROM = "1", POS = 1000200L, REF = ref, ALT = alts,
                         stringsAsFactors = FALSE)
  catalogs <- lapply(list(one_row, two_rows), function(vcf) {
    s <- suppressMessages(split_vcf(vcf))
    a <- annotate_sbs_or_dbs_vcf(s$SBS, ref_genome = "GRCh37")
    vcf_to_sbs_catalog(a, type = "SBS96", ref_genome = "GRCh37")
  })
  expect_equal(sum(catalogs[[1]]), 2)
  expect_equal(catalogs[[1]], catalogs[[2]])
})
