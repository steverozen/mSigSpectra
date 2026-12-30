# A caller can write a variant with bases that REF and ALT share, for example
# the deletion of one A as REF = "CAA", ALT = "CA" instead of REF = "CA",
# ALT = "C". Platypus writes about one indel in six this way. Such a row is
# the same variant as the short form, so it must be classified and counted in
# the same way. Before 0.1.4 it was rejected as a complex indel, or as a wrong
# doublet substitution, or as a substitution of three or more bases.

rows <- function(x) paste(x$POS, x$REF, x$ALT)

mk <- function(pos, ref, alt, chrom = "1") {
  data.frame(CHROM = chrom, POS = pos, REF = ref, ALT = alt, FILTER = "PASS",
             stringsAsFactors = FALSE)
}

test_that("a padded simple indel is rewritten in its shortest form", {
  vcf <- mk(c(100L, 200L, 300L, 400L, 500L),
            c("CAAA", "ATCT", "TT", "ACCA", "GCCCTCTC"),
            c("CA", "ATT", "TTAAAAA", "ACC", "GCTCTC"))
  expect_message(out <- expand_multi_allele_rows(vcf),
                 "5 rows .* shortest form")
  expect_equal(rows(out$df),
               c("100 CAA C", "201 TC T", "301 T TAAAAA", "402 CA C",
                 "500 GCC G"))
  expect_null(out$discarded.variants)
})

test_that("a padded substitution is rewritten as the substitution it is", {
  vcf <- mk(c(100L, 200L, 300L), c("CA", "ACGT", "ACG"), c("CT", "ATTT", "TCG"))
  out <- suppressMessages(expand_multi_allele_rows(vcf))
  expect_equal(rows(out$df), c("101 A T", "201 CG TT", "300 A T"))
})

test_that("a row that trimming does not make simple is left as written", {
  # A deletion with an insertion, a substitution of three bases, and an indel
  # whose first bases differ.
  vcf <- mk(c(100L, 200L, 300L, 400L), c("ATC", "ACG", "CTG", "ACGTA"),
            c("ATTTT", "TCA", "TT", "ATGCA"))
  expect_silent(out <- expand_multi_allele_rows(vcf))
  expect_equal(rows(out$df), rows(vcf))
})

test_that("a row that is already in its shortest form is not changed", {
  vcf <- mk(c(100L, 200L, 300L, 400L), c("A", "AC", "A", "ACC"),
            c("T", "GT", "ACC", "A"))
  expect_silent(out <- expand_multi_allele_rows(vcf))
  expect_equal(rows(out$df), rows(vcf))
})

test_that("rewriting a padded row keeps the class of POS", {
  for (pos in list(100000000L, "100000000", 100000000)) {
    out <- suppressMessages(expand_multi_allele_rows(mk(pos, "ATCT", "ATT")))
    expect_identical(class(out$df$POS), class(pos))
    expect_equal(as.character(out$df$POS), "100000001")
  }
})

test_that("rewriting a padded row does not change the caller's table", {
  vcf <- data.table::as.data.table(mk(100L, "CAAA", "CA"))
  out <- suppressMessages(expand_multi_allele_rows(vcf))
  expect_equal(rows(vcf), "100 CAAA CA")
  expect_equal(rows(out$df), "100 CAA C")
})

test_that("a padded row and a split allele are rewritten in one call", {
  vcf <- mk(c(100L, 200L), c("GA", "CAA"), c("G,TA", "CA"))
  out <- suppressMessages(expand_multi_allele_rows(vcf))
  expect_equal(rows(out$df), c("100 GA G", "100 G T", "200 CA C"))
})

test_that("split_vcf classifies a padded row by its shortest form", {
  vcf <- mk(c(100L, 200L, 300L, 400L), c("CA", "CAA", "ACGT", "AT"),
            c("CT", "CA", "ATTT", "ATT"))
  out <- suppressMessages(split_vcf(vcf))
  expect_equal(rows(out$SBS), "101 A T")
  expect_equal(rows(out$DBS), "301 CG TT")
  # Shared bases are removed at the end first, so AT > ATT keeps the A.
  expect_setequal(rows(out$ID), c("200 CA C", "400 A AT"))
  expect_null(out$discarded)
})

test_that("the cleaning step keeps padded rows", {
  vcf <- mk(c(100L, 200L, 300L), c("CA", "ACG", "CAA"), c("CT", "TCG", "CA"))
  out <- suppressMessages(check_and_remove_discarded_variants(vcf))
  expect_null(out$discarded.variants)
  expect_equal(rows(out$df), c("101 A T", "200 A T", "300 CA C"))
})

test_that("a padded row and its short form in one VCF are one variant", {
  vcf <- mk(c(100L, 100L), c("CAA", "CA"), c("CA", "C"))
  out <- suppressWarnings(suppressMessages(
    check_and_remove_discarded_variants(vcf)
  ))
  expect_equal(rows(out$df), "100 CA C")
  expect_equal(nrow(out$discarded.variants), 1L)
})

test_that("a padded indel is annotated and counted as its short form is", {
  skip_if("" == system.file(package = "BSgenome.Hsapiens.1000genomes.hs37d5"))
  g <- normalize_genome_arg("GRCh37")
  pos <- 100000000L
  b <- strsplit(
    as.character(BSgenome::getSeq(g, "2", start = pos - 1L, end = pos + 3L)),
    ""
  )[[1]]
  # b[2] is the base at pos. Each pair is one variant written in two ways.
  pairs <- list(
    # Deletion of the base after pos, padded at the end.
    list(short = mk(pos, paste0(b[2], b[3]), b[2], "2"),
         padded = mk(pos, paste(b[2:5], collapse = ""),
                     paste(b[c(2, 4, 5)], collapse = ""), "2")),
    # Insertion after pos, padded at the end.
    list(short = mk(pos, b[2], paste0(b[2], "TCGG"), "2"),
         padded = mk(pos, paste(b[2:4], collapse = ""),
                     paste0(b[2], "TCGG", b[3], b[4]), "2")),
    # Deletion of the base after pos, padded at the start.
    list(short = mk(pos, paste0(b[2], b[3]), b[2], "2"),
         padded = mk(pos - 1L, paste(b[1:3], collapse = ""),
                     paste(b[1:2], collapse = ""), "2"))
  )
  for (p in pairs) {
    res <- lapply(p, function(vcf) {
      a <- suppressWarnings(suppressMessages(annotate_id_vcf(
        vcf, ref_genome = "GRCh37", name_of_vcf = "t",
        add_transcript_ranges = FALSE
      )))
      expect_null(a$discarded.variants)
      expect_equal(nrow(a$annotated.vcf), 1L)
      list(
        labels = unlist(a$annotated.vcf[, c("COSMIC_83", "Koh_89", "Koh_476")]),
        catalog = suppressMessages(vcf_to_id_catalog(a, type = "ID476",
                                                     clip_le_9 = FALSE))
      )
    })
    expect_equal(res$padded$labels, res$short$labels)
    expect_equal(sum(res$padded$catalog), 1)
    expect_equal(res$padded$catalog, res$short$catalog)
  }
})

test_that("a padded substitution is in the SBS spectrum", {
  skip_if("" == system.file(package = "BSgenome.Hsapiens.1000genomes.hs37d5"))
  g <- normalize_genome_arg("GRCh37")
  pos <- 100000000L
  b <- strsplit(
    as.character(BSgenome::getSeq(g, "2", start = pos, end = pos + 1L)), ""
  )[[1]]
  alt <- setdiff(c("A", "C", "G", "T"), b[2])[1]
  catalogs <- lapply(
    list(short = mk(pos + 1L, b[2], alt, "2"),
         padded = mk(pos, paste0(b[1], b[2]), paste0(b[1], alt), "2")),
    function(vcf) {
      s <- suppressMessages(split_vcf(vcf))
      expect_equal(nrow(s$DBS), 0L)
      a <- annotate_sbs_or_dbs_vcf(s$SBS, ref_genome = "GRCh37")
      vcf_to_sbs_catalog(a, type = "SBS96", ref_genome = "GRCh37")
    }
  )
  expect_equal(sum(catalogs$padded), 1)
  expect_equal(catalogs$padded, catalogs$short)
})
