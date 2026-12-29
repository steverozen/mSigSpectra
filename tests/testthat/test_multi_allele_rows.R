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
  # On a row of its own the insertion of A at 300 is G > GA, not GA > GAA:
  # the row with two alleles has REF = "GA" only because of the deletion.
  two_rows <- data.frame(
    CHROM = rep("1", 6), POS = c(100L, 100L, 300L, 300L, 500L, 500L),
    REF = c("G", "G", "GA", "G", "AT", "AT"),
    ALT = c("A", "C", "G", "GA", "GC", "TA"),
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

# A row with several alleles has one REF for all of them, long enough for the
# longest deletion. A shorter deletion, an insertion or a substitution on the
# same row therefore ends with bases that it shares with REF
# (REF = "GCCCTCTC", ALT = "GCTCTC,G": the first allele deletes 2 bases, not
# 6). After the split each allele must be written as it would be on a row of
# its own, or the indel annotator rejects it. Found in Hartwig PURPLE VCFs
# (Steve, 2026-12-29).

test_that("a split allele loses the trailing bases it shares with REF", {
  vcf <- data.frame(CHROM = "2", POS = 100000000L, REF = "GCCCTCTC",
                    ALT = "GCTCTC,G", stringsAsFactors = FALSE)
  out <- suppressMessages(expand_multi_allele_rows(vcf))$df
  expect_equal(out$POS, c(100000000L, 100000000L))
  expect_equal(out$REF, c("GCC", "GCCCTCTC"))
  expect_equal(out$ALT, c("G", "G"))
})

test_that("a split insertion allele on a row with a deletion is trimmed", {
  vcf <- data.frame(CHROM = "2", POS = 100000000L, REF = "GCCCTCTC",
                    ALT = "GTCGGCCCTCTC,G", stringsAsFactors = FALSE)
  out <- suppressMessages(expand_multi_allele_rows(vcf))$df
  expect_equal(out$POS, c(100000000L, 100000000L))
  expect_equal(out$REF, c("G", "GCCCTCTC"))
  expect_equal(out$ALT, c("GTCGG", "G"))
})

test_that("a split substitution allele on a row with a deletion is an SBS", {
  # Untrimmed, GA > TA would be classified as a doublet substitution.
  vcf <- data.frame(CHROM = "1", POS = 100L, REF = "GA", ALT = "G,TA",
                    stringsAsFactors = FALSE)
  out <- suppressMessages(split_vcf(vcf))
  expect_equal(nrow(out$DBS), 0L)
  expect_equal(paste(out$ID$POS, out$ID$REF, out$ID$ALT), "100 GA G")
  expect_equal(paste(out$SBS$POS, out$SBS$REF, out$SBS$ALT), "100 G T")
})

test_that("shared leading bases of a split allele are trimmed and POS moves", {
  # ACG > ACT is G > T two bases to the right. GCCA > GCCTA is an insertion
  # of T after the second C.
  vcf <- data.frame(CHROM = c("1", "1"), POS = c(100L, 200L),
                    REF = c("ACG", "GCCA"), ALT = c("A,ACT", "G,GCCTA"),
                    stringsAsFactors = FALSE)
  out <- suppressMessages(split_vcf(vcf))
  expect_equal(paste(out$SBS$POS, out$SBS$REF, out$SBS$ALT), "102 G T")
  expect_setequal(paste(out$ID$POS, out$ID$REF, out$ID$ALT),
                  c("100 ACG A", "200 GCCA G", "202 C CT"))
})

test_that("trimming keeps one base in each allele and leaves real doublets", {
  vcf <- data.frame(CHROM = c("1", "1", "1"), POS = c(100L, 200L, 300L),
                    REF = c("AC", "G", "GAAAT"),
                    ALT = c("GT,TT", "GA,GAA", "GAAT,G"),
                    stringsAsFactors = FALSE)
  out <- suppressMessages(expand_multi_allele_rows(vcf))$df
  expect_equal(paste(out$POS, out$REF, out$ALT),
               c("100 AC GT", "100 AC TT", "200 G GA", "200 G GAA",
                 "300 GA G", "300 GAAAT G"))
})

# A row with one allele that is written with shared bases is rewritten too.
# test_padded_alleles.R has the tests.
test_that("a row with one allele equals the same allele from a split row", {
  one <- data.frame(CHROM = "2", POS = 100000000L, REF = "GCCCTCTC",
                    ALT = "GCTCTC", stringsAsFactors = FALSE)
  two <- data.frame(CHROM = "2", POS = 100000000L, REF = "GCCCTCTC",
                    ALT = "GCTCTC,G", stringsAsFactors = FALSE)
  a <- suppressMessages(expand_multi_allele_rows(one))$df
  b <- suppressMessages(expand_multi_allele_rows(two))$df
  expect_equal(paste(a$POS, a$REF, a$ALT), "100000000 GCC G")
  expect_equal(paste(b$POS, b$REF, b$ALT)[1], "100000000 GCC G")
})

test_that("a character POS is still a character POS after a shift", {
  vcf <- data.frame(CHROM = "1", POS = "100000000", REF = "ACG",
                    ALT = "A,ACT", stringsAsFactors = FALSE)
  out <- suppressMessages(expand_multi_allele_rows(vcf))$df
  expect_identical(out$POS, c("100000000", "100000002"))
})

test_that("a deletion and a shorter indel on one row equal two rows", {
  skip_if("" == system.file(package = "BSgenome.Hsapiens.1000genomes.hs37d5"))
  g <- normalize_genome_arg("GRCh37")
  pos <- 100000000L
  ref8 <- as.character(BSgenome::getSeq(g, "2", start = pos, end = pos + 7L))
  b <- strsplit(ref8, "")[[1]]
  mk <- function(pos, ref, alt) {
    data.frame(CHROM = "2", POS = pos, REF = ref, ALT = alt, FILTER = "PASS",
               stringsAsFactors = FALSE)
  }
  del2_padded <- paste0(b[1], paste(b[4:8], collapse = ""))
  ins4_padded <- paste0(b[1], "TCGG", ref8 |> substr(2, 8))
  pairs <- list(
    list(one = mk(pos, ref8, paste0(del2_padded, ",", b[1])),
         two = rbind(mk(pos, paste(b[1:3], collapse = ""), b[1]),
                     mk(pos, ref8, b[1]))),
    list(one = mk(pos, ref8, paste0(ins4_padded, ",", b[1])),
         two = rbind(mk(pos, b[1], paste0(b[1], "TCGG")),
                     mk(pos, ref8, b[1])))
  )
  for (p in pairs) {
    res <- lapply(p, function(vcf) {
      a <- suppressWarnings(suppressMessages(annotate_id_vcf(
        vcf, ref_genome = "GRCh37", name_of_vcf = "t",
        add_transcript_ranges = FALSE
      )))
      expect_null(a$discarded.variants)
      expect_equal(nrow(a$annotated.vcf), 2L)
      list(
        labels = sort(a$annotated.vcf$Koh_476),
        catalog = suppressMessages(vcf_to_id_catalog(a, type = "ID476",
                                                     clip_le_9 = FALSE))
      )
    })
    expect_equal(res$one$labels, res$two$labels)
    expect_equal(sum(res$one$catalog), 2)
    expect_equal(res$one$catalog, res$two$catalog)
  }
})
