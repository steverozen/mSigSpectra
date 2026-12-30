# annotate_sbs_or_dbs_vcf() stopped with an error when the VCF had a
# substitution on the mitochondrial chromosome or on an unplaced sequence,
# because those are not in the transcript table. annotate_id_vcf() removes
# such rows and returns them in discarded.variants, and the substitution
# annotator now does the same. It also removes a substitution so close to
# the end of its chromosome that its sequence context does not fit, which
# stopped it with an error too.

no_grch37 <- function() {
  "" == system.file(package = "BSgenome.Hsapiens.1000genomes.hs37d5")
}

sbs_rows <- function(chrom, pos, genome) {
  ref <- vapply(seq_along(chrom), function(i) {
    as.character(BSgenome::getSeq(genome, chrom[i], start = pos[i],
                                  end = pos[i]))
  }, character(1))
  alt <- vapply(ref, function(b) setdiff(c("A", "C", "G", "T"), b)[1],
                character(1), USE.NAMES = FALSE)
  data.frame(CHROM = chrom, POS = pos, REF = ref, ALT = alt, FILTER = "PASS",
             stringsAsFactors = FALSE)
}

test_that("a substitution on MT or an unplaced sequence is removed", {
  skip_if(no_grch37())
  g <- normalize_genome_arg("GRCh37")
  vcf <- sbs_rows(c("1", "MT", "GL000220.1"), c(1000200L, 100L, 1000L), g)
  for (input in list(vcf, data.table::as.data.table(vcf))) {
    a <- suppressWarnings(annotate_sbs_or_dbs_vcf(
      input, ref_genome = "GRCh37", name_of_vcf = "t"
    ))
    expect_equal(unique(a$annotated.vcf$CHROM), "1")
    expect_setequal(a$discarded.variants$CHROM, c("MT", "GL000220.1"))
    expect_equal(
      a$discarded.variants$discarded.reason,
      rep("Chromosome is not in the transcript table", 2)
    )
    catalog <- vcf_to_sbs_catalog(a, type = "SBS96", ref_genome = "GRCh37")
    expect_equal(sum(catalog), 1)
  }
})

test_that("removing a substitution on MT gives a warning", {
  skip_if(no_grch37())
  g <- normalize_genome_arg("GRCh37")
  vcf <- sbs_rows(c("1", "MT"), c(1000200L, 100L), g)
  expect_warning(
    annotate_sbs_or_dbs_vcf(vcf, ref_genome = "GRCh37", name_of_vcf = "t"),
    "1 of 2 rows are on chromosomes that are not in the transcript table"
  )
})

test_that("discarded.variants is NULL when every substitution is annotated", {
  skip_if(no_grch37())
  g <- normalize_genome_arg("GRCh37")
  vcf <- sbs_rows(c("1", "2"), c(1000200L, 100000000L), g)
  expect_silent(
    a <- annotate_sbs_or_dbs_vcf(vcf, ref_genome = "GRCh37", name_of_vcf = "t")
  )
  expect_null(a$discarded.variants)
  expect_setequal(unique(a$annotated.vcf$CHROM), c("1", "2"))
})

test_that("a VCF with substitutions on MT only gives an empty table", {
  skip_if(no_grch37())
  g <- normalize_genome_arg("GRCh37")
  vcf <- sbs_rows(c("MT", "MT"), c(100L, 200L), g)
  a <- suppressWarnings(annotate_sbs_or_dbs_vcf(
    vcf, ref_genome = "GRCh37", name_of_vcf = "t"
  ))
  expect_equal(nrow(a$annotated.vcf), 0L)
  expect_equal(nrow(a$discarded.variants), 2L)
})

test_that("a doublet on MT is removed too", {
  skip_if(no_grch37())
  vcf <- data.frame(CHROM = c("1", "MT"), POS = c(1000200L, 100L),
                    REF = c("AC", "AC"), ALT = c("GT", "GT"),
                    stringsAsFactors = FALSE)
  a <- suppressWarnings(annotate_sbs_or_dbs_vcf(
    vcf, ref_genome = "GRCh37", name_of_vcf = "t"
  ))
  expect_equal(unique(a$annotated.vcf$CHROM), "1")
  expect_equal(a$discarded.variants$CHROM, "MT")
})

test_that("GRCh38 names without chr work when the VCF has MT", {
  # With MT in the VCF the names could not be matched to the genome, which
  # calls the mitochondrial chromosome chrM, and the error listed every
  # chromosome of the VCF.
  skip_if("" == system.file(package = "BSgenome.Hsapiens.UCSC.hg38"))
  g <- normalize_genome_arg("GRCh38")
  ref <- as.character(BSgenome::getSeq(g, "chr1", start = 1000200L,
                                       end = 1000200L))
  alt <- setdiff(c("A", "C", "G", "T"), ref)[1]
  vcf <- data.frame(CHROM = c("1", "MT"), POS = c(1000200L, 100L),
                    REF = c(ref, "A"), ALT = c(alt, "G"),
                    stringsAsFactors = FALSE)
  a <- suppressWarnings(annotate_sbs_or_dbs_vcf(
    vcf, ref_genome = "GRCh38", name_of_vcf = "t"
  ))
  expect_equal(unique(a$annotated.vcf$CHROM), "1")
  expect_equal(a$discarded.variants$CHROM, "MT")
})

test_that("a substitution at the end of a chromosome is removed", {
  skip_if(no_grch37())
  g <- normalize_genome_arg("GRCh37")
  len17 <- GenomeInfoDb::seqlengths(g)[["17"]]
  reason <- "Sequence context extends beyond the end of the chromosome"
  # Row 1 is 3 bases before the last base of chromosome 17, so a window of 10
  # bases on each side does not fit. Row 2 is exactly 10 bases before the
  # last base, where the window just fits. Row 3 is far from both ends.
  vcf <- sbs_rows(c("17", "17", "1"), c(len17 - 3L, len17 - 10L, 1000200L), g)
  for (input in list(vcf, data.table::as.data.table(vcf))) {
    a <- annotate_sbs_or_dbs_vcf(input, ref_genome = "GRCh37",
                                 name_of_vcf = "t")
    expect_true(data.table::is.data.table(a$annotated.vcf))
    expect_true(data.table::is.data.table(a$discarded.variants))
    expect_setequal(unique(a$annotated.vcf$POS), c(len17 - 10L, 1000200L))
    expect_equal(a$discarded.variants$POS, len17 - 3L)
    expect_equal(a$discarded.variants$discarded.reason, reason)
    catalog <- vcf_to_sbs_catalog(a, type = "SBS96", ref_genome = "GRCh37")
    expect_equal(sum(catalog), 2)
  }
  # With a wider window, row 2 does not fit either.
  wide <- annotate_sbs_or_dbs_vcf(vcf, ref_genome = "GRCh37",
                                  seq_context_width = 11L)
  expect_equal(nrow(wide$discarded.variants), 2L)
})

test_that("a substitution at the start of a chromosome is removed too", {
  skip_if(no_grch37())
  # The first bases of chromosome 1 in GRCh37 are N, so this row is made up.
  # It is removed for its position before its sequence is looked up. Row 2
  # is on MT, so discarded.variants holds rows with two different reasons.
  vcf <- data.frame(
    CHROM = c("1", "MT", "1"), POS = c(5L, 100L, 1000200L),
    REF = c("N", "A", "T"), ALT = c("A", "C", "G"), FILTER = "PASS",
    stringsAsFactors = FALSE
  )
  a <- suppressWarnings(annotate_sbs_or_dbs_vcf(vcf, ref_genome = "GRCh37"))
  expect_equal(unique(a$annotated.vcf$POS), 1000200L)
  expect_setequal(
    a$discarded.variants$discarded.reason,
    c("Chromosome is not in the transcript table",
      "Sequence context extends beyond the end of the chromosome")
  )
})

test_that("a VCF with one substitution, at a chromosome end, gives no rows", {
  skip_if(no_grch37())
  g <- normalize_genome_arg("GRCh37")
  len17 <- GenomeInfoDb::seqlengths(g)[["17"]]
  a <- annotate_sbs_or_dbs_vcf(sbs_rows("17", len17 - 3L, g),
                               ref_genome = "GRCh37")
  expect_equal(nrow(a$annotated.vcf), 0L)
  expect_equal(nrow(a$discarded.variants), 1L)
})
