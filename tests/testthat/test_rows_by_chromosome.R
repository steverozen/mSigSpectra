# The two tests that the annotators make on the chromosome of each row: is
# it in the reference genome, and is it in the transcript table. They
# replaced a list of name patterns in version 0.1.4.

no_hs37d5 <- function() {
  "" == system.file(package = "BSgenome.Hsapiens.1000genomes.hs37d5")
}
no_hg38 <- function() {
  "" == system.file(package = "BSgenome.Hsapiens.UCSC.hg38")
}

# One substitution table and one insertion table with a row at each of the
# given positions. genome_chrom is the name of the sequence in the genome
# when CHROM is written differently.
rows_at <- function(chrom, pos, genome, genome_chrom = chrom) {
  ref <- as.character(BSgenome::getSeq(
    genome, GenomicRanges::GRanges(genome_chrom, IRanges::IRanges(pos, pos))
  ))
  stopifnot(all(ref %in% c("A", "C", "G", "T")))
  other_base <- c(A = "C", C = "G", G = "T", T = "A")
  list(
    sbs = data.frame(CHROM = chrom, POS = pos, REF = ref,
                     ALT = unname(other_base[ref]), stringsAsFactors = FALSE),
    id = data.frame(CHROM = chrom, POS = pos, REF = ref,
                    ALT = paste0(ref, "A"), stringsAsFactors = FALSE)
  )
}

test_that("a chromosome that the genome does not have stops the annotators", {
  skip_if(no_hs37d5())
  g <- normalize_genome_arg("GRCh37")
  v <- rows_at(c("1", "MT"), c(50000200L, 100L), g)
  v$sbs$CHROM[2] <- "chrEBV"
  v$id$CHROM[2] <- "chrEBV"
  expect_error(
    annotate_sbs_or_dbs_vcf(v$sbs, ref_genome = "GRCh37", name_of_vcf = "s1"),
    "not in ref.genome: chrEBV. Use not_in_genome = \"drop\"",
    fixed = TRUE
  )
  expect_error(
    annotate_id_vcf(v$id, ref_genome = "GRCh37", name_of_vcf = "s1"),
    "not in ref.genome: chrEBV. Use not_in_genome = \"drop\"",
    fixed = TRUE
  )
})

test_that("not_in_genome = \"drop\" removes such a row with a reason", {
  skip_if(no_hs37d5())
  g <- normalize_genome_arg("GRCh37")
  v <- rows_at(c("1", "MT"), c(50000200L, 100L), g)
  v$sbs$CHROM[2] <- "chrEBV"
  v$id$CHROM[2] <- "chrEBV"

  expect_warning(
    a <- annotate_sbs_or_dbs_vcf(v$sbs, ref_genome = "GRCh37",
                                 not_in_genome = "drop"),
    "1 of 2 rows are on chromosomes that are not in the reference genome"
  )
  expect_equal(unique(a$annotated.vcf$CHROM), "1")
  expect_equal(a$discarded.variants$CHROM, "chrEBV")
  expect_equal(a$discarded.variants$discarded.reason,
               "Chromosome is not in the reference genome")

  a <- suppressMessages(annotate_id_vcf(v$id, ref_genome = "GRCh37",
                                        not_in_genome = "drop"))
  expect_equal(a$annotated.vcf$CHROM, "1")
  expect_equal(a$discarded.variants$CHROM, "chrEBV")
  expect_equal(a$discarded.variants$discarded.reason,
               "Chromosome is not in the reference genome")
})

test_that("not_in_genome = \"drop\" stops when the genome has none of the names", {
  skip_if(no_hs37d5())
  g <- normalize_genome_arg("GRCh37")
  v <- rows_at(c("1", "2"), c(50000200L, 50000200L), g)
  v$sbs$CHROM <- c("Chr1", "Chr2")
  v$id$CHROM <- c("Chr1", "Chr2")
  expect_error(
    annotate_sbs_or_dbs_vcf(v$sbs, ref_genome = "GRCh37",
                            not_in_genome = "drop"),
    "None of the chromosome names in VCF are in ref.genome: Chr1 Chr2",
    fixed = TRUE
  )
  expect_error(
    annotate_id_vcf(v$id, ref_genome = "GRCh37", not_in_genome = "drop"),
    "None of the chromosome names in VCF are in ref.genome: Chr1 Chr2",
    fixed = TRUE
  )
})

test_that("not_in_transcripts = \"stop\" stops for a mitochondrial row", {
  skip_if(no_hs37d5())
  g <- normalize_genome_arg("GRCh37")
  v <- rows_at(c("1", "MT"), c(50000200L, 100L), g)
  expect_error(
    annotate_sbs_or_dbs_vcf(v$sbs, ref_genome = "GRCh37",
                            not_in_transcripts = "stop"),
    "not in the transcript table: MT. Use not_in_transcripts = \"drop\"",
    fixed = TRUE
  )
  expect_error(
    annotate_id_vcf(v$id, ref_genome = "GRCh37",
                    not_in_transcripts = "stop"),
    "not in the transcript table: MT. Use not_in_transcripts = \"drop\"",
    fixed = TRUE
  )
  # A value other than the two that are allowed is an error.
  expect_error(
    annotate_sbs_or_dbs_vcf(v$sbs, ref_genome = "GRCh37",
                            not_in_transcripts = "keep"),
    "should be one of"
  )
})

test_that("the two tests keep only the autosomes, X and Y", {
  # For each genome that has a transcript table in the package, a VCF with
  # one row on every sequence of the genome keeps the rows on the
  # autosomes, X and Y.
  genomes <- list(
    list(pkg = "BSgenome.Hsapiens.1000genomes.hs37d5",
         keep = c(1:22, "X", "Y")),
    list(pkg = "BSgenome.Hsapiens.UCSC.hg38",
         keep = paste0("chr", c(1:22, "X", "Y"))),
    list(pkg = "BSgenome.Mmusculus.UCSC.mm10",
         keep = paste0("chr", c(1:19, "X", "Y")))
  )
  for (g in genomes) {
    if ("" != system.file(package = g$pkg)) {
      genome <- BSgenome::getBSgenome(g$pkg)
      df <- data.table::data.table(
        CHROM = as.character(GenomeInfoDb::seqnames(genome)), POS = 1L
      )
      out <- suppressWarnings(select_rows_by_chromosome(
        df, ref.genome = genome,
        trans.ranges = infer_trans_ranges(genome, NULL)
      ))
      expect_setequal(out$df$CHROM, g$keep)
      expect_equal(nrow(out$df) + nrow(out$discarded.variants), nrow(df))
      expect_true(all(
        out$discarded.variants$discarded.reason ==
          "Chromosome is not in the transcript table"
      ))
    }
  }
})

test_that("without a transcript table every sequence of the genome is kept", {
  skip_if(no_hs37d5())
  genome <- normalize_genome_arg("GRCh37")
  df <- data.table::data.table(
    CHROM = c("1", "MT", "GL000220.1", "NC_007605"), POS = 1L
  )
  expect_message(
    out <- select_rows_by_chromosome(df, ref.genome = genome,
                                     trans.ranges = NULL),
    "no transcript table"
  )
  expect_equal(out$df$CHROM, df$CHROM)
  expect_null(out$discarded.variants)
})

test_that("a genome without a transcript table is annotated on all sequences", {
  # BSgenome.Hsapiens.UCSC.hg19 is GRCh37 too, but it is not the genome
  # package that the transcript table of the package belongs to.
  skip_if("" == system.file(package = "BSgenome.Hsapiens.UCSC.hg19"))
  g19 <- BSgenome::getBSgenome("BSgenome.Hsapiens.UCSC.hg19")
  v <- rows_at(c("chr1", "chrM", "chr6_apd_hap1"),
               c(50000200L, 100L, 100000L), g19)
  expect_message(
    a <- annotate_sbs_or_dbs_vcf(v$sbs, ref_genome = g19),
    "no transcript table"
  )
  expect_equal(a$annotated.vcf$CHROM, v$sbs$CHROM)
  expect_null(a$discarded.variants)
  a <- suppressMessages(annotate_id_vcf(v$id, ref_genome = g19))
  expect_equal(a$annotated.vcf$CHROM, v$id$CHROM)

  # With a transcript table passed by the caller, the second test is made.
  a <- suppressMessages(annotate_id_vcf(
    v$id, ref_genome = g19, trans_ranges = mSigSpectra::trans.ranges.GRCh37
  ))
  expect_equal(a$annotated.vcf$CHROM, "chr1")
  expect_equal(a$discarded.variants$CHROM, c("chrM", "chr6_apd_hap1"))
})

test_that("M and MT are both names of the mitochondrial chromosome", {
  skip_if(no_hs37d5())
  g37 <- normalize_genome_arg("GRCh37")
  expect_equal(match_chrom_names_to_genome(c("1", "MT"), g37), c("1", "MT"))
  expect_equal(match_chrom_names_to_genome(c("chr1", "chrM"), g37),
               c("1", "MT"))
  expect_equal(match_chrom_names_to_genome(c("1", "M"), g37), c("1", "MT"))
  expect_equal(match_chrom_names_to_genome(c("23", "chr24"), g37),
               c("X", "Y"))
  expect_equal(match_chrom_names_to_genome(c("Chr1", "chrEBV"), g37),
               c(NA_character_, NA_character_))
  expect_equal(
    check_and_fix_chrom_names(data.frame(CHROM = c("chr1", "chrM")), g37),
    c("1", "MT")
  )

  skip_if(no_hg38())
  g38 <- normalize_genome_arg("GRCh38")
  expect_equal(match_chrom_names_to_genome(c("1", "MT"), g38),
               c("chr1", "chrM"))
  expect_equal(
    check_and_fix_chrom_names(data.frame(CHROM = c("1", "MT")), g38),
    c("chr1", "chrM")
  )
})

test_that("a GRCh38 VCF that writes 1 and MT is annotated", {
  # A set of Korean colorectal cancer VCFs writes the chromosomes of GRCh38
  # as 1, 2, ... and MT. BSgenome.Hsapiens.UCSC.hg38 has chr1 and chrM, so
  # MT is matched to chrM and then removed by the transcript table test.
  skip_if(no_hg38())
  g38 <- normalize_genome_arg("GRCh38")
  v <- rows_at(c("1", "MT"), c(50000200L, 100L), g38, c("chr1", "chrM"))
  a <- suppressWarnings(annotate_sbs_or_dbs_vcf(v$sbs, ref_genome = "GRCh38"))
  expect_equal(unique(a$annotated.vcf$CHROM), "1")
  expect_equal(a$discarded.variants$CHROM, "MT")
  expect_equal(a$discarded.variants$discarded.reason,
               "Chromosome is not in the transcript table")
  a <- suppressMessages(annotate_id_vcf(v$id, ref_genome = "GRCh38"))
  expect_equal(a$annotated.vcf$CHROM, "1")
  expect_equal(a$discarded.variants$CHROM, "MT")
})

test_that("a name without the chr prefix that the genome lacks can be dropped", {
  # GRCh38 VCFs from the analysis set have rows on HLA sequences, whose
  # names have no chr prefix, next to chr1. With not_in_genome = "drop" the
  # row is removed before the check that all names use one form.
  skip_if(no_hg38())
  g38 <- normalize_genome_arg("GRCh38")
  v <- rows_at(c("chr1", "chr2"), c(50000200L, 50000200L), g38)
  v$sbs$CHROM[2] <- "HLA-A*01:01:01:01"
  a <- suppressWarnings(annotate_sbs_or_dbs_vcf(
    v$sbs, ref_genome = "GRCh38", not_in_genome = "drop"
  ))
  expect_equal(unique(a$annotated.vcf$CHROM), "chr1")
  expect_equal(a$discarded.variants$CHROM, "HLA-A*01:01:01:01")
})

test_that("the lower-level functions stop where an annotator removes a row", {
  skip_if(no_hs37d5())
  g <- normalize_genome_arg("GRCh37")
  v <- rows_at(c("1", "MT"), c(50000200L, 100L), g)$sbs

  # add_seq_context() gives a mitochondrial row its context.
  out <- add_seq_context(v, ref_genome = "GRCh37")
  expect_equal(out$CHROM, c("1", "MT"))
  expect_false(anyNA(out$seq.21bases))
  # chrM is matched to MT, and CHROM comes back as it was given.
  v_chr <- v
  v_chr$CHROM <- c("chr1", "chrM")
  out_chr <- add_seq_context(v_chr, ref_genome = "GRCh37")
  expect_equal(out_chr$CHROM, c("chr1", "chrM"))
  expect_equal(out_chr$seq.21bases, out$seq.21bases)

  # A chromosome that the genome does not have.
  v_ebv <- v
  v_ebv$CHROM[2] <- "EBV"
  expect_error(add_seq_context(v_ebv, ref_genome = "GRCh37"),
               "not in ref.genome: EBV", fixed = TRUE)

  # A position at the end of a chromosome.
  v_end <- v
  v_end$CHROM[2] <- "17"
  v_end$POS[2] <- GenomeInfoDb::seqlengths(g)[["17"]] - 3L
  expect_error(add_seq_context(v_end, ref_genome = "GRCh37"),
               "beyond the boundaries")

  # add_transcript_strand(): the transcript table has no mitochondrial
  # chromosome.
  expect_error(add_transcript_strand(v, ref_genome = "GRCh37"),
               "not in trans ranges: MT", fixed = TRUE)
})
