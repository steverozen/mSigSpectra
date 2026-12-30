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
               "Chromosome is not in the transcript table")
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

test_that("the error for an unknown chromosome name does not name a species", {
  skip_if("" == system.file(package = "BSgenome.Hsapiens.1000genomes.hs37d5"))
  ref <- BSgenome::getBSgenome("BSgenome.Hsapiens.1000genomes.hs37d5")
  vcf.df <- data.frame(CHROM = c("Chr1", "Chr2"), POS = 1:2)
  msg <- tryCatch(
    check_and_fix_chrom_names(vcf.df, ref, name.of.VCF = "s1"),
    error = function(e) conditionMessage(e)
  )
  expect_match(msg, "s1", fixed = TRUE)
  expect_match(msg, "not in ref.genome: Chr1 Chr2", fixed = TRUE)
  expect_no_match(msg, "Homo sapiens", fixed = TRUE)

  # Without a VCF name the message has no gap where the name would be.
  msg <- tryCatch(
    check_and_fix_chrom_names(vcf.df, ref),
    error = function(e) conditionMessage(e)
  )
  expect_equal(
    trimws(msg), "Chromosome names in VCF not in ref.genome: Chr1 Chr2"
  )
})

test_that("the warning for 23 and X in one VCF names the reference genome", {
  skip_if("" == system.file(package = "BSgenome.Hsapiens.1000genomes.hs37d5"))
  ref <- BSgenome::getBSgenome("BSgenome.Hsapiens.1000genomes.hs37d5")
  vcf.df <- data.frame(CHROM = c("1", "23", "X"), POS = 1:3)
  expect_warning(
    out <- check_and_fix_chrom_names(vcf.df, ref),
    paste(
      "23 and X are both chromosome names in VCF. The reference genome is",
      "Homo sapiens, so 23 has been read as X"
    ),
    fixed = TRUE
  )
  expect_equal(out, c("1", "X", "X"))
  # With a VCF name there is a space before the name and a period after it.
  expect_warning(
    check_and_fix_chrom_names(vcf.df, ref, name.of.VCF = "s1"),
    "in VCF .s1.\\. The reference genome is Homo sapiens"
  )
})

test_that("the transcript table errors name the reference genome", {
  skip_if("" == system.file(package = "BSgenome.Hsapiens.1000genomes.hs37d5"))
  ref <- BSgenome::getBSgenome("BSgenome.Hsapiens.1000genomes.hs37d5")
  tr <- mSigSpectra::trans.ranges.GRCh37

  # 23 and X in one VCF.
  msg <- tryCatch(
    check_and_fix_chrom_names_for_trans_ranges(
      tr, data.frame(CHROM = c("1", "23", "X"), POS = 1:3), ref
    ),
    error = function(e) conditionMessage(e)
  )
  expect_equal(
    trimws(msg),
    paste(
      "23 and X are both chromosome names in VCF. The reference genome is",
      "Homo sapiens, in which 23 and X name the same chromosome. Use one of",
      "the two names in the VCF, or pass the correct reference genome"
    )
  )

  # A name that the transcript table does not have.
  msg <- tryCatch(
    check_and_fix_chrom_names_for_trans_ranges(
      tr, data.frame(CHROM = c("1", "MT"), POS = 1:2), ref
    ),
    error = function(e) conditionMessage(e)
  )
  expect_equal(
    trimws(msg),
    paste(
      "Chromosome names in VCF not in trans ranges: MT. The reference",
      "genome is Homo sapiens"
    )
  )
})

test_that("rows on the virus and decoy sequences of hs37d5 are removed", {
  skip_if("" == system.file(package = "BSgenome.Hsapiens.1000genomes.hs37d5"))
  # NC_007605 (Epstein-Barr virus) and hs37d5 (decoy) are sequences of
  # BSgenome.Hsapiens.1000genomes.hs37d5 that the transcript table does not
  # have. Until 0.1.4 one row on either stopped both annotators with
  # "Chromosome names in VCF not in trans ranges".
  genome <- BSgenome.Hsapiens.1000genomes.hs37d5::BSgenome.Hsapiens.1000genomes.hs37d5
  chrom <- c("1", "NC_007605", "hs37d5")
  pos <- c(50000200L, 20000L, 20000L)
  ref <- as.character(BSgenome::getSeq(
    genome, GenomicRanges::GRanges(chrom, IRanges::IRanges(pos, pos))
  ))
  expect_true(all(ref %in% c("A", "C", "G", "T")))
  other_base <- c(A = "C", C = "G", G = "T", T = "A")
  reasons <- rep("Chromosome is not in the transcript table", 2)

  sbs <- data.frame(CHROM = chrom, POS = pos, REF = ref,
                    ALT = unname(other_base[ref]), stringsAsFactors = FALSE)
  expect_warning(
    out <- annotate_sbs_or_dbs_vcf(sbs, ref_genome = "GRCh37"),
    "not in the transcript table and were removed: NC_007605 hs37d5"
  )
  expect_equal(unique(out$annotated.vcf$CHROM), "1")
  expect_equal(out$discarded.variants$CHROM, c("NC_007605", "hs37d5"))
  expect_equal(out$discarded.variants$discarded.reason, reasons)

  id <- data.frame(CHROM = chrom, POS = pos, REF = ref,
                   ALT = paste0(ref, "A"), stringsAsFactors = FALSE)
  out <- suppressWarnings(suppressMessages(
    annotate_id_vcf(id, ref_genome = "GRCh37")
  ))
  expect_equal(unique(out$annotated.vcf$CHROM), "1")
  expect_equal(out$discarded.variants$CHROM, c("NC_007605", "hs37d5"))
  expect_equal(out$discarded.variants$discarded.reason, reasons)
})

test_that("the name patterns leave only the autosomes, X and Y", {
  # check_and_remove_discarded_variants() has no reference genome and uses
  # the name patterns of standard_chrom_name_new(). For each genome that
  # has a transcript table in the package, they remove every sequence other
  # than the autosomes, X and Y.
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
      names_in_genome <- GenomeInfoDb::seqnames(BSgenome::getBSgenome(g$pkg))
      df <- data.frame(CHROM = names_in_genome, POS = 1L,
                       stringsAsFactors = FALSE)
      out <- suppressWarnings(standard_chrom_name_new(df))
      expect_setequal(out$df$CHROM, g$keep)
    }
  }
})
