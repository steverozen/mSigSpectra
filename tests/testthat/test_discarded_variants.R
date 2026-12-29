test_that("check_and_remove_discarded_variants: empty VCF returns empty df", {
  vcf <- data.frame(CHROM = character(), POS = integer(),
                    REF = character(), ALT = character())
  out <- check_and_remove_discarded_variants(vcf)
  expect_equal(nrow(out$df), 0L)
  expect_null(out$discarded.variants)
})

test_that("rows with REF == ALT are discarded", {
  vcf <- data.frame(
    CHROM = c("1", "1", "2"),
    POS   = c(100L, 200L, 300L),
    REF   = c("A", "C", "G"),
    ALT   = c("A", "T", "G"),   # row 1 and 3 have REF==ALT
    stringsAsFactors = FALSE
  )
  out <- suppressWarnings(check_and_remove_discarded_variants(vcf))
  expect_equal(nrow(out$df), 1L)
  expect_equal(nrow(out$discarded.variants), 2L)
  expect_true(all(out$discarded.variants$discarded.reason ==
                    "Variant with same REF and ALT"))
})

test_that("multi-ALT rows are split into one row per allele", {
  vcf <- data.frame(
    CHROM = c("1", "1"), POS = c(100L, 200L),
    REF   = c("A", "C"), ALT = c("G,T", "T"),
    stringsAsFactors = FALSE
  )
  out <- suppressMessages(check_and_remove_discarded_variants(vcf))
  expect_equal(out$df$ALT, c("G", "T", "T"))
  expect_equal(out$df$POS, c(100L, 100L, 200L))
  expect_null(out$discarded.variants)
})

test_that("exact duplicate rows collapse to one", {
  vcf <- data.frame(
    CHROM = c("1", "1", "1"),
    POS   = c(100L, 100L, 200L),
    REF   = c("A", "A", "C"),
    ALT   = c("G", "G", "T"),
    stringsAsFactors = FALSE
  )
  out <- suppressWarnings(check_and_remove_discarded_variants(vcf))
  expect_equal(nrow(out$df), 2L)
  expect_equal(nrow(out$discarded.variants), 1L)
})

test_that("duplicate CHROM/POS/REF with different ALT are all kept", {
  vcf <- data.frame(
    CHROM = c("1", "1", "2"),
    POS   = c(100L, 100L, 200L),
    REF   = c("A", "A", "C"),
    ALT   = c("G", "T", "G"),
    stringsAsFactors = FALSE
  )
  expect_no_warning(out <- check_and_remove_discarded_variants(vcf))
  expect_equal(nrow(out$df), 3L)
  expect_null(out$discarded.variants)
})

test_that("3+ bp substitutions are discarded", {
  vcf <- data.frame(
    CHROM = c("1", "1"), POS = c(100L, 200L),
    REF   = c("A", "ACG"), ALT = c("T", "TGA"),
    stringsAsFactors = FALSE
  )
  out <- suppressWarnings(check_and_remove_discarded_variants(vcf))
  expect_equal(nrow(out$df), 1L)
  expect_true("Variant involves three or more nucleotides"
              %in% out$discarded.variants$discarded.reason)
})

test_that("complex indels (REF[1] != ALT[1]) are discarded", {
  vcf <- data.frame(
    CHROM = c("1", "1"), POS = c(100L, 200L),
    REF   = c("A", "ATG"), ALT = c("ATG", "CGC"),  # A -> ATG is clean insertion
    stringsAsFactors = FALSE                        # ATG -> CGC is complex
  )
  out <- suppressWarnings(check_and_remove_discarded_variants(vcf))
  # ATG -> CGC: REF[1]='A' != ALT[1]='C' AND lengths equal -> caught by "3+ bp subs"
  # A -> ATG: REF[1]='A' == ALT[1]='A' -> passes as clean insertion
  expect_equal(nrow(out$df), 1L)
  expect_equal(out$df$REF, "A")
})

test_that("three bases that end with a shared base are a doublet", {
  # ATG -> CGG changes AT to CG. The G is shared, so the row is rewritten as
  # the doublet substitution AT > CG and is kept.
  vcf <- data.frame(CHROM = "1", POS = 200L, REF = "ATG", ALT = "CGG",
                    stringsAsFactors = FALSE)
  out <- suppressMessages(check_and_remove_discarded_variants(vcf))
  expect_null(out$discarded.variants)
  expect_equal(paste(out$df$POS, out$df$REF, out$df$ALT), "200 AT CG")
})

test_that("ambiguous REF bases are discarded", {
  vcf <- data.frame(
    CHROM = c("1", "1"), POS = c(100L, 200L),
    REF   = c("N", "A"), ALT = c("A", "G"),
    stringsAsFactors = FALSE
  )
  out <- suppressWarnings(check_and_remove_discarded_variants(vcf))
  expect_equal(nrow(out$df), 1L)
  expect_true("Variant has ambiguous REF base"
              %in% out$discarded.variants$discarded.reason)
})

test_that("two bases with a shared base are a single base substitution", {
  # 'TA>TT' shares position 1. Since 0.1.4 it is rewritten as A > T one
  # position to the right. Before, it was discarded as a wrong DBS variant.
  vcf <- data.frame(
    CHROM = c("1", "1"), POS = c(100L, 200L),
    REF   = c("TA", "AT"), ALT = c("TT", "GC"),
    stringsAsFactors = FALSE
  )
  out <- suppressMessages(check_and_remove_discarded_variants(vcf))
  expect_null(out$discarded.variants)
  expect_equal(paste(out$df$POS, out$df$REF, out$df$ALT),
               c("101 A T", "200 AT GC"))
})

test_that("wrong DBS rows that are not plain nucleotide sequences are discarded", {
  # R is the IUPAC code for A or G. The row is not rewritten, because its
  # alleles are not sequences of A, C, G, T and N, and it shares position 1.
  vcf <- data.frame(
    CHROM = c("1", "1"), POS = c(100L, 200L),
    REF   = c("TR", "AT"), ALT = c("TT", "GC"),
    stringsAsFactors = FALSE
  )
  out <- suppressWarnings(check_and_remove_discarded_variants(vcf))
  expect_equal(nrow(out$df), 1L)
  expect_true("Wrong DBS variant"
              %in% out$discarded.variants$discarded.reason)
})

# In the Hartwig PURPLE VCFs about 0.3% of the indel rows are like
# REF = "ACG", ALT = "ATTTT": the first base is shared, so the row is not a
# "Complex indel" by the REF[1] != ALT[1] test, but it is not a plain
# insertion or deletion either. Such rows were rejected with the reason "REF
# alleles do not match the extracted sequence from ref.genome", although REF
# did match the genome (Steve, 2026-12-29).
test_that("an indel whose shorter allele has several bases gets its own reason", {
  skip_if("" == system.file(package = "BSgenome.Hsapiens.1000genomes.hs37d5"))
  g <- normalize_genome_arg("GRCh37")
  pos <- 100000000L
  ref3 <- as.character(BSgenome::getSeq(g, "2", start = pos, end = pos + 2L))
  first <- substr(ref3, 1, 1)
  wrong <- paste0(first, chartr("ACGT", "CATG", substr(ref3, 2, 3)))
  vcf <- data.frame(
    CHROM = "2", POS = pos,
    REF = c(ref3, first, wrong),
    ALT = c(paste0(first, "TTTT"), paste0(first, "T"), first),
    FILTER = "PASS", stringsAsFactors = FALSE
  )
  a <- suppressWarnings(suppressMessages(annotate_id_vcf(
    vcf, ref_genome = "GRCh37", name_of_vcf = "t",
    add_transcript_ranges = FALSE
  )))
  # The plain insertion is annotated.
  expect_equal(a$annotated.vcf$ALT, paste0(first, "T"))
  d <- as.data.frame(a$discarded.variants)
  # REF matches the genome, but REF and ALT both have more than one base.
  expect_match(d$discarded.reason[d$REF == ref3],
               "shorter allele has more than one base")
  # A deletion whose REF is not what the genome has.
  expect_match(d$discarded.reason[d$REF == wrong],
               "do not match the extracted sequence")
})

test_that("an indel too close to the end of a chromosome is rejected with a reason", {
  skip_if("" == system.file(package = "BSgenome.Hsapiens.1000genomes.hs37d5"))
  # The sequence context of an indel is 20 times its length on each side, 21
  # bases at least. For an indel near the end of a chromosome that window ran
  # past the end, BSgenome::getSeq() stopped with "trying to load regions
  # beyond the boundaries of non-circular sequence", and not one indel of the
  # VCF was annotated. An ovarian cancer genome had a 39 bp insertion 259
  # bases from the end of chromosome 17 (found 2026-12-29).
  genome <- BSgenome.Hsapiens.1000genomes.hs37d5::BSgenome.Hsapiens.1000genomes.hs37d5
  chr17_length <- GenomeInfoDb::seqlengths(genome)[["17"]]
  near_end <- chr17_length - 259L
  ref_near_end <- as.character(BSgenome::getSeq(
    genome, GenomicRanges::GRanges("17", IRanges::IRanges(near_end, near_end))
  ))
  # NC_007605 starts with A, C, G and T bases, where chromosomes 1 to 22
  # start with N.
  ref_near_start <- as.character(BSgenome::getSeq(
    genome, GenomicRanges::GRanges("NC_007605", IRanges::IRanges(5L, 5L))
  ))
  vcf <- data.frame(
    CHROM = c("17", "NC_007605", "7"),
    POS = c(near_end, 5L, 122618109L),
    REF = c(ref_near_end, ref_near_start, "G"),
    ALT = c(paste0(ref_near_end, strrep("TAGGGC", 6), "TAG"),
            paste0(ref_near_start, "A"), "GC"),
    stringsAsFactors = FALSE
  )
  out <- suppressWarnings(suppressMessages(annotate_id_vcf(
    vcf, ref_genome = "GRCh37", name_of_vcf = "t",
    add_transcript_ranges = FALSE
  )))
  expect_equal(out$annotated.vcf$CHROM, "7")
  expect_equal(nrow(out$discarded.variants), 2L)
  expect_setequal(out$discarded.variants$CHROM, c("17", "NC_007605"))
  expect_true(all(
    out$discarded.variants$discarded.reason ==
      "Sequence context extends beyond the end of the chromosome"
  ))
})
