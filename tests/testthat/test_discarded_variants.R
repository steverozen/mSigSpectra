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
    REF   = c("A", "ATG"), ALT = c("ATG", "CGG"),  # A -> ATG is clean insertion
    stringsAsFactors = FALSE                        # ATG -> CGG is complex
  )
  out <- suppressWarnings(check_and_remove_discarded_variants(vcf))
  # ATG -> CGG: REF[1]='A' != ALT[1]='C' AND lengths equal -> caught by "3+ bp subs"
  # A -> ATG: REF[1]='A' == ALT[1]='A' -> passes as clean insertion
  expect_equal(nrow(out$df), 1L)
  expect_equal(out$df$REF, "A")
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

test_that("wrong DBS (shared base) rows are discarded", {
  vcf <- data.frame(
    CHROM = c("1", "1"), POS = c(100L, 200L),
    REF   = c("TA", "AT"), ALT = c("TT", "GC"),  # 'TA>TT' shares position 1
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
