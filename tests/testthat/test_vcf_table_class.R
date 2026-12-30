# The rule (Steve, 2026-12-29): every exported function that takes a VCF as a
# table converts it with as_vcf_data_table() first. So a data.frame gives the
# same results as a data.table, every VCF table that is returned is a
# data.table, and the table of the caller is not changed.
#
# A tibble is a data.frame that is not a data.table, so the data.frame cases
# cover the conversion. A tibble is not tested directly, which keeps the
# tibble package out of Suggests.

hs37d5_missing <- function() {
  "" == system.file(package = "BSgenome.Hsapiens.1000genomes.hs37d5")
}

quietly <- function(expr) suppressMessages(suppressWarnings(expr))

# A small VCF with substitutions, doublets and indels from the example files,
# and with the kinds of rows that take the less common paths: a row with two
# ALT alleles, a row written with shared bases, a mitochondrial row, a row on
# an unplaced sequence, a repeated row, a deletion with an insertion and a
# substitution of three bases.
class_test_vcf <- function() {
  cols <- c("CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO")
  id <- quietly(read_vcf(
    extdata("Strelka-ID-GRCh37", "Strelka.ID.GRCh37.s1.vcf")
  ))
  sbs <- quietly(read_vcf(extdata("Mutect-GRCh37", "Mutect.GRCh37.s1.vcf")))
  dbs <- sbs[nchar(REF) == 2L & nchar(ALT) == 2L]
  base <- rbind(
    utils::head(id[, cols, with = FALSE], 60L),
    utils::head(sbs[, cols, with = FALSE], 120L),
    utils::head(dbs[, cols, with = FALSE], 10L)
  )
  g <- BSgenome.Hsapiens.1000genomes.hs37d5::BSgenome.Hsapiens.1000genomes.hs37d5
  r3 <- as.character(BSgenome::getSeq(g, "1", 1000000L, 1000002L))
  r1 <- substr(r3, 1L, 1L)
  other <- setdiff(c("A", "C", "G", "T"), r1)
  not_r3 <- chartr("ACGT", "CATG", r3)
  extra <- data.table::data.table(
    CHROM = c("1", "1", "MT", "GL000220.1", "1", "1", "1"),
    POS = c(1000000L, 1000000L, 100L, 100L, 1000000L, 1000000L, 1000000L),
    ID = ".",
    REF = c(r3, r1, "A", "A", r1, r3, r3),
    ALT = c(substr(r3, 1L, 2L), paste(other[1:2], collapse = ","), "G", "G",
            other[3L], "TTTTT", not_r3),
    QUAL = ".", FILTER = "PASS", INFO = "."
  )
  rbind(base, extra, extra[5L])
}

sbs_types <- c("SBS96", "SBS192", "SBS1536")
dbs_types <- c("DBS78", "DBS136", "DBS144")
id_types <- c("ID83", "ID89", "ID476")

# Runs every exported step. `as_class` converts the input of each step, so
# that each function is given a table of the class under test.
run_all_steps <- function(vcf, as_class) {
  out <- list()
  out$clean <- quietly(check_and_remove_discarded_variants(as_class(vcf)))
  out$split <- quietly(split_vcf(as_class(out$clean$df)))
  out$split_raw <- quietly(split_vcf(as_class(vcf)))
  out$sbs <- quietly(
    annotate_sbs_or_dbs_vcf(as_class(out$split$SBS), ref_genome = "GRCh37")
  )
  out$dbs <- quietly(
    annotate_sbs_or_dbs_vcf(as_class(out$split$DBS), ref_genome = "GRCh37")
  )
  out$id <- quietly(
    annotate_id_vcf(as_class(out$split$ID), ref_genome = "GRCh37")
  )
  out$justified <- quietly(
    justify_id_vcf(as_class(out$split$ID), ref.genome = "GRCh37")
  )
  out$context <- quietly(
    add_seq_context(as_class(out$split$SBS), ref_genome = "GRCh37")
  )
  out$strand <- quietly(
    add_transcript_strand(as_class(out$context), ref_genome = "GRCh37")
  )
  out$region <- quietly(add_dna_region(as_class(out$id$annotated.vcf)))
  for (ty in sbs_types) {
    out[[ty]] <- quietly(vcf_to_sbs_catalog(
      as_class(out$sbs$annotated.vcf), type = ty, ref_genome = "GRCh37"
    ))
  }
  for (ty in dbs_types) {
    out[[ty]] <- quietly(vcf_to_dbs_catalog(
      as_class(out$dbs$annotated.vcf), type = ty, ref_genome = "GRCh37"
    ))
  }
  for (ty in id_types) {
    out[[ty]] <- quietly(vcf_to_id_catalog(
      as_class(out$id$annotated.vcf), type = ty, FILTER_PASS = FALSE
    ))
  }
  out$direct_83 <- quietly(annot_vcf_to_83_catalog(
    as_class(out$id$annotated.vcf), FILTER_PASS = FALSE
  ))
  out$direct_89 <- quietly(annot_vcf_to_89_catalog(
    as_class(out$id$annotated.vcf), FILTER_PASS = FALSE
  ))
  out$direct_476 <- quietly(annot_vcf_to_476_catalog(
    as_class(out$id$annotated.vcf), FILTER_PASS = FALSE
  ))
  out
}

# The VCF tables in the result of run_all_steps(), by name.
vcf_tables_of <- function(res) {
  list(
    clean_df = res$clean$df,
    clean_discarded = res$clean$discarded.variants,
    split_SBS = res$split$SBS,
    split_DBS = res$split$DBS,
    split_ID = res$split$ID,
    split_raw_discarded = res$split_raw$discarded,
    sbs_annotated = res$sbs$annotated.vcf,
    dbs_annotated = res$dbs$annotated.vcf,
    id_annotated = res$id$annotated.vcf,
    id_discarded = res$id$discarded.variants,
    justified_annotated = res$justified$annotated.vcf,
    justified_discarded = res$justified$discarded.variants,
    context = res$context,
    strand = res$strand,
    region = res$region
  )
}

test_that("as_vcf_data_table() returns a data.table that is a copy", {
  df <- data.frame(CHROM = "1", POS = 5L, REF = "A", ALT = "T")
  dt <- data.table::as.data.table(df)

  from_df <- as_vcf_data_table(df)
  from_dt <- as_vcf_data_table(dt)
  expect_true(data.table::is.data.table(from_df))
  expect_true(data.table::is.data.table(from_dt))
  expect_equal(from_df, dt)
  expect_equal(from_dt, dt)

  # Changing the returned table in place leaves the argument as it was.
  data.table::set(from_df, j = "REF", value = "G")
  data.table::set(from_dt, j = "REF", value = "G")
  from_dt[, new_column := 1L]
  expect_identical(df$REF, "A")
  expect_identical(dt$REF, "A")
  expect_identical(names(dt), c("CHROM", "POS", "REF", "ALT"))
})

test_that("a data.frame gives the same results as a data.table", {
  skip_if(hs37d5_missing())
  vcf <- class_test_vcf()

  as_dt <- run_all_steps(vcf, data.table::as.data.table)
  as_df <- run_all_steps(vcf, as.data.frame)

  # The test VCF takes the paths it was built for.
  expect_gt(nrow(as_dt$clean$discarded.variants), 0L)
  expect_gt(nrow(as_dt$id$discarded.variants), 0L)
  expect_gt(sum(as_dt$SBS96), 0)
  expect_gt(sum(as_dt$DBS78), 0)
  expect_gt(sum(as_dt$ID83), 0)

  for (step in names(as_dt)) {
    expect_equal(as_df[[step]], as_dt[[step]], info = step)
  }
})

test_that("every VCF table that is returned is a data.table", {
  skip_if(hs37d5_missing())
  vcf <- class_test_vcf()

  tables <- vcf_tables_of(run_all_steps(vcf, as.data.frame))
  for (name in names(tables)) {
    expect_true(data.table::is.data.table(tables[[name]]), info = name)
  }

  # A table without rows takes an early return in most functions.
  empty <- as.data.frame(vcf[0L])
  expect_true(data.table::is.data.table(
    check_and_remove_discarded_variants(empty)$df
  ))
  expect_true(data.table::is.data.table(split_vcf(empty)$ID))
  expect_true(data.table::is.data.table(
    annotate_sbs_or_dbs_vcf(empty, ref_genome = "GRCh37")$annotated.vcf
  ))
  expect_true(data.table::is.data.table(
    annotate_id_vcf(empty, ref_genome = "GRCh37")$annotated.vcf
  ))
  expect_true(data.table::is.data.table(
    justify_id_vcf(empty, ref.genome = "GRCh37")$annotated.vcf
  ))
  expect_true(data.table::is.data.table(
    add_seq_context(empty, ref_genome = "GRCh37")
  ))
  expect_true(data.table::is.data.table(
    add_transcript_strand(empty, ref_genome = "GRCh37")
  ))
})

test_that("an exported function does not change the table of its caller", {
  skip_if(hs37d5_missing())
  vcf <- class_test_vcf()

  for (cls in c("data.table", "data.frame")) {
    # `kept` holds every table that was passed to a function, and `before`
    # holds a deep copy of it made before the call. data.table::copy() is
    # used for a data.frame too, because a plain assignment would share its
    # columns with `kept`, and a change in place would then go unnoticed.
    kept <- list()
    before <- list()
    as_class <- function(x) {
      x <- if (cls == "data.table") {
        data.table::copy(data.table::as.data.table(x))
      } else {
        as.data.frame(x)
      }
      i <- length(kept) + 1L
      kept[[i]] <<- x
      before[[i]] <<- data.table::copy(x)
      x
    }
    run_all_steps(vcf, as_class)

    expect_gt(length(kept), 20L)
    for (i in seq_along(kept)) {
      expect_identical(names(kept[[i]]), names(before[[i]]),
                       info = paste(cls, "input", i))
      expect_equal(kept[[i]], before[[i]], info = paste(cls, "input", i))
    }
  }
})
