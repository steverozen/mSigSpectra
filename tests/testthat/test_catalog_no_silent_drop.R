# Regression tests for the silent drop fixed on 2026-12-28. The spectrum
# builders joined their tallies against catalog_row_order(), which keeps only
# the canonical rows, so a count whose class string was spelled under the
# closed-interval convention was discarded with no warning and no count. On
# PCAWG breast that lost 2.41% of the variants in the 476 spectrum and 0.57% in
# the 89 spectrum, concentrated in the repeat channels, and nothing in the test
# suite asserted a spectrum total, which is why it reached CRAN in 0.1.3.

make_annot_df <- function(type_strings, column, n = length(type_strings)) {
  df <- data.frame(
    CHROM  = rep("1", n),
    POS    = seq_len(n) * 1000L,
    REF    = rep("AT", n),
    ALT    = rep("A", n),
    FILTER = rep("PASS", n),
    R      = rep(1L, n),
    stringsAsFactors = FALSE
  )
  df[[column]] <- type_strings
  df
}

test_that("a spectrum accounts for every variant it was given", {
  for (spec in list(
    list(f = annot_vcf_to_476_catalog, col = "Koh_476", ro = "ID476"),
    list(f = annot_vcf_to_89_catalog,  col = "Koh_89",  ro = "ID89"),
    list(f = annot_vcf_to_83_catalog,  col = "COSMIC_83", ro = "ID")
  )) {
    rows <- utils::head(catalog_row_order()[[spec$ro]], 20)
    df <- make_annot_df(rows, spec$col)
    cat_out <- spec$f(df, sample_id = "t", FILTER_PASS = FALSE,
                      clip_le_9 = TRUE)
    expect_equal(sum(cat_out[[1]]), nrow(df))
    expect_equal(nrow(cat_out), length(catalog_row_order()[[spec$ro]]))
  }
})

test_that("closed-interval class strings are refused, not dropped", {
  closed <- c("Del2:U1:R(5,9)", "Ins2:U2:R(5,9)")
  df <- make_annot_df(closed, "Koh_476")
  expect_error(
    annot_vcf_to_476_catalog(df, sample_id = "legacy", FILTER_PASS = FALSE,
                             clip_le_9 = TRUE),
    "must move to the open-interval convention"
  )
  # The message names the offending strings and the converter to use.
  expect_error(
    annot_vcf_to_476_catalog(df, sample_id = "legacy", FILTER_PASS = FALSE,
                             clip_le_9 = TRUE),
    "change_476_type_ids_to_open_intervals"
  )
  expect_error(
    annot_vcf_to_476_catalog(df, sample_id = "legacy", FILTER_PASS = FALSE,
                             clip_le_9 = TRUE),
    "Del2:U1:R\\(5,9\\)"
  )
})

test_that("an input mixing the two conventions is reported as mixed", {
  df <- make_annot_df(c("Ins2:U2:R(5,)", "Ins2:U2:R(5,9)"), "Koh_476")
  expect_error(
    annot_vcf_to_476_catalog(df, sample_id = "mixed", FILTER_PASS = FALSE,
                             clip_le_9 = TRUE),
    "mixes the two conventions"
  )
})

test_that("class strings in no convention are reported as uncategorizable", {
  df <- make_annot_df(c("NotAClass", "Del99:U9:R9"), "Koh_476")
  expect_error(
    annot_vcf_to_476_catalog(df, sample_id = "weird", FILTER_PASS = FALSE,
                             clip_le_9 = TRUE),
    "cannot be categorized now"
  )
})

test_that("uncategorized variants are excluded and counted, not dropped", {
  rows <- utils::head(catalog_row_order()$ID476, 5)
  df <- make_annot_df(c(rows, "Context_too_short"), "Koh_476")
  expect_message(
    cat_out <- annot_vcf_to_476_catalog(df, sample_id = "sentinel",
                                        FILTER_PASS = FALSE, clip_le_9 = TRUE),
    "excluding 1 uncategorized variant"
  )
  expect_equal(sum(cat_out[[1]]), length(rows))
})

test_that("the 89 generator and the 89 row order agree on Del(C):R(6,)", {
  arglist <- list(ins_or_del = "d", ins_or_del_seq = "C", R = 7,
                  pre = "A", post = "A")
  expect_true(gen_89_type_string(arglist) %in% catalog_row_order()$ID89)
  expect_identical(gen_89_type_string(arglist), "Del(C):R(6,)")
  # The published closed-interval spelling is still reachable, and is the one
  # the legacy annotated VCFs carry.
  expect_identical(
    gen_89_type_string(arglist, open_interval_format = FALSE),
    "Del(C):R(6,9)"
  )
})

test_that("every class the 89 generator can emit is a row of ID89", {
  # Only arglists that describe a real, left-justified variant. Two
  # constraints, both visible in catalog_row_order()$ID89:
  #   * For a single-base insertion neither neighbour equals the inserted
  #     base, because an adjacent identical base makes R at least 1 and moves
  #     where the insertion is justified. ID89 has no Ins(T) row with T on
  #     either side.
  #   * A single-base deletion needs R >= 1: a base that is not there cannot
  #     be deleted. ID89's Del(C) rows start at R1.
  seen <- character(0)
  for (b in c("C", "T")) {
    others <- setdiff(c("A", "C", "G", "T"), b)
    for (r in 0:12) {
      for (pre in others) {
        for (post in others) {
          seen <- c(seen, gen_89_type_string(list(
            ins_or_del = "i", ins_or_del_seq = b, R = r,
            pre = pre, post = post
          )))
          if (r >= 1) {
            seen <- c(seen, gen_89_type_string(list(
              ins_or_del = "d", ins_or_del_seq = b, R = r,
              pre = pre, post = post
            )))
          }
        }
      }
    }
  }
  expect_gt(length(unique(seen)), 20)
  expect_equal(setdiff(unique(seen), catalog_row_order()$ID89), character(0))
})

test_that("a single-base A or G insertion errors rather than misclassifying", {
  # This branch used to hold a browser() call, which does not stop a
  # non-interactive run: execution fell through and returned
  # "Del(3,):U(3,):R(3,)", classifying an insertion as a deletion.
  expect_error(
    gen_89_type_string(list(ins_or_del = "i", ins_or_del_seq = "A", R = 1,
                            pre = "A", post = "A")),
    "must be reverse complemented first"
  )
})

test_that("the real pipeline emits only canonical class strings", {
  # End to end on the packaged Reijns VCFs, which is the check that would have
  # caught the silent drop: every class string the annotator produces must be
  # a row of the matching spectrum row order, apart from the sentinels for
  # variants it could not categorize.
  vcf_files <- list.files(
    system.file("reijns_cell_data", package = "mSigSpectra"),
    pattern = "\\.vcf$", full.names = TRUE
  )
  skip_if(length(vcf_files) == 0, "no packaged Reijns VCFs")
  skip_if("" == system.file(package = "BSgenome.Hsapiens.UCSC.hg38"))
  v <- read_vcf(vcf_files[1])
  annotated <- suppressWarnings(suppressMessages(
    annotate_id_vcf(v, ref_genome = "GRCh38", name_of_vcf = "t",
                    add_transcript_ranges = FALSE)
  ))
  df <- as.data.frame(annotated$annotated.vcf)
  for (spec in list(
    list(col = "Koh_476", ro = "ID476"),
    list(col = "Koh_89",  ro = "ID89"),
    list(col = "COSMIC_83", ro = "ID")
  )) {
    strings <- df[[spec$col]]
    strings <- strings[!is_uncategorized_type(strings)]
    expect_equal(
      setdiff(strings, catalog_row_order()[[spec$ro]]),
      character(0)
    )
  }
})

test_that("the three classifications of one sample have equal totals", {
  # They partition the same variants, so their totals agree for this VCF.
  # They did not before 2026-12-28: on PCAWG breast SP124207 the 476, 89
  # and 83 spectra gave 832, 836 and 848. The one exception that remains
  # is an indel in a repeat run with an N of the reference genome right
  # before or after it, which only the 83 scheme classifies (see
  # ?vcf_to_id_catalog). This VCF has no such indel.
  vcf_files <- list.files(
    system.file("reijns_cell_data", package = "mSigSpectra"),
    pattern = "\\.vcf$", full.names = TRUE
  )
  skip_if(length(vcf_files) == 0, "no packaged Reijns VCFs")
  skip_if("" == system.file(package = "BSgenome.Hsapiens.UCSC.hg38"))
  v <- read_vcf(vcf_files[1])
  annotated <- suppressWarnings(suppressMessages(
    annotate_id_vcf(v, ref_genome = "GRCh38", name_of_vcf = "t",
                    add_transcript_ranges = FALSE)
  ))
  df <- as.data.frame(annotated$annotated.vcf)
  totals <- vapply(
    list(annot_vcf_to_476_catalog, annot_vcf_to_89_catalog,
         annot_vcf_to_83_catalog),
    function(f) {
      sum(suppressWarnings(suppressMessages(
        f(df, sample_id = "t", FILTER_PASS = FALSE, clip_le_9 = TRUE)
      ))[[1]])
    },
    numeric(1)
  )
  expect_equal(totals[[2]], totals[[1]])
  expect_equal(totals[[3]], totals[[1]])
  expect_gt(totals[[1]], 0)
})

test_that("FILTER_PASS = TRUE warns when no row has FILTER == PASS", {
  # PCAWG consensus VCFs write "." for every variant, so the default setting
  # silently returned an empty spectrum for them.
  rows <- utils::head(catalog_row_order()$ID476, 5)
  df <- make_annot_df(rows, "Koh_476")
  df$FILTER <- "."
  expect_warning(
    cat_out <- annot_vcf_to_476_catalog(df, sample_id = "dot",
                                        FILTER_PASS = TRUE, clip_le_9 = TRUE),
    "FILTER_PASS = TRUE kept 0 of 5 rows"
  )
  expect_equal(sum(cat_out[[1]]), 0)
  # With FILTER_PASS = FALSE the same rows are counted.
  expect_equal(
    sum(annot_vcf_to_476_catalog(df, sample_id = "dot", FILTER_PASS = FALSE,
                                 clip_le_9 = TRUE)[[1]]),
    length(rows)
  )
})

test_that("the spectrum records how many variants it could not categorize", {
  rows <- utils::head(catalog_row_order()$ID476, 5)
  df <- make_annot_df(c(rows, "Context_too_short", "Context_too_short"),
                      "Koh_476")
  cat_out <- suppressMessages(
    annot_vcf_to_476_catalog(df, sample_id = "s", FILTER_PASS = FALSE,
                             clip_le_9 = TRUE)
  )
  expect_equal(attr(cat_out, "n_uncategorized"), 2L)
  expect_equal(attr(cat_out, "uncategorized_types"), "Context_too_short")
  expect_equal(sum(cat_out[[1]]), length(rows))
})

test_that("the attributes are set even when nothing was excluded", {
  rows <- utils::head(catalog_row_order()$ID476, 5)
  cat_out <- annot_vcf_to_476_catalog(
    make_annot_df(rows, "Koh_476"), sample_id = "s", FILTER_PASS = FALSE,
    clip_le_9 = TRUE
  )
  expect_equal(attr(cat_out, "n_uncategorized"), 0L)
  expect_equal(attr(cat_out, "uncategorized_types"), character(0))
})

test_that("the attributes are set on an empty spectrum too", {
  df <- make_annot_df(utils::head(catalog_row_order()$ID476, 3), "Koh_476")
  df$FILTER <- "."
  cat_out <- suppressWarnings(
    annot_vcf_to_476_catalog(df, sample_id = "s", FILTER_PASS = TRUE,
                             clip_le_9 = TRUE)
  )
  expect_equal(sum(cat_out[[1]]), 0)
  expect_equal(attr(cat_out, "n_uncategorized"), 0L)
  expect_false(is.null(attr(cat_out, "uncategorized_types")))
})

test_that("all three builders set the attributes", {
  for (spec in list(
    list(f = annot_vcf_to_476_catalog, col = "Koh_476", ro = "ID476"),
    list(f = annot_vcf_to_89_catalog,  col = "Koh_89",  ro = "ID89"),
    list(f = annot_vcf_to_83_catalog,  col = "COSMIC_83", ro = "ID")
  )) {
    rows <- utils::head(catalog_row_order()[[spec$ro]], 4)
    df <- make_annot_df(c(rows, "Context_too_short"), spec$col)
    cat_out <- suppressMessages(
      spec$f(df, sample_id = "s", FILTER_PASS = FALSE, clip_le_9 = TRUE)
    )
    expect_equal(attr(cat_out, "n_uncategorized"), 1L)
    expect_equal(sum(cat_out[[1]]), length(rows))
  }
})

test_that("vcf_to_id_catalog() passes the two attributes on", {
  for (spec in list(
    list(type = "ID476", col = "Koh_476",   ro = "ID476"),
    list(type = "ID89",  col = "Koh_89",    ro = "ID89"),
    list(type = "ID83",  col = "COSMIC_83", ro = "ID")
  )) {
    rows <- utils::head(catalog_row_order()[[spec$ro]], 4)
    df <- make_annot_df(c(rows, "Context_too_short", "Context_too_short"),
                        spec$col)
    cat_out <- suppressMessages(
      vcf_to_id_catalog(df, type = spec$type, FILTER_PASS = FALSE)
    )
    expect_true(is_catalog(cat_out))
    expect_equal(sum(cat_out), length(rows))
    expect_equal(attr(cat_out, "n_uncategorized"), 2L)
    expect_equal(attr(cat_out, "uncategorized_types"), "Context_too_short")

    # Every variant is classified.
    all_in <- vcf_to_id_catalog(make_annot_df(rows, spec$col),
                                type = spec$type, FILTER_PASS = FALSE)
    expect_equal(attr(all_in, "n_uncategorized"), 0L)
    expect_equal(attr(all_in, "uncategorized_types"), character(0))

    # A VCF without rows.
    empty <- vcf_to_id_catalog(df[0, ], type = spec$type)
    expect_equal(sum(empty), 0)
    expect_equal(attr(empty, "n_uncategorized"), 0L)
    expect_equal(attr(empty, "uncategorized_types"), character(0))
  }
})

test_that("an indel next to an assembly gap is counted by ID83 only", {
  skip_if("" == system.file(package = "BSgenome.Hsapiens.1000genomes.hs37d5"))
  # In hs37d5 an assembly gap of chromosome 1 starts at 177418. The base
  # before it is a single C, with a T before that. The ID89 and ID476
  # classes of a single-base indel need the base after the repeat run,
  # which is N here, so only the ID83 scheme classifies the deletion of
  # that C. The second row is an ordinary deletion.
  g <- normalize_genome_arg("GRCh37")
  expect_equal(as.character(BSgenome::getSeq(g, "1", 177416, 177418)), "TCN")
  ref2 <- as.character(BSgenome::getSeq(g, "1", 7578400, 7578401))
  vcf <- data.frame(
    CHROM = "1", POS = c(177416L, 7578400L),
    REF = c("TC", ref2), ALT = c("T", substr(ref2, 1, 1)),
    stringsAsFactors = FALSE
  )
  annotated <- suppressWarnings(suppressMessages(
    annotate_id_vcf(vcf, ref_genome = "GRCh37", add_transcript_ranges = FALSE)
  ))$annotated.vcf
  expect_equal(nrow(annotated), 2L)
  spectrum <- function(type) {
    suppressMessages(vcf_to_id_catalog(annotated, type = type,
                                       ref_genome = "GRCh37",
                                       FILTER_PASS = FALSE))
  }
  id83 <- spectrum("ID83")
  expect_equal(sum(id83), 2)
  expect_equal(attr(id83, "n_uncategorized"), 0L)
  for (type in c("ID89", "ID476")) {
    ct <- spectrum(type)
    expect_equal(sum(ct), 1)
    expect_equal(attr(ct, "n_uncategorized"), 1L)
    expect_match(attr(ct, "uncategorized_types"),
                 "^Cannot categorize indel followed by")
  }
})

test_that("a single-base indel of N is uncategorized in all three schemes", {
  # One tumor of the PCAWG consensus calls has three rows with ALT = "AN" or
  # "TN", an inserted base that the caller could not determine. The 89-type
  # and 476-type classifiers returned the sentinel "Cannot categorize indel
  # of N", but the 83-type classifier returned "INS:N:1:0", which is not a
  # spectrum row, so vcf_to_id_catalog(type = "ID83") stopped with an error
  # for that tumor (found 2026-12-29). annotate_id_vcf() now discards such a
  # row before it is classified (see the next test), so this tests the
  # classifier on its own.
  for (ins_or_del in c("i", "d")) {
    type83 <- gen_83_type_string(list(
      ins_or_del = ins_or_del, ins_or_del_seq = "N",
      indel_str_count_in_ref = 1, mh = 0
    ))
    expect_equal(type83, "Cannot categorize indel of N")
    expect_true(is_uncategorized_type(type83))
  }
  # A determined base is classified as before.
  expect_equal(
    gen_83_type_string(list(ins_or_del = "i", ins_or_del_seq = "T",
                            indel_str_count_in_ref = 0, mh = NA)),
    "INS:T:1:0"
  )
})

test_that("an indel with an undetermined inserted base is discarded", {
  skip_if("" == system.file(package = "BSgenome.Hsapiens.1000genomes.hs37d5"))
  # Rows 1 and 2 are made up: an insertion of N and an insertion of NN at
  # two positions of the examples in ?vcf_to_id_catalog. Row 3 is the
  # insertion of C after 7:122618109 from the 560 breast cancer genomes.
  # Row 4 is the same insertion written in lower case, which this check
  # leaves alone.
  reason <- "Inserted or deleted sequence has a base other than A, C, G or T"
  vcf <- data.frame(
    CHROM = c("1", "3", "7", "7"),
    POS = c(63691439L, 53050172L, 122618109L, 122618109L),
    REF = c("G", "T", "G", "G"), ALT = c("GN", "TNN", "GC", "Gt"),
    FILTER = "PASS", stringsAsFactors = FALSE
  )
  for (input in list(vcf, data.table::as.data.table(vcf))) {
    a <- suppressWarnings(suppressMessages(annotate_id_vcf(
      input, ref_genome = "GRCh37", name_of_vcf = "t",
      add_transcript_ranges = FALSE
    )))
    df <- as.data.frame(a$annotated.vcf)
    expect_equal(sort(df$ALT), c("GC", "Gt"))
    dv <- as.data.frame(a$discarded.variants)
    expect_equal(sort(dv$ALT), c("GN", "TNN"))
    expect_true(all(dv$discarded.reason == reason))
    # The three schemes count the same variants, and none of them meets
    # an undetermined base.
    for (col in c("COSMIC_83", "Koh_89", "Koh_476")) {
      expect_false(any(grepl("of N", df[[col]], fixed = TRUE)))
    }
    one <- a$annotated.vcf[a$annotated.vcf$ALT == "GC", ]
    for (type in c("ID83", "ID89", "ID476")) {
      ct <- suppressMessages(vcf_to_id_catalog(one, type = type))
      expect_equal(sum(ct), 1)
    }
  }
})
