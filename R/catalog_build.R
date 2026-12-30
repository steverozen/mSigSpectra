# Accept either a bare annotated table or the list returned by
# annotate_sbs_or_dbs_vcf() / annotate_id_vcf().
unpack_annotated_vcf <- function(x) {
  if (is.list(x) && !is.data.frame(x) && "annotated.vcf" %in% names(x)) {
    x <- x$annotated.vcf
  }
  # The builders below remove the extra rows of a variant that lies in more
  # than one transcript with unique(vcf, by = ...). On a plain data.frame or a
  # tibble, unique() ignores `by` and compares whole rows, so such a variant
  # was counted once per transcript. A data.table is needed, whatever class
  # the caller passed.
  as_vcf_data_table(x)
}

# -----------------------------------------------------------------------------
# DBS spectrum builder
# -----------------------------------------------------------------------------

#' Build a DBS mutational-spectrum catalog from an annotated DBS VCF
#'
#' @param annotated_vcf A DBS VCF annotated by [annotate_sbs_or_dbs_vcf()].
#'   May be the bare annotated `data.table` or the full
#'   `list(annotated.vcf, discarded.variants)` returned by the annotator.
#'   Must contain a `seq.<N>bases` column; for `type = "DBS144"` also
#'   requires `trans.strand` / `bothstrand`.
#' @param type One of `"DBS78"`, `"DBS136"`, `"DBS144"`.
#' @param ref_genome Optional BSgenome object or alias; recorded on the
#'   output spectrum.
#' @param region One of `"genome"`, `"exome"`, `"transcript"`,
#'   `"unknown"`.
#' @param sample_name Column name for the single-sample spectrum matrix.
#'
#' @return A single-column numeric matrix with spectrum attributes (see
#'   [as_catalog()]).
#'
#' @export
vcf_to_dbs_catalog <- function(annotated_vcf,
                               type = c("DBS78", "DBS136", "DBS144"),
                               ref_genome = NULL,
                               region = "unknown",
                               sample_name = "count") {
  vcf <- unpack_annotated_vcf(annotated_vcf)
  type <- match.arg(type)
  stop_if_region_illegal(region)

  if (nrow(vcf) == 0L) {
    return(empty_dbs_catalog(type, ref_genome, region, sample_name))
  }

  seq_col <- find_seq_context_col(vcf)
  if (is.null(seq_col)) {
    stop("Input VCF has no seq.<N>bases column; run annotate_sbs_or_dbs_vcf() first.")
  }
  half_width <- (nchar(vcf[[seq_col]][1]) - 1L) %/% 2L
  center_pos <- half_width + 1L
  quad_start <- center_pos - 1L
  quad_end   <- center_pos + 2L

  stopifnot(all(nchar(vcf$ALT) == 2L))
  stopifnot(all(nchar(vcf$REF) == 2L))

  # Drop rows with N in the tetranucleotide context
  has_n <- grep("N", substr(vcf[[seq_col]], quad_start, quad_end))
  if (length(has_n) > 0L) {
    warning(
      "In sample ", sample_name, ", ", length(has_n),
      " DBS variants have tetranucleotide contexts containing N and were discarded."
    )
    vcf <- vcf[-has_n, ]
  }
  if (nrow(vcf) == 0L) {
    return(empty_dbs_catalog(type, ref_genome, region, sample_name))
  }

  # Deduplicate by (CHROM, ALT, POS) -- one DBS can appear on multiple overlapping
  # transcripts after annotation.
  dedup <- unique(vcf, by = c("CHROM", "ALT", "POS"))

  mat <- NULL
  if (type == "DBS78") {
    canon <- canonicalize_dbs(dedup$REF, dedup$ALT)
    mat <- tabulate_to_catalog_matrix(
      canon, catalog_row_order()$DBS78, sample_name
    )
  } else if (type == "DBS136") {
    quad <- canonicalize_quad(substr(dedup[[seq_col]], quad_start, quad_end))
    mat <- tabulate_to_catalog_matrix(
      quad, catalog_row_order()$DBS136, sample_name
    )
  } else if (type == "DBS144") {
    if (!all(c("trans.strand", "bothstrand") %in% colnames(dedup))) {
      stop(
        "vcf_to_dbs_catalog(type = 'DBS144') requires trans.strand + ",
        "bothstrand; run annotate_sbs_or_dbs_vcf() with a valid ",
        "trans_ranges first."
      )
    }
    keep <- !is.na(dedup$trans.strand) & (dedup$bothstrand == FALSE)
    sub <- dedup[keep, ]
    if (nrow(sub) == 0L) {
      return(empty_dbs_catalog(type, ref_genome, region, sample_name))
    }
    labels <- paste0(sub$REF, sub$ALT)
    rev_labels <- revc_dbs144(labels)
    labels_final <- ifelse(sub$trans.strand == "-", rev_labels, labels)
    mat <- tabulate_to_catalog_matrix(
      labels_final, catalog_row_order()$DBS144, sample_name
    )
  }

  as_catalog(mat, type = type, ref_genome = ref_genome, region = region)
}

# Reverse-complement DBS78 REF+ALT pairs whose orientation is non-canonical.
canonicalize_dbs <- function(ref_vec, alt_vec) {
  dbs <- paste0(ref_vec, alt_vec)
  idx <- which(!(dbs %in% catalog_row_order()$DBS78))
  if (length(idx) == 0L) return(dbs)
  dbs[idx] <- paste0(fastrc::fast_rc(ref_vec[idx]), fastrc::fast_rc(alt_vec[idx]))
  stopifnot(all(dbs %in% catalog_row_order()$DBS78))
  dbs
}

# Reverse-complement DBS136 tetranucleotides whose orientation is non-canonical.
canonicalize_quad <- function(quad) {
  idx <- which(!(quad %in% catalog_row_order()$DBS136))
  if (length(idx) == 0L) return(quad)
  quad[idx] <- fastrc::fast_rc(quad[idx])
  stopifnot(all(quad %in% catalog_row_order()$DBS136))
  quad
}

empty_dbs_catalog <- function(type, ref_genome, region, sample_name) {
  rns <- catalog_row_order()[[type]]
  m <- matrix(0, nrow = length(rns), ncol = 1L,
              dimnames = list(rns, sample_name))
  as_catalog(m, type = type, ref_genome = ref_genome, region = region)
}

# -----------------------------------------------------------------------------
# ID spectrum builder
# -----------------------------------------------------------------------------

#' Build an ID (indel) mutational-spectrum catalog from an annotated ID VCF
#'
#' Turns an indel-annotated VCF (with `COSMIC_83` / `Koh_89` / `Koh_476`
#' columns as produced by [annotate_id_vcf()]) into a count matrix for the
#' requested ID classification scheme.
#'
#' @param annotated_vcf An ID VCF annotated by [annotate_id_vcf()]. May
#'   be the bare annotated `data.table` or the full
#'   `list(annotated.vcf, discarded.variants)` returned by the annotator.
#'   Must contain the categorization column corresponding to `type`.
#' @param type One of `"ID83"`, `"ID89"`, `"ID476"`.
#' @param ref_genome Optional BSgenome object or alias; recorded on the
#'   output spectrum.
#' @param region One of `"genome"`, `"exome"`, `"transcript"`,
#'   `"unknown"`.
#' @param sample_name Column name for the single-sample spectrum matrix.
#' @param FILTER_PASS If `TRUE`, retain only rows where the VCF `FILTER`
#'   column is `"PASS"`.
#' @param clip_le_9 If `TRUE`, drop variants with repeat count
#'   `R > 9`, approximating PCAWG indel calling. `R` is the column of that name in the
#'   annotated VCF, the number of copies of the shortest repeat unit. The
#'   row names are the same for both values. With `TRUE`, a row whose repeat
#'   count is open-ended, such as `Del(C):R(6,)` or `DEL:C:1:5+`, therefore
#'   holds only the indels in repeats of up to 9 units. A few other rows
#'   lose indels too, mostly in the COSMIC_83 scheme, whose row names count
#'   copies of the whole deleted or inserted sequence: a deletion of `AA`
#'   from a run of ten `A`s is in the row `DEL:repeats:2:4` and has
#'   `R = 10`. The spectrum does not record which value was used, so it is
#'   up to the user to keep track of it, and of other clipping applied to
#'   the VCF beforehand.
#'
#' @section Two variants at one position:
#' A VCF writes an indel in a repeat at the base to the left of the repeat.
#' Two different indels in one repeat tract therefore have the same `CHROM`
#' and `POS`. The three kinds are shown here with rows from the 560 breast
#' cancer genomes of Nik-Zainal et al. (2016). Positions are in GRCh37, and
#' the base in square brackets is the base at `POS`.
#'
#' * **An insertion and a deletion next to each other.** Tumor PD23564a has
#'   two rows at 1:63691439, the G before a run of 9 A
#'   (`CCAGAAAA[G]AAAAAAAAATGGGG`). The row `REF = "G"`, `ALT = "GA"` adds
#'   an A to the run (`INS:T:1:5+`), and the row `REF = "GA"`, `ALT = "G"`
#'   removes one (`DEL:T:1:5+`).
#' * **Two deletions.** The same tumor has two rows at 3:53050172
#'   (`GGACAAAG[T]GAAAAAAAAAAACAAAA`). The row `REF = "TG"`, `ALT = "T"`
#'   deletes the G (`DEL:C:1:0`), and the row `REF = "TGA"`, `ALT = "T"`
#'   deletes GA (`DEL:repeats:2:0`).
#' * **Two insertions.** Tumor PD10011a has two rows at 7:122618109
#'   (`TACCTAAT[G]TAAATGATGA`), both with `REF = "G"`. `ALT = "GC"` inserts
#'   a C (`INS:C:1:0`) and `ALT = "GT"` inserts a T (`INS:T:1:1`). Tumors
#'   PD13602a and PD8660a2 have the same two rows.
#'
#' These are different mutations, and each one is counted, in its own
#' category. A variant is identified by `CHROM`, `POS`, `REF` and `ALT`.
#' Only rows that agree on all four are one variant and are counted once,
#' as happens when [annotate_id_vcf()] gives a variant one row per
#' transcript. A message lists the positions that have more than one
#' distinct variant.
#'
#' The package cannot tell whether two indels at one position are two
#' alleles in the tumor or one event that the variant caller reported in two
#' ways. That would need the read support, which is not in `REF` and `ALT`.
#' It counts what the caller reported. The two insertions at 7:122618109,
#' reported in three tumors, show why this cannot be decided from the rows
#' alone.
#'
#' @section Several ALT alleles on one row:
#' The two variants can also be on one row, with the alleles separated by
#' commas in `ALT`, as in `REF = "G"`, `ALT = "GC,GT"` for the two
#' insertions above. [split_vcf()] and
#' [check_and_remove_discarded_variants()], which [annotate_id_vcf()] calls,
#' split such a row into one row per allele, so both ways of writing the
#' two variants give the same spectrum.
#'
#' A row with several alleles has one `REF` for all of them, long enough
#' for its longest deletion. A shorter deletion or an insertion on the same
#' row therefore ends with bases that it shares with `REF`. Written on one
#' row, the two deletions at 3:53050172 above would be `REF = "TGA"`,
#' `ALT = "TA,T"`, where `TGA` to `TA` is the deletion of the G. Each
#' allele of a split row is rewritten as it would be on a row of its own,
#' here as `REF = "TG"`, `ALT = "T"`, by removing the bases that `REF` and
#' `ALT` share at the end and then at the start. See
#' [expand_multi_allele_rows()].
#'
#' A row with one allele that is written with such shared bases, as
#' Platypus writes many of its indels, is rewritten in the same way when
#' that makes it a plain indel.
#'
#' Whether a data set uses one row or two depends on the variant caller.
#' The 560 breast cancer genomes and the consensus calls of the Pan-Cancer
#' Analysis of Whole Genomes (PCAWG) Consortium (2020) use one row per
#' allele and have no row with several alleles. In the whole genome
#' sequences of metastatic tumors of the Hartwig Medical Foundation
#' (Priestley et al. 2019) it is the other way round. In 300 of those
#' tumors, 714 of 11,264,425 rows listed two or three alleles (564 rows of
#' indels and 150 rows of substitutions), and none of the tumors had two
#' indel rows at one position.
#'
#' @section How often two variants are at one position:
#' Two indels at one position are rare. In the 560 breast cancer genomes
#' there were 558 such positions among 369,342 annotated indels (0.15%).
#' They were in 13 of the 560 tumors, and 262 of them were in one tumor. At
#' 546 of the positions the two indels were an insertion and a deletion, at
#' 8 they were two deletions, and at 4 they were two insertions. At 522 of
#' the 546, the two were a 1 bp insertion and a 1 bp deletion of the same
#' base in a run of 6 or more of that base, as in the first example. None
#' of the positions had more than two indels.
#'
#' In the PCAWG consensus indel calls of 2,783 tumors there were 7,502 such
#' positions among 3,965,248 annotated indels (0.19%), in 172 tumors. At
#' 6,005 of them the two indels were an insertion and a deletion, at 1,082
#' two insertions and at 394 two deletions. 21 positions had three indels.
#'
#' Substitutions are treated in the same way. [vcf_to_sbs_catalog()] and
#' [vcf_to_dbs_catalog()] count two different substitutions at one position
#' as two mutations, whether they were on two rows or on one row that
#' [split_vcf()] split. They are much rarer than two indels at one
#' position. See the section "Two substitutions at one position" in
#' [vcf_to_sbs_catalog()].
#'
#' Before version 0.1.4 three things were different. Of two indels at one
#' position with different `REF`, only the first row was counted. Two indels
#' at one position with the same `REF` were both discarded. A row with
#' several `ALT` alleles was discarded. In the 560 breast cancer genomes,
#' 562 of the 369,342 indels were not counted for the first two reasons.
#'
#' @section Complex indels:
#' Complex indels are not counted. A row that deletes and inserts bases at
#' once, such as `REF = "CTC"`, `ALT = "TA"`, is removed by
#' [annotate_id_vcf()] and returned in `discarded.variants`. The `Complex`
#' row of an ID89 spectrum and the five `Complex` rows of an ID476 spectrum,
#' `Complex(0,1)` to `Complex(21,)`, are therefore always 0. A 0 in one of
#' these rows does not mean that the tumor has no complex indel. To count
#' complex indels, tally the rows of `discarded.variants` whose
#' `discarded.reason` starts with `Complex indel`.
#'
#' @section When the three schemes count different indels:
#' The ID83, ID89 and ID476 spectra of one tumor normally have the same
#' total. One kind of indel is an exception. The ID89 and ID476 classifiers
#' of a single-base indel use the reference base before the repeat run that
#' the indel is in and the reference base after that run, as in the ID476
#' class `A[Del(T):R3]G`. When one of those two bases is not A, C, G or T,
#' as next to a gap in the genome assembly, [annotate_id_vcf()] writes a
#' label that starts with `Cannot categorize indel preceded by` or
#' `Cannot categorize indel followed by` in `Koh_89` and `Koh_476`, and the
#' indel is left out of the ID89 and ID476 spectra, with a message. The
#' ID83 class does not use those bases, so the indel is counted in the ID83
#' spectrum. The ID83 total is then higher than the other two.
#'
#' This is rare. In one set of 1,063 whole genomes aligned to GRCh38 it
#' affected 11 of 32 million indels, one in each of 11 genomes. The PCAWG
#' consensus indel calls have no such indel.
#'
#' An indel labeled `Context_too_short` is left out of all three spectra,
#' so it does not make the totals differ.
#'
#' @references Nik-Zainal S, et al. (2016). Landscape of somatic mutations
#'   in 560 breast cancer whole-genome sequences. *Nature* 534, 47-54.
#'   \doi{10.1038/nature17676}.
#'
#'   The ICGC/TCGA Pan-Cancer Analysis of Whole Genomes Consortium (2020).
#'   Pan-cancer analysis of whole genomes. *Nature* 578, 82-93.
#'   \doi{10.1038/s41586-020-1969-6}.
#'
#'   Priestley P, et al. (2019). Pan-cancer whole-genome analyses of
#'   metastatic solid tumours. *Nature* 575, 210-216.
#'   \doi{10.1038/s41586-019-1689-y}.
#'
#' @return A single-column numeric matrix with spectrum attributes (see
#'   [as_catalog()]).
#'
#'   Two more attributes record what the spectrum left out:
#'   `n_uncategorized`, the number of variants that were left out because
#'   the classifier could not classify them, and `uncategorized_types`, the
#'   distinct labels of those variants, such as `"Context_too_short"` or
#'   `"Cannot categorize indel followed by  N"`. Both are set on every
#'   return value (`0L` and `character(0)` when nothing was left out), so
#'   the left-out variants can be totaled per sample without reading the
#'   messages. They are the attributes that [annot_vcf_to_83_catalog()],
#'   [annot_vcf_to_89_catalog()] and [annot_vcf_to_476_catalog()] set.
#'   Variants removed by `FILTER_PASS` or by `clip_le_9` are not in this
#'   number. [cbind_catalogs()], [subset_catalog()] and
#'   [transform_catalog()] do not carry the two attributes over, so read
#'   them before combining spectra.
#'
#' @export
vcf_to_id_catalog <- function(annotated_vcf,
                              type = c("ID83", "ID89", "ID476"),
                              ref_genome = NULL,
                              region = "unknown",
                              sample_name = "count",
                              FILTER_PASS = TRUE,
                              clip_le_9 = TRUE) {
  vcf <- unpack_annotated_vcf(annotated_vcf)
  type <- match.arg(type)
  stop_if_region_illegal(region)

  if (nrow(vcf) == 0L) {
    rns <- catalog_row_order()[[if (type == "ID83") "ID" else type]]
    m <- matrix(0, nrow = length(rns), ncol = 1L,
                dimnames = list(rns, sample_name))
    out <- as_catalog(m, type = type, ref_genome = ref_genome, region = region)
    attr(out, "n_uncategorized") <- 0L
    attr(out, "uncategorized_types") <- character(0)
    return(out)
  }

  col <- switch(type, ID83 = "COSMIC_83", ID89 = "Koh_89", ID476 = "Koh_476")
  if (!col %in% colnames(vcf)) {
    stop(
      "vcf_to_id_catalog(type = '", type, "') requires column '", col,
      "' on the input; run annotate_id_vcf() first."
    )
  }

  df <- as.data.frame(vcf)
  res <- switch(
    type,
    ID83  = annot_vcf_to_83_catalog(df,  sample_id = sample_name,
                                    FILTER_PASS = FILTER_PASS,
                                    clip_le_9 = clip_le_9),
    ID89  = annot_vcf_to_89_catalog(df,  sample_id = sample_name,
                                    FILTER_PASS = FILTER_PASS,
                                    clip_le_9 = clip_le_9),
    ID476 = annot_vcf_to_476_catalog(df, sample_id = sample_name,
                                     FILTER_PASS = FILTER_PASS,
                                     clip_le_9 = clip_le_9)
  )
  m <- as.matrix(res)
  storage.mode(m) <- "numeric"
  out <- as_catalog(m, type = type, ref_genome = ref_genome, region = region)
  # as.matrix() drops the two attributes that the annot_vcf_to_*_catalog()
  # functions set, so copy them to the value that is returned.
  attr(out, "n_uncategorized") <- attr(res, "n_uncategorized")
  attr(out, "uncategorized_types") <- attr(res, "uncategorized_types")
  out
}

#' Build an SBS mutational-spectrum catalog from an annotated SBS VCF
#'
#' Returns a single spectrum matrix of the requested `type`. Intermediate
#' matrices for the other SBS resolutions are still computed (cheap) but
#' not returned, keeping the public API focused on "one call, one spectrum
#' type".
#'
#' @param annotated_vcf An SBS VCF annotated by
#'   [annotate_sbs_or_dbs_vcf()]. May be the bare annotated `data.table`
#'   or the full `list(annotated.vcf, discarded.variants)` returned by the
#'   annotator. Must contain a `seq.<N>bases` column; for
#'   `type = "SBS192"` also requires `trans.strand` / `bothstrand`.
#' @param type One of `"SBS96"`, `"SBS192"`, `"SBS1536"`.
#' @param ref_genome Optional BSgenome object or alias; recorded on the
#'   output spectrum.
#' @param region One of `"genome"`, `"exome"`, `"transcript"`,
#'   `"unknown"`.
#' @param sample_name Column name for the single-sample spectrum matrix.
#'
#' @section Two substitutions at one position:
#' A tumor can have two different substitutions at one position, for
#' example C to G on one allele and C to A on the other. A VCF writes them
#' on two rows, or on one row with `ALT = "G,A"`, which [split_vcf()] splits
#' into two rows. Either way both are counted, each in its own category. A
#' variant is identified by `CHROM`, `POS`, `REF` and `ALT`, and only rows
#' that agree on all four are counted once.
#'
#' This is rare. The consensus substitution calls of the Pan-Cancer
#' Analysis of Whole Genomes (PCAWG) Consortium (2020) for 2,709 tumors
#' have 45,179,461 substitutions and 10 positions with two different
#' substitutions, all on two rows. An example is a chronic lymphocytic
#' leukemia with two rows at one position in an immunoglobulin heavy chain
#' gene, one row for C to G and one for C to A. Six of the ten positions
#' are like this one: in a lymphoma or a chronic lymphocytic leukemia, and
#' in the immunoglobulin heavy chain locus on chromosome 14 or the
#' immunoglobulin lambda locus on chromosome 22, which B cells mutate at a
#' high rate. In the Hartwig
#' Medical Foundation whole genome sequences, which write several alleles
#' on one row, 150 of 11,264,425 rows in 300 tumors listed two
#' substitutions. The section "Two variants at one position" in
#' [vcf_to_id_catalog()] has the corresponding numbers for indels, where
#' this is more common.
#'
#' @references The ICGC/TCGA Pan-Cancer Analysis of Whole Genomes
#'   Consortium (2020). Pan-cancer analysis of whole genomes. *Nature* 578,
#'   82-93. \doi{10.1038/s41586-020-1969-6}.
#'
#' @return A single-column numeric matrix with spectrum attributes (see
#'   [as_catalog()]).
#'
#' @export
vcf_to_sbs_catalog <- function(annotated_vcf,
                               type = c("SBS96", "SBS192", "SBS1536"),
                               ref_genome = NULL,
                               region = "unknown",
                               sample_name = "count") {
  vcf <- unpack_annotated_vcf(annotated_vcf)
  type <- match.arg(type)
  stop_if_region_illegal(region)

  seq_col <- find_seq_context_col(vcf)
  if (is.null(seq_col) && nrow(vcf) > 0L) {
    stop(
      "Input VCF has no seq.<N>bases column; run ",
      "annotate_sbs_or_dbs_vcf() on an SBS VCF first."
    )
  }

  # Short-circuit for empty input.
  if (nrow(vcf) == 0L) {
    return(empty_sbs_catalog(type, ref_genome, region, sample_name))
  }

  stopifnot(all(nchar(vcf$ALT) == 1L))
  stopifnot(all(nchar(vcf$REF) == 1L))
  stopifnot(all(vcf$ALT != vcf$REF))

  # Drop rows where the REF allele doesn't match the reference genome
  # pentanucleotide (VCF / genome mismatch), or where the pentanucleotide
  # context contains N.
  half_width <- (nchar(vcf[[seq_col]][1]) - 1L) %/% 2L
  center_pos <- half_width + 1L
  penta_start <- center_pos - 2L
  penta_end   <- center_pos + 2L

  mismatches <- which(
    vcf$REF != substr(vcf[[seq_col]], center_pos, center_pos)
  )
  if (length(mismatches) > 0L) {
    message(
      "In sample ", sample_name, ", ", length(mismatches), " of ",
      nrow(vcf), " SBS variants have REF != reference-genome base and ",
      "have been discarded."
    )
    vcf <- vcf[-mismatches, ]
  }
  has_n <- grep("N", substr(vcf[[seq_col]], penta_start, penta_end))
  if (length(has_n) > 0L) {
    warning(
      "In sample ", sample_name, ", ", length(has_n), " SBS variants have ",
      "pentanucleotide contexts containing N and have been discarded."
    )
    vcf <- vcf[-has_n, ]
  }

  if (nrow(vcf) == 0L) {
    return(empty_sbs_catalog(type, ref_genome, region, sample_name))
  }

  # Build pentanucleotide + ALT string, canonicalize to pyrimidine form.
  context <- substr(vcf[[seq_col]], penta_start, penta_end)
  vcf$mutation <- paste0(context, vcf$ALT)
  vcf$pyr.mut  <- pyr_penta(vcf$mutation)

  # One SBS can appear on multiple transcripts. Deduplicate on
  # (CHROM, ALT, POS) before counting SBS96 / SBS1536.
  dedup <- unique(vcf, by = c("CHROM", "ALT", "POS"))

  # SBS1536 counts
  mat1536 <- tabulate_to_catalog_matrix(
    dedup$pyr.mut,
    row_order = catalog_row_order()$SBS1536,
    sample_name = sample_name
  )

  # SBS96 counts derived from SBS1536 (collapse 5mer -> 3mer + ALT)
  # Row label for SBS96: central trinucleotide + ALT, i.e.
  # substr(pyr.mut, 2, 4) + substr(pyr.mut, 6, 6).
  sbs96_rows <- paste0(
    substr(rownames(mat1536), 2L, 4L),
    substr(rownames(mat1536), 6L, 6L)
  )
  mat96_rawdt <- data.table::data.table(rn = sbs96_rows, count = mat1536[, 1L])
  mat96_dt <- mat96_rawdt[, .(count = sum(count)), by = rn]
  mat96 <- matrix(
    mat96_dt$count[match(catalog_row_order()$SBS96, mat96_dt$rn)],
    ncol = 1L,
    dimnames = list(catalog_row_order()$SBS96, sample_name)
  )
  mat96[is.na(mat96)] <- 0

  # SBS192 (stranded). It requires the trans.strand / bothstrand columns.
  mat192 <- NULL
  if (type == "SBS192") {
    if (!all(c("trans.strand", "bothstrand") %in% colnames(vcf))) {
      stop(
        "vcf_to_sbs_catalog(type = 'SBS192') requires trans.strand / ",
        "bothstrand columns on the input; run annotate_sbs_or_dbs_vcf() ",
        "with a non-NULL trans_ranges or a supported ref_genome first."
      )
    }
    mat192 <- build_sbs192_matrix(vcf, sample_name)
  }

  out <- switch(
    type,
    SBS96   = mat96,
    SBS1536 = mat1536,
    SBS192  = mat192
  )

  as_catalog(out, type = type, ref_genome = ref_genome, region = region)
}

find_seq_context_col <- function(vcf) {
  cols <- grep("^seq\\.\\d+bases$", colnames(vcf), value = TRUE)
  if (length(cols) == 0L) return(NULL)
  cols[1L]
}

tabulate_to_catalog_matrix <- function(values, row_order, sample_name) {
  tab <- table(factor(values, levels = row_order))
  m <- matrix(as.numeric(tab), ncol = 1L,
              dimnames = list(names(tab), sample_name))
  m[row_order, , drop = FALSE]
}

empty_sbs_catalog <- function(type, ref_genome, region, sample_name) {
  key <- if (type == "ID83") "ID" else type
  rns <- catalog_row_order()[[key]]
  m <- matrix(0, nrow = length(rns), ncol = 1L,
              dimnames = list(rns, sample_name))
  as_catalog(m, type = type, ref_genome = ref_genome, region = region)
}

build_sbs192_matrix <- function(vcf, sample_name) {
  # Only count rows that have a non-NA strand and are not on bothstrand
  keep <- !is.na(vcf$trans.strand) & (vcf$bothstrand == FALSE)
  sub <- vcf[keep, ]

  # Deduplicate on (CHROM, ALT, POS) within transcribed subset
  sub <- unique(sub, by = c("CHROM", "ALT", "POS"))

  if (nrow(sub) == 0L) {
    rns <- catalog_row_order()$SBS192
    return(matrix(0, nrow = length(rns), ncol = 1L,
                  dimnames = list(rns, sample_name)))
  }

  # SBS192 row label = trinucleotide + ALT, oriented by transcript strand:
  #   '+' strand: use pyr-canonical form directly.
  #   '-' strand: reverse-complement to put onto the pyr-canonical strand.
  # We already computed pyr.mut on the unstranded strand; for strand-aware
  # counting we need the mutation on the transcript strand itself.
  trin <- substr(sub$mutation, 2L, 4L)
  alt_base <- substr(sub$mutation, 6L, 6L)
  labels <- paste0(trin, alt_base)
  labels_rev <- revc_sbs96(labels)
  labels_final <- ifelse(sub$trans.strand == "-", labels_rev, labels)

  dt <- data.table::data.table(rn = labels_final)
  dt_counts <- dt[, .(count = .N), by = rn]

  rns <- catalog_row_order()$SBS192
  m <- matrix(
    dt_counts$count[match(rns, dt_counts$rn)],
    ncol = 1L,
    dimnames = list(rns, sample_name)
  )
  m[is.na(m)] <- 0
  m
}

