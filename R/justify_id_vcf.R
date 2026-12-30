#' @title Add sequence context and transcript information to an in-memory ID
#'   (insertion/deletion) VCF, and confirm that they match the given reference
#'   genome
#'
#' @details
#' **The position of an indel is not always well defined.** In a repeat,
#' and for a deletion with microhomology, the same mutation can be written
#' at several positions. For example, in the reference sequence `TAGGGGC`,
#' deleting any one of the four Gs gives the same sequence, `TAGGGC`, so a
#' VCF can write that deletion at the T before the first G (`REF = "TG"`)
#' or at any of the first three Gs (`REF = "GG"`). Variant callers and
#' simulators differ in which position they write. For example,
#' SigProfilerSimulator writes 1-bp deletions in a repeat at the right end
#' of the run. To give each indel one canonical position, this function
#' left-justifies (left-aligns) each indel: it moves the indel to the
#' leftmost position that gives the same sequence and rewrites `POS`,
#' `REF` and `ALT` to match. `pos_shift` is how far `POS` moved, so the
#' original position is `POS + pos_shift`. All later steps, including
#' transcript-strand annotation and classification, use the left-justified
#' `POS`, `REF` and `ALT`.
#'
#' Before that, the chromosome of each row is tested against `ref.genome`
#' and the transcript table, and chromosome names are matched to the
#' sequences of the genome, as the section "Chromosome names" of
#' [annotate_id_vcf()] describes.
#'
#' @param ID.vcf An in-memory ID (insertion/deletion) VCF as a
#'   \code{data.frame}, a \code{data.table} or a tibble. It is converted to
#'   a \code{data.table}, and the table of the caller is not changed. This
#'   function expects that there is a "context base" to
#'   the left, for example REF = ACG, ALT = A (deletion of CG) or REF = A, ALT =
#'   ACC (insertion of CC).
#'
#' @param ref.genome Can be a string or a BSgenome. If a string, it should
#' a well-known name for reference genome in BSgenome
#'
#' @param name.of.VCF Name of the VCF file.
#'
#' @param suppress.discarded.variants.warnings If TRUE, do warn when variants
#' that cannot be processed are discarded.
#'
#' @param explain_indels If 0, do not explain, if 1, explain indels that were
#'  justified (via messages), if 2, generate messages for all indels.
#'
#' @param context_width_multiplier Used to guess how much sequence on each side
#' of an indel is needed to categorize it.
#'
#' @param trans_ranges Optional transcript-ranges `data.table`. If `NULL`,
#'   the table of the package is used when there is one for `ref.genome`.
#'   This function uses only the chromosomes of the table, for the test
#'   that `not_in_transcripts` controls.
#'
#' @param not_in_genome What to do with rows whose chromosome is not a
#'   sequence of `ref.genome`. `"stop"` stops with an error. `"drop"`
#'   removes the rows and returns them in `discarded.variants`. See the
#'   section "Chromosome names" in [annotate_id_vcf()].
#'
#' @param not_in_transcripts What to do with rows whose chromosome is a
#'   sequence of `ref.genome` but is not in the transcript table. `"drop"`
#'   removes the rows and returns them in `discarded.variants`. `"stop"`
#'   stops with an error.
#'
#' @importFrom GenomicRanges GRanges
#'
#' @importFrom IRanges IRanges
#'
#' @importFrom BSgenome getSeq seqnames
#'
#' @importFrom stats start end
#'
#' @importFrom utils write.csv
#'
#'
#' @return A list of elements:
#'   * \code{annotated.vcf}: A \code{data.table}, the input VCF with
#'   `POS`, `REF` and `ALT` rewritten for the left-justified indel and with
#'   these new columns:
#'       + \code{seq.context}: The sequence embedding the variant.
#'       + \code{seq.context.width}: The width of \code{seq.context} to the left of the indel
#'       + \code{pos_shift}
#'   * \code{discarded.variants}: A \code{data.table}.
#'   \strong{Non-NULL only if} there are variants
#'   that were excluded from the analysis. See the added extra column
#'   \code{discarded.reason} for more details.
#' @md
#'
#' @export
#'
#' @examples
#' # See tests/testthat/test_indel_classification.R for an end-to-end example
#' # against a real Strelka ID VCF.
#'
justify_id_vcf <-
  function(
    ID.vcf,
    ref.genome,
    name.of.VCF = NULL,
    suppress.discarded.variants.warnings = TRUE,
    explain_indels = 1,
    context_width_multiplier = 20L,
    trans_ranges = NULL,
    not_in_genome = c("stop", "drop"),
    not_in_transcripts = c("drop", "stop")
  ) {
    not_in_genome <- match.arg(not_in_genome)
    not_in_transcripts <- match.arg(not_in_transcripts)
    ID.vcf <- as_vcf_data_table(ID.vcf)
    if (nrow(ID.vcf) == 0) {
      return(list(annotated.vcf = ID.vcf))
    }

    # The test on the chromosome of each row: is it in the reference genome,
    # and is it in the transcript table. It replaces the list of name
    # patterns that was used until 0.1.4.
    ref.genome <- normalize_genome_arg(ref.genome)
    resolved.ranges <- infer_trans_ranges(ref.genome, trans_ranges)
    chrom.filter <- function(df) {
      select_rows_by_chromosome(
        df,
        ref.genome = ref.genome,
        trans.ranges = resolved.ranges,
        not.in.genome = not_in_genome,
        not.in.transcripts = not_in_transcripts,
        name.of.VCF = name.of.VCF
      )
    }

    # Create an empty table for discarded variants. It is a data.table, as
    # ID.vcf is, which the rbind(fill = TRUE) calls below need: they add
    # rows that have the extra column discarded.reason, and rbind() on a
    # plain data frame stops when the columns differ.
    discarded.variants <- ID.vcf[0, ]

    # Check and remove discarded variants
    if (suppress.discarded.variants.warnings == TRUE) {
      retval <-
        suppressWarnings(remove_discarded_variants(
          vcf = ID.vcf,
          name_of_vcf = name.of.VCF,
          chrom_filter = chrom.filter
        ))
    } else {
      retval <-
        remove_discarded_variants(
          vcf = ID.vcf,
          name_of_vcf = name.of.VCF,
          chrom_filter = chrom.filter
        )
    }
    df <- retval$df
    discarded.variants <-
      rbind(discarded.variants, retval$discarded.variants, fill = TRUE)

    # Remove variants which have the same number of bases
    # for REF and ALT alleles
    idx <- which(nchar(df$REF) == nchar(df$ALT))
    if (length(idx) > 0) {
      df1 <- df[-idx, ]
      df1.to.remove <- df[idx, ]
      df1.to.remove$discarded.reason <-
        "ID variant with same number of bases for REF and ALT alleles"
      discarded.variants <- rbind(discarded.variants, df1.to.remove, fill = TRUE)
    } else {
      df1 <- df
    }

    # stopifnot(nchar(df$REF) != nchar(df$ALT)) # This has to be an indel, maybe a complex indel

    # Remove variants which have empty REF or ALT alleles
    idx1 <- which(df1$REF == "" | df1$ALT == "")
    if (length(idx1) > 0) {
      df2 <- df1[-idx1, ]
      df2.to.remove <- df1[idx1, ]
      df2.to.remove$discarded.reason <- "Variant has empty REF or ALT alleles"
      discarded.variants <- rbind(discarded.variants, df2.to.remove, fill = TRUE)
    } else {
      df2 <- df1
    }

    # We expect either eg ref = ACG, alt = A (deletion of CG) or
    # ref = A, alt = ACC (insertion of CC)
    complex.indels.to.remove <-
      which(substr(df2$REF, 1, 1) != substr(df2$ALT, 1, 1))
    if (length(complex.indels.to.remove) > 0) {
      df3 <- df2[-complex.indels.to.remove, ]
      df3.to.remove <- df2[complex.indels.to.remove, ]
      df3.to.remove$discarded.reason <- "Complex indel"
      discarded.variants <-
        rbind(discarded.variants, df3.to.remove, fill = TRUE)
    } else {
      df3 <- df2
    }

    has_na_to_remove =
      which(is.na(df3$REF) | is.na(df3$ALT))
    if (length(has_na_to_remove) > 0) {
      dfx.to.remove <- df3[has_na_to_remove, ]
      df3 <- df3[-has_na_to_remove, ]
      dfx.to.remove$discarded.reason <- "REF or ALT is NA"
      discarded.variants <-
        rbind(discarded.variants, dfx.to.remove, fill = TRUE)
      rm(dfx.to.remove)
    }

    # A plain deletion is e.g. ACG > A and a plain insertion is e.g. A > ACC,
    # so the shorter allele is the one shared base. A row such as ACG > ATTTT
    # passes the first-base test above, but it is a deletion and an insertion
    # at once. (A plain indel that was only written with extra shared bases,
    # such as CAA > CA, was rewritten in its shortest form by
    # check_and_remove_discarded_variants() above.) Until 0.1.4 such a row
    # was removed further down with the reason that its REF does not match
    # the reference genome, although its REF did match.
    shorter.allele.too.long <-
      which(pmin(nchar(df3$REF), nchar(df3$ALT)) > 1)
    if (length(shorter.allele.too.long) > 0) {
      dfy.to.remove <- df3[shorter.allele.too.long, ]
      df3 <- df3[-shorter.allele.too.long, ]
      dfy.to.remove$discarded.reason <-
        "Complex indel: shorter allele has more than one base"
      discarded.variants <-
        rbind(discarded.variants, dfy.to.remove, fill = TRUE)
      rm(dfy.to.remove)
    }

    # Each row is now a plain indel, so the inserted or deleted sequence is
    # the longer allele without its first base. When that sequence has a base
    # other than A, C, G or T, such as the N of A > ANN, its repeat count and
    # its microhomology cannot be determined, so the indel is rejected (since
    # 0.1.4). Lower case a, c, g and t are not rejected here.
    longer.allele <-
      ifelse(nchar(df3$REF) >= nchar(df3$ALT), df3$REF, df3$ALT)
    not.acgt <-
      which(grepl("[^ACGT]", toupper(substring(longer.allele, 2))))
    if (length(not.acgt) > 0) {
      dfn.to.remove <- df3[not.acgt, ]
      df3 <- df3[-not.acgt, ]
      dfn.to.remove$discarded.reason <-
        "Inserted or deleted sequence has a base other than A, C, G or T"
      discarded.variants <-
        rbind(discarded.variants, dfn.to.remove, fill = TRUE)
      rm(dfn.to.remove)
    }
    rm(longer.allele, not.acgt)

    # First, figure out how much sequence context is needed.
    var.width <- abs(nchar(df3$ALT) - nchar(df3$REF))

    is.del <- nchar(df3$ALT) <= nchar(df3$REF)
    var.width.in.genome <- ifelse(is.del, var.width, 0)

    # Set the minimum seq.context.width to be 21, this is to facilitate
    # extended sequence context analysis
    df3$seq.context.width <- as.integer(ifelse(
      var.width * context_width_multiplier < 21,
      21,
      var.width * context_width_multiplier
    ))

    # Extract the sequence context from the reference genome
    ref.genome <- normalize_genome_arg(ref.genome)
    # Check if the format of sequence names in df and genome are the same
    chr.names <- check_and_fix_chrom_names(
      vcf.df = df3,
      ref.genome = ref.genome,
      name.of.VCF = name.of.VCF
    )

    # An indel so close to the end of its chromosome that the context window
    # runs past the end cannot be given its full sequence context.
    # BSgenome::getSeq() stops with an error for such a window, which until
    # 0.1.4 stopped the annotation of the whole VCF. Reject the indel instead.
    context.start <- df3$POS - df3$seq.context.width
    context.end <- df3$POS + var.width.in.genome + df3$seq.context.width
    chrom.length <- GenomeInfoDb::seqlengths(ref.genome)[chr.names]
    beyond.end <- which(context.start < 1 | context.end > chrom.length)
    if (length(beyond.end) > 0) {
      dfz.to.remove <- df3[beyond.end, ]
      dfz.to.remove$discarded.reason <-
        "Sequence context extends beyond the end of the chromosome"
      discarded.variants <-
        rbind(discarded.variants, dfz.to.remove, fill = TRUE)
      rm(dfz.to.remove)
      df3 <- df3[-beyond.end, ]
      chr.names <- chr.names[-beyond.end]
      var.width.in.genome <- var.width.in.genome[-beyond.end]
      context.start <- context.start[-beyond.end]
      context.end <- context.end[-beyond.end]
    }

    # Create a GRanges object with the needed width.
    Ranges <-
      GRanges(
        chr.names,
        IRanges(start = context.start, end = context.end)
      )

    df3$seq.context <- BSgenome::getSeq(ref.genome, Ranges, as.character = TRUE)

    seq.to.check <-
      substr(
        df3$seq.context,
        df3$seq.context.width + 1,
        df3$seq.context.width + var.width.in.genome + 1
      )

    mismatches <- which(seq.to.check != df3$REF)

    if (length(mismatches) > 0) {
      df3$seq.to.check <- seq.to.check
      df4 <- df3[-mismatches, ]
      df4.to.remove <- df3[mismatches, ]
      df4.to.remove$discarded.reason <-
        "ID variant whose REF alleles do not match the extracted sequence from ref.genome"
      # df4.to.remove has extra columns added during processing (seq.context.width,
      # seq.context, seq.to.check) that aren't on discarded.variants from earlier
      # branches; fill = TRUE lets rbind pad the missing columns with NA.
      discarded.variants <-
        rbind(discarded.variants, df4.to.remove, fill = TRUE)
    } else {
      df4 <- df3
    }

    df5 = justify_indels_in_id_vcf_with_contexts(
      df4,
      explain_indels = explain_indels
    )

    if (nrow(discarded.variants) > 0) {
      if (suppress.discarded.variants.warnings == TRUE) {
        return(list(
          annotated.vcf = df5,
          discarded.variants = discarded.variants
        ))
      } else {
        warning(
          "\nSome ID variants were discarded, see element discarded.variants",
          " in the return value for more details"
        )
        return(list(
          annotated.vcf = df5,
          discarded.variants = discarded.variants
        ))
      }
    } else {
      return(list(annotated.vcf = df5, discarded.variants = NULL))
    }
  }
