#' "VCF" and, when the VCF has a name, that name in quotes
#'
#' For warnings and errors, so that a message about a VCF without a name
#' has no gap where the name would be.
#'
#' @param name.of.VCF Name of the VCF, or `NULL`.
#'
#' @return `"VCF"`, or `"VCF"` followed by the quoted name.
#'
#' @keywords internal
#' @noRd
vcf_label <- function(name.of.VCF) {
  if (is.null(name.of.VCF)) return("VCF")
  paste("VCF", dQuote(name.of.VCF))
}

#' Standardize chromosome names in the first column of a data frame
#'
#' Drops rows whose chromosome name contains any of `GL`, `KI`, `random`,
#' `Hs` (anchored at start), `M`, or `JH`, and strips any leading `chr`
#' prefix from the remainder.
#'
#' @param df A data frame whose first column contains chromosome names.
#'
#' @return `df` restricted to rows with canonical chromosome names
#'   (`1:22`, `X`, `Y`), with `chr` prefixes removed.
#'
#' @keywords internal
standard_chrom_name <- function(df) {
  patterns <- c("GL", "KI", "random", "^Hs", "M", "JH")
  for (p in patterns) {
    hits <- grepl(p, df[[1]])
    if (any(hits)) df <- df[!hits, ]
  }
  df[[1]] <- sub(pattern = "chr", replacement = "", df[[1]])
  df
}

#' Standardize the chromosome names in a VCF data.frame
#'
#' Splits `df` into rows with canonical chromosome names and rows with
#' non-standard chromosome names (those containing any of `GL`, `KI`,
#' `random`, `Hs`, `M`, `JH`, `fix`, `alt`, `NC_007605`, `hs37d5`). Emits a
#' warning when rows are discarded.
#'
#' [check_and_remove_discarded_variants()] uses this function, because it
#' is not given a reference genome. The annotators use
#' `select_rows_by_chromosome()`, which compares each chromosome with the
#' reference genome and the transcript table.
#'
#' @param df An in-memory data frame representing a VCF; must contain a
#'   `CHROM` column.
#' @param name.of.VCF Name of the VCF file (for warning messages).
#'
#' @return A list with elements
#'   * `df`: data frame of rows with canonical chromosome names.
#'   * `discarded.variants`: **non-NULL only if** any rows were discarded;
#'     each discarded row gets a `discarded.reason` column.
#' @md
#'
#' @keywords internal
standard_chrom_name_new <- function(df, name.of.VCF = NULL) {
  # The removed rows of each pattern, combined after the loop. Every piece
  # has the columns of df plus discarded.reason, so they can be bound without
  # fill. Starting from df[0, ], which lacks discarded.reason, made rbind()
  # stop with an error when df was a data.table (fixed in 0.1.4).
  removed <- list()
  patterns <- list(
    list(pat = "GL",   label = "GL"),
    list(pat = "KI",   label = "KI"),
    list(pat = "random", label = "random"),
    list(pat = "^Hs",  label = "Hs"),
    list(pat = "M",    label = "M"),
    list(pat = "JH",   label = "JH"),
    list(pat = "fix",  label = "fix"),
    list(pat = "alt",  label = "alt"),
    # The Epstein-Barr virus sequence and the decoy sequence of
    # BSgenome.Hsapiens.1000genomes.hs37d5. "^Hs" above does not match
    # hs37d5, because the test is case sensitive.
    list(pat = "NC_007605", label = "NC_007605"),
    list(pat = "hs37d5", label = "hs37d5")
  )

  n.orig <- nrow(df)
  for (p in patterns) {
    hits <- grepl(p$pat, df$CHROM)
    if (any(hits)) {
      warning(
        "In ", vcf_label(name.of.VCF),
        " ", sum(hits), " row out of ", n.orig,
        " had chromosome names that contain '", p$label, "' and were removed. ",
        "See discarded.variants in the return value for more details"
      )
      to.remove <- df[hits, ]
      to.remove$discarded.reason <-
        paste0("Chromosome name contains \"", p$label, "\"")
      removed[[length(removed) + 1L]] <- to.remove
      df <- df[!hits, ]
    }
  }

  if (length(removed) == 0) {
    list(df = df)
  } else {
    list(df = df, discarded.variants = do.call(rbind, removed))
  }
}

#' Restrict a VCF data frame to a user-specified set of chromosome names
#'
#' @param df An in-memory data frame representing a VCF.
#' @param chr.names.to.process A character vector of chromosome names to keep.
#' @param name.of.VCF Name of the VCF file (for warning messages).
#'
#' @return A list with elements
#'   * `df`: data frame of rows whose `CHROM` is in `chr.names.to.process`.
#'   * `discarded.variants`: **non-NULL only if** any rows were discarded.
#' @md
#'
#' @keywords internal
select_variants_by_chrom_name <-
  function(df, chr.names.to.process, name.of.VCF = NULL) {
    keep <- df$CHROM %in% chr.names.to.process
    df1 <- df[keep, ]
    discarded.variants <- df[!keep, ]

    if (nrow(discarded.variants) == 0) {
      list(df = df1)
    } else {
      warning(
        "In ", vcf_label(name.of.VCF),
        " ", nrow(discarded.variants), " row out of ", nrow(df),
        " had chromosome names that were not selected by user and were removed. ",
        "See discarded.variants in the return value for more details"
      )
      discarded.variants$discarded.reason <-
        "Chromosome names not selected by user"
      list(df = df1, discarded.variants = discarded.variants)
    }
  }

#' Check and, if possible, correct the chromosome names in a VCF data.frame
#'
#' Harmonizes the `CHROM` column of `vcf.df` with the chromosome names used
#' by `ref.genome` (a BSgenome object). Adds or strips the `chr` prefix as
#' needed; for human and mouse, translates `23/24` or `20/21` to `X/Y`.
#'
#' @param vcf.df A VCF as a data frame with a `CHROM` column.
#' @param ref.genome A BSgenome object (e.g. `BSgenome.Hsapiens.UCSC.hg38`).
#' @param name.of.VCF Name of the VCF file (for warning/error messages).
#'
#' @return A character vector of chromosome names that can be used as a
#'   replacement for `vcf.df$CHROM`. Errors if reconciliation is impossible.
#'
#' @keywords internal
check_and_fix_chrom_names <- function(vcf.df, ref.genome, name.of.VCF = NULL) {
  names.to.check <- unique(vcf.df$CHROM)

  if (!sum(grepl("^chr", names.to.check)) %in% c(0, length(names.to.check))) {
    stop(
      "\nNaming of chromosomes in ", vcf_label(name.of.VCF),
      " is not consistent: ", paste(names.to.check, collapse = " ")
    )
  }

  ref.genome.names <- GenomeInfoDb::seqnames(ref.genome)

  not.matched <- setdiff(names.to.check, ref.genome.names)
  if (length(not.matched) == 0) return(vcf.df$CHROM)

  vcf.has.chr.prefix <- any(grepl("^chr", names.to.check))
  ref.has.chr.prefix <- any(grepl("^chr", ref.genome.names))

  new.chr.names <- vcf.df$CHROM
  if (ref.has.chr.prefix && !vcf.has.chr.prefix) {
    names.to.check <- paste0("chr", names.to.check)
    new.chr.names <- paste0("chr", new.chr.names)
    if (length(setdiff(names.to.check, ref.genome.names)) == 0) {
      return(new.chr.names)
    }
  }

  if (!ref.has.chr.prefix && vcf.has.chr.prefix) {
    names.to.check <- gsub("chr", "", names.to.check)
    new.chr.names <- gsub("chr", "", new.chr.names)
    if (length(setdiff(names.to.check, ref.genome.names)) == 0) {
      return(new.chr.names)
    }
  }

  organism <- BSgenome::organism(ref.genome)

  check_for_possible_match <- function(chr1, chr2) {
    if (chr1 %in% names.to.check) {
      if (chr2 %in% names.to.check) {
        emit_warning <- function(x, y) {
          warning(
            "\n", x, " and ", y, " are both chromosome names in ",
            vcf_label(name.of.VCF), ". The reference genome is ", organism,
            ", so ", x, " has been read as ", y
          )
        }
        if (vcf.has.chr.prefix) {
          if (grepl("^chr", chr1)) {
            emit_warning(chr1, chr2)
          } else {
            emit_warning(paste0("chr", chr1), paste0("chr", chr2))
          }
        } else {
          if (!grepl("^chr", chr1)) {
            emit_warning(chr1, chr2)
          } else {
            emit_warning(gsub("chr", "", chr1), gsub("chr", "", chr2))
          }
        }
      }
      new.chr.names[new.chr.names == chr1] <<- chr2
      names.to.check <- setdiff(names.to.check, chr1)
      names.to.check <<- unique(c(names.to.check, chr2))
    }
  }

  if (organism == "Homo sapiens") {
    check_for_possible_match("chr23", "chrX")
    check_for_possible_match("chr24", "chrY")
    check_for_possible_match("23", "X")
    check_for_possible_match("24", "Y")
  }
  if (organism == "Mus musculus") {
    check_for_possible_match("chr20", "chrX")
    check_for_possible_match("chr21", "chrY")
    check_for_possible_match("20", "X")
    check_for_possible_match("21", "Y")
  }

  # The mitochondrial chromosome: MT in some genomes and VCFs, M in others.
  # names.to.check has the prefix of the genome by now.
  for (pair in list(c("chrMT", "chrM"), c("M", "MT"), c("MT", "M"),
                    c("chrM", "chrMT"))) {
    if (pair[1] %in% names.to.check && !(pair[1] %in% ref.genome.names) &&
        pair[2] %in% ref.genome.names && !(pair[2] %in% names.to.check)) {
      new.chr.names[new.chr.names == pair[1]] <- pair[2]
      names.to.check <- unique(c(setdiff(names.to.check, pair[1]), pair[2]))
    }
  }

  if (length(setdiff(names.to.check, ref.genome.names)) == 0) {
    return(new.chr.names)
  }

  stop(
    "\nChromosome names in ", vcf_label(name.of.VCF),
    " not in ref.genome: ",
    paste(not.matched, collapse = " ")
  )
}

#' Check and, if possible, correct the chromosome names in a trans.ranges table
#'
#' Harmonizes `trans.ranges$chrom` with the chromosome naming used by
#' `vcf.df$CHROM`, adding or stripping `chr` as needed and translating
#' organism-specific numeric X/Y encodings.
#'
#' @param trans.ranges A `data.table` of transcript ranges (see
#'   [trans.ranges]).
#' @param vcf.df A VCF as a data frame with a `CHROM` column.
#' @param ref.genome A BSgenome object used to determine organism.
#' @param name.of.VCF Name of the VCF file.
#'
#' @return A character vector of chromosome names that can be used as a
#'   replacement for `trans.ranges$chrom`. Errors if reconciliation is
#'   impossible.
#'
#' @keywords internal
check_and_fix_chrom_names_for_trans_ranges <-
  function(trans.ranges, vcf.df, ref.genome, name.of.VCF = NULL) {
    names.to.check <- as.character(unique(trans.ranges$chrom))

    vcf.chr.names <- as.character(unique(vcf.df$CHROM))
    if (!sum(grepl("^chr", vcf.chr.names)) %in% c(0, length(vcf.chr.names))) {
      stop(
        "\nNaming of chromosomes in ", vcf_label(name.of.VCF),
        " is not consistent: ", paste(vcf.chr.names, collapse = " ")
      )
    }

    not.matched <- setdiff(vcf.chr.names, names.to.check)
    if (length(not.matched) == 0) return(trans.ranges$chrom)

    vcf.has.chr.prefix <- any(grepl("^chr", vcf.chr.names))
    trans.has.chr.prefix <- any(grepl("^chr", names.to.check))

    new.chr.names <- as.character(trans.ranges$chrom)
    if (trans.has.chr.prefix && !vcf.has.chr.prefix) {
      names.to.check <- gsub("chr", "", names.to.check)
      new.chr.names <- gsub("chr", "", names.to.check)
      names.to.check <- paste0("chr", names.to.check)
      new.chr.names <- paste0("chr", new.chr.names)
      if (length(setdiff(vcf.chr.names, names.to.check)) == 0) {
        return(new.chr.names)
      }
    }

    if (!trans.has.chr.prefix && vcf.has.chr.prefix) {
      names.to.check <- paste0("chr", names.to.check)
      new.chr.names <- paste0("chr", new.chr.names)
      if (length(setdiff(vcf.chr.names, names.to.check)) == 0) {
        return(new.chr.names)
      }
    }

    organism <- BSgenome::organism(ref.genome)

    check_for_possible_match <- function(chr1, chr2) {
      if (chr2 %in% vcf.chr.names) {
        if (chr1 %in% vcf.chr.names) {
          emit_stop <- function() {
            stop(
              "\n", chr2, " and ", chr1, " are both chromosome names in ",
              vcf_label(name.of.VCF), ". The reference genome is ", organism,
              ", in which ", chr2, " and ", chr1, " name the same chromosome. ",
              "Use one of the two names in the VCF, or pass the correct ",
              "reference genome"
            )
          }
          if (vcf.has.chr.prefix) {
            if (grepl("^chr", chr2)) emit_stop() else emit_stop()
          } else {
            if (!grepl("^chr", chr1)) emit_stop() else emit_stop()
          }
        }
        new.chr.names[new.chr.names == chr1] <<- chr2
        names.to.check <- setdiff(names.to.check, chr1)
        names.to.check <<- unique(c(names.to.check, chr2))
      }
    }

    if (organism == "Homo sapiens") {
      check_for_possible_match("chrX", "chr23")
      check_for_possible_match("chrY", "chr24")
      check_for_possible_match("X", "23")
      check_for_possible_match("Y", "24")
    }
    if (organism == "Mus musculus") {
      check_for_possible_match("chrX", "chr20")
      check_for_possible_match("chrY", "chr21")
      check_for_possible_match("X", "20")
      check_for_possible_match("Y", "21")
    }

    if (length(setdiff(vcf.chr.names, names.to.check)) == 0) {
      return(new.chr.names)
    }

    stop(
      "\nChromosome names in ", vcf_label(name.of.VCF),
      " not in trans ranges: ", paste(not.matched, collapse = " "),
      ". The reference genome is ", organism
    )
  }

#' Chromosome names for a warning or an error
#'
#' @param x Character vector of chromosome names.
#' @param max The most names to write out.
#'
#' @return One string: the names separated by spaces, and "and <n> more"
#'   when there are more than `max`.
#'
#' @keywords internal
#' @noRd
chrom_names_for_message <- function(x, max = 8L) {
  x <- unique(as.character(x))
  if (length(x) <= max) return(paste(x, collapse = " "))
  paste0(
    paste(x[seq_len(max)], collapse = " "), " and ", length(x) - max, " more"
  )
}

#' Give each chromosome name of a VCF its name in the reference genome
#'
#' A name matches a sequence of the genome when it is the same, when it is
#' the same after the prefix `chr` is added or removed, when it is the
#' number that some VCFs use for X and Y (23 and 24 for a human genome, 20
#' and 21 for a mouse genome), or when both are a name of the mitochondrial
#' chromosome (`M` and `MT`, with or without `chr`). These are the forms
#' that [check_and_fix_chrom_names()] accepts. Unlike that function, this
#' one does not stop for a name without a match.
#'
#' @param chrom Character vector of chromosome names, one for each row of a
#'   VCF.
#' @param ref.genome A BSgenome object.
#'
#' @return A character vector as long as `chrom`: the name of the sequence
#'   in `ref.genome`, or `NA` when the genome does not have the chromosome.
#'
#' @keywords internal
#' @noRd
match_chrom_names_to_genome <- function(chrom, ref.genome) {
  chrom <- as.character(chrom)
  vcf.names <- unique(chrom)
  genome.names <- as.character(GenomeInfoDb::seqnames(ref.genome))
  genome.has.chr.prefix <- any(grepl("^chr", genome.names))

  matched <- ifelse(vcf.names %in% genome.names, vcf.names, NA_character_)

  # The same name with the prefix that the genome uses.
  bare <- sub("^chr", "", vcf.names)
  in.genome.form <- if (genome.has.chr.prefix) paste0("chr", bare) else bare
  hit <- is.na(matched) & in.genome.form %in% genome.names
  matched[hit] <- in.genome.form[hit]

  # The mitochondrial chromosome is MT in some genomes and VCFs and M (chrM)
  # in others. A set of Korean GRCh38 VCFs writes 1, 2, ... and MT, where
  # BSgenome.Hsapiens.UCSC.hg38 has chrM.
  hit <- is.na(matched) & bare %in% c("M", "MT")
  if (any(hit)) {
    mito <- intersect(c("MT", "M", "chrM", "chrMT"), genome.names)
    if (length(mito) == 1L) matched[hit] <- mito
  }

  # Numbers for X and Y.
  organism <- BSgenome::organism(ref.genome)
  numbers <- NULL
  if (organism == "Homo sapiens") numbers <- c("23" = "X", "24" = "Y")
  if (organism == "Mus musculus") numbers <- c("20" = "X", "21" = "Y")
  if (!is.null(numbers)) {
    hit <- is.na(matched) & bare %in% names(numbers)
    if (any(hit)) {
      sex.chrom <- unname(numbers[bare[hit]])
      if (genome.has.chr.prefix) sex.chrom <- paste0("chr", sex.chrom)
      matched[hit] <-
        ifelse(sex.chrom %in% genome.names, sex.chrom, NA_character_)
    }
  }

  matched[match(chrom, vcf.names)]
}

#' Keep the rows of a VCF whose chromosome can be annotated
#'
#' The two annotators, [annotate_id_vcf()] and [annotate_sbs_or_dbs_vcf()],
#' use this function in place of a list of name patterns. It makes two
#' tests on the chromosome of each row:
#'
#' 1. Is the chromosome a sequence of the reference genome? If not, the
#'    function stops (`not.in.genome = "stop"`), or removes the row with a
#'    warning (`"drop"`). With `"drop"` it still stops when the genome has
#'    none of the chromosomes of the VCF, because that points to the wrong
#'    genome or to names in another form.
#' 2. Is the chromosome in the transcript table? If not, the function
#'    removes the row with a warning (`not.in.transcripts = "drop"`), or
#'    stops (`"stop"`). The test is made only when there is a transcript
#'    table. Without one, every row on a sequence of the genome is kept and
#'    a message says so.
#'
#' For the three genomes that have a transcript table in the package, the
#' table has the autosomes, X and Y, so the second test removes rows on the
#' mitochondrial chromosome and on unplaced, unlocalized, alternate, fix,
#' virus and decoy sequences.
#'
#' @param df A VCF as a `data.table` with a `CHROM` column.
#' @param ref.genome A BSgenome object.
#' @param trans.ranges A transcript table with a `chrom` column, or `NULL`.
#' @param not.in.genome `"stop"` or `"drop"`.
#' @param not.in.transcripts `"drop"` or `"stop"`.
#' @param name.of.VCF Name of the VCF, for warnings and errors.
#'
#' @return A list with elements
#'   * `df`: the rows that are kept.
#'   * `discarded.variants`: **non-NULL only if** rows were removed. The
#'     removed rows, with a `discarded.reason` column.
#'
#' @keywords internal
#' @noRd
select_rows_by_chromosome <- function(df, ref.genome, trans.ranges = NULL,
                                      not.in.genome = "stop",
                                      not.in.transcripts = "drop",
                                      name.of.VCF = NULL) {
  stopifnot(not.in.genome %in% c("stop", "drop"))
  stopifnot(not.in.transcripts %in% c("drop", "stop"))
  n.orig <- nrow(df)
  removed <- list()

  # Test 1: the reference genome.
  genome.name <- match_chrom_names_to_genome(df$CHROM, ref.genome)
  absent <- is.na(genome.name)
  if (any(absent)) {
    absent.names <- chrom_names_for_message(df$CHROM[absent])
    if (not.in.genome == "stop") {
      stop(
        "\nChromosome names in ", vcf_label(name.of.VCF),
        " not in ref.genome: ", absent.names,
        ". Use not_in_genome = \"drop\" to remove these rows"
      )
    }
    if (all(absent)) {
      stop(
        "\nNone of the chromosome names in ", vcf_label(name.of.VCF),
        " are in ref.genome: ", absent.names
      )
    }
    warning(
      "In ", vcf_label(name.of.VCF), " ", sum(absent), " of ", n.orig,
      " rows are on chromosomes that are not in the reference genome and ",
      "were removed: ", absent.names,
      ". See discarded.variants in the return value for more details"
    )
    to.remove <- df[absent, ]
    to.remove$discarded.reason <- "Chromosome is not in the reference genome"
    removed[[length(removed) + 1L]] <- to.remove
    df <- df[!absent, ]
    genome.name <- genome.name[!absent]
  }

  # Test 2: the transcript table.
  if (is.null(trans.ranges)) {
    message(
      "There is no transcript table for the reference genome, so variants ",
      "on every sequence of the genome are annotated. Remove rows from the ",
      "VCF beforehand to leave out sequences such as the mitochondrial ",
      "chromosome"
    )
  } else {
    table.names <- unique(sub("^chr", "", as.character(trans.ranges$chrom)))
    outside <- !(sub("^chr", "", genome.name) %in% table.names)
    if (any(outside)) {
      outside.names <- chrom_names_for_message(df$CHROM[outside])
      if (not.in.transcripts == "stop") {
        stop(
          "\nChromosome names in ", vcf_label(name.of.VCF),
          " not in the transcript table: ", outside.names,
          ". Use not_in_transcripts = \"drop\" to remove these rows"
        )
      }
      warning(
        "In ", vcf_label(name.of.VCF), " ", sum(outside), " of ", n.orig,
        " rows are on chromosomes that are not in the transcript table and ",
        "were removed: ", outside.names,
        ". See discarded.variants in the return value for more details"
      )
      to.remove <- df[outside, ]
      to.remove$discarded.reason <- "Chromosome is not in the transcript table"
      removed[[length(removed) + 1L]] <- to.remove
      df <- df[!outside, ]
    }
  }

  if (length(removed) == 0) {
    list(df = df)
  } else {
    list(df = df, discarded.variants = do.call(rbind, removed))
  }
}
