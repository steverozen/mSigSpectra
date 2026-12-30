gen_89_type_string = function(arglist,
                              open_interval_format = TRUE) {
  if (arglist$ins_or_del == "d") {
    INS_OR_DEL = "Del"
  } else {
    stopifnot(arglist$ins_or_del == "i")
    INS_OR_DEL = "Ins"
  }
  if (nchar(arglist$ins_or_del_seq) == 1) {
    return(gen_89_type_Leq1(arglist, INS_OR_DEL, open_interval_format))
  }
  gen_89_type_Lgt1(arglist, INS_OR_DEL)
}

gen_89_type_Leq1 = function(arglist, INS_OR_DEL,
                            open_interval_format = TRUE) {
  R = arglist$R
  ins_or_del_seq = arglist$ins_or_del_seq
  pre = arglist$pre
  post = arglist$post

  if (!ins_or_del_seq %in% c("A", "C", "G", "T")) {
    return(paste0("Cannot categorize indel of ", ins_or_del_seq))
  }
  if (!pre %in% c("A", "C", "G", "T")) {
    return(paste0("Cannot categorize indel preceded by  ", pre))
  }
  if (!post %in% c("A", "C", "G", "T")) {
    return(paste0("Cannot categorize indel followed by  ", post))
  }

  if (INS_OR_DEL == "Ins") {
    # Lines 4 through 35 of Koh et al. sup table 6
    if (ins_or_del_seq == "C") {
      if (pre == "A" && R == 0 && post %in% c("A", "T")) {
        return(paste0("A[Ins(C):R0]", post))
      } else {
        if (R <= 3) {
          return("Ins(C):R(0,3)")
        } else if (R <= 6) {
          return("Ins(C):R(4,6)")
        } else {
          return("Ins(C):R(7,)")
        }
      }
    } else if (ins_or_del_seq == "T") {
      if (R <= 4) {
        return(paste0(pre, "[Ins(T):R(0,4)]", post))
      }
      if (R <= 7) {
        return(paste0(pre, "[Ins(T):R(5,7)]", post))
      }
      return(paste0(pre, "[Ins(T):R(8,)]", post))
    } else {
      # Unreachable from categorize_1_justified_indel(), which reverse
      # complements a single-base A or G to T or C before building the
      # arglist, so only C and T arrive here. This was a browser() call, which
      # does not stop a non-interactive run: execution fell through the whole
      # if-chain and returned the last line's "Del(3,):U(3,):R(3,)", silently
      # classifying an insertion as a deletion (Steve, 2026-12-28).
      stop(
        "cannot generate an 89-category string for a single-base insertion ",
        "of ", ins_or_del_seq, ". Expected C or T: a single-base A or G must ",
        "be reverse complemented first, as categorize_1_justified_indel() does."
      )
    }
  } else if (INS_OR_DEL == "Del") {
    if (ins_or_del_seq == "C") {
      if (R >= 6) {
        # Koh et al. supplementary table 6 spells this one class with a closed
        # interval, "Del(C):R(6,9)", although every other open-ended bin in the
        # 89 classification is written open. catalog_row_order()$ID89 uses the
        # open form "Del(C):R(6,)", in this package and in mSigPlot, so the
        # closed form matched no spectrum row and was silently dropped by the
        # join in annot_vcf_to_89_catalog(), losing 0.57% of the variants on
        # PCAWG breast (Steve, 2026-12-28). Emit the canonical open form.
        # Pass open_interval_format = FALSE for the published closed spelling,
        # which is what the legacy annotated VCFs carry.
        if (open_interval_format) {
          return("Del(C):R(6,)")
        } else {
          return("Del(C):R(6,9)") ## Sic, closed interval (6,9) in Koh et al.
        }
      } else if (post == "G") {
        return("[Del(C):R(1,5)]G")
      }
      R_str = if (R >= 4) "(4,5)" else R
      return(paste0("[Del(C):R", R_str, "]", post))
    } else if (ins_or_del_seq == "T") {
      if (R <= 4) {
        R_str = "1,4"
      } else if (R <= 7) {
        R_str = "5,7"
      } else {
        R_str = "8,"
      }
      return(paste0(pre, "[Del(T):R(", R_str, ")]", post))
    } else {
      stop("Programming error in gen_89_type_Leq1")
    }
  }
}

gen_89_type_Lgt1 = function(arglist, INS_OR_DEL) {
  R = arglist$R
  ins_or_del_seq = arglist$ins_or_del_seq
  L = nchar(ins_or_del_seq)

  if (INS_OR_DEL == "Ins") {
    # browser()

    if (arglist$spacer_length > 0) {
      if (L >= 5) {
        return("Ins(5,):R0")
      } else {
        return("Ins(2,4):R0")
      }
    }

    indel_seq_count_in_ref = arglist$indel_str_count_in_ref

    testR = R
    # It looks like, for insertions, the Koh paper takes R to be the indel_seq_count_in_ref
    if (testR <= 1) {
      if (L <= 4) {
        return(paste0("Ins(2,4):R", testR))
      } else {
        return(paste0("Ins(5,):R", testR))
      }
    } else {
      if (testR <= 4) {
        return("Ins(2,):R(2,4)")
      } else {
        return("Ins(2,):R(5,)")
      }
    }
  }

  ### L > 1 && Del ######################

  stopifnot(INS_OR_DEL == "Del")
  # browser()
  if (arglist$spacer_length > 0 && arglist$prime3_reps > 0) {
    return(gen_89_type_mh_string(arglist))
  }

  if (arglist$spacer_length == 0 && arglist$prime3_reps == 0) {
    if (L <= 4) {
      return("Del(2,4):R1")
    } else {
      return("Del(5,):R1")
    }
  }

  if (R == 1) {
    if (L <= 4) {
      return("Del(2,4):R1")
    }
    return("Del(5,):R1")
  }

  U = arglist$U

  if (U <= 2) {
    if (R <= 4) {
      stopifnot(R <= 8) # R > 8 (actualy > 7?) should be impossible
      return("Del(2,8):U(1,2):R(2,4)")
    }
    return("Del(2,):U(1,2):R(5,)")
  }

  if (R == 2) {
    return("Del(3,):U(3,):R2")
  }

  return("Del(3,):U(3,):R(3,)")
}
