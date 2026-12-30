gen_83_type_string = function(arglist) {
  if (arglist$ins_or_del == "d") {
    INS_OR_DEL = "DEL:"
    rep_count = arglist$indel_str_count_in_ref - 1
  } else {
    stopifnot(arglist$ins_or_del == "i")
    INS_OR_DEL = "INS:"
    rep_count = arglist$indel_str_count_in_ref
  }

  rep_count_string = if (rep_count >= 5) "5+" else rep_count
  rm(rep_count)
  if (nchar(arglist$ins_or_del_seq) == 1) {
    # A single inserted or deleted base that is not A, C, G or T, such as the
    # "N" of ALT = "AN", has no row in the 83-type spectrum. Return the same
    # sentinel as gen_89_type_string() and gen_476_type_string(), so that the
    # functions that build spectra exclude the variant and count it, as they
    # do for the other two schemes. annotate_id_vcf() discards such an indel
    # before it is classified (since 0.1.4), so this is reached only when the
    # classifier is called in another way.
    if (!arglist$ins_or_del_seq %in% c("A", "C", "G", "T")) {
      return(paste0("Cannot categorize indel of ", arglist$ins_or_del_seq))
    }
    return(paste0(INS_OR_DEL, arglist$ins_or_del_seq, ":1:", rep_count_string))
  }

  size_string = nchar(arglist$ins_or_del_seq)
  if (size_string >= 5) {
    size_string = "5+"
  } else {
    size_string = as.character(size_string)
  }

  if (arglist$ins_or_del == "d" && !is.na(arglist$mh) && arglist$mh > 0) {
    mh_string = if (arglist$mh >= 5) "5+" else arglist$mh
    return(paste0("DEL:MH:", size_string, ":", mh_string))
  }

  paste0(
    INS_OR_DEL,
    "repeats:",
    size_string,
    ":",
    rep_count_string
  )
}
