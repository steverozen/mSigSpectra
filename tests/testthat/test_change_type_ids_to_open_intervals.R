test_that("change_476_type_ids_to_open_intervals replaces :R(5,9) suffix", {
  input <- c("Del(C):Ins(C):R(5,9)", "Ins(C):R(5,9)")
  out <- change_476_type_ids_to_open_intervals(input)
  expect_equal(out, c("Del(C):Ins(C):R(5,)", "Ins(C):R(5,)"))
})

test_that("change_476_type_ids_to_open_intervals leaves non-matching strings unchanged", {
  input <- c("Del(T):R(3,5)", "Ins(C):R(5,9):extra", "Del(C):R(5,9)x")
  out <- change_476_type_ids_to_open_intervals(input)
  expect_equal(out, input)
})

test_that("change_476_type_ids_to_open_intervals handles empty input", {
  expect_equal(change_476_type_ids_to_open_intervals(character(0)), character(0))
})

test_that("change_89_type_ids_to_open_intervals replaces all bounded repeat suffixes", {
  input <- c(
    "Ins(2,):R(5,9)",
    "Ins(C):R(7,9)",
    "[Del(T):R(8,9)]",
    "[Ins(T):R(8,9)]",
    "Del(2,):U(1,2):R(5,9)",
    "Del(3,):U(3,):R(3,9)"
  )
  expected <- c(
    "Ins(2,):R(5,)",
    "Ins(C):R(7,)",
    "[Del(T):R(8,)]",
    "[Ins(T):R(8,)]",
    "Del(2,):U(1,2):R(5,)",
    "Del(3,):U(3,):R(3,)"
  )
  expect_equal(change_89_type_ids_to_open_intervals(input), expected)
})

test_that("change_89_type_ids_to_open_intervals leaves non-matching strings unchanged", {
  input <- c("Del(T):R(3,5)", "Ins(C):R(5,8)", "Del(3,):U(3,):R(3,)")
  expect_equal(change_89_type_ids_to_open_intervals(input), input)
})

test_that("change_89_type_ids_to_open_intervals handles empty input", {
  expect_equal(change_89_type_ids_to_open_intervals(character(0)), character(0))
})

test_that("the closed-interval converters invert the open-interval ones", {
  ro <- catalog_row_order()

  closed_476 <- change_476_type_ids_to_closed_intervals(ro$ID476)
  expect_equal(sum(closed_476 != ro$ID476), 23L)
  expect_identical(
    change_476_type_ids_to_open_intervals(closed_476), ro$ID476
  )
  # "R(9,)" in a single-base class is not a bounded bin and must not change.
  expect_false(any(grepl("R\\(9,9\\)", closed_476)))

  closed_89 <- change_89_type_ids_to_closed_intervals(ro$ID89)
  expect_identical(change_89_type_ids_to_open_intervals(closed_89), ro$ID89)
  expect_true("Del(C):R(6,9)" %in% closed_89)
  expect_false("Del(C):R(6,9)" %in% ro$ID89)
})

test_that("a catalog can be relabelled to the pre-0.1.4 spelling", {
  ro <- catalog_row_order()
  counts <- stats::setNames(seq_along(ro$ID476), ro$ID476)
  names(counts) <- change_476_type_ids_to_closed_intervals(names(counts))
  # Relabelling is one to one, so no count is merged or lost.
  expect_equal(length(unique(names(counts))), length(ro$ID476))
  expect_equal(sum(counts), sum(seq_along(ro$ID476)))
})
