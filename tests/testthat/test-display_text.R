# LogMu mortality experience analysis and model fitting
#
# This file is licensed to you under the Apache Licence 2.0.
#
# Copyright (c) Tim Gordon

# `display_text()`: the stand-ins for characters a destination cannot show.
# Every character is built with `intToUtf8()` so that this file stays ASCII.

minus <- intToUtf8(0x2212L)
plus_minus_sign <- intToUtf8(0xB1L)
mu <- intToUtf8(0x3BCL)
no_break_space <- intToUtf8(0xA0L)
intersection <- intToUtf8(0x2229L)
union_sign <- intToUtf8(0x222AL)
element_of <- intToUtf8(0x2208L)

test_that("every entry has its stand-in", {
  stand_in <- function(code_point) display_text(paste0("a", intToUtf8(code_point), "b"), "ascii")
  expect_identical(stand_in(0x2212L), "a-b")
  expect_identical(stand_in(0x00B1L), "a+/-b")
  expect_identical(stand_in(0x03BCL), "amub")
  expect_identical(stand_in(0x00A0L), "a b")
  expect_identical(stand_in(0x2264L), "a<=b")
  expect_identical(stand_in(0x2265L), "a>=b")
  expect_identical(stand_in(0x2260L), "a!=b")
  expect_identical(stand_in(0x2013L), "a-b")
  expect_identical(stand_in(0x2014L), "a-b")
  expect_identical(stand_in(0x2026L), "a...b")
  expect_identical(stand_in(0x2229L), "a and b")
  expect_identical(stand_in(0x222AL), "a or b")
  expect_identical(stand_in(0x2208L), "a in b")
  expect_identical(stand_in(0x2018L), "a'b")
  expect_identical(stand_in(0x2019L), "a'b")
  expect_identical(stand_in(0x201CL), "a\"b")
  expect_identical(stand_in(0x201DL), "a\"b")
  expect_length(display_substitutions$code_point, 17L)
  expect_false(anyDuplicated(display_substitutions$code_point) > 0L)
})

test_that("the destination decides which entries apply", {
  everything <- intToUtf8(display_substitutions$code_point)
  expect_identical(display_text(everything, "unicode"), everything)
  expect_identical(Encoding(display_text(everything, "ascii")), "unknown")
  expect_false(grepl("[^ -~]", display_text(everything, "ascii")))

  # Latin-1 is the code points up to U+00FF, so the plus-minus sign and the
  # no-break space stay and everything else goes.
  label <- paste0("x", no_break_space, plus_minus_sign, minus, "1", mu)
  expect_identical(display_text(label, "latin1"), paste0("x", no_break_space, plus_minus_sign, "-1mu"))
  expect_identical(display_text(label, "ascii"), "x +/--1mu")
  latin1 <- display_text(everything, "latin1")
  expect_true(all(utf8ToInt(latin1) <= 0xFFL))

  expect_error(display_text(label, "utf8"), "`charset` must be")
})

test_that("a word takes a space each side and takes up those already there", {
  for (sign in list(c(intersection, "and"), c(union_sign, "or"), c(element_of, "in"))) {
    expected <- paste("A", sign[[2L]], "B")
    expect_identical(display_text(paste0("A", sign[[1L]], "B"), "ascii"), expected)
    expect_identical(display_text(paste0("A ", sign[[1L]], " B"), "ascii"), expected)
    expect_identical(display_text(paste0("A   ", sign[[1L]], "B"), "ascii"), expected)
    # At either end there is no space outside it.
    expect_identical(display_text(paste0(sign[[1L]], "B"), "ascii"), paste(sign[[2L]], "B"))
    expect_identical(display_text(paste0("A ", sign[[1L]]), "ascii"), paste("A", sign[[2L]]))
  }
  expect_identical(
    display_text(paste0("a", intersection, "b", union_sign, "c", intersection, "d"), "ascii"),
    "a and b or c and d"
  )
})

test_that("nothing else in the text is touched", {
  # Spaces are not collapsed or trimmed: the data summary indents with them.
  indented <- paste0(no_break_space, no_break_space, "Start  here ")
  expect_identical(display_text(indented, "ascii"), "  Start  here ")
  expect_identical(display_text("  plain  ASCII  ", "ascii"), "  plain  ASCII  ")

  # A script with no stand-in is left as it is.
  chinese <- intToUtf8(c(0x4E2DL, 0x6587L))
  expect_identical(display_text(chinese, "ascii"), chinese)
  expect_identical(display_text(paste0(chinese, minus, "1"), "ascii"), paste0(chinese, "-1"))

  # Vectors, missing values, names and other types pass through.
  labels <- c(first = paste0(minus, "1"), second = NA, third = "plain", fourth = paste0("2", mu))
  expect_identical(display_text(labels, "ascii"), c(first = "-1", second = NA, third = "plain", fourth = "2mu"))
  expect_identical(display_text(character(0L), "ascii"), character(0L))
  expect_identical(display_text(NULL, "ascii"), NULL)
  expect_identical(display_text(1.5, "ascii"), 1.5)

  # Text marked as Latin-1 is read as what it says.
  marked <- iconv(paste0("a", plus_minus_sign, "b"), "UTF-8", "latin1")
  expect_identical(Encoding(marked), "latin1")
  expect_identical(display_text(marked, "ascii"), "a+/-b")
})

test_that("the console's charset comes from the locale", {
  local_mocked_bindings(l10n_info = function() list(MBCS = TRUE, `UTF-8` = TRUE, `Latin-1` = FALSE), .package = "base")
  expect_identical(display_charset(), "unicode")
  expect_identical(display_text(minus), minus)

  local_mocked_bindings(l10n_info = function() list(MBCS = FALSE, `UTF-8` = FALSE, `Latin-1` = TRUE), .package = "base")
  expect_identical(display_charset(), "latin1")
  expect_identical(display_text(paste0(plus_minus_sign, minus)), paste0(plus_minus_sign, "-"))

  local_mocked_bindings(l10n_info = function() list(MBCS = FALSE, `UTF-8` = FALSE, `Latin-1` = FALSE), .package = "base")
  expect_identical(display_charset(), "ascii")
  expect_identical(display_text(paste0(plus_minus_sign, minus)), "+/--")
})

test_that("the substitution works whatever the session's own locale", {
  old <- Sys.getlocale("LC_CTYPE")
  on.exit(Sys.setlocale("LC_CTYPE", old))
  Sys.setlocale("LC_CTYPE", "C")
  expect_identical(display_text(paste0("A", intersection, "B ", minus, "1", mu), "ascii"), "A and B -1mu")
  expect_identical(display_charset(), "ascii")
  Sys.setlocale("LC_CTYPE", old)
})

test_that("printed names and the A/E summary go through it", {
  local_mocked_bindings(l10n_info = function() list(MBCS = FALSE, `UTF-8` = FALSE, `Latin-1` = FALSE), .package = "base")
  base <- base_table(x_start = 60, as_at = 2020, q = c(0.01, 0.011, 0.012), name = "S4PFA")
  scaled <- mu_scaled(base, 1.1)
  # The name holds the Greek letter; only the printing changes.
  expect_identical(name(scaled), paste0("110%", mu, " S4PFA"))
  expect_match(capture.output(print(scaled)), "<base_table: 110%mu S4PFA>", fixed = TRUE)

  clear_registry <- function() {
    for (ns in ls(lib_registry$owners, all.names = TRUE)) lib_unregister(lib_registry$owners[[ns]], ns)
  }
  clear_registry()
  lib_register("logmu", "mortality", "Test", function(log_mu) mortality_const(log_mu = log_mu), "d", "Flat")
  flat <- lib("Test::Flat", log_mu = -4.5)
  expect_identical(name(flat), paste0("Test::Flat(log_mu = ", minus, "4.5)"))
  expect_match(capture.output(print(flat))[[1L]], "Test::Flat(log_mu = -4.5)", fixed = TRUE)
  lib_register("logmu", "mortality", "Test", function(shift = -1) NULL, "d", "Shifted")
  expect_true("    Shifted(shift = -1)" %in% capture.output(print(list_lib("Test"))))
  clear_registry()

  summary_text <- format(create_aev_unchecked(90, 100, 100))
  expect_match(summary_text, "A/E = 90.0% +/-", fixed = TRUE)
  expect_match(summary_text, "(dev resid = -", fixed = TRUE)
  expect_identical(Encoding(summary_text), "unknown")
})
