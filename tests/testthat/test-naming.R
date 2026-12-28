# LogMu mortality experience analysis and model fitting
#
# This file is licensed to you under the Apache Licence 2.0.
#
# Copyright (c) Tim Gordon

# The three kinds of name in `R/naming.R`. The label's spacing and blank rules
# are witnessed in `test-checks.R` and the library name's in `test-lib.R`; this
# file covers the identifier, the label's Unicode rules, and the two places the
# rules were changed on 2026-11-20: data columns and struct fields.

# Characters outside ASCII are built from their code points, so that this file
# is ASCII and an invisible character is never typed into it.
no_break_space <- intToUtf8(0x00A0L)
thin_space <- intToUtf8(0x2009L)
narrow_no_break_space <- intToUtf8(0x202FL)
ogham_space <- intToUtf8(0x1680L)
ideographic_space <- intToUtf8(0x3000L)
zero_width_space <- intToUtf8(0x200BL)
zero_width_joiner <- intToUtf8(0x200DL)
left_to_right_mark <- intToUtf8(0x200EL)
soft_hyphen <- intToUtf8(0x00ADL)
line_separator <- intToUtf8(0x2028L)
paragraph_separator <- intToUtf8(0x2029L)
byte_order_mark <- intToUtf8(0xFEFFL)
e_acute <- intToUtf8(0x00E9L)
o_circumflex <- intToUtf8(0x00F4L)
true_minus <- intToUtf8(0x2212L)
en_dash <- intToUtf8(0x2013L)
cafe <- paste0("caf", e_acute)
pension_in_chinese <- intToUtf8(c(0x517BL, 0x8001L, 0x91D1L))
above_the_basic_plane <- intToUtf8(0x2000BL)

# ---- identifiers -------------------------------------------------------------

test_that("an identifier starts with a letter and holds ASCII letters, digits and underscores", {
  for (good in c("a", "LTR", "smoothing_7", "a_b_c", "x1", "Z")) {
    expect_true(is_valid_identifier(good), info = good)
  }
  for (bad in c("", "1st", "_a", "a b", "a.b", "a-b", "a$", cafe, pension_in_chinese)) {
    expect_false(is_valid_identifier(bad), info = bad)
  }
})

test_that("an identifier has no consecutive or trailing underscores", {
  expect_false(is_valid_identifier("a__b"))
  expect_false(is_valid_identifier("a_"))
  expect_false(is_valid_identifier("a_b_"))
  expect_true(is_valid_identifier("a_b"))
})

test_that("an identifier ends where the text ends", {
  # `$` in a Perl-style pattern also matches before a final newline.
  expect_false(is_valid_identifier("LTR\n"))
  expect_false(is_valid_identifier("LTR\r"))
})

test_that("an identifier is a single plain string", {
  expect_false(is_valid_identifier(NA_character_))
  expect_false(is_valid_identifier(c("a", "b")))
  expect_false(is_valid_identifier(1))
  expect_false(is_valid_identifier(factor("a")))
})

# ---- labels ------------------------------------------------------------------

test_that("a label may be in any script and hold any visible character", {
  for (good in c(
    pension_in_chinese, cafe, paste0("C", o_circumflex, "te d'Ivoire"), paste0(true_minus, " 0.5"),
    paste0("65", en_dash, "80"), "a.b", "a:b", "a::b",
    "say \"hi\"", "[60, 70)", ">= 70", "< 60", "a+b", "100%", "a_b_", "_a", "1st",
    paste0(above_the_basic_plane, "x")
  )) {
    expect_true(is_valid_name(good), info = good)
  }
})

test_that("a label holds no control character", {
  for (bad in c("a\tb", "a\nb", "a\rb", "a\u0001b", "a\u007fb", "a\u0085b", "a\u009fb")) {
    expect_false(is_valid_name(bad), info = encodeString(bad))
  }
})

test_that("a label holds no invisible format character or line or paragraph separator", {
  for (bad in c(zero_width_space, soft_hyphen, byte_order_mark, zero_width_joiner, left_to_right_mark, line_separator, paragraph_separator)) {
    expect_false(is_valid_name(paste0("a", bad, "b")), info = encodeString(bad))
  }
})

test_that("the only space a label may hold is the ordinary one", {
  expect_true(is_valid_name("a b"))
  for (bad in c(no_break_space, ideographic_space, thin_space, narrow_no_break_space, ogham_space)) {
    expect_false(is_valid_name(paste0("a", bad, "b")), info = encodeString(bad))
  }
})

test_that("the label rule does not depend on the locale or the encoding", {
  latin1 <- "caf\xe9"
  Encoding(latin1) <- "latin1"
  expect_true(is_valid_name(latin1))
  latin1_no_break_space <- "a\xa0b"
  Encoding(latin1_no_break_space) <- "latin1"
  expect_false(is_valid_name(latin1_no_break_space))

  # Text that is not valid in the encoding it declares.
  broken <- "a\xffb"
  Encoding(broken) <- "UTF-8"
  expect_false(is_valid_name(broken))

  skip_on_cran()
  old <- Sys.getlocale("LC_CTYPE")
  if (!identical(suppressWarnings(Sys.setlocale("LC_CTYPE", "C")), "")) {
    on.exit(Sys.setlocale("LC_CTYPE", old))
    expect_true(is_valid_name(pension_in_chinese))
    expect_false(is_valid_name(paste0("a", no_break_space, "b")))
    expect_false(is_valid_name(paste0("a", zero_width_space, "b")))
  }
})

# ---- data columns ------------------------------------------------------------

columns_named <- function(column_name) {
  columns <- list(
    birth = datey::datey(c(1945, 1950, 1955)),
    amount = c(5000, 12000, 30000),
    E2R_start = datey::datey(c(2015, 2015, 2015)),
    E2R_end = datey::datey(c(2020, 2020, 2018)),
    E2R_died = c(FALSE, FALSE, TRUE)
  )
  names(columns)[[2L]] <- column_name
  columns
}
data_with_column <- function(column_name) {
  exp_data(columns_named(column_name), exp_start = datey::datey(2015), exp_end = datey::datey(2020))
}

test_that("a column name follows the label rule", {
  for (good in c("pension", "pension.amount", "Pension amount", "pension_", "1st", pension_in_chinese, cafe)) {
    expect_no_error(data_with_column(good))
  }
  for (bad in c(" pension", "pension ", "pension  amount", "pension\tamount",
                paste0("pension", no_break_space, "amount"), paste0("pension", zero_width_space))) {
    expect_error(data_with_column(bad), "cannot be used as a column name", info = encodeString(bad))
  }
  expect_error(data_with_column(""), "Missing name for column 2")
})

test_that("a column name may hold a full stop but not begin with one", {
  expect_no_error(data_with_column("a.b"))
  expect_no_error(data_with_column("a."))
  for (bad in c(".t", ".i", ".data", ".pension", ".")) {
    expect_error(data_with_column(bad), "beginning with a full stop are reserved", info = bad)
  }
})

test_that("a column with a full stop, a space or non-English letters is usable in an analysis", {
  basis <- settings()
  flat <- mortality_const(log_mu = -4)
  expected <- aev(data_with_column("pension"), mortality = flat, weight = .i$pension, overdispersion = 1, settings = basis)

  dotted <- aev(data_with_column("pension.amount"), mortality = flat, weight = .i$pension.amount, overdispersion = 1, settings = basis)
  spaced <- aev(data_with_column("Pension amount"), mortality = flat, weight = .i$`Pension amount`, overdispersion = 1, settings = basis)
  data_in_chinese <- data_with_column(pension_in_chinese)
  # `.i$"..."`, built as a call so that this file stays ASCII.
  field <- call("$", quote(.i), pension_in_chinese)
  quoted <- eval(bquote(aev(data_in_chinese, mortality = flat, weight = .(field), overdispersion = 1, settings = basis)))

  for (result in list(dotted, spaced, quoted)) {
    expect_identical(unclass(result)[c("A", "E", "V")], unclass(expected)[c("A", "E", "V")])
  }
})

# ---- struct fields -----------------------------------------------------------

test_that("a struct field name is an identifier", {
  keys <- category_codes(c(1, 2), category_domain(2, name = "types"))
  expect_no_error(category_map(keys, data.frame(easting = c(1, 2), north_ing = c(3, 4))))
  for (bad in c("a__b", "a_", "_a", "a.b", "grid ref", pension_in_chinese)) {
    values <- data.frame(c(1, 2))
    names(values) <- bad
    expect_error(category_map(keys, values), "no consecutive or trailing underscores", info = bad)
  }
})
