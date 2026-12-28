# LogMu mortality experience analysis and model fitting
#
# This file is licensed to you under the Apache Licence 2.0.
#
# Copyright (c) Tim Gordon

# Tests summary() of an `exp_data` and a `val_data`.

quantity_labels <- c("Min", "Q1", "Median", "Mean", "Q3", "Max", "Missing")

summarised <- function(...) {
  columns <- list(...)
  n <- length(columns[[1L]])
  data <- val_data(c(list(birth = rep(datey::datey(1950), n)), columns), as_at = datey::datey(2020))
  summary(data)
}

test_that("a number has quartiles, mean, range and missing", {
  x <- c(10, 20, NA, 40, 80)
  s <- summarised(x = x)$x
  expect_named(s, quantity_labels)
  expect_equal(unlist(s), c(Min = 10, Q1 = 17.5, Median = 30, Mean = 37.5, Q3 = 50, Max = 80, Missing = 1))

  whole <- summarised(x = as.integer(x))$x
  expect_identical(unlist(whole), unlist(s))
})

test_that("a date and a duration have the same labels as a number, in their own type", {
  s <- summarised(date = datey::datey(c(2000, 2002, NA, 2004)), gap = datey::durationy(c(1, 2, 3, NA)))
  expect_named(s$date, quantity_labels)
  expect_identical(s$date$Min, datey::datey(2000))
  expect_identical(s$date$Q1, datey::datey(2001))
  expect_identical(s$date$Mean, datey::datey(2002))
  expect_identical(s$date$Max, datey::datey(2004))
  expect_identical(s$date$Missing, 1L)

  expect_named(s$gap, quantity_labels)
  expect_identical(s$gap$Q1, datey::durationy(1.5))
  expect_identical(s$gap$Max, datey::durationy(3))
})

test_that("an encoded category counts valid, invalid, distinct and commonest", {
  sex <- encode(c("M", "F", NA, "M"), category_domain(labels = c("F", "M", "X")))
  expect_identical(
    summarised(sex = sex)$sex[1:4],
    list(Valid = 3L, Invalid = 1L, Distinct = 2L, Commonest = c(M = 2L))
  )
})

test_that("a naxp has the labels of a categorical", {
  skip_if_not_installed("naxp")
  postcode <- encode(c("SW1A 1AA", "junk", "SW1A1AA", "M1 1AE"), naxp::naxp_standard("uk-postcode"))
  expect_identical(
    summarised(postcode = postcode)$postcode[1:4],
    list(Valid = 3L, Invalid = 1L, Distinct = 2L, Commonest = c("SW1A 1AA" = 2L))
  )
})

test_that("text, a factor and a logical are summarised", {
  text <- c("b", "a", NA, "b")
  expected <- list(Valid = 3L, Missing = 1L, Distinct = 2L, Commonest = c(b = 2L))
  s <- summarised(text = text, factor = factor(text), flag = c(TRUE, FALSE, NA, TRUE))
  expect_identical(s$text[1:4], expected)
  expect_identical(s$factor[1:4], expected)
  expect_identical(unlist(s$flag), c(True = 2L, False = 1L, Missing = 1L))
})

commonest_line <- function(counts) {
  s <- summarised(x = rep(names(counts), counts))
  line <- grep("Commonest", capture.output(print(s)), value = TRUE)
  if (length(line) == 0L) NULL else trimws(line)
}

test_that("commonest is the five highest counts above one", {
  expect_null(commonest_line(c(a = 1)))
  expect_null(commonest_line(c(a = 1, b = 1, c = 1)))
  expect_identical(commonest_line(c(a = 1, b = 3, c = 2)), "Commonest: b (3), c (2)")
  expect_identical(
    commonest_line(c(a = 2, b = 3, c = 4, d = 5, e = 6, f = 7)),
    "Commonest: f (7), e (6), d (5), c (4), b (3)"
  )
})

test_that("'+ others' appears only where the cut falls among ties", {
  expect_identical(
    commonest_line(c(f = 2, e = 2, d = 2, c = 2, b = 2, a = 2)),
    "Commonest: a (2), b (2), c (2), d (2), e (2) + others"
  )
  expect_identical(
    commonest_line(c(a = 2, b = 2, c = 2, d = 2, e = 2)),
    "Commonest: a (2), b (2), c (2), d (2), e (2)"
  )
  # One record each is not a tie, because it is never shown.
  expect_identical(commonest_line(c(a = 2, b = 1, c = 1)), "Commonest: a (2)")
})

test_that("a date is printed to one decimal place of a day", {
  short <- function(...) short_datey_text(datey::datey(...))
  expect_identical(short(1945, 1, 11, day_fraction = 0), "1945-01-11.0")
  expect_identical(short(1945, 1, 11, day_fraction = 0.2188), "1945-01-11.2")
  expect_identical(short(1945, 1, 11, day_fraction = 0.94), "1945-01-11.9")
  expect_identical(short(1945, 1, 11, day_fraction = 0.98), "1945-01-12.0")
  expect_identical(short(2019, 12, 31, day_fraction = 0.98), "2020-01-01.0")
  expect_identical(short(2020, 2, 28, day_fraction = 0.98), "2020-02-29.0")
  expect_identical(short(2020, 2, 29, day_fraction = 0.98), "2020-03-01.0")
  # datey has a short 29 February in an ordinary year too.
  expect_identical(short(2019, 2, 28, day_fraction = 0.98), "2019-02-29.0")
  expect_identical(short_datey_text(datey::NA_datey_), format(datey::NA_datey_))
})

test_that("a column with nothing in it is summarised", {
  s <- summarised(x = c(NA_real_, NA), date = rep(datey::NA_datey_, 2), text = c(NA_character_, NA))
  expect_true(is.na(s$x$Min) && is.na(s$date$Mean))
  expect_identical(s$x$Missing, 2L)
  expect_identical(s$text$Distinct, 0L)
  expect_output(print(s), "Missing: 2")
})

test_that("a column logmu cannot read is named and left alone", {
  data <- val_data(
    list(birth = datey::datey(1950), joined = as.Date("2010-01-01")),
    as_at = datey::datey(2020), on_unreadable = "ignore"
  )
  expect_output(print(summary(data)), "joined (not readable by logmu)", fixed = TRUE)
})

test_that("an exp_data prints its header and every column", {
  data <- exp_data(
    list(
      birth = datey::datey(c(1940, 1950)), E2R_start = datey::datey(c(2015, 2015)),
      E2R_end = datey::datey(c(2018, 2020)), E2R_died = c(TRUE, FALSE), pension = c(1e5, 3e5)
    ),
    exp_start = datey::datey(2015), exp_end = datey::datey(2020)
  )
  s <- summary(data)
  expect_named(s, names(data))
  output <- paste(capture.output(print(s)), collapse = "\n")
  expect_match(output, "Exp data: 2 records, 5 columns, 5 yr\n  Start: 2015-01-01.0\n  End: 2020-01-01.0\n", fixed = TRUE)

  output <- paste(capture.output(print(summary(val_from_exp_data(data)))), collapse = "\n")
  expect_match(output, "Val data: 1 record, 2 columns\n  As at: 2020-01-01.0\n", fixed = TRUE)
  output <- paste(capture.output(print(s)), collapse = "\n")
  expect_match(output, "birth (date)\n  Min: 1940-01-01.0", fixed = TRUE)
  # Not '1e+05'.
  expect_match(output, "pension (number)\n  Min: 100000", fixed = TRUE)
})
