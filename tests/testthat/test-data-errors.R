# LogMu mortality experience analysis and model fitting
#
# This file is licensed to you under the Apache Licence 2.0.
#
# Copyright (c) Tim Gordon

# Tests that an error about a value says which rows hold it.

lives <- function(n = 4L) {
  data.frame(
    birth     = rep(datey::datey(1950), n),
    count     = rep(1, n),
    E2R_start = rep(datey::datey(2015), n),
    E2R_end   = rep(datey::datey(2018), n),
    E2R_died  = rep(FALSE, n)
  )
}

build <- function(data) {
  exp_data(data, exp_start = datey::datey(2014), exp_end = datey::datey(2020))
}

test_that("a missing value is reported with its row", {
  data <- lives()
  data$birth[3] <- datey::NA_datey_
  expect_error(build(data), "`birth` cannot contain NAs: see row 3.", fixed = TRUE)

  data <- lives()
  data$E2R_died[c(1, 4)] <- NA
  expect_error(build(data), "`E2R_died` cannot contain NAs: see rows 1, 4.", fixed = TRUE)
})

test_that("a bad count is reported with its row", {
  for (bad in c(NA, NaN, Inf, -1)) {
    data <- lives()
    data$count[2] <- bad
    expect_error(build(data), "non-negative and finite: see row 2.", fixed = TRUE)
  }
})

test_that("an improper E2R is reported with its row", {
  data <- lives()
  data$E2R_end[2] <- datey::datey(2014.5)
  expect_error(build(data), "`E2R_start` is after `E2R_end`: see row 2.", fixed = TRUE)

  data <- lives()
  data$E2R_end[4] <- data$E2R_start[4]
  data$E2R_died[4] <- TRUE
  expect_error(build(data), "`E2R_died` is true: see row 4.", fixed = TRUE)
})

test_that("a birth after `E2R_start` is refused, and one at it is not", {
  data <- lives()
  data$birth[2] <- datey::datey(2016)
  expect_error(build(data), "`birth` is after `E2R_start`: see row 2.", fixed = TRUE)

  data$birth[2] <- data$E2R_start[2]
  expect_identical(nrow(build(data)), 4L)
})

test_that("assigning a birth after `E2R_start` is refused", {
  data <- build(lives())
  birth <- data$birth
  birth[3] <- datey::datey(2016)
  expect_error(data$birth <- birth, "`birth` is after `E2R_start`: see row 3.", fixed = TRUE)
})

test_that("rows are numbered as supplied even when a nil count drops some", {
  data <- lives()
  data$count[1:2] <- 0
  data$E2R_end[4] <- datey::datey(2014.5)
  expect_error(build(data), "see row 4.", fixed = TRUE)
})

test_that("a long list of rows is cut short", {
  expect_identical(describe_rows(rep(TRUE, 5)), "rows 1, 2, 3, 4, 5")
  expect_identical(describe_rows(rep(TRUE, 12)), "rows 1, 2, 3, 4, 5 and 7 more")
  # Not '1e+05'.
  expect_identical(describe_rows(c(logical(99999), TRUE)), "row 100000")
})
