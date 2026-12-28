# LogMu mortality experience analysis and model fitting
#
# This file is licensed to you under the Apache Licence 2.0.
#
# Copyright (c) Tim Gordon

# An integer column is read as ordinary numbers, so it must give exactly what
# the same column gives as a double.

integer_lives <- data.frame(
  birth     = datey::datey(c(1940, 1945, 1950, 1955)),
  count     = c(1L, 2L, 1L, 3L),
  E2R_start = datey::datey(rep(2015, 4)),
  E2R_end   = datey::datey(c(2017, 2020, 2018, 2020)),
  E2R_died  = c(TRUE, FALSE, TRUE, FALSE),
  id        = 1:4,
  pension   = c(9000L, -4100L, .Machine$integer.max, 0L)
)

double_lives <- integer_lives
for (column in c("count", "id", "pension")) {
  double_lives[[column]] <- as.double(double_lives[[column]])
}

as_experience <- function(data) {
  exp_data(data, exp_start = datey::datey(2015), exp_end = datey::datey(2020))
}

one <- settings()

test_that("an integer column that is not used does no harm", {
  expect_identical(
    aev(as_experience(integer_lives), mortality_default(), weight = 1, overdispersion = 1, settings = one),
    aev(as_experience(double_lives), mortality_default(), weight = 1, overdispersion = 1, settings = one)
  )
})

test_that("an integer weight gives what the same double does", {
  expect_identical(
    aev(as_experience(integer_lives), mortality_default(), weight = .i$pension, overdispersion = 1, settings = one),
    aev(as_experience(double_lives), mortality_default(), weight = .i$pension, overdispersion = 1, settings = one)
  )
})

test_that("a missing integer is a missing number", {
  integer_lives$pension[2] <- NA
  double_lives$pension[2] <- NA

  scan <- cpp_veil_scan(list(pension = integer_lives$pension))
  expect_identical(scan, cpp_veil_scan(list(pension = double_lives$pension)))
  expect_true(scan$has_nas)

  known <- function(data) {
    aev(as_experience(data), mortality_default(), settings = one,
        weight = ifelse(is.na(.i$pension), 0, .i$pension), overdispersion = 1)
  }
  expect_identical(known(integer_lives), known(double_lives))
  expect_true(is.finite(known(integer_lives)$E))
})
