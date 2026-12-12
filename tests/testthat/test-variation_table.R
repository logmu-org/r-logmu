# LogMu mortality experience analysis and model fitting
#
# This file is licensed to you under the Apache Licence 2.0.
#
# Copyright (c) Tim Gordon

# `variation_table()` and `log_variation()` on one.
#
# THE HAND-WORKED VALUES ARE THE ORACLE. Every figure below is chosen so that
# an expected value can be written down from the definition: ages of 70, 71 and
# 72 read 1, 10 and 100 times a column's value, so a blend between two ages and
# a blend between two nodes are both visible in the answer, and an age or a
# node read from the wrong place cannot give the right number by accident.
#
# Every time is a whole number of eighths of a year, which is a whole number of
# clicks, so nothing here depends on rounding.

quarter_pattern <- rbind(c(1, 2, 3, 4), c(10, 20, 30, 40), c(100, 200, 300, 400))
quarter_block <- rbind(c(-1, -2), c(-10, -20), c(-100, -200))

# Quarterly nodes at the middle of each quarter.
pattern_only <- variation_table(
  x_start = 70, t_start = 2020.125, time_scale = 1 / 4,
  recurring_log_variation = quarter_pattern)

# A block for the third and fourth quarters of 2020, on top of the pattern.
with_block <- variation_table(
  x_start = 70, t_start = 2020.625, time_scale = 1 / 4,
  log_variation = quarter_block, recurring_log_variation = quarter_pattern)

block_only <- variation_table(
  x_start = 70, t_start = 2020.625, time_scale = 1 / 4,
  log_variation = quarter_block)

at <- function(x, birth, t) {
  log_variation(x, list(birth = datey::datey(birth)), datey::datey(t))
}

# ---- construction ----------------------------------------------------------

test_that("a variation table is a variation and a logmu function, and not a mortality", {
  expect_true(is_variation(pattern_only))
  expect_true(is_logmu_function(pattern_only))
  expect_false(is_mortality(pattern_only))
  expect_s3_class(pattern_only, c("variation_table", "variation", "logmu_function"), exact = TRUE)
  expect_false(is_variation(mortality_const(log_mu = -4)))
  expect_false(is_variation(quarter_pattern))
})

test_that("a variation table declares its grid as its time scale", {
  for (per_year in c(1, 4, 12, 60)) {
    x <- variation_table(
      x_start = 70, t_start = 2020, time_scale = 1 / per_year,
      recurring_log_variation = matrix(0, nrow = 2L, ncol = per_year))
    expect_identical(time_scale(x), datey::durationy(1 / per_year))
  }
  expect_identical(
    time_scale(variation_table(70, 2020, datey::durationy(1 / 12),
                               log_variation = matrix(0, 2L, 5L))),
    datey::durationy(1 / 12))
})

test_that("a variation table carries a name, and may be given one later", {
  named <- variation_table(70, 2020.125, 1 / 4, recurring_log_variation = quarter_pattern,
                           name = "winter")
  expect_identical(name(named), "winter")
  expect_null(name(pattern_only))
  name(named) <- "seasonal"
  expect_identical(name(named), "seasonal")
  expect_error(variation_table(70, 2020.125, 1 / 4, recurring_log_variation = quarter_pattern,
                               name = " bad"), "name")
})

test_that("a variation table is immutable", {
  expect_error(pattern_only$x_start <- 1, "immutable")
  expect_error(pattern_only[["time_scale"]] <- 1, "immutable")
})

test_that("a variation table prints what it holds, on one line", {
  expect_output(print(pattern_only), "<variation_table> 3 ages from 70 yr, grid 1/4 year, recurring pattern",
                fixed = TRUE)
  expect_output(print(block_only), "block of 2 nodes from", fixed = TRUE)
  expect_output(print(with_block), "block of 2 nodes from .*, recurring pattern")
  named <- variation_table(70, 2020.125, 1 / 4, recurring_log_variation = quarter_pattern,
                           name = "winter")
  expect_output(print(named), "<variation_table: winter>", fixed = TRUE)
})

test_that("at least one matrix is required", {
  expect_error(variation_table(70, 2020, 1 / 4), "At least one of")
})

test_that("the time scale is required and must be one of the four", {
  expect_error(variation_table(70, 2020, recurring_log_variation = quarter_pattern),
               "`time_scale` is required")
  expect_error(variation_table(70, 2020, 1 / 2, recurring_log_variation = quarter_pattern),
               "must be one of 1, 1/4, 1/12, 1/60")
  expect_error(variation_table(70, 2020, "monthly", recurring_log_variation = quarter_pattern),
               "durationy")
})

test_that("the recurring pattern must have one column for each node in a year", {
  expect_error(
    variation_table(70, 2020, 1 / 12, recurring_log_variation = quarter_pattern),
    "12 at a `time_scale` of 1/12 year, not 4")
  expect_error(
    variation_table(70, 2020, 1, recurring_log_variation = quarter_pattern),
    "1 at a `time_scale` of 1 year, not 4")
  # The block may have any number of columns.
  expect_true(is_variation(variation_table(70, 2020, 1 / 12, log_variation = quarter_block)))
})

test_that("the block and the pattern must have the same ages", {
  expect_error(
    variation_table(70, 2020.125, 1 / 4, log_variation = quarter_block[1:2, ],
                    recurring_log_variation = quarter_pattern),
    "they have 2 and 3 rows")
})

test_that("the values must be finite doubles in a matrix", {
  bad <- quarter_pattern
  bad[2L, 3L] <- NA
  expect_error(variation_table(70, 2020, 1 / 4, recurring_log_variation = bad),
               "`recurring_log_variation` must be a matrix of finite values")
  bad[2L, 3L] <- Inf
  expect_error(variation_table(70, 2020, 1 / 4, log_variation = bad),
               "`log_variation` must be a matrix of finite values")
  expect_error(variation_table(70, 2020, 1 / 4, log_variation = c(1, 2, 3)),
               "`log_variation` must be a matrix")
  expect_error(variation_table(70, 2020, 1 / 4, log_variation = matrix(1L, 2L, 2L)),
               "`log_variation` must be a matrix")
})

test_that("the ages and the start are checked, and a block may not pass the calendar", {
  expect_error(variation_table("70", 2020, 1 / 4, recurring_log_variation = quarter_pattern),
               "x_start")
  expect_error(variation_table(70, "2020", 1 / 4, recurring_log_variation = quarter_pattern),
               "t_start")
  expect_error(
    variation_table(70, datey::valid_years_end - 0.25, 1 / 4, log_variation = quarter_block),
    "past the last valid date")
})

test_that("attributes a user's matrix carried are dropped", {
  labelled <- quarter_pattern
  dimnames(labelled) <- list(c("a", "b", "c"), c("q1", "q2", "q3", "q4"))
  x <- variation_table(70, 2020.125, 1 / 4, recurring_log_variation = labelled)
  expect_identical(unclass(x)$recurring_log_variation, quarter_pattern)
})

# ---- the recurring pattern -------------------------------------------------

test_that("at a node, a life at a table age reads that age's value", {
  # Born 1949.125, so aged exactly 71 at the node 2020.125.
  expect_identical(at(pattern_only, 1949.125, 2020.125), 10)
  # Aged exactly 70 and exactly 72 at the same node.
  expect_identical(at(pattern_only, 1950.125, 2020.125), 1)
  expect_identical(at(pattern_only, 1948.125, 2020.125), 100)
})

test_that("at a node, a life between two ages reads their blend", {
  # At the next node the life is 71.25: a quarter of the way from 71 to 72, in
  # the second column.
  expect_equal(at(pattern_only, 1949.125, 2020.375), 0.75 * 20 + 0.25 * 200)
  # And 71.5 and 71.75 at the two after that.
  expect_equal(at(pattern_only, 1949.125, 2020.625), 0.5 * 30 + 0.5 * 300)
  expect_equal(at(pattern_only, 1949.125, 2020.875), 0.25 * 40 + 0.75 * 400)
})

test_that("between two nodes the value is linear in time", {
  from <- 10
  to <- 0.75 * 20 + 0.25 * 200
  expect_equal(at(pattern_only, 1949.125, 2020.25), (from + to) / 2)
  # A tenth of the way: 0.025 of a year is a whole number of clicks.
  expect_equal(at(pattern_only, 1949.125, 2020.15), 0.9 * from + 0.1 * to)
})

test_that("the pattern recurs every year, and wraps from its last column to its first", {
  # The same life three years on is three years older, so shift the birth too.
  expect_identical(at(pattern_only, 1952.125, 2023.125), 10)
  expect_identical(at(pattern_only, 1919.125, 1990.125), 10)

  # From the last node of 2020 (age 71.75, column 4) to the first of 2021 (age
  # 72, column 1): half way between them.
  last <- 0.25 * 40 + 0.75 * 400
  first <- 100
  expect_equal(at(pattern_only, 1949.125, 2021), (last + first) / 2)
})

test_that("with no block, the year of `t_start` does not matter", {
  moved <- variation_table(
    x_start = 70, t_start = 1987.125, time_scale = 1 / 4,
    recurring_log_variation = quarter_pattern)
  births <- c(1949.125, 1950.5, 1947.875)
  times <- 2020 + (0:23) / 8
  for (birth in births) {
    expect_identical(at(moved, birth, times), at(pattern_only, birth, times))
  }
})

test_that("`t_start` fixes where the nodes sit within the year", {
  # Nodes at the start of each quarter instead of the middle: the first column
  # is now read at 2020.0, not at 2020.125.
  starts <- variation_table(
    x_start = 70, t_start = 2020, time_scale = 1 / 4,
    recurring_log_variation = quarter_pattern)
  expect_identical(at(starts, 1949, 2020), 10)
  expect_identical(at(pattern_only, 1949.125, 2020.125), 10)
  expect_false(isTRUE(all.equal(at(starts, 1949, 2020.125), at(pattern_only, 1949, 2020.125))))
})

test_that("an age outside the table is read at the nearest age in it", {
  # Aged 60 and aged 90 at the node 2020.125, first column.
  expect_identical(at(pattern_only, 1960.125, 2020.125), 1)
  expect_identical(at(pattern_only, 1930.125, 2020.125), 100)
  # Just below the first age and just above the last.
  expect_identical(at(pattern_only, 1950.375, 2020.125), 1)
  expect_identical(at(pattern_only, 1947.875, 2020.125), 100)
})

# ---- the block -------------------------------------------------------------

test_that("the block replaces the nodes it covers", {
  # Born 1949.625, so aged exactly 71 at the block's first node, 2020.625.
  expect_identical(at(with_block, 1949.625, 2020.625), -10)
  # Aged 71.25 at its second node.
  expect_equal(at(with_block, 1949.625, 2020.875), 0.75 * -20 + 0.25 * -200)
})

test_that("nodes either side of the block come from the pattern, by position within the year", {
  # The node before the block is 2020.375, the second of the year: age 70.75.
  expect_equal(at(with_block, 1949.625, 2020.375), 0.25 * 2 + 0.75 * 20)
  # The node after it is 2021.125, the first of the year: age 71.5.
  expect_equal(at(with_block, 1949.625, 2021.125), 0.5 * 10 + 0.5 * 100)
  # And a node well away from the block, 2018.875, the fourth of its year: the
  # life is 69.25, below the table, so it reads the first age.
  expect_identical(at(with_block, 1949.625, 2018.875), 4)
})

test_that("interpolation runs from the block into the pattern with no special rule", {
  last_of_block <- 0.75 * -20 + 0.25 * -200
  next_of_pattern <- 0.5 * 10 + 0.5 * 100
  expect_equal(at(with_block, 1949.625, 2021), (last_of_block + next_of_pattern) / 2)

  before_block <- 0.25 * 2 + 0.75 * 20
  expect_equal(at(with_block, 1949.625, 2020.5), (before_block + -10) / 2)
})

test_that("away from the block, a table with a block is its pattern", {
  times <- c(2018 + (0:9) / 8, 2021.125 + (0:15) / 8)
  for (birth in c(1949.625, 1951, 1946.25)) {
    expect_identical(at(with_block, birth, times), at(pattern_only, birth, times))
  }
})

test_that("with no pattern, the variation is nil outside the block and runs linearly to nil", {
  expect_identical(at(block_only, 1949.625, 2020.625), -10)
  # Nil at the node before the block and at the node after it.
  expect_identical(at(block_only, 1949.625, 2020.375), 0)
  expect_identical(at(block_only, 1949.625, 2021.125), 0)
  # Half way in, half the first node's value; half way out, half the last's.
  expect_equal(at(block_only, 1949.625, 2020.5), -10 / 2)
  expect_equal(at(block_only, 1949.625, 2021), (0.75 * -20 + 0.25 * -200) / 2)
  # Nil beyond.
  expect_identical(at(block_only, 1949.625, c(1990, 2019.5, 2022, 2050)), rep(0, 4L))
})

# ---- against the annual table ----------------------------------------------

test_that("on an annual grid, inside the block, it is the mortality table's own interpolation", {
  # A `mortality_table` interpolates by cohort and period with the weight
  # between two ages fixed for life. At a step of a year a variation's weight
  # is the same at every node, so the two must agree.
  set.seed(42)
  values <- matrix(rnorm(8 * 6), nrow = 8L, ncol = 6L)
  annual <- variation_table(x_start = 60, t_start = 2015.5, time_scale = 1, log_variation = values)
  table <- mortality_table(x_start = 60, t_start = 2015.5, log_mu = values)

  # Inside the block's nodes only: beyond them a mortality table holds its edge
  # and a variation with no pattern goes to nil.
  births <- datey::datey(c(1940.3, 1950, 1951.77, 1958.01, 1962.5, 1930))
  times <- datey::datey(2015.5 + c(0, 0.37, 1, 2.5, 3.999, 4.25, 5))
  for (index in seq_along(births)) {
    .i <- list(birth = births[index])
    expect_equal(log_variation(annual, .i, times), log_mu(table, .i, times), tolerance = 1e-12)
  }
})

# ---- many individuals ------------------------------------------------------

test_that("births and times recycle against each other", {
  births <- c(1949.125, 1950.125, 1948.125)
  together <- log_variation(pattern_only, list(birth = datey::datey(births)),
                            datey::datey(2020.125))
  expect_identical(together, c(10, 1, 100))

  times <- c(2020.125, 2020.375, 2020.25)
  along <- at(pattern_only, 1949.125, times)
  expect_identical(along, vapply(times, function(t) at(pattern_only, 1949.125, t), numeric(1L)))
})

test_that("log_variation() needs a variation, a birth and valid times", {
  expect_error(log_variation(42, list(birth = datey::datey(1950)), datey::datey(2020)),
               "not implemented")
  expect_error(log_variation(mortality_const(log_mu = -4), list(birth = datey::datey(1950)),
                             datey::datey(2020)), "not implemented")
  expect_error(log_variation(pattern_only, list(age = 1), datey::datey(2020)), "birth")
  expect_error(log_variation(pattern_only, list(birth = datey::datey(1950)), 2020), "datey")
})
