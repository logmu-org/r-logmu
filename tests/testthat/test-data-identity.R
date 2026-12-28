# LogMu mortality experience analysis and model fitting
#
# This file is licensed to you under the Apache Licence 2.0.
#
# Copyright (c) Tim Gordon

# Tests the optional `identity` column of an `exp_data` and a `val_data`.

# One row for each element of `identity`.
records <- function(identity, start, end, died = FALSE, birth = 1950, ...) {
  n <- length(identity)
  data <- list(
    birth = datey::datey(rep_len(birth, n)), E2R_start = datey::datey(rep_len(start, n)),
    E2R_end = datey::datey(rep_len(end, n)), E2R_died = rep_len(died, n), ...
  )
  data$identity <- identity
  data
}

build <- function(...) {
  exp_data(records(...), exp_start = datey::datey(2010), exp_end = datey::datey(2020))
}

value <- function(identity) {
  val_data(list(birth = rep(datey::datey(1950), length(identity)), identity = identity), as_at = datey::datey(2020))
}

test_that("a person may have several records that do not overlap", {
  # The second starts exactly as the first ends, and the rows are not in order.
  data <- build(c("a", "b", "a", "a"), c(2014, 2010, 2012, 2017), c(2016, 2020, 2014, 2019))
  expect_identical(nrow(data), 4L)
  expect_identical(data$identity, c("a", "b", "a", "a"))
})

test_that("E2Rs that overlap are an error that gives the rows in pairs", {
  expect_error(
    build(c("a", "b", "a"), c(2010, 2010, 2013), c(2014, 2020, 2016)),
    "cannot have E2Rs that overlap: see rows 1 and 3.", fixed = TRUE
  )
  # The smallest overlap there is: one click.
  click <- 1 / 350640
  expect_error(build(c("a", "a"), c(2010, 2014 - click), c(2014, 2016)), "overlap: see rows 1 and 2.", fixed = TRUE)

  # The third is clear of the second but not of the first.
  expect_error(
    build(c("a", "a", "a"), c(2010, 2011, 2014), c(2018, 2012, 2015)),
    "see rows 1 and 2, rows 1 and 3.", fixed = TRUE
  )
  # Exact copies.
  expect_error(build(rep(c("a", "b", "c", "d", "e"), 2), 2010, 2015),
               "see rows 1 and 6, rows 2 and 7, rows 3 and 8, and 2 more pairs.", fixed = TRUE)
})

test_that("an overlap outside the experience period does not matter", {
  expect_identical(nrow(build(c("a", "a"), c(2000, 2005), c(2009, 2015))), 1L)
  expect_identical(nrow(build(c("a", "a"), c(2000, 2012), c(2012, 2025))), 2L)
  expect_error(build(c("a", "a"), c(2000, 2005), c(2011, 2015)), "overlap")
})

test_that("an E2R after the person died is an error, even if they died before the period", {
  expect_error(
    build(c("a", "b", "a"), c(2015, 2010, 2010), c(2018, 2020, 2013), c(FALSE, FALSE, TRUE)),
    "after the person died: see rows 1 and 3.", fixed = TRUE
  )
  expect_error(
    build(c("a", "a"), c(2000, 2012), c(2005, 2015), c(TRUE, FALSE)),
    "after the person died: see rows 1 and 2.", fixed = TRUE
  )
  # Earlier records, and a death after the period, are as they should be.
  expect_identical(nrow(build(c("a", "a"), c(2010, 2014), c(2012, 2016), c(FALSE, TRUE))), 2L)
  expect_identical(nrow(build(c("a", "a"), c(2010, 2014), c(2012, 2025), c(FALSE, TRUE))), 2L)
})

test_that("records of one person must agree about birth", {
  expect_error(
    build(c("a", "b", "a"), c(2010, 2010, 2014), c(2012, 2020, 2016), birth = c(1950, 1940, 1951)),
    "must have the same `birth`: see rows 1 and 3.", fixed = TRUE
  )
})

test_that("valuation data has one record for each person", {
  expect_identical(nrow(value(c("a", "b", "c"))), 3L)
  expect_error(value(c("a", "b", "a")), "more than one record with the same `identity`: see rows 1 and 3.", fixed = TRUE)
})

test_that("identity may be of any type that can name a person", {
  who <- category_domain(labels = c("x", "y", "z"))
  for (identity in list(c(1, 2, 1), c(1L, 2L, 1L), c("x", "y", "x"), factor(c("x", "y", "x")),
                        encode(c("x", "y", "x"), who))) {
    expect_error(value(identity), "see rows 1 and 3.", fixed = TRUE)
    expect_identical(nrow(value(identity[1:2])), 2L)
  }
  for (identity in list(c(TRUE, FALSE), as.Date(c("2020-01-01", "2020-01-02")), datey::datey(c(1950, 1951)))) {
    expect_error(value(identity), "must be numbers, text, a factor or an encoded category")
  }
})

test_that("a naxp can be an identity", {
  skip_if_not_installed("naxp")
  postcodes <- naxp::naxp_standard("uk-postcode")
  expect_error(value(encode(c("SW1A 1AA", "M1 1AE", "SW1A1AA"), postcodes)), "see rows 1 and 3.", fixed = TRUE)
  expect_error(value(encode(c("SW1A 1AA", "junk"), postcodes)), "missing or invalid values: see row 2.", fixed = TRUE)
})

test_that("a missing identity is an error", {
  for (identity in list(c(1, NA, 3), c(1, Inf, 3), c(1L, NA, 3L), c("a", NA, "c"), c("a", " ", "c"),
                        factor(c("a", NA, "c")), encode(c("a", NA, "c"), category_domain(labels = c("a", "c"))))) {
    expect_error(value(identity), "missing or invalid values: see row 2.", fixed = TRUE)
  }
})

test_that("count must be 1 with an identity, and rows are counted as supplied", {
  expect_identical(nrow(build(c("a", "b"), 2010, 2015, count = c(1, 1))), 2L)
  expect_error(build(c("a", "b"), 2010, 2015, count = c(1, 2)), "`count` must be 1 .*: see row 2\\.")
  # Row 1 is dropped, having a count of nil.
  expect_error(build(c("a", "b", "b"), 2010, 2015, count = c(0, 1, 1)), "see rows 2 and 3.", fixed = TRUE)
  expect_error(
    val_data(list(birth = rep(datey::datey(1950), 3), count = c(0, 1, 1), identity = c("a", "b", "b")),
             as_at = datey::datey(2020)),
    "see rows 2 and 3.", fixed = TRUE
  )
})

test_that("assigning a column checks identity again", {
  data <- build(c("a", "b"), 2010, 2015)
  expect_error(data$identity <- c("a", "a"), "overlap")
  expect_error(data$count <- c(1, 3), "`count` must be 1")
  data$identity <- c("c", "d")
  expect_identical(data$identity, c("c", "d"))

  data <- build(c("a", "a"), c(2010, 2014), c(2012, 2016))
  expect_error(data$E2R_end <- datey::datey(c(2015, 2016)), "overlap")
  expect_error(data$birth <- datey::datey(c(1950, 1951)), "same `birth`")
})

test_that("the case of identity matters, and uid is an ordinary name", {
  data <- records(c("a", "b"), 2010, 2015)
  names(data)[names(data) == "identity"] <- "Identity"
  expect_error(exp_data(data, exp_start = datey::datey(2010), exp_end = datey::datey(2020)), "the case is wrong")
  expect_identical(nrow(build(c("a", "b"), 2010, 2015, uid = c(1, 1), UID = c(1, 1))), 2L)
})

test_that("somebody whose records meet at the date of a valuation is in it once", {
  data <- build(c("a", "a", "b"), c(2010, 2014, 2010), c(2014, 2018, 2014), pension = c(1, 2, 3))
  valuation <- val_from_exp_data(data, as_at = datey::datey(2014))
  expect_identical(valuation$identity, c("a", "b"))
  expect_identical(valuation$pension, c(2, 3))
})

test_that("the check agrees with comparing every pair", {
  set.seed(20261217)
  for (trial in 1:200) {
    n <- 8L
    identity <- sample(4L, n, replace = TRUE)
    start <- 2008 + sample(0:11, n, replace = TRUE)
    end <- start + sample(1:4, n, replace = TRUE)
    from <- pmax(start, 2010)
    to <- pmin(end, 2020)
    pairs <- outer(seq_len(n), seq_len(n), function(i, j) {
      i < j & identity[i] == identity[j] & pmax(from[i], from[j]) < pmin(to[i], to[j])
    })
    result <- tryCatch(build(identity, start, end), error = conditionMessage)
    if (any(pairs)) {
      expect_match(result, "overlap")
    } else {
      expect_s3_class(result, "exp_data")
    }
  }
})
