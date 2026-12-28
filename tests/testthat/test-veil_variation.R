# LogMu mortality experience analysis and model fitting
#
# This file is licensed to you under the Apache Licence 2.0.
#
# Copyright (c) Tim Gordon

# Tests `vector_log_variation`: a variation table read over the time vector.
#
# THE ORACLE IS `log_variation()`, which `test-variation_table.R` holds to
# hand-worked values. The engine compiles the same lookup, so what is tested
# here is the plumbing: that the right table reaches the instruction with its
# block, its pattern and its grid intact, that birth stays in clicks, and that
# the lookup is made at the sample points the grid says.
#
# THE INTEGRAL IS REBUILT IN R FROM THE GRID'S DEFINITION: whole steps from the
# exposure's own start, each read at its midpoint, then whatever is left, read
# at its own midpoint. Every exposure below leaves an even number of clicks, so
# no midpoint needs rounding.

clicks_per_year <- 350640L

datey_clicks <- function(clicks) {
  structure(as.integer(clicks), class = class(datey::datey(2010)))
}

set.seed(7)
age_count <- 5L
monthly_pattern <- matrix(rnorm(age_count * 12L, sd = 0.2), nrow = age_count)
monthly_block <- matrix(rnorm(age_count * 9L, sd = 0.5), nrow = age_count)

# Mid-month nodes. The block runs from mid-March 2016 for nine months.
winter <- variation_table(
  x_start = 70, t_start = 2016 + 5 / 24, time_scale = 1 / 12,
  log_variation = monthly_block, recurring_log_variation = monthly_pattern)

# The first is inside the table's ages throughout, the second starts below
# them and the third ends above them. Exposures start off the grid and leave
# an even remainder at every permitted step.
birth_years <- c(1944.3, 1948.9, 1941.05)
start_clicks <- as.integer(round(c(2015.11, 2015.57, 2015) * clicks_per_year / 2) * 2)
end_clicks <- start_clicks + c(1200000L, 900002L, 1500004L)

cols <- list(
  birth     = datey::datey(birth_years),
  E2R_start = datey_clicks(start_clicks),
  E2R_end   = datey_clicks(end_clicks),
  E2R_died  = c(TRUE, TRUE, TRUE)
)

# The midpoint rule over one exposure, for any function of time in clicks.
midpoint_integral <- function(f, from, to, step) {
  whole <- (to - from) %/% step
  left <- (to - from) %% step
  stopifnot(left %% 2L == 0L)
  mids <- from + step * (seq_len(whole) - 1L) + step %/% 2L
  total <- sum(f(mids)) * step
  if (left > 0L) total <- total + f(from + whole * step + left %/% 2L) * left
  total / clicks_per_year
}

expected_integrals <- function(x, step, transform = identity) {
  vapply(seq_along(birth_years), function(i) {
    midpoint_integral(
      function(clicks) transform(log_variation(x, list(birth = cols$birth[i]), datey_clicks(clicks))),
      start_clicks[i], end_clicks[i], step)
  }, double(1L))
}

expected_at_death <- function(x) {
  vapply(seq_along(birth_years), function(i) {
    log_variation(x, list(birth = cols$birth[i]), datey_clicks(end_clicks[i]))
  }, double(1L))
}

integrate_node <- function(node, time_scale) {
  cpp_veil_integrate(node, cols, time_scale, NULL)
}

test_that("a variation table lowers to vector_log_variation over the time vector", {
  res <- integrate_node(it_obj(winter), month_scale)

  expect_true("vector_log_variation" %in% res$monikers)
  expect_true("integrate" %in% res$monikers)
  expect_false("vector_log_mu" %in% res$monikers)
  expect_false("vector_t" %in% res$monikers)
})

test_that("the value at death agrees with log_variation() on the same table", {
  res <- integrate_node(it_obj(winter), month_scale)
  expect_equal(res$died_value, expected_at_death(winter), tolerance = 1e-12)

  # The value at death does not depend on the step.
  expect_identical(integrate_node(it_obj(winter), quarter_scale)$died_value, res$died_value)
})

test_that("the integral is the midpoint rule over log_variation(), at every step", {
  for (step in c(year_scale, quarter_scale, month_scale, fine_scale)) {
    res <- integrate_node(it_obj(winter), step)
    expect_equal(res$integral, expected_integrals(winter, step), tolerance = 1e-12)
  }
})

test_that("the steps give different integrals, so the comparison above can tell them apart", {
  at_month <- integrate_node(it_obj(winter), month_scale)$integral
  at_quarter <- integrate_node(it_obj(winter), quarter_scale)$integral
  expect_true(all(abs(at_month - at_quarter) > 1e-6))
})

test_that("a table with only a block, and one with only a pattern, both cross intact", {
  block_only <- variation_table(
    x_start = 70, t_start = 2016 + 5 / 24, time_scale = 1 / 12, log_variation = monthly_block)
  pattern_only <- variation_table(
    x_start = 70, t_start = 2016 + 5 / 24, time_scale = 1 / 12,
    recurring_log_variation = monthly_pattern)

  for (x in list(block_only, pattern_only)) {
    res <- integrate_node(it_obj(x), month_scale)
    expect_equal(res$integral, expected_integrals(x, month_scale), tolerance = 1e-12)
    expect_equal(res$died_value, expected_at_death(x), tolerance = 1e-12)
  }

  # And they are three different things.
  expect_false(isTRUE(all.equal(expected_integrals(block_only, month_scale),
                                expected_integrals(winter, month_scale))))
  expect_false(isTRUE(all.equal(expected_integrals(pattern_only, month_scale),
                                expected_integrals(winter, month_scale))))
})

test_that("a quarterly and an annual grid cross with their own steps", {
  quarterly <- variation_table(
    x_start = 70, t_start = 2015.125, time_scale = 1 / 4,
    log_variation = matrix(rnorm(age_count * 7L), nrow = age_count),
    recurring_log_variation = matrix(rnorm(age_count * 4L), nrow = age_count))
  annual <- variation_table(
    x_start = 70, t_start = 2014.5, time_scale = 1,
    log_variation = matrix(rnorm(age_count * 3L), nrow = age_count),
    recurring_log_variation = matrix(rnorm(age_count), nrow = age_count))

  for (x in list(quarterly, annual)) {
    res <- integrate_node(it_obj(x), month_scale)
    expect_equal(res$integral, expected_integrals(x, month_scale), tolerance = 1e-12)
    expect_equal(res$died_value, expected_at_death(x), tolerance = 1e-12)
  }
})

test_that("a variation expression is spliced, so scaling and selection reach the engine", {
  damped <- variation(0.5 * winter)
  res <- integrate_node(damped$ast, month_scale)
  expect_equal(res$integral, 0.5 * expected_integrals(winter, month_scale), tolerance = 1e-12)
  expect_equal(res$died_value, 0.5 * expected_at_death(winter), tolerance = 1e-12)

  other <- variation_table(
    x_start = 70, t_start = 2016 + 1 / 24, time_scale = 1 / 12,
    recurring_log_variation = -monthly_pattern)
  chosen <- variation(if (.i$birth < 1945) winter else other)
  res <- integrate_node(chosen$ast, month_scale)
  earlier <- birth_years < 1945
  expect_equal(
    res$integral,
    ifelse(earlier, expected_integrals(winter, month_scale), expected_integrals(other, month_scale)),
    tolerance = 1e-12)
})

test_that("a variation on top of a mortality reaches the A/E as a sum in log mu", {
  # E is the integral of mu, so of exp(log mu + variation).
  base <- mortality_const(log_mu = -4)
  data <- exp_data(cols, exp_start = datey::datey(2015), exp_end = datey::datey(2020))
  result <- aev(data, mortality = base + winter, weight = 1, overdispersion = 1,
                time_scale_override = 1 / 12)

  expected <- sum(expected_integrals(winter, month_scale, function(v) exp(-4 + v)))
  expect_equal(result$E, expected, tolerance = 1e-12)

  # The same through an object made beforehand.
  combined <- mortality(base + winter)
  spelled <- aev(data, mortality = combined, weight = 1, overdispersion = 1, time_scale_override = 1 / 12)
  expect_identical(spelled$E, result$E)
})

test_that("a missing birth date is refused rather than read at the table's edge", {
  bad <- cols
  bad$birth[2L] <- NA
  expect_error(cpp_veil_integrate(it_obj(winter), bad, month_scale, NULL), "birth")
})
