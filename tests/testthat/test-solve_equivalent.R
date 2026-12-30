# LogMu mortality experience analysis and model fitting
#
# This file is licensed to you under the Apache Licence 2.0.
#
# Copyright (c) Tim Gordon

solve_test_data <- function() {
  val_data(
    list(
      birth = datey::datey(c(1950, 1955.25, 1960, 1985.7)),
      pension = c(12000, 8000, 15000, 5000),
      nra = c(65, 65, 62.5, 67)
    ),
    as_at = datey::datey(2025)
  )
}

pension_value <- function(mortality) {
  pv_metric(.i$pension * annuity(mortality, net_discount = 0.015))
}

mu_multiple <- function(s) mortality_gompertz(log_mu_0 = -3.8 + log(s))

test_that("solve_equivalent() recovers a scaling it was given", {
  data <- solve_test_data()
  for (truth in c(0.6, 1, 1.2345, 3)) {
    s <- solve_equivalent(data, pension_value, mu_multiple, mu_multiple(truth))
    expect_type(s, "double")
    expect_length(s, 1L)
    expect_equal(s, truth, tolerance = 1e-6)
  }
})

test_that("solve_equivalent() matches the present values to the tolerance", {
  data <- solve_test_data()
  target <- mortality_gompertz(log_mu_0 = -3.6, slope_x = 0.095)

  s <- solve_equivalent(data, pension_value, mu_multiple, target)
  matched <- pv(data, pension_value(mu_multiple(s)))
  wanted <- pv(data, pension_value(target))
  expect_lte(abs(log(matched / wanted)), 1e-8)

  loose <- solve_equivalent(data, pension_value, mu_multiple, target, pv_tolerance = 1e-3)
  expect_lte(abs(log(pv(data, pension_value(mu_multiple(loose))) / wanted)), 1e-3)
  expect_equal(loose, s, tolerance = 1e-2)
})

test_that("solve_equivalent() scales a base table before it is projected", {
  ages <- 0:70
  base <- base_table(x_start = 50, as_at = 2020, log_mu = -9.5 + 0.1 * (50 + ages))
  projection <- projection_table_q(
    x_start = 50, t_start = 2020,
    log_factor = matrix(-0.01 * rep(0:99, each = length(ages)), nrow = length(ages)))
  scaled_mortality <- function(s) q_scaled(base, s) + projection
  data <- solve_test_data()

  s <- solve_equivalent(data, pension_value, scaled_mortality, scaled_mortality(0.87))
  expect_equal(s, 0.87, tolerance = 1e-6)

  # With a deferred benefit and deaths ignored before it starts.
  deferred_value <- function(mortality) pv_metric(.i$pension * annuity(
    mortality, net_discount = 0, start_age = .i$nra,
    pre_start_mortality = minimal_mortality()))
  s <- solve_equivalent(data, deferred_value, scaled_mortality, scaled_mortality(1.31))
  expect_equal(s, 1.31, tolerance = 1e-6)
})

test_that("solve_equivalent() takes few trials and honours where it is told to start", {
  data <- solve_test_data()
  target <- mu_multiple(1.6)
  tried <- numeric(0)
  recording <- function(s) {
    tried <<- c(tried, s)
    mu_multiple(s)
  }

  s <- solve_equivalent(data, pension_value, recording, target)
  expect_equal(s, 1.6, tolerance = 1e-6)
  expect_identical(tried[1:2], c(1, 1.1))
  expect_lte(length(tried), 7L)

  tried <- numeric(0)
  solve_equivalent(data, pension_value, recording, target, start = 0.9)
  expect_identical(tried[1:2], c(1, 0.9))

  tried <- numeric(0)
  solve_equivalent(data, pension_value, recording, target, start = c(1.5, 1.7))
  expect_identical(tried[1:2], c(1.5, 1.7))

  # A start that is already the answer costs one trial.
  tried <- numeric(0)
  expect_identical(
    solve_equivalent(data, pension_value, recording, target, start = c(1.6, 2)), 1.6)
  expect_length(tried, 2L)
})

test_that("solve_equivalent() works whichever way the present value moves", {
  data <- solve_test_data()
  # Here a larger s is LIGHTER mortality, so the present value rises with s.
  lighter <- function(s) mortality_gompertz(log_mu_0 = -3.8 - log(s))
  expect_equal(
    solve_equivalent(data, pension_value, lighter, lighter(0.7)), 0.7, tolerance = 1e-6)
})

test_that("solve_equivalent() values only the individuals an include chooses", {
  data <- solve_test_data()
  target <- mortality_gompertz(log_mu_0 = -3.6, slope_x = 0.08)
  everyone <- solve_equivalent(data, pension_value, mu_multiple, target)
  larger <- solve_equivalent(data, pension_value, mu_multiple, target,
                             include = include(.i$pension > 10000))
  expect_false(isTRUE(all.equal(everyone, larger, tolerance = 1e-4)))

  chosen <- include(.i$pension > 10000)
  expect_lte(
    abs(log(pv(data, pension_value(mu_multiple(larger)), include = chosen) /
              pv(data, pension_value(target), include = chosen))),
    1e-8)
})

test_that("solve_equivalent() uses one step for both sides", {
  data <- solve_test_data()
  winter <- variation_table(
    x_start = 20,
    t_start = 2020 + 1 / 24,
    time_scale = 1 / 12,
    recurring_log_variation = matrix(0.1 * cos(2 * pi * (1:12 - 0.5) / 12), nrow = 1)
  )
  # The target declares a monthly scale and the scaled mortality a yearly one.
  target <- mu_multiple(1.25) + winter
  s <- solve_equivalent(data, pension_value, mu_multiple, target)
  expect_lte(
    abs(log(pv(data, pension_value(mu_multiple(s)), time_scale_override = 1 / 12) /
              pv(data, pension_value(target), time_scale_override = 1 / 12))),
    1e-8)
})

test_that("solve_equivalent() fails clearly when there is no answer to find", {
  data <- solve_test_data()
  target <- mu_multiple(1.6)

  expect_error(
    solve_equivalent(data, pension_value, function(s) mortality_gompertz(), target),
    "does not respond to the scaling")
  expect_error(
    solve_equivalent(data, pension_value, mu_multiple, target, max_iterations = 1),
    "No equivalent scaling was found in 1 trials")
  expect_error(
    solve_equivalent(data, function(mortality) pv_metric(-annuity(mortality, net_discount = 0)),
                     mu_multiple, target),
    "must be positive to be matched")
})

test_that("solve_equivalent() checks its arguments", {
  data <- solve_test_data()
  target <- mu_multiple(1.6)
  expect_error(
    solve_equivalent(data, pension_value(target), mu_multiple, target),
    "`pv_metric` must be a function")
  expect_error(
    solve_equivalent(data, pension_value, mu_multiple(1), target),
    "`scaled_mortality` must be a function")
  expect_error(
    solve_equivalent(data, pension_value, mu_multiple, 1.6),
    "`target_mortality` must be a `mortality`")
  expect_error(
    solve_equivalent(data, function(mortality) 1, mu_multiple, target),
    "`pv_metric` must return a `pv_metric`")
  expect_error(
    solve_equivalent(data, pension_value, function(s) s, target),
    "`scaled_mortality` must return a `mortality`")
  expect_error(solve_equivalent(data, pension_value, mu_multiple, target, start = 1),
               "`start` cannot be 1")
  expect_error(solve_equivalent(data, pension_value, mu_multiple, target, start = c(2, 2)),
               "must differ")
  expect_error(solve_equivalent(data, pension_value, mu_multiple, target, start = -1),
               "positive numbers")
  expect_error(solve_equivalent(data, pension_value, mu_multiple, target, pv_tolerance = 0),
               "`pv_tolerance`")
  expect_error(
    solve_equivalent(data, pension_value, mu_multiple, target, include = include_age(60, 70)),
    "must choose individuals")
})

test_that("solve_equivalent() refuses a later trial that declares a finer scale", {
  data <- solve_test_data()
  winter <- variation_table(
    x_start = 20,
    t_start = 2020 + 1 / 24,
    time_scale = 1 / 12,
    recurring_log_variation = matrix(0.1 * cos(2 * pi * (1:12 - 0.5) / 12), nrow = 1)
  )
  # Yearly at the two starting trials, 1 and 1.1, and monthly beyond them.
  shifting <- function(s) if (s > 1.15) mu_multiple(s) + winter else mu_multiple(s)
  target <- mu_multiple(1.4)

  expect_error(
    solve_equivalent(data, pension_value, shifting, target),
    "finer than the 1/4 year fixed")

  # An override sets the declared scales aside, so the search runs.
  s <- solve_equivalent(data, pension_value, shifting, target, time_scale_override = 0.25)
  expect_lte(
    abs(log(pv(data, pension_value(shifting(s)), time_scale_override = 0.25) /
              pv(data, pension_value(target), time_scale_override = 0.25))),
    1e-8)
})

test_that("solve_equivalent() keeps the scaling within `max_scaling`", {
  data <- solve_test_data()
  target <- mu_multiple(20)

  expect_error(
    solve_equivalent(data, pension_value, mu_multiple, target),
    "No equivalent scaling was found between 0.1 and 10. At a scaling of 10 .* above the target's")
  expect_equal(
    solve_equivalent(data, pension_value, mu_multiple, target, max_scaling = 30),
    20, tolerance = 1e-6)

  # The lower edge too, and it is reached in a few trials.
  trials <- 0L
  counted <- function(s) {
    trials <<- trials + 1L
    mu_multiple(s)
  }
  expect_error(
    solve_equivalent(data, pension_value, counted, mu_multiple(0.01)),
    "At a scaling of 0.1 .* below the target's")
  expect_lte(trials, 5L)

  # An answer at the edge itself is found.
  expect_equal(
    solve_equivalent(data, pension_value, mu_multiple, mu_multiple(10)),
    10, tolerance = 1e-6)

  expect_error(
    solve_equivalent(data, pension_value, mu_multiple, target, start = 11),
    "`start` must lie between 0.1 and 10")
  expect_error(
    solve_equivalent(data, pension_value, mu_multiple, target, start = c(0.05, 1)),
    "`start` must lie between 0.1 and 10")
  expect_equal(
    solve_equivalent(data, pension_value, mu_multiple, target, start = 15, max_scaling = 30),
    20, tolerance = 1e-6)
  expect_error(
    solve_equivalent(data, pension_value, mu_multiple, target, max_scaling = 1),
    "`max_scaling` must be a single number above 1")
})

test_that("solve_equivalent() stops when the present value changes direction", {
  data <- solve_test_data()
  # Mortality falls as s rises to exp(0.3) and rises after it, so the present
  # value turns there. The target is lighter than anything it reaches.
  turning <- function(s) mu_multiple(exp((log(s) - 0.3)^2))
  expect_error(
    solve_equivalent(data, pension_value, turning, mu_multiple(0.9)),
    "rises with the scaling in one place and falls in another")
})
