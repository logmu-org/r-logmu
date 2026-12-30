# LogMu mortality experience analysis and model fitting
#
# This file is licensed to you under the Apache Licence 2.0.
#
# Copyright (c) Tim Gordon

# The engine's running integral, `accumulate`, reached the way present values
# reach it: as the log mu of an exposure nobody dies in, so that E is the
# integral of exp(-accumulate(...)).

year_clicks_for_test <- as.integer(unclass(datey::durationy(1)))

accumulate_columns <- function(years, died = FALSE) {
  count <- length(years)
  list(
    birth = datey::datey(rep(1950, count)),
    E2R_start = datey::datey(rep(2025, count)),
    E2R_end = datey::datey(2025 + years),
    E2R_died = rep(died, count)
  )
}

# E for each record when log mu is -accumulate(exp(log_mu) + delta).
accumulated_annuity <- function(log_mu, delta, years, clicks) {
  hazard <- it_call("+", list(
    it_call("exp", list(it_obj(mortality_const(log_mu = log_mu)))),
    it_lit(delta)
  ))
  run <- cpp_veil_run(
    list(list(
      mortality = it_call("-", list(it_call("accumulate", list(hazard)))),
      overdispersion = 1
    )),
    accumulate_columns(years),
    clicks,
    TRUE,
    1L
  )
  run$results[[1L]]
}

exact_annuity <- function(rate, years) (1 - exp(-rate * years)) / rate

test_that("accumulate of a constant is that constant times the time elapsed", {
  # With mu + delta = 0 there is nothing to accumulate, so the integrand is 1
  # throughout and the integral is the length of the exposure. A constant is
  # not time-varying on its own, so this is also the case that shows
  # accumulate is treated as a time vector whatever its argument.
  years <- c(30, 12.4321, 0.1)
  result <- accumulated_annuity(-50, 0, years, year_clicks_for_test %/% 4L)
  # The exposure as the data holds it, a datey being a whole number of clicks.
  columns <- accumulate_columns(years)
  held <- as.double(columns$E2R_end - columns$E2R_start)
  expect_equal(result$contributions$E, held, tolerance = 1e-13)
  expect_identical(result$A, 0)
})

test_that("accumulate gives the annuity of a constant hazard to the midpoint rule's order", {
  rate <- exp(-3) + 0.02
  years <- c(30, 12.4321, 5)
  exact <- exact_annuity(rate, years)

  error_at <- function(clicks) {
    accumulated_annuity(-3, 0.02, years, clicks)$contributions$E / exact - 1
  }
  yearly <- error_at(year_clicks_for_test)
  quarterly <- error_at(year_clicks_for_test %/% 4L)

  # The midpoint rule with a constant hazard c understates each step's
  # integral by a proportion of (c dt)^2 / 24.
  expect_equal(yearly[[1L]], -rate^2 / 24, tolerance = 0.02)
  expect_equal(quarterly[[1L]], -(rate / 4)^2 / 24, tolerance = 0.02)
  expect_true(all(abs(quarterly) < abs(yearly) / 10))
})

test_that("accumulate allows for a final interval shorter than the step", {
  # 2.5 years on a yearly step: two full intervals and a half one. Worked by
  # hand from the rule: all of each interval before the sample point, and half
  # of the one the sample point is the middle of.
  rate <- 0.3
  result <- accumulated_annuity(log(rate), 0, 2.5, year_clicks_for_test)
  by_hand <- exp(-rate * 0.5) + exp(-rate * 1.5) + 0.5 * exp(-rate * 2.25)
  expect_equal(result$contributions$E, by_hand, tolerance = 1e-12)
})

test_that("the total of accumulate is the sum of the records and does not depend on threads", {
  years <- seq(0.5, 40, length.out = 257)
  hazard <- it_call("+", list(
    it_call("exp", list(it_obj(mortality_const(log_mu = -3.5)))),
    it_lit(0.01)
  ))
  specs <- list(list(
    mortality = it_call("-", list(it_call("accumulate", list(hazard)))),
    overdispersion = 1
  ))
  one <- cpp_veil_run(specs, accumulate_columns(years), year_clicks_for_test %/% 4L, TRUE, 1L)
  four <- cpp_veil_run(specs, accumulate_columns(years), year_clicks_for_test %/% 4L, FALSE, 4L)
  expect_equal(one$results[[1L]]$E, sum(one$results[[1L]]$contributions$E), tolerance = 1e-13)
  expect_identical(four$results[[1L]]$E, one$results[[1L]]$E)
})

test_that("a user cannot write accumulate", {
  expect_error(mortality(accumulate(.t - .b)))
  expect_error(variable(acc(.i$pension)))
})
