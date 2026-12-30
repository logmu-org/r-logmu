# LogMu mortality experience analysis and model fitting
#
# This file is licensed to you under the Apache Licence 2.0.
#
# Copyright (c) Tim Gordon

flat <- mortality_const(log_mu = -3)
other <- mortality_const(log_mu = -2.5)

test_that("annuity() is a pv_metric of one term with an amount of 1", {
  a <- annuity(flat, net_discount = 0.02)
  expect_true(is_pv_metric(a))
  expect_false(is_pv_metric(flat))
  expect_length(a$terms, 1L)
  term <- a$terms[[1L]]
  expect_identical(term$sign, 1)
  expect_null(term$coefficient)
  expect_identical(term$annuity$mortality, flat)
  expect_identical(term$annuity$net_discount, 0.02)
  expect_null(term$annuity$start_age)
  expect_null(term$annuity$pre_start_mortality)
  expect_identical(term$annuity$max_age, 125)
})

test_that("annuity() checks its arguments", {
  expect_error(annuity(net_discount = 0), "`mortality` must be a `mortality`")
  expect_error(annuity(1, net_discount = 0), "`mortality` must be a `mortality`")
  expect_error(annuity(flat), "`net_discount` is required")
  expect_error(annuity(flat, net_discount = c(0, 1)), "single finite number")
  expect_error(annuity(flat, net_discount = NA_real_), "single finite number")
  expect_error(annuity(flat, net_discount = 0, max_age = 0), "`max_age`")
  expect_error(annuity(flat, net_discount = 0, start_age = 65),
               "`pre_start_mortality` is required")
  expect_error(annuity(flat, net_discount = 0, pre_start_mortality = flat),
               "without a `start_age`")
  expect_error(annuity(flat, net_discount = 0, start_age = 65, pre_start_mortality = 1),
               "`pre_start_mortality` must be a `mortality`")
  expect_error(
    annuity(flat, net_discount = 0, start_age = .t - .b, pre_start_mortality = flat),
    "must not depend on time")
})

test_that("annuity() takes a start age as a number, a field or a name holding NULL", {
  by_number <- annuity(flat, 0, start_age = 65, pre_start_mortality = other)
  expect_identical(by_number$terms[[1L]]$annuity$start_age$value, 65)

  by_field <- annuity(flat, 0, start_age = .i$nra, pre_start_mortality = other)
  expect_identical(by_field$terms[[1L]]$annuity$start_age$name, "nra")

  none <- NULL
  expect_null(annuity(flat, 0, start_age = none)$terms[[1L]]$annuity$start_age)
})

test_that("pv_metric() reads an amount times an annuity", {
  metric <- pv_metric(.i$pension * annuity(flat, net_discount = 0.02))
  expect_true(is_pv_metric(metric))
  expect_length(metric$terms, 1L)
  expect_identical(it_deparse(metric$terms[[1L]]$coefficient), ".i$pension")

  # Either order, and through brackets.
  reversed <- pv_metric((annuity(flat, net_discount = 0.02)) * .i$pension)
  expect_identical(reversed$terms, metric$terms)
})

test_that("pv_metric() reads sums, differences, multiples and quotients", {
  metric <- pv_metric(
    .i$pension * annuity(flat, net_discount = 0) -
      0.5 * (.i$pension * annuity(other, net_discount = 0) + annuity(flat, net_discount = 0.01)) / 2
  )
  expect_length(metric$terms, 3L)
  expect_identical(vapply(metric$terms, function(term) term$sign, numeric(1L)), c(1, -1, -1))
  expect_identical(metric$terms[[2L]]$annuity$mortality, other)

  # Worth what its parts are worth.
  .i <- list(birth = datey::datey(1950), pension = 100)
  .t <- datey::datey(2025)
  part <- function(mortality, net_discount) {
    value(annuity(mortality, net_discount = net_discount), .i, .t)
  }
  expect_equal(
    value(metric, .i, .t),
    100 * part(flat, 0) - 0.5 * (100 * part(other, 0) + part(flat, 0.01)) / 2,
    tolerance = 1e-13)

  expect_identical(pv_metric(-annuity(flat, net_discount = 0))$terms[[1L]]$sign, -1)
})

test_that("pv_metric() takes metrics built earlier and a mortality from a closure", {
  earlier <- annuity(flat, net_discount = 0.02)
  expect_identical(pv_metric(earlier)$terms, earlier$terms)
  expect_identical(
    pv_metric(.i$pension * earlier)$terms,
    pv_metric(.i$pension * annuity(flat, net_discount = 0.02))$terms)

  pension_value <- function(mortality) {
    pv_metric(.i$pension * annuity(mortality, net_discount = 0.02))
  }
  expect_identical(pension_value(other)$terms[[1L]]$annuity$mortality, other)
})

test_that("pv_metric() refuses what is not a sum of amounts times annuities", {
  expect_error(pv_metric(.i$pension), "must be an amount times an `annuity\\(\\)`")
  expect_error(pv_metric(3), "must be an amount times an `annuity\\(\\)`")
  expect_error(pv_metric(.i$pension + annuity(flat, net_discount = 0)),
               "cannot be added to or taken from")
  expect_error(pv_metric(annuity(flat, net_discount = 0) * annuity(other, net_discount = 0)),
               "cannot multiply one `annuity\\(\\)` by another")
  expect_error(pv_metric(.i$pension / annuity(flat, net_discount = 0)),
               "cannot divide by an `annuity\\(\\)`")
  expect_error(pv_metric(exp(.i$pension * annuity(flat, net_discount = 0))),
               "must be an amount times an `annuity\\(\\)`")
  expect_error(pv_metric((.t - .b) * annuity(flat, net_discount = 0)),
               "must not depend on time")
})

test_that("minimal_mortality() is a mortality under which survival is exactly 1", {
  minimal <- minimal_mortality()
  expect_true(is_mortality(minimal))
  expect_identical(name(minimal), "minimal")
  mu <- exp(log_mu(minimal, list(birth = datey::datey(1950)), datey::datey(2025)))
  expect_gt(mu, 0)
  expect_identical(exp(-mu * 3000), 1)
})

test_that("value() of an annuity on a constant mortality is close to the closed form", {
  rate <- exp(-3) + 0.02
  .i <- list(birth = datey::datey(c(1950, 1962.5)))
  years <- c(50, 62.5)
  exact <- (1 - exp(-rate * years)) / rate
  metric <- annuity(flat, net_discount = 0.02)

  quarterly <- value(metric, .i, datey::datey(2025))
  expect_equal(quarterly, exact, tolerance = 1e-4)
  # Not exact: the midpoint rule understates by about (rate dt)^2 / 24.
  expect_true(all(quarterly < exact))

  monthly <- value(metric, .i, datey::datey(2025), time_scale = 1 / 12)
  expect_true(all(abs(monthly - exact) < abs(quarterly - exact) / 5))
})

test_that("value() allows for the time before the start age", {
  .i <- list(birth = datey::datey(c(1970, 1950)), nra = c(65, 65))
  .t <- datey::datey(2025)
  immediate <- annuity(flat, net_discount = 0.02, max_age = 100)
  deferred <- annuity(flat, net_discount = 0.02, start_age = .i$nra,
                      pre_start_mortality = other, max_age = 100)

  # Born 1970: ten years to wait at exp(-2.5) + 0.02, then 35 years of payment,
  # which under a constant mortality is worth what it is to someone 65 today.
  # Born 1950: already past 65, so nothing to wait for.
  waiting <- exp(-(exp(-2.5) + 0.02) * 10)
  from_65 <- value(immediate, list(birth = datey::datey(1960)), .t)
  expect_equal(
    value(deferred, .i, .t),
    c(waiting * from_65, value(immediate, list(birth = datey::datey(1950)), .t)),
    tolerance = 1e-13)

  # Minimal mortality before the start leaves discounting alone.
  ignored <- annuity(flat, net_discount = 0.02, start_age = 65,
                     pre_start_mortality = minimal_mortality(), max_age = 100)
  expect_equal(value(ignored, .i, .t)[[1L]], exp(-0.02 * 10) * from_65, tolerance = 1e-13)
})

test_that("value() is zero past the maximum age and needs a valuation date", {
  metric <- annuity(flat, net_discount = 0)
  expect_identical(value(metric, list(birth = datey::datey(1890)), datey::datey(2025)), 0)
  expect_error(value(metric, list(birth = datey::datey(1950))), "valuation date")
  expect_error(value(metric, list(pension = 1), datey::datey(2025)), "birth")
})

test_that("a start age that is missing is an error naming the rows", {
  metric <- annuity(flat, 0, start_age = .i$nra, pre_start_mortality = other)
  .i <- list(birth = datey::datey(c(1970, 1950)), nra = c(65, NA))
  expect_error(value(metric, .i, datey::datey(2025)), "`start_age` is missing for row 2")
})

test_that("a pv_metric prints its terms", {
  metric <- pv_metric(
    .i$pension * annuity(flat, net_discount = 0.02, start_age = 65,
                         pre_start_mortality = minimal_mortality()))
  printed <- capture.output(print(metric))
  expect_match(printed[[1L]], "<pv_metric> 1 term", fixed = TRUE)
  expect_match(printed[[2L]], "start_age = 65, pre_start_mortality = minimal", fixed = TRUE)
})

test_that("value() takes its step as pv() does", {
  winter <- variation_table(
    x_start = 20,
    t_start = 2020 + 1 / 24,
    time_scale = 1 / 12,
    recurring_log_variation = matrix(0.1 * cos(2 * pi * (1:12 - 0.5) / 12), nrow = 1)
  )
  metric <- pv_metric(.i$pension * annuity(mortality_gompertz() + winter, net_discount = 0.01))
  .i <- list(birth = datey::datey(c(1950, 1961.3)), pension = c(100, 250))
  as_at <- datey::datey(2025)

  # `time_scale` is the coarsest step allowed: the monthly scale still wins.
  monthly <- value(metric, .i, as_at, time_scale_override = 1 / 12)
  expect_identical(value(metric, .i, as_at), monthly)
  expect_identical(value(metric, .i, as_at, time_scale = 0.25), monthly)

  # `time_scale_override` is the step itself.
  expect_false(identical(value(metric, .i, as_at, time_scale_override = 0.25), monthly))

  expect_error(
    value(metric, .i, as_at, time_scale = 0.25, time_scale_override = 0.25),
    "not both")
})
