# LogMu mortality experience analysis and model fitting
#
# This file is licensed to you under the Apache Licence 2.0.
#
# Copyright (c) Tim Gordon

pv_test_data <- function() {
  val_data(
    list(
      birth = datey::datey(c(1950, 1955.25, 1960, 1985.7, 1890)),
      pension = c(12000, 8000, 15000, 5000, 100),
      nra = c(65, 65, 62.5, 67, 65)
    ),
    as_at = datey::datey(2025)
  )
}

flat <- mortality_const(log_mu = -3)
gompertz <- mortality_gompertz()

# The plain R route, which shares no integration code with the engine.
reference_total <- function(data, metric, ...) {
  sum(value(metric, data, as_at(data), ...))
}

test_that("pv() of a constant mortality is close to the closed form", {
  data <- pv_test_data()
  rate <- exp(-3) + 0.02
  years <- pmax(0, as.double((data$birth + datey::durationy(125)) - as_at(data)))
  exact <- sum(data$pension * (1 - exp(-rate * years)) / rate)

  total <- pv(data, pv_metric(.i$pension * annuity(flat, net_discount = 0.02)))
  expect_type(total, "double")
  expect_length(total, 1L)
  expect_equal(total, exact, tolerance = 1e-4)
  # Approximate, and known to be: quarterly steps understate.
  expect_lt(total, exact)
})

test_that("pv() agrees with value() for an annuity in payment", {
  data <- pv_test_data()
  metric <- pv_metric(.i$pension * annuity(gompertz, net_discount = 0.015))
  expect_equal(pv(data, metric), reference_total(data, metric), tolerance = 1e-12)
})

test_that("pv() agrees with value() for a deferred annuity", {
  data <- pv_test_data()

  ignoring_deaths <- pv_metric(.i$pension * annuity(
    gompertz, net_discount = 0.01, start_age = .i$nra,
    pre_start_mortality = minimal_mortality()))
  expect_equal(pv(data, ignoring_deaths), reference_total(data, ignoring_deaths),
               tolerance = 1e-12)

  # A pre-start mortality that is not constant takes a pass of its own.
  with_deaths <- pv_metric(.i$pension * annuity(
    gompertz, net_discount = 0.01, start_age = .i$nra, pre_start_mortality = gompertz))
  expect_equal(pv(data, with_deaths), reference_total(data, with_deaths), tolerance = 1e-12)

  # Deaths before the start can only lower the value.
  expect_lt(pv(data, with_deaths), pv(data, ignoring_deaths))
})

test_that("pv() adds and subtracts terms", {
  data <- pv_test_data()
  member <- pv_metric(.i$pension * annuity(gompertz, net_discount = 0.01))
  other <- pv_metric(annuity(flat, net_discount = 0))
  combined <- pv_metric(
    .i$pension * annuity(gompertz, net_discount = 0.01) - 0.5 * annuity(flat, net_discount = 0))
  expect_equal(pv(data, combined), pv(data, member) - 0.5 * pv(data, other), tolerance = 1e-13)
})

test_that("pv() gives nothing to someone past the maximum age or the end of the mortality", {
  data <- pv_test_data()
  metric <- pv_metric(.i$pension * annuity(gompertz, net_discount = 0.01))
  without_oldest <- val_data(
    lapply(as.list(data), function(column) column[1:4]), as_at = as_at(data))
  expect_identical(pv(data, metric), pv(without_oldest, metric))

  # Nobody at all to value.
  all_old <- val_data(list(birth = datey::datey(c(1880, 1890))), as_at = datey::datey(2025))
  expect_identical(pv(all_old, annuity(flat, net_discount = 0)), 0)

  # A table ends at its last age, which here comes before `max_age`.
  table <- mortality_table(
    x_start = 60, t_start = 2020, log_mu = matrix(-3, nrow = 30, ncol = 80))
  one <- val_data(list(birth = datey::datey(1950)), as_at = datey::datey(2025))
  years <- as.double(terminal(table, list(birth = datey::datey(1950))) - datey::datey(2025))
  expect_equal(
    pv(one, annuity(table, net_discount = 0)),
    (1 - exp(-exp(-3) * years)) / exp(-3),
    tolerance = 1e-4)
})

test_that("pv() values only the individuals an include chooses", {
  data <- pv_test_data()
  metric <- pv_metric(.i$pension * annuity(gompertz, net_discount = 0.01))
  chosen <- pv(data, metric, include = include(.i$pension > 6000))
  expect_equal(
    chosen,
    sum(value(metric, data, as_at(data))[data$pension > 6000]),
    tolerance = 1e-12)
  expect_lt(chosen, pv(data, metric))

  expect_error(pv(data, metric, include = include_age(60, 70)), "must choose individuals")
  expect_error(pv(data, metric, include = include_period(2025, 2030)),
               "must choose individuals")
})

test_that("pv() chooses its step as aev() does", {
  data <- pv_test_data()
  metric <- pv_metric(.i$pension * annuity(gompertz, net_discount = 0.01))

  quarterly <- pv(data, metric)
  expect_identical(pv(data, metric, time_scale = 0.25), quarterly)
  expect_identical(pv(data, metric, settings = settings(time_scale = 0.25)), quarterly)

  monthly <- pv(data, metric, time_scale_override = 1 / 12)
  expect_false(identical(monthly, quarterly))
  expect_equal(monthly, reference_total(data, metric, time_scale = 1 / 12), tolerance = 1e-12)
  expect_equal(monthly, quarterly, tolerance = 1e-3)

  # A mortality that declares a finer scale is integrated on it.
  winter <- variation_table(
    x_start = 20,
    t_start = 2020 + 1 / 24,
    time_scale = 1 / 12,
    recurring_log_variation = matrix(0.1 * cos(2 * pi * (1:12 - 0.5) / 12), nrow = 1)
  )
  seasonal <- pv_metric(.i$pension * annuity(gompertz + winter, net_discount = 0.01))
  expect_identical(pv(data, seasonal), pv(data, seasonal, time_scale_override = 1 / 12))
})

test_that("pv() does not depend on the number of threads", {
  count <- 25000L
  data <- val_data(
    list(
      birth = datey::datey(seq(1930, 1990, length.out = count)),
      pension = seq(1000, 30000, length.out = count)
    ),
    as_at = datey::datey(2025)
  )
  metric <- pv_metric(.i$pension * annuity(gompertz, net_discount = 0.01))
  expect_identical(pv(data, metric, threads = 1L), pv(data, metric, threads = 4L))
})

test_that("pv() checks its arguments", {
  data <- pv_test_data()
  metric <- pv_metric(.i$pension * annuity(flat, net_discount = 0.02))
  expect_error(pv(list(birth = datey::datey(1950)), metric), "val_data")
  expect_error(pv(data, flat), "must be a `pv_metric`")
  expect_error(
    pv(data, function(mortality) metric),
    "this is a function")
  expect_error(pv(data, metric, time_scale = 0.25, time_scale_override = 0.25), "not both")
  expect_error(pv(data, pv_metric(.i$absent * annuity(flat, net_discount = 0))))
})

test_that("someone who outlives the pre-start mortality before the start age is worth nothing", {
  # The pre-start table ends at 60 and payments start at 65, so under it nobody
  # reaches the start.
  early <- mortality_table(
    x_start = 30, t_start = 2020, log_mu = matrix(-4, nrow = 30, ncol = 60))
  data <- val_data(
    list(birth = datey::datey(c(1975, 1955)), pension = c(1000, 1000)),
    as_at = datey::datey(2025)
  )
  metric <- pv_metric(.i$pension * annuity(
    flat, net_discount = 0.01, start_age = 65, pre_start_mortality = early))

  # Born 1975 is 50: worth nothing. Born 1955 is 70 and already in payment.
  values <- value(metric, data, as_at(data))
  expect_identical(values[[1L]], 0)
  expect_gt(values[[2L]], 0)
  expect_equal(pv(data, metric), values[[2L]], tolerance = 1e-12)
})

test_that("pv() multiplies each row by its count", {
  columns <- list(
    birth = datey::datey(c(1950, 1958.4, 1975)),
    pension = c(12000, 8000, 5000),
    nra = c(65, 65, 67)
  )
  count <- c(1, 3, 2.5)
  single <- val_data(columns, as_at = datey::datey(2025))
  grouped <- val_data(c(columns, list(count = count)), as_at = datey::datey(2025))

  in_payment <- pv_metric(.i$pension * annuity(gompertz, net_discount = 0.02))
  deferred <- pv_metric(
    .i$pension * annuity(gompertz, net_discount = 0.02, start_age = .i$nra,
                         pre_start_mortality = gompertz) -
      100 * annuity(flat, net_discount = 0.02))

  for (metric in list(in_payment, deferred)) {
    each <- value(metric, single, as_at(single))
    expect_false(isTRUE(all.equal(pv(grouped, metric), pv(single, metric))))
    expect_equal(pv(grouped, metric), sum(count * each), tolerance = 1e-12)
    # `value()` applies the count too.
    expect_equal(value(metric, grouped, as_at(grouped)), count * each, tolerance = 1e-12)
  }

  # The search sees the same totals.
  scaled <- function(s) mortality_gompertz(log_mu_0 = -3.8 + log(s))
  metric_of <- function(mortality) pv_metric(.i$pension * annuity(mortality, net_discount = 0.02))
  s <- solve_equivalent(grouped, metric_of, scaled, mortality_gompertz(log_mu_0 = -3.6, slope_x = 0.09))
  expect_lte(
    abs(log(pv(grouped, metric_of(scaled(s))) /
              pv(grouped, metric_of(mortality_gompertz(log_mu_0 = -3.6, slope_x = 0.09))))),
    1e-8)
  expect_false(isTRUE(all.equal(
    s,
    solve_equivalent(single, metric_of, scaled, mortality_gompertz(log_mu_0 = -3.6, slope_x = 0.09)),
    tolerance = 1e-6)))
})
