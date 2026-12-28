# LogMu mortality experience analysis and model fitting
#
# This file is licensed to you under the Apache Licence 2.0.
#
# Copyright (c) Tim Gordon

# Declared time scales and the step an analysis runs at.
#
# THE ORACLE FOR THE STEP IS `time_scale_override`, which runs at exactly the
# step given. The mortality below carries a monthly pattern with real size, so
# the four permitted steps give four different E, and "which step did this run
# at" is answered by which of the four it matches identically.

year <- datey::durationy(1)
quarter <- datey::durationy(1 / 4)
month <- datey::durationy(1 / 12)
fifth <- datey::durationy(1 / 60)

set.seed(11)
monthly <- variation_table(
  x_start = 60, t_start = 2015 + 1 / 24, time_scale = 1 / 12,
  recurring_log_variation = matrix(rnorm(36L, sd = 0.3), nrow = 3L), name = "monthly")
quarterly <- variation_table(
  x_start = 60, t_start = 2015.125, time_scale = 1 / 4,
  recurring_log_variation = matrix(rnorm(12L, sd = 0.3), nrow = 3L), name = "quarterly")
ageing <- mortality(-10 + 0.1 * .x)
seasonal <- ageing + monthly

data <- exp_data(
  list(
    birth     = datey::datey(c(1945, 1950, 1955, 1940)),
    pension   = c(5000, 12000, 30000, 8000),
    E2R_start = datey::datey(c(2015, 2015.3, 2015, 2016.2)),
    E2R_end   = datey::datey(c(2020, 2020, 2018.77, 2019.4)),
    E2R_died  = c(FALSE, TRUE, TRUE, FALSE)
  ),
  exp_start = datey::datey(2015), exp_end = datey::datey(2020))

exact <- function(mortality, step) {
  aev(data, mortality = mortality, weight = 1, overdispersion = 1, time_scale_override = step)$E
}

# ---- what an object declares ----------------------------------------------

test_that("an object with no table finer than a year declares a year", {
  expect_identical(time_scale(mortality_const(log_mu = -4)), year)
  expect_identical(time_scale(ageing), year)
  expect_identical(time_scale(mortality_gompertz()), year)
  expect_identical(time_scale(variable(.i$pension * .x)), year)
  expect_identical(
    time_scale(mortality_table(x_start = 60, t_start = 2015, log_mu = matrix(-4, 2L, 2L))), year)
  expect_identical(time_scale(base_table(x_start = 60, as_at = 2020, log_mu = c(-5, -4.9))), year)
})

test_that("an expression declares the finest scale of what it refers to", {
  expect_identical(time_scale(monthly), month)
  expect_identical(time_scale(seasonal), month)
  expect_identical(time_scale(ageing + quarterly), quarter)
  expect_identical(time_scale(quarterly + monthly), month)
  expect_identical(time_scale(variation(0.5 * quarterly)), quarter)
  expect_identical(time_scale(mortality(if (.i$pension > 1e4) ageing + quarterly else seasonal)),
                   month)
})

test_that("a model and its variables declare the finest scale within them", {
  plain <- variables(level = 1)
  expect_identical(time_scale(plain), year)
  expect_identical(time_scale(model(ref_mortality = ageing, variables = plain)), year)
  expect_identical(time_scale(model(ref_mortality = seasonal, variables = plain)), month)
})

test_that("time_scale() refuses what cannot be integrated over time", {
  expect_error(time_scale(42), "needs a logmu object")
  expect_error(time_scale("monthly"), "needs a logmu object")
})

# ---- settings --------------------------------------------------------------

test_that("settings() holds an at-most scale or an override, never both", {
  expect_false(settings()$time_scale_exact)
  expect_false(settings(time_scale = 1 / 12)$time_scale_exact)
  override <- settings(time_scale_override = 1 / 12)
  expect_true(override$time_scale_exact)
  expect_identical(override$time_scale_clicks, month_scale)
  expect_output(print(override), "1/12 year (override)", fixed = TRUE)
  expect_error(settings(time_scale = 1, time_scale_override = 1 / 12),
               "Give either `time_scale` or `time_scale_override`, not both")
  expect_error(settings(time_scale_override = 1 / 2), "must be one of")
})

# ---- the step of an A/E ----------------------------------------------------

test_that("the four steps give four different answers on a monthly pattern", {
  values <- vapply(c(1, 1 / 4, 1 / 12, 1 / 60), function(step) exact(seasonal, step), double(1L))
  expect_identical(anyDuplicated(values), 0L)
})

test_that("by default the step is a quarter, or what the mortality declares if that is finer", {
  expect_identical(aev(data, mortality = ageing, weight = 1, overdispersion = 1)$E, exact(ageing, 1 / 4))
  expect_identical(aev(data, mortality = seasonal, weight = 1, overdispersion = 1)$E, exact(seasonal, 1 / 12))
  expect_identical(aev(data, mortality = ageing + quarterly, weight = 1, overdispersion = 1)$E,
                   exact(ageing + quarterly, 1 / 4))
})

test_that("`time_scale` is the coarsest step allowed, and refinement is silent", {
  expect_silent(coarse <- aev(data, mortality = seasonal, weight = 1, overdispersion = 1, time_scale = 1))
  expect_identical(coarse$E, exact(seasonal, 1 / 12))
  expect_identical(aev(data, mortality = seasonal, weight = 1, overdispersion = 1, time_scale = 1 / 60)$E,
                   exact(seasonal, 1 / 60))
  expect_identical(aev(data, mortality = ageing, weight = 1, overdispersion = 1, time_scale = 1)$E,
                   exact(ageing, 1))
})

test_that("`time_scale_override` is the step itself, however coarse", {
  expect_false(identical(exact(seasonal, 1), exact(seasonal, 1 / 12)))
  through_settings <- aev(data, mortality = seasonal, weight = 1, overdispersion = 1,
                          settings = settings(time_scale_override = 1))
  expect_identical(through_settings$E, exact(seasonal, 1))
})

test_that("a weight's declared scale counts too", {
  weighted <- aev(data, mortality = ageing, weight = exp(monthly), overdispersion = 1)
  expect_identical(
    weighted$E,
    aev(data, mortality = ageing, weight = exp(monthly), overdispersion = 1,
        time_scale_override = 1 / 12)$E)
})

test_that("a direct argument replaces the settings' choice of either kind", {
  at_most <- settings(time_scale = 1 / 60)
  override <- settings(time_scale_override = 1)
  expect_identical(aev(data, mortality = seasonal, weight = 1, overdispersion = 1, settings = at_most, time_scale_override = 1)$E,
                   exact(seasonal, 1))
  expect_identical(aev(data, mortality = seasonal, weight = 1, overdispersion = 1, settings = override, time_scale = 1 / 60)$E,
                   exact(seasonal, 1 / 60))
  expect_identical(aev(data, mortality = seasonal, weight = 1, overdispersion = 1, settings = override, time_scale = 1)$E,
                   exact(seasonal, 1 / 12))
})

test_that("both in one place is an error everywhere", {
  both <- "Give either `time_scale` or `time_scale_override`, not both"
  plain <- model(ref_mortality = ageing, variables = variables(level = 1))
  expect_error(aev(data, mortality = ageing, weight = 1, overdispersion = 1, time_scale = 1,
                   time_scale_override = 1), both)
  expect_error(fit_model(data, plain, weight = 1, overdispersion = 1, time_scale = 1, time_scale_override = 1), both)
  expect_error(compare_models(data, models = list(a = plain), weight = 1, overdispersion = 1, time_scale = 1,
                              time_scale_override = 1), both)
  expect_error(measure_overdispersion(data, mortality = ageing, weight = 1, parameter_count = 0, time_scale = 1,
                                      time_scale_override = 1), both)
  expect_error(simulate_exp_data(ageing, lives = data.frame(birth = datey::datey(1950)), exp_start = 2015,
                        exp_end = 2016, time_scale = 1, time_scale_override = 1), both)
  expect_error(batch(.exp_data = data, .overdispersion = 1, .time_scale = 1,
                     .time_scale_override = 1, one = aev(mortality = ageing, weight = 1)),
               "Give either `.time_scale` or `.time_scale_override`, not both")
})

# ---- fitting ---------------------------------------------------------------

plain_model <- model(ref_mortality = ageing, variables = variables(level = 1))
seasonal_model <- model(ref_mortality = seasonal, variables = variables(level = 1))

test_that("a fit refines its step from the model and reports the step it used", {
  expect_identical(fit_model(data, plain_model, weight = 1, overdispersion = 1)$time_scale, quarter)

  refined <- fit_model(data, seasonal_model, weight = 1, overdispersion = 1)
  expect_identical(refined$time_scale, month)
  expect_identical(
    refined$beta,
    fit_model(data, seasonal_model, weight = 1, overdispersion = 1, time_scale_override = 1 / 12)$beta)

  forced <- fit_model(data, seasonal_model, weight = 1, overdispersion = 1, time_scale_override = 1)
  expect_identical(forced$time_scale, year)
  expect_false(identical(forced$beta, refined$beta))

  expect_output(print(refined), "time scale      1/12 year", fixed = TRUE)
  expect_identical(summary(refined)$time_scale, month)
})

test_that("a comparison runs every candidate at the finest step any of them needs", {
  compared <- compare_models(data, models = list(plain = plain_model, seasonal = seasonal_model), weight = 1,
                             overdispersion = 1)
  expect_identical(compared$time_scale, month)
  expect_output(print(compared), "time scale      1/12 year", fixed = TRUE)

  # The plain candidate is therefore fitted monthly, not quarterly.
  alone_monthly <- fit_model(data, plain_model, weight = 1, overdispersion = 1, time_scale_override = 1 / 12)
  alone_quarterly <- fit_model(data, plain_model, weight = 1, overdispersion = 1)
  expect_identical(compared$fits$plain$beta, alone_monthly$beta)
  expect_false(identical(alone_monthly$beta, alone_quarterly$beta))

  expect_identical(
    compare_models(data, models = list(plain = plain_model), weight = 1, overdispersion = 1)$time_scale,
    quarter)
})

test_that("measure_overdispersion() refines its step as an A/E does", {
  # Four records make a noisy measure, which is not what is being tested.
  measured <- function(...) {
    suppressWarnings(measure_overdispersion(data, mortality = seasonal, weight = 1,
                                            parameter_count = 0, ...))
  }
  expect_identical(measured(), measured(time_scale_override = 1 / 12))
  expect_identical(measured(time_scale = 1), measured(time_scale_override = 1 / 12))
  expect_false(identical(measured(), measured(time_scale_override = 1)))
})

# ---- simulate --------------------------------------------------------------

test_that("simulate_exp_data() refines its step from the mortality", {
  heavy <- mortality_const(log_mu = -1) + monthly
  lives <- data.frame(birth = datey::datey(rep(1950, 200L)))
  draw <- function(...) {
    simulate_exp_data(heavy, seed = 3, lives = lives, exp_start = 2015, exp_end = 2018, ...)
  }
  expect_identical(draw(), draw(time_scale_override = 1 / 12))
  expect_identical(draw(time_scale = 1), draw(time_scale_override = 1 / 12))
  expect_false(identical(draw(), draw(time_scale_override = 1)))
})

# ---- batch -----------------------------------------------------------------

test_that("each calculation in a batch runs at its own refined step", {
  b <- batch(
    .exp_data = data, .overdispersion = 1,
    plain = aev(mortality = ageing, weight = 1),
    with_pattern = aev(mortality = seasonal, weight = 1),
    forced = aev(mortality = seasonal, time_scale_override = 1, weight = 1),
    fitted = fit_model(model = seasonal_model, weight = 1)
  )
  expect_identical(b$plain$E, exact(ageing, 1 / 4))
  expect_identical(b$with_pattern$E, exact(seasonal, 1 / 12))
  expect_identical(b$forced$E, exact(seasonal, 1))
  expect_identical(b$fitted$time_scale, month)
  expect_identical(b$fitted$beta, fit_model(data, seasonal_model, weight = 1, overdispersion = 1)$beta)
})

test_that("`.time_scale_override` sets the step for the whole batch unless one says otherwise", {
  b <- batch(
    .exp_data = data, .overdispersion = 1, .time_scale_override = 1,
    with_pattern = aev(mortality = seasonal, weight = 1),
    finer = aev(mortality = seasonal, time_scale = 1 / 60, weight = 1)
  )
  expect_identical(b$with_pattern$E, exact(seasonal, 1))
  expect_identical(b$finer$E, exact(seasonal, 1 / 60))
})
