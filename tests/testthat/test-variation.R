# LogMu mortality experience analysis and model fitting
#
# This file is licensed to you under the Apache Licence 2.0.
#
# Copyright (c) Tim Gordon

# `variation(expr)`, adding a variation with `+`, and what `terminal()` and the
# library make of one. The table's own values are tested in
# `test-variation_table.R`.

quarter_pattern <- rbind(c(1, 2, 3, 4), c(10, 20, 30, 40), c(100, 200, 300, 400))
seasonal <- variation_table(
  x_start = 70, t_start = 2020.125, time_scale = 1 / 4,
  recurring_log_variation = quarter_pattern, name = "seasonal")
shock <- variation_table(
  x_start = 70, t_start = 2020.625, time_scale = 1 / 12,
  log_variation = matrix(-(1:9) / 10, nrow = 3L), name = "shock")
base <- mortality_const(log_mu = -4)

lives <- list(birth = datey::datey(c(1949.125, 1948.4)), male = c(TRUE, FALSE))
times <- datey::datey(c(2020.125, 2020.7))

# ---- variation(expr) -------------------------------------------------------

test_that("variation() of a variation alone is that variation", {
  expect_identical(variation(seasonal), seasonal)
})

test_that("a variation expression scales, selects and adds variations", {
  damped <- variation(0.5 * seasonal)
  expect_s3_class(damped, c("variation_expr", "variation", "logmu_function"), exact = TRUE)
  expect_false(is_mortality(damped))
  expect_equal(log_variation(damped, lives, times), 0.5 * log_variation(seasonal, lives, times))

  both <- variation(seasonal + shock)
  expect_equal(log_variation(both, lives, times),
               log_variation(seasonal, lives, times) + log_variation(shock, lives, times))

  chosen <- variation(if (.i$male) seasonal else shock)
  expect_equal(
    log_variation(chosen, lives, times),
    c(log_variation(seasonal, lives, times)[1L], log_variation(shock, lives, times)[2L]))
})

test_that("a variation expression may only refer to variations", {
  expect_error(variation(base), "may only reference `variation` objects; got a `mortality_const`")
  expect_error(variation(seasonal + base), "may only reference `variation` objects")
  expect_error(variation(if (.i$male) seasonal else include_age(65, 95)), "may only reference `variation`")
})

test_that("a variation expression prints its expression", {
  expect_output(print(variation(0.5 * seasonal)), "<variation_expr> (0.5 * seasonal)", fixed = TRUE)
})

# ---- adding ----------------------------------------------------------------

test_that("a mortality plus a variation is a mortality, either way round", {
  for (sum in list(base + seasonal, seasonal + base)) {
    expect_true(is_mortality(sum))
    expect_false(is_variation(sum))
    expect_equal(log_mu(sum, lives, times), -4 + log_variation(seasonal, lives, times))
  }
  expect_output(print(base + seasonal), "<mortality_expr> (<mortality_const> + seasonal)",
                fixed = TRUE)
})

test_that("a variation plus a variation is a variation", {
  sum <- seasonal + shock
  expect_true(is_variation(sum))
  expect_false(is_mortality(sum))
  expect_equal(log_variation(sum, lives, times),
               log_variation(seasonal, lives, times) + log_variation(shock, lives, times))

  # And the sum goes on to a mortality like any other.
  expect_equal(log_mu(base + sum, lives, times), -4 + log_variation(sum, lives, times))
  expect_equal(log_mu(base + seasonal + shock, lives, times), log_mu(base + sum, lives, times))
})

test_that("the sum written with `+` is the sum written as an expression", {
  expect_identical(
    log_mu(base + seasonal, lives, times),
    log_mu(mortality(base + seasonal), lives, times))
})

test_that("`+` on anything else is refused, and so is every other operator", {
  expect_error(base + base, "not defined for logmu function objects")
  expect_error(seasonal + 1, "adds a `variation` to a `mortality` or to another `variation`")
  expect_error(1 + seasonal, "adds a `variation` to a `mortality`")
  expect_error(seasonal + include_age(65, 95), "adds a `variation` to a `mortality`")
  expect_error(seasonal * 2, "not defined for logmu function objects")
  expect_error(base - seasonal, "not defined for logmu function objects")
  expect_error(-seasonal, "not defined for logmu function objects")
})

test_that("a mortality expression may refer to mortalities and variations, and to nothing else", {
  expect_true(is_mortality(mortality(if (.i$male) base + seasonal else base)))
  expect_error(mortality(base + include_age(65, 95)), "may only reference `mortality` and `variation`")
})

# ---- terminal() ------------------------------------------------------------

test_that("a variation leaves a mortality's terminal date alone", {
  rates <- matrix(c(0.01, 0.02, 0.03, 0.011, 0.021, 0.031), nrow = 3L, ncol = 2L)
  table <- mortality_table(x_start = 60, t_start = 2020, mu = rates)
  expect_identical(terminal(table + seasonal, lives), terminal(table, lives))
  expect_identical(terminal(table + seasonal + shock, lives), terminal(table, lives))
  expect_identical(terminal(base + seasonal, lives), terminal(base, lives))
  expect_error(terminal(seasonal, lives), "not implemented")
})

# ---- the library -----------------------------------------------------------

test_that("a variation can be registered and looked up", {
  on.exit(lib_unregister(lib_registry$owners[["VarTest"]], "VarTest"), add = TRUE)
  register_lib("variation", "VarTest", function() seasonal, "A seasonal pattern", name = "Seasonal")
  register_lib("variation", "VarTest", function(scale = 0.5) variation(scale * seasonal),
               "A damped seasonal pattern", name = "Damped")
  register_lib("mortality", "VarTest", function() base, "A constant", name = "Flat")

  found <- lib_variation("VarTest::Seasonal")
  expect_s3_class(found, "variation_table")
  expect_identical(name(found), "VarTest::Seasonal")
  expect_identical(lib("VarTest::Seasonal"), found)
  expect_true(is_variation(lib_variation("VarTest::Damped", scale = 0.25)))

  expect_error(lib_variation("VarTest::Flat"), "is a `mortality`, not a `variation`")
  expect_error(lib_mortality("VarTest::Seasonal"), "is a `variation`, not a `mortality`")

  register_lib("variation", "VarTest", function() base, "Not one", name = "Wrong")
  expect_error(lib("VarTest::Wrong"), "did not return a `variation`")
})
