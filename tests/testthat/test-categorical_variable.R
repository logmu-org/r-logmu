# LogMu mortality experience analysis and model fitting
#
# This file is licensed to you under the Apache Licence 2.0.
#
# Copyright (c) Tim Gordon

types <- categorical(3, name = "types")
clusters <- categorical(labels = c("low", "high", "unknown"), name = "clusters")
to_cluster <- category_map(categorical_encoded(c(1, 2), types), encode(c("low", "high"), clusters),
                           undefined = encode("unknown", clusters), name = "to_cluster")
loading <- category_map(categorical_encoded(c(1, 2), types), c(1.1, 0.9), undefined = 1)
flagged <- category_map(categorical_encoded(1, types), TRUE, undefined = FALSE)

test_that("a categorical-valued map is inferred to be a categorical_variable", {
  cluster <- variable(to_cluster(.i$type))
  expect_true(is_categorical_variable(cluster))
  expect_false(is_variable(cluster))
  expect_output(print(cluster), "<categorical_variable> to_cluster\\(.i\\$type\\)")
})

test_that("a choice between categorical maps is inferred too", {
  chosen <- variable(ifelse(.i$smoker, to_cluster(.i$type), to_cluster(.i$spouse_type)))
  expect_true(is_categorical_variable(chosen))
})

test_that("a double-valued map stays a static_variable, and a logical one an indicator", {
  expect_true(is_static_variable(variable(loading(.i$type))))
  expect_false(is_categorical_variable(variable(loading(.i$type))))
  expect_true(is_indicator(variable(flagged(.i$type))))
})

test_that("an indicator is a categorical_variable as well as a variable and an include", {
  male <- indicator(.i$sex == "male")
  expect_true(is_categorical_variable(male))
  expect_true(is_variable(male))
  expect_true(is_include(male))
  expect_output(print(male), "<indicator>")
})

test_that("categorical_variable() declares a field, which cannot be inferred", {
  sex <- categorical_variable(.i$sex)
  expect_true(is_categorical_variable(sex))
  expect_false(is_categorical_variable(variable(.i$sex)))
})

test_that("categorical_variable() refuses what cannot be a category", {
  expect_error(categorical_variable(.i$age + 1), "must be a field, a categorical map")
  expect_error(categorical_variable(loading(.i$type)), "must be a field, a categorical map")
  expect_error(categorical_variable(.t), "must not depend on time")
})

test_that("value() gives the codes, in the value domain", {
  cluster <- variable(to_cluster(.i$type))
  result <- value(cluster, .i = list(type = categorical_encoded(c(1, 3, 0), types)))
  expect_identical(decode(result), c("low", "unknown", "unknown"))
})

test_that("a categorical_variable splices into an expression as its tree", {
  cluster <- variable(to_cluster(.i$type))
  high <- indicator(cluster == "high")
  expect_identical(it_deparse(high$ast), "(to_cluster(.i$type) == \"high\")")
})

test_that("a categorical_variable cannot be a weight", {
  cluster <- variable(to_cluster(.i$type))
  data <- exp_data(
    list(
      birth     = datey::datey(c(1950, 1955)),
      type      = categorical_encoded(c(1, 2), types),
      E2R_start = datey::datey(rep(2015, 2)),
      E2R_end   = datey::datey(rep(2020, 2)),
      E2R_died  = c(FALSE, FALSE)
    ),
    exp_start = datey::datey(2015),
    exp_end   = datey::datey(2020)
  )
  expect_error(aev(data, mortality = mortality_const(log_mu = -4), weight = cluster,
                   settings = settings(overdispersion = 1)))
})
