# LogMu mortality experience analysis and model fitting
#
# This file is licensed to you under the Apache Licence 2.0.
#
# Copyright (c) Tim Gordon

# Tests category maps inside pronoun expressions: R's capture turns `map(.i$x)` into a lookup whose
# map is a leaf, the binding reads the map into the core, and the engine looks each code up. Every
# answer is checked against `it_eval()`, the plain-R reference evaluator, which applies the map as the
# R function it is.

sexes <- categorical(labels = c("female", "male"), name = "sex")
types <- categorical(3, name = "types")
clusters <- categorical(labels = c("low", "high", "unknown"), name = "clusters")

cols <- list(
  birth = datey::datey(c(1960, 1961, 1962, 1963)),
  sex = encode(c("male", NA, "female", "male"), sexes),
  type = categorical_encoded(c(1, 2, 0, 3), types)
)

engine <- function(expr) cpp_veil_eval(it_ast(expr), cols)$values
reference <- function(expr) it_eval(it_ast(expr), .i = cols)

loading <- category_map(encode(c("female", "male"), sexes), c(-0.1, 0.1), name = "loading")
to_cluster <- category_map(categorical_encoded(c(1, 2), types), encode(c("low", "high"), clusters),
                           undefined = encode("unknown", clusters), name = "to_cluster")
flagged <- category_map(categorical_encoded(1, types), TRUE, undefined = FALSE)
details <- category_map(categorical_encoded(c(1, 3), types),
                        data.frame(weight = c(0.9, 1.2), flagged = c(FALSE, TRUE)),
                        undefined = data.frame(weight = 1, flagged = FALSE), name = "details")

# ---- capture ---------------------------------------------------------------

test_that("a map applied to a pronoun expression is captured as a lookup", {
  ast <- it_ast(~ loading(.i$sex))
  expect_identical(ast$fn, "map_lookup")
  expect_identical(ast$args[[1L]]$kind, "obj")
  expect_identical(ast$args[[2L]]$name, "sex")
  expect_identical(it_deparse(ast), "loading(.i$sex)")
})

test_that("a map applied to a constant is folded by R", {
  male <- encode("male", sexes)
  ast <- it_ast(~ .i$salary * loading(male))
  expect_identical(ast$args[[2L]]$kind, "lit")
  expect_identical(ast$args[[2L]]$value, 0.1)
})

test_that("a map takes exactly one argument", {
  expect_error(it_ast(~ loading(.i$sex, .i$sex)), "exactly one argument")
})

# ---- the engine against the reference --------------------------------------

test_that("a double map gives its values, and NaN for invalid and unlisted codes", {
  expect_identical(engine(~ loading(.i$sex)), c(0.1, NaN, -0.1, 0.1))
  expect_identical(engine(~ loading(.i$sex)), reference(~ loading(.i$sex)))
})

test_that("a categorical map gives codes of its value domain, compared by label", {
  expect_identical(engine(~ to_cluster(.i$type) == "high"), c(FALSE, TRUE, FALSE, FALSE))
  expect_identical(engine(~ to_cluster(.i$type) == "unknown"), c(FALSE, FALSE, TRUE, TRUE))
  expect_identical(engine(~ to_cluster(.i$type) == "unknown"),
                   as.vector(reference(~ to_cluster(.i$type) == "unknown")))
})

test_that("a logical map is a logical, usable as a gate", {
  expect_identical(engine(~ flagged(.i$type)), c(TRUE, FALSE, FALSE, FALSE))
  expect_identical(engine(~ flagged(.i$type) & .i$sex == "male"), c(TRUE, FALSE, FALSE, FALSE))
})

test_that("a lookup takes part in arithmetic and selection like any value", {
  expect_identical(engine(~ loading(.i$sex) + 1), c(1.1, NaN, 0.9, 1.1))
  expect_identical(engine(~ ifelse(to_cluster(.i$type) == "high", 1, 2)), c(2, 1, 2, 2))
})

test_that("an ordered value domain orders a lookup by rank", {
  ranked <- categorical(labels = c("low", "high", "unknown"), sorted_codes = c(1, 2, 3))
  to_ranked <- category_map(categorical_encoded(c(1, 2), types), encode(c("low", "high"), ranked),
                            undefined = encode("unknown", ranked))
  expect_identical(engine(~ to_ranked(.i$type) < "unknown"), c(TRUE, TRUE, FALSE, FALSE))
})

test_that("a map in a mortality expression is a parameter, not a referenced mortality", {
  m <- mortality(~ -3 + loading(.i$sex))
  expect_identical(it_deparse(m$ast), "(-3 + loading(.i$sex))")
})

# ---- structs ---------------------------------------------------------------

test_that("a struct is used one field at a time, by `$` or `[[`", {
  expect_identical(engine(~ details(.i$type)$weight), c(0.9, 1, 1, 1.2))
  expect_identical(engine(~ details(.i$type)[["flagged"]]), c(FALSE, FALSE, FALSE, TRUE))
  expect_identical(engine(~ details(.i$type)$weight), reference(~ details(.i$type)$weight))
  expect_identical(it_deparse(it_ast(~ details(.i$type)$weight)), "details$weight(.i$type)")
})

test_that("a struct used whole, or a field it lacks, is refused at capture", {
  expect_error(it_ast(~ details(.i$type)), "through one field")
  expect_error(it_ast(~ details(.i$type)$nothing), "has no field `nothing`; its fields are `weight`, `flagged`")
  expect_error(it_ast(~ loading(.i$sex)$weight), "only where its values are a struct")
})

test_that("a field chosen by the data cannot be projected", {
  expect_error(it_ast(~ details(.i$type)[[.i$field]]), "constant name")
})

# ---- refusals --------------------------------------------------------------

test_that("an integer-valued map is refused in a pronoun expression", {
  counts <- category_map(categorical_encoded(1, types), 5L, undefined = 0L)
  expect_error(it_ast(~ counts(.i$type)), "integer-valued map cannot yet be used")
})

test_that("a map applied to a code of another domain is refused, naming both", {
  expect_error(engine(~ loading(.i$type)),
               "looks up codes of one domain, categories female, male, but was given codes 1 to 3")
})

# ---- naxp ------------------------------------------------------------------

test_that("a naxp-keyed map, and one composed from it, look up postcodes", {
  skip_if_not_installed("naxp")
  postcode <- test_naxp("\\9\\9\\9\\9 \\A\\A")
  coded <- list(birth = datey::datey(c(1960, 1961, 1962)),
                postcode = encode(c("1234AB", NA, "9999ZZ"), postcode))
  oac <- category_map(encode(c("1234AB", "5555CC"), postcode), categorical_encoded(c(2, 3), types),
                      name = "oac")
  composed <- compose_maps(to_cluster, oac)

  run <- function(expr) cpp_veil_eval(it_ast(expr), coded)$values
  expect_identical(run(~ is.na(oac(.i$postcode))), c(FALSE, TRUE, TRUE))
  expect_identical(run(~ oac(.i$postcode) == "2"), c(TRUE, FALSE, FALSE))
  expect_identical(run(~ composed(.i$postcode) == "high"), c(TRUE, FALSE, FALSE))
  expect_identical(run(~ composed(.i$postcode) == "unknown"), c(FALSE, TRUE, TRUE))
})
