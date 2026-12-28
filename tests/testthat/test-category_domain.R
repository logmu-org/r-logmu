# LogMu mortality experience analysis and model fitting
#
# This file is licensed to you under the Apache Licence 2.0.
#
# Copyright (c) Tim Gordon

test_that("category_domain() takes a size, labels or both", {
  by_size <- category_domain(3)
  expect_true(is_category_domain(by_size))
  expect_identical(by_size$size, 3L)
  expect_null(by_size$labels)
  expect_null(by_size$sorted_codes)
  expect_identical(names(unclass(by_size)), c("size", "labels", "sorted_codes"))

  by_labels <- category_domain(labels = c("a", "b"))
  expect_identical(by_labels$size, 2L)

  expect_identical(category_domain(2, labels = c("a", "b"))$size, 2L)
  expect_error(category_domain(3, labels = c("a", "b")), "one label per code")
  expect_error(category_domain(), "needs a `size` or `labels`")
})

test_that("category_domain() checks its arguments", {
  expect_error(category_domain(0), "whole number from 1")
  expect_error(category_domain(2.5), "whole number from 1")
  expect_error(category_domain(NA_real_), "whole number from 1")
  expect_error(category_domain(.Machine$integer.max), "whole number from 1")
  expect_error(category_domain(labels = c("a", "a")), "must be unique; repeated: \"a\"")
  expect_error(category_domain(labels = c("a", " b")), "valid names")
  expect_error(category_domain(labels = character(0)), "at least one label")
  expect_error(category_domain(2, name = ""), "valid name")
  # The arguments of the first design are gone.
  expect_error(category_domain(2, allows_undefined = TRUE), "unused argument")
  expect_error(category_domain(2, undefined_label = "none"), "unused argument")
})

test_that("sorted_codes holds every category once, and code 0 has no place", {
  ordered <- category_domain(labels = c("low", "unknown", "mid", "high"), sorted_codes = c(1, 3, 4, 2))
  expect_identical(ordered$sorted_codes, c(1L, 3L, 4L, 2L))
  expect_true(logmu:::is_ordered_domain(ordered))
  # Ranks by code + 1: code 0 ranks lowest, below every category.
  expect_identical(logmu:::category_ranks(ordered), c(0L, 1L, 4L, 2L, 3L))

  expect_error(category_domain(3, sorted_codes = c(1, 2)), "every code from 1 to 3 exactly once")
  expect_error(category_domain(3, sorted_codes = c(1, 2, 2)), "exactly once")
  expect_error(category_domain(3, sorted_codes = c(0, 1, 2, 3)), "exactly once")
  expect_error(category_domain(3, sorted_codes = c(0, 1, 2)), "exactly once")
  expect_error(category_domain(3, sorted_codes = c(1, 2.5, 3)), "exactly once")
  expect_error(category_domain(3, sorted_codes = c("1", "2", "3")), "exactly once")
})

test_that("unlabelled codes are written as plain digits, and only those are read back", {
  domain <- category_domain(100000)
  # Never "1e+05", whatever the scipen setting.
  old_options <- options(scipen = -9)
  on.exit(options(old_options), add = TRUE)
  expect_identical(logmu:::category_text(domain, c(0L, 7L, 100000L)), c(NA, "7", "100000"))
  expect_identical(logmu:::codes_from_text(domain, c(NA, "7", "100000")), c(0L, 7L, 100000L))
  expect_error(logmu:::codes_from_text(domain, "0"), "Not a category")
  expect_error(logmu:::codes_from_text(domain, "07"), "Not a category")
  expect_error(logmu:::codes_from_text(domain, "100001"), "Not a category")
  expect_error(logmu:::codes_from_text(domain, "7.0"), "Not a category")
})

test_that("text is read as codes, with NA as code 0 and unknown text an error", {
  domain <- category_domain(labels = c("a", "b"))
  expect_identical(logmu:::codes_from_text(domain, c("b", NA, "a")), c(2L, 0L, 1L))
  expect_error(logmu:::codes_from_text(domain, c("a", "c", "d")), "Not a category of this domain: \"c\", \"d\"")
  expect_identical(logmu:::category_text(domain, c(2L, 0L)), c("b", NA))
})

test_that("domains are the same if their content is, whatever their names", {
  a <- category_domain(labels = c("x", "y"), name = "first")
  b <- category_domain(labels = c("x", "y"), name = "second")
  expect_true(logmu:::same_domain(a, b))
  expect_false(logmu:::same_domain(a, category_domain(labels = c("y", "x"))))
  expect_false(logmu:::same_domain(a, category_domain(2)))
  expect_false(logmu:::same_domain(a, category_domain(labels = c("x", "y"), sorted_codes = c(1, 2))))
  expect_false(logmu:::same_domain(
    category_domain(labels = c("x", "y"), sorted_codes = c(1, 2)),
    category_domain(labels = c("x", "y"), sorted_codes = c(2, 1))
  ))
})

test_that("a naxp is a domain equal only to a naxp with the same pattern", {
  skip_if_not_installed("naxp")
  a <- category_domain(labels = c("x", "y"))
  expect_false(logmu:::same_domain(a, test_naxp("\\9")))
  expect_false(logmu:::same_domain(test_naxp("\\9"), a))
  expect_true(logmu:::same_domain(test_naxp("\\9"), test_naxp("\\9")))
  expect_false(logmu:::same_domain(test_naxp("\\9"), test_naxp("\\A")))
})

test_that("a domain is immutable and has a name", {
  domain <- category_domain(3, name = "types")
  expect_identical(name(domain), "types")
  name(domain) <- "renamed"
  expect_identical(name(domain), "renamed")
  expect_error(domain$size <- 4L, "immutable")
  expect_error(domain[["size"]] <- 4L, "immutable")
  expect_error(domain["size"] <- 4L, "immutable")
})

test_that("a domain prints its shape and order", {
  expect_output(print(category_domain(60, name = "types")), "<category_domain: types> 60 categories, unordered")
  expect_output(print(category_domain(1)), "<category_domain> 1 category, unordered")
  expect_output(
    print(category_domain(labels = c("low", "unknown", "mid", "high"), sorted_codes = c(1, 3, 4, 2))),
    "4 categories, ordered\nLabels: low, unknown, mid, high\nOrder: low < mid < high < unknown"
  )
})
