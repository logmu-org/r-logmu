# LogMu mortality experience analysis and model fitting
#
# This file is licensed to you under the Apache Licence 2.0.
#
# Copyright (c) Tim Gordon

# `settings` carries the one choice an analysis needs that is not part of the
# question being asked, the time scale. It has a trap in it: a time scale is
# checked as WHOLE CLICKS, which is what lets 1/12 be accepted exactly despite
# being unrepresentable as a double.
#
# WEIGHT AND OVERDISPERSION ARE NOT SETTINGS (ruled 2026-12-21). Each analysis
# takes them as mandatory arguments of its own, tested in `test-aev.R`.

clicks_per_year <- unclass(datey::durationy(1))

test_that("settings does not carry an overdispersion", {
  # A `settings(overdispersion = 2)` left over from before the ruling is refused
  # by R itself, rather than being accepted and then ignored.
  expect_error(settings(overdispersion = 2), "unused argument")
  expect_null(unclass(settings())$overdispersion)
})

test_that("the four permitted time scales are accepted, as numbers or durationy", {
  for (per_year in c(1, 4, 12, 60)) {
    expected <- clicks_per_year %/% per_year

    expect_equal(settings(time_scale = 1 / per_year)$time_scale_clicks, expected)
    expect_equal(
      settings(time_scale = datey::durationy(1 / per_year))$time_scale_clicks,
      expected)
  }
})

test_that("a month lands on a whole click, so the check is exact integer work", {
  # THE PROPERTY THE WHOLE CHECK RESTS ON. A month is a whole number of clicks
  # and `durationy()` gets there from a double, so the comparison against the
  # permitted set is integer and needs no tolerance anywhere. If datey ever stops
  # storing whole clicks, this fails before anything subtler does.
  expect_identical(settings(time_scale = 1 / 12)$time_scale_clicks, 29220L)
  expect_identical(clicks_per_year %% 29220L, 0L)
  expect_identical(29220L %% 2L, 0L) # The half-interval too -- midpoints need it.
})

test_that("a truncated fraction is forgiven to half a click and no further", {
  # A consequence of routing a double through `durationy()` rather than a choice.
  # It is worth pinning because it is the only tolerance anywhere in this path:
  # about 45 seconds, so a user writing out a fraction by hand is fine and a
  # genuinely different number is not.
  expect_identical(settings(time_scale = 0.083333)$time_scale_clicks, 29220L)
  expect_error(settings(time_scale = 0.08333), "must be one of")
})

test_that("the default time scale is a quarter", {
  expect_equal(settings()$time_scale_clicks, clicks_per_year %/% 4L)
})

test_that("a time scale outside the permitted set is refused", {
  # Half a year satisfies the whole-clicks constraint the engine asserts, so it
  # is excluded by the CHOSEN SET rather than by arithmetic -- which is exactly
  # why it needs refusing explicitly. A day is whole clicks but does not divide
  # a year of 365.25 days.
  expect_error(settings(time_scale = 0.5), "must be one of")
  expect_error(settings(time_scale = 1 / 365.25), "must be one of")
  expect_error(settings(time_scale = 1 / 2), "must be one of")
  expect_error(settings(time_scale = 0), "must be one of")

  # A number of INTERVALS is the old spelling, and 4 years is not what anyone
  # writing it meant.
  expect_error(settings(time_scale = 4), "must be one of")

  expect_error(settings(time_scale = "quarterly"), "durationy")
  expect_error(settings(time_scale = c(0.25, 1)), "durationy")
})

test_that("the error names the values that are permitted", {
  # Derived from the engine's own list, so the message cannot describe a set that
  # is no longer the set being enforced.
  expect_error(settings(time_scale = 0.5), "1, 1/4, 1/12, 1/60", fixed = TRUE)
})

test_that("the permitted set comes from the engine, not from a copy in R", {
  # A second spelling in R is somewhere for the two to drift, and the failure it
  # hides is one-sided and silent.
  expect_identical(
    sort(cpp_veil_time_scales()),
    sort(as.integer(clicks_per_year %/% c(1L, 4L, 12L, 60L))))
})

test_that("settings are immutable", {
  s <- settings()
  expect_error(s$time_scale_exact <- TRUE, "invalid")
  expect_error(s[["time_scale_clicks"]] <- 1L, "invalid")
})

test_that("settings print the time scale", {
  expect_output(print(settings(time_scale = 1 / 12)), "1/12 year")
  expect_output(print(settings(time_scale = 1)), "1 year")
})

test_that("is_settings recognises one and only one thing", {
  expect_true(is_settings(settings()))
  expect_false(is_settings(list(overdispersion = 2)))
  expect_false(is_settings(2))
  expect_false(is_settings(NULL))
})
