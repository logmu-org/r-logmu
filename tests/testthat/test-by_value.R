# LogMu mortality experience analysis and model fitting
#
# This file is licensed to you under the Apache Licence 2.0.
#
# Copyright (c) Tim Gordon

# Tests for the band constructor family and the `includes` collection.
#
# THE ONE EDGE RULE IS WHAT MOST OF THIS PINS. Band edges are `c(from, thresholds, to)` with an infinite
# bound meaning no limit, and `by` generating the interior thresholds. Every difference between
# `by_age(65, 95, width = 5)` excluding the outside and `by_value(.i$pension, -Inf, Inf, thresholds = ...)` being open
# at both ends falls out of which bounds the user supplied -- not out of which constructor was
# called. The tests are written to fail if that ever becomes two rules again.

test_that("singular constructors return an include, plural an includes", {
  expect_true(is_include(include_band(.i$pension, 0, 100)))
  expect_true(is_include(include_age(65, 95)))
  expect_true(is_include(include_period(2010, 2020)))

  expect_true(is_includes(by_value(.i$pension, 0, 100)))
  expect_true(is_includes(by_age(65, 95)))
  expect_true(is_includes(by_period(2010, 2020)))
})

test_that("a plural constructor with no `by` still returns an includes of one", {
  # The return type does not depend on which arguments were supplied, which is the whole reason the
  # singular constructors were kept rather than letting `by = NULL` collapse to a scalar.
  one <- by_age(65, 95)
  expect_true(is_includes(one))
  expect_equal(length(one), 1L)
})

test_that("`by` divides the range into bands, outside excluded", {
  a <- by_age(65, 95, width = 5)
  expect_equal(length(a), 6L)
  expect_equal(names(a), c("65-70", "70-75", "75-80", "80-85", "85-90", "90-95"))
  expect_equal(group_names(a), rep("age", 6L))
})

test_that("thresholds with no bounds give bands open at both ends", {
  b <- by_value(.i$pension, -Inf, Inf, thresholds = c(5000, 10000, 20000))
  expect_equal(length(b), 4L)
  expect_equal(names(b), c("< 5000", "5000-10000", "10000-20000", "\u2265 20000"))
  expect_equal(group_names(b), rep("pension", 4L))
})

test_that("a bound closes the end it is given for", {
  b <- by_value(.i$pension, 0, Inf, thresholds = c(5000, 10000))
  expect_equal(length(b), 3L)
  expect_equal(names(b), c("0-5000", "5000-10000", "\u2265 10000"))
})

test_that("`by` must divide `to - from` exactly", {
  # Refused rather than yielding a silent short final band, which would be a reporting trap once it
  # reached a chart axis.
  expect_error(by_age(65, 96, width = 5), "divide")
  expect_silent(by_age(65, 95, width = 5))
})

test_that("`by` and `thresholds` cannot both be given", {
  expect_error(by_age(65, 95, width = 5, thresholds = 80), "not both")
})

test_that("`by` needs both bounds", {
  expect_error(by_age(-Inf, 95, width = 5), "needs a finite `from` and `to`")
  expect_error(by_age(65, Inf, width = 5), "needs a finite `from` and `to`")
})

test_that("thresholds must increase", {
  expect_error(by_value(.i$pension, -Inf, Inf, thresholds = c(10000, 5000)), "strictly increasing")
  expect_error(by_value(.i$pension, 6000, Inf, thresholds = 5000), "strictly increasing")
})

test_that("a band needs at least one edge", {
  expect_error(by_age(-Inf, Inf), "at least one finite edge")
  expect_error(include_age(-Inf, Inf), "at least one finite edge")
  expect_error(include_period(-Inf, Inf), "at least one finite edge")
  expect_error(include_band(.i$pension, -Inf, Inf), "at least one finite edge")
  # A limit of what a datey or a durationy can hold is an infinity by another name.
  expect_error(include_period(1000, 3000), "at least one finite edge")
  expect_error(include_period(1000, Inf), "at least one finite edge")
  expect_error(include_age(-2000, 2000), "at least one finite edge")
})

test_that("`from` and `to` have no defaults", {
  expect_error(include_age(75), "\"to\" is missing")
  expect_error(include_age(to = 75), "\"from\" is missing")
  expect_error(include_period(2017), "\"to\" is missing")
  expect_error(include_band(.i$pension, 10000), "\"to\" is missing")
  expect_error(include_duration(.i$entry, 5), "\"to\" is missing")
  expect_error(by_age(thresholds = c(70, 80)), "is missing")
  expect_error(by_period(2010, width = 5), "\"to\" is missing")
  expect_error(by_value(.i$pension, thresholds = 5000), "is missing")
  expect_error(by_duration(.i$entry, thresholds = 5), "is missing")
})

test_that("no limit is written as an infinity, and NULL and NaN are refused", {
  expect_error(include_age(75, NULL), "`to` must not be `NULL`")
  expect_error(include_age(NULL, 75), "`from` must not be `NULL`")
  expect_error(include_period(NaN, 2020), "`from` must be a single finite number")
  expect_error(include_age(75, NA_real_), "`to` must be a single finite number")

  # Each infinity belongs at one end only.
  expect_error(include_age(Inf, 75), "or `-Inf` for no limit")
  expect_error(include_age(75, -Inf), "or `Inf` for no limit")
  expect_error(by_age(-Inf, Inf, thresholds = c(70, Inf)), "`thresholds` must be a single finite number")

  # ONLY AN INFINITY IS MOVED TO THE LIMIT. A finite edge beyond what a datey
  # can hold is far more likely a slip of the keyboard than a wish for no limit.
  expect_error(include_period(201, 2020), "Year must be in")
  expect_error(include_age(75, 5000), "Years cannot be more than")
})

test_that("an open band is named from its one edge", {
  at_least <- function(x) paste0("\u2265 ", x)
  expect_identical(names(by_age(-Inf, Inf, thresholds = c(70, 80))), c("< 70", "70-80", at_least(80)))
  expect_identical(name(include_age(75, Inf)), at_least(75))
  expect_identical(name(include_age(-Inf, 75)), "< 75")
  expect_identical(name(include_period(-Inf, 2027)), "< 2027-01-01")
  expect_identical(name(include_period(2027, Inf)), at_least("2027-01-01"))

  expect_output(print(include_age(75, Inf)), paste0("age ", at_least("75 yr")), fixed = TRUE)
  expect_output(print(include_age(-Inf, 75)), "age < 75 yr", fixed = TRUE)
  expect_output(print(include_period(-Inf, 2027)), "<include: period < 2027-01-01>", fixed = TRUE)
  expect_output(print(include_period(-Inf, 2027)), "  period < 2027-01-01", fixed = TRUE)
  expect_output(print(include_period(2027, Inf)), paste0("  period ", at_least("2027-01-01")), fixed = TRUE)
})

test_that("an edge at a limit of a datey or a durationy is the same as an infinity", {
  expect_identical(include_period(1000, 2027), include_period(-Inf, 2027))
  expect_identical(include_period(2027, 3000), include_period(2027, Inf))
  expect_identical(include_period(datey::datey(1000), 2027), include_period(-Inf, 2027))
  expect_identical(include_age(75, 2000), include_age(75, Inf))
  expect_identical(include_age(-2000, 75), include_age(-Inf, 75))
  expect_identical(include_duration(.i$entry, 5, datey::durationy(2000)), include_duration(.i$entry, 5, Inf))
  expect_identical(name(include_period(1000, 2027)), "< 2027-01-01")
  expect_identical(names(by_period(1000, 3000, width = 1000)), c("< 2000-01-01", "\u2265 2000-01-01"))

  # Not so for any other variable, where 1000 and 3000 are ordinary numbers.
  expect_identical(name(include_band(.i$pension, 1000, 3000)), "1000-3000")
})

test_that("a band of dates is named after its years only when both edges start a year", {
  expect_identical(names(by_period(2010, 2020, width = 5)), c("2010-2015", "2015-2020"))
  expect_identical(name(include_period(datey::datey(2010), datey::datey(2015))), "2010-2015")
  expect_identical(name(include_period(2010.5, 2015)), "2010-07-02.375 to 2015-01-01")
  expect_identical(name(include_period(2010, 2015.5)), "2010-01-01 to 2015-07-02.375")
  expect_identical(name(include_period(datey::start_day(datey::datey(2010.5)), 2015)),
                   "2010-07-02 to 2015-01-01")
  expect_identical(name(include_period(2010.5, Inf)), "\u2265 2010-07-02.375")
  expect_output(print(include_period(2010, 2015)), "period [2010-01-01, 2015-01-01)", fixed = TRUE)

  # Durations and other variables stay as numbers.
  expect_identical(name(include_age(65.5, 70)), "65.5-70")
})

test_that("an infinite edge of a date or a duration is stored as the limit of a datey", {
  span <- datey::valid_years_end - datey::valid_years_start

  period <- include_period(2017, Inf)$terms[[1L]]
  expect_identical(period$to, datey::datey(datey::valid_years_end))
  expect_identical(include_period(-Inf, 2017)$terms[[1L]]$from, datey::datey(datey::valid_years_start))

  expect_identical(include_age(75, Inf)$terms[[1L]]$to, datey::durationy(span))
  expect_identical(include_age(-Inf, 75)$terms[[1L]]$from, datey::durationy(-span))

  # Any other variable keeps no limit as no comparison at all, so a value of
  # infinity in the data still falls in the top band.
  top <- include_band(.i$pension, 10000, Inf)
  expect_identical(it_deparse(top$terms[[1L]]$ast), it_deparse(include(.i$pension >= 10000)$ast))
  expect_equal(period_included(top, .i = list(pension = Inf)), include_all_interval())
})

# ---- what the bands actually resolve to ------------------------------------

test_that("banding a time-invariant variable gates rather than clips", {
  b <- by_value(.i$pension, -Inf, Inf, thresholds = 5000)

  # Below the threshold the first band admits the whole of time; above it, none of it.
  expect_equal(period_included(b[[1]], .i = list(pension = 3000)), include_all_interval())
  expect_equal(period_included(b[[1]], .i = list(pension = 7000)), include_none_interval())
  expect_equal(period_included(b[[2]], .i = list(pension = 7000)), include_all_interval())
})

test_that("banding is clopen at every internal edge", {
  # An individual exactly on a threshold belongs to the UPPER band and not the lower one. This is
  # what stops adjacent bands double-counting, and it is why the gate is `>= lo & < hi`.
  b <- by_value(.i$pension, -Inf, Inf, thresholds = 5000)
  expect_equal(period_included(b[[1]], .i = list(pension = 5000)), include_none_interval())
  expect_equal(period_included(b[[2]], .i = list(pension = 5000)), include_all_interval())
})

test_that("an unbounded side does not narrow the interval", {
  after <- include_band(.t, 2010, Inf)
  expect_equal(
    period_included(after, .i = list()),
    datey::datey_interval(datey::datey(2010), datey::datey(datey::valid_years_end))
  )

  # An age band with no upper limit must not push the date past what a datey
  # can hold when it is added to the birth date.
  expect_equal(
    period_included(include_age(75, Inf), .i = list(birth = datey::datey(1950))),
    datey::datey_interval(datey::datey(2025), datey::datey(datey::valid_years_end))
  )
  expect_equal(
    period_included(include_age(-Inf, 75), .i = list(birth = datey::datey(1950))),
    datey::datey_interval(datey::datey(datey::valid_years_start), datey::datey(2025))
  )

  before <- include_band(.t, -Inf, 2020)
  expect_equal(
    period_included(before, .i = list()),
    datey::datey_interval(datey::datey(datey::valid_years_start), datey::datey(2020))
  )
})

test_that("age bands resolve per individual", {
  a <- by_age(65, 95, width = 15)
  .i <- list(birth = datey::datey(1950))
  expect_equal(period_included(a[[1]], .i = .i),
               datey::datey_interval(datey::datey(2015), datey::datey(2030)))
  expect_equal(period_included(a[[2]], .i = .i),
               datey::datey_interval(datey::datey(2030), datey::datey(2045)))
})

test_that("a NaN banded variable falls in no band", {
  # IEEE 754, deliberately: a NaN compares FALSE against every threshold, so the record is simply
  # absent rather than erroring. Note base R would give NA here, which needs a third logical state
  # logmu does not have.
  b <- by_value(.i$pension, -Inf, Inf, thresholds = c(5000, 10000))
  for (i in seq_len(length(b))) {
    expect_equal(period_included(b[[i]], .i = list(pension = NaN)), include_none_interval())
  }
})

# ---- duration, the general form of age -------------------------------------

# THE RULE THESE PIN is that `include_duration()` is sugar and not a second mechanism. Every one of them
# compares the shorthand against the general `include_band(.t - origin, ...)` form or against `include_age()`,
# which is the duration whose origin happens to be birth.

test_that("duration constructors follow the family's singular and plural rule", {
  expect_true(is_include(include_duration(.i$entry, 0, 10)))
  expect_true(is_includes(by_duration(.i$entry, 0, 10)))
  expect_equal(length(by_duration(.i$entry, 0, 10, width = 5)), 2L)
})

test_that("duration bands are named by their edges and grouped by their origin", {
  d <- by_duration(.i$entry, 0, 10, width = 5)
  expect_equal(names(d), c("0-5", "5-10"))
  # Two duration sets in one breakdown are told apart only by the origin, so it is part of the
  # group name rather than a bare "duration". A chart axis is where a collision would surface.
  expect_equal(group_names(d), rep("duration since entry", 2L))
  expect_equal(group_names(by_duration(.i$retirement, 0, 5)), "duration since retirement")
})

test_that("duration bands clip exposure from the origin", {
  d <- by_duration(.i$entry, 0, 10, width = 5)
  .i <- list(entry = datey::datey(2000))
  expect_equal(period_included(d[[1]], .i = .i),
               datey::datey_interval(datey::datey(2000), datey::datey(2005)))
  expect_equal(period_included(d[[2]], .i = .i),
               datey::datey_interval(datey::datey(2005), datey::datey(2010)))
})

test_that("the shorthand builds exactly what the general form builds", {
  expect_equal(include_duration(.i$entry, 0, 5)$terms, include_band(.t - .i$entry, 0, 5)$terms)
})

test_that("age is the duration whose origin is birth", {
  expect_equal(include_duration(.i$birth, 65, 95)$terms, include_age(65, 95)$terms)
})

test_that("the origin may be computed, not only a bare field", {
  d <- include_duration(min(.i$entry, .i$retirement), 0, 5)
  expect_equal(
    period_included(d, .i = list(entry = datey::datey(2000),
                                 retirement = datey::datey(2010))),
    datey::datey_interval(datey::datey(2000), datey::datey(2005))
  )
})

test_that("an origin that moves with time is refused at its own argument", {
  # Left to `band_variable`, this would reach the user as a complaint about banded variables when
  # what they got wrong is one argument of `by_duration()`.
  expect_error(include_duration(.t, 0, 5), "origin")
  expect_error(by_duration(.i$entry + .t, 0, 5), "origin")
})

test_that("duration bands take the family's edge rules unchanged", {
  expect_error(by_duration(.i$entry, 0, 11, width = 5), "divide")
  expect_equal(names(by_duration(.i$entry, -Inf, Inf, thresholds = c(5, 10))),
               c("< 5", "5-10", "\u2265 10"))
})

# ---- the includes collection -----------------------------------------------

test_that("includes() flattens and keeps both levels of naming", {
  std <- includes(by_age(65, 95, width = 15), by_period(2000, 2020, width = 10))

  expect_equal(length(std), 4L)
  expect_equal(names(std), c("65-80", "80-95", "2000-2010", "2010-2020"))
  expect_equal(group_names(std), c("age", "age", "period", "period"))
})

test_that("naming an includes argument renames its group", {
  std <- includes(cohort = by_age(65, 95, width = 15))
  expect_equal(group_names(std), c("cohort", "cohort"))
  expect_equal(names(std), c("65-80", "80-95"))
})

test_that("naming an include argument renames that element", {
  std <- includes(young = include_age(65, 80), old = include_age(80, 95))
  expect_equal(names(std), c("young", "old"))
  expect_equal(group_names(std), c("age", "age"))
})

test_that("an indicator can be an element and stays an indicator", {
  # Relabelling must not demote it to a plain include, which would lose the {0,1} guarantee behind
  # V = E.
  std <- includes(male = include(.i$sex == "male"))
  expect_true(is_indicator(std[[1]]))
  expect_equal(names(std), "male")
})

test_that("subsetting keeps the type", {
  std <- includes(by_age(65, 95, width = 15), by_period(2000, 2020, width = 10))
  expect_true(is_includes(std[1:2]))
  expect_equal(length(std[1:2]), 2L)
  expect_true(is_include(std[[1]]))
  expect_false(is_includes(std[[1]]))
})

test_that("renaming writes through to the elements", {
  # THE ELEMENTS ARE THE SOURCE OF TRUTH and the list names are a cache. A rename that touched only
  # the cache would revert the moment anything rebuilt from the elements, silently.
  std <- by_age(65, 95, width = 15)
  names(std)[1] <- "young"

  expect_equal(names(std), c("young", "80-95"))
  expect_equal(name(std[[1]]), "young")
  expect_equal(names(includes(std)), c("young", "80-95"))
})

test_that("group_names<- writes through, and recycles a single value", {
  std <- by_value(.i$pension, -Inf, Inf, thresholds = 5000)
  group_names(std) <- "Pension amount"

  expect_equal(group_names(std), rep("Pension amount", 2L))
  expect_equal(group_name(std[[1]]), "Pension amount")
  expect_equal(group_names(includes(std)), rep("Pension amount", 2L))

  group_names(std) <- c("a", "b")
  expect_equal(group_names(std), c("a", "b"))
})

test_that("names<- does not recycle", {
  # `names(x)[1] <- "y"` on an includes with no names yet yields a length-1 vector, and recycling
  # that would rename every element instead of the first.
  std <- by_age(65, 95, width = 15)
  expect_error({ names(std) <- "only one" }, "one name per include")
  expect_error({ group_names(std) <- c("a", "b", "c") }, "one per include")
})

test_that("renaming keeps the type and the other level", {
  std <- includes(by_age(65, 95, width = 15), by_period(2000, 2020, width = 10))
  names(std) <- c("w", "x", "y", "z")

  expect_true(is_includes(std))
  expect_equal(group_names(std), c("age", "age", "period", "period"))
})

test_that("includes() refuses anything that is not an include", {
  expect_error(includes(42), "must be an `include`")
  expect_error(includes(by_age(65, 95), "x"), "must be an `include`")
})

test_that("include() builds an indicator and refuses time", {
  expect_true(is_indicator(include(.i$sex == "male")))
  expect_true(is_include(include(.i$sex == "male")))
  expect_error(include(.t > 2010), "must not depend on time")
})

# ---- open-ended bands through the engine -------------------------------------

# AN OPEN END USED TO REACH THE ENGINE AS A MISSING BOUND AND FAIL THERE. THE
# ORACLE is additivity: the bands either side of an edge must share out the
# whole, and a band with no upper limit must equal one whose limit nobody
# reaches.
test_that("open-ended bands run through a calculation and share out the whole", {
  set.seed(8)
  lives <- data.frame(birth = datey::datey(1930 + 25 * stats::runif(1500)),
                      pension = exp(stats::rnorm(1500, 9, 1)))
  data <- simulate_exp_data(mortality_gompertz(), seed = 8, lives = lives,
                            exp_start = 2015, exp_end = 2020)
  run <- function(...) {
    unclass(aev(data, mortality = mortality_gompertz(), weight = 1, overdispersion = 1, ...))
  }
  whole <- run()

  expect_identical(run(include = include_age(75, Inf)), run(include = include_age(75, 150)))
  expect_identical(run(include = include_age(-Inf, 75)), run(include = include_age(0, 75)))
  expect_identical(run(include = include_duration(.i$birth, 75, Inf)), run(include = include_age(75, Inf)))
  expect_identical(run(include = include_period(2017, Inf)), run(include = include_period(2017, 2020)))
  expect_identical(run(include = include_period(-Inf, 2017)),
                   run(include = include_period(2015, 2017)))

  for (breakdown in list(by_age(-Inf, Inf, thresholds = c(70, 80)), by_period(-Inf, Inf, thresholds = c(2016, 2018)),
                         by_duration(.i$birth, -Inf, Inf, thresholds = 75),
                         by_value(.i$pension, -Inf, Inf, thresholds = c(5000, 10000)))) {
    parts <- run(breakdown = breakdown)
    expect_identical(sum(parts$A), whole$A)
    expect_equal(sum(parts$E), whole$E, tolerance = 1e-6)
    expect_true(all(parts$E > 0))
  }
})
