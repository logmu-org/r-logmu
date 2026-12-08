# LogMu mortality experience analysis and model fitting
#
# This file is licensed to you under the Apache Licence 2.0.
#
# Copyright (c) Tim Gordon

# `number_text()` writes a double with the fewest digits that identify it, in a
# layout that is the same on every platform and in every locale.
#
# WHAT IS TESTED WHERE. The digits were compared with the standard library's
# shortest `std::to_chars` over 21 million doubles by the development harness
# `bench/number_text_oracle.cpp`, which cannot ship: that function is missing
# from Apple's libc++ on the macOS versions CRAN builds for. This file holds
# the contract instead -- a table of expected strings that every platform's
# implementation must reproduce character for character.
#
# THE TABLE GIVES EACH DOUBLE EXACTLY, as an integer mantissa times a power of
# two, and never as a decimal literal. R's reader of decimal text is not
# correctly rounded on every platform, so `1e23` typed into R is not certain to
# be the double nearest to 10^23, and a test written that way would be testing
# R's reader. The expected strings came from an independent implementation of
# the layout over Python's `repr`, whose digits are the same shortest digits.

true_minus <- intToUtf8(0x2212L)

test_that("a double is written as its shortest text, the same on every platform", {
  cases <- list(
    #     mantissa, exponent, expected                          # the value
    list(                1,     0, "1"),                        # 1
    list(               -1,     0, "-1"),                       # -1
    list(                1,     1, "2"),                        # 2
    list(                5,     1, "10"),                       # 10
    list( 1080863910568919,   -56, "0.015"),                    # 0.015
    list(-1080863910568919,   -56, "-0.015"),                   # -0.015
    list( 3602879701896397,   -55, "0.1"),                      # 0.1
    list( 1351079888211149,   -52, "0.30000000000000004"),      # 0.1 + 0.2
    list( 6004799503160661,   -54, "0.3333333333333333"),       # 1 / 3
    list( 6004799503160661,   -53, "0.6666666666666666"),       # 2 / 3
    list(               25,     2, "100"),                      # 100
    list(            46875,     5, "1500000"),                  # 1500000
    list( 8687443681197687,   -46, "123.456"),                  # 123.456
    list(-8687443681197687,   -46, "-123.456"),                 # -123.456
    list(                1,    -1, "0.5"),                      # 0.5
    list(                1,    -2, "0.25"),                     # 0.25
    list(  884279719003555,   -48, "3.141592653589793"),        # pi
    list( 6121026514868073,   -51, "2.718281828459045"),        # exp(1)
    list( 2448832297382707,   -49, "4.35"),                     # 4.35
    list( 5404319552844595,   -54, "0.3"),                      # 0.3
    list( 3011782250804019,   -50, "2.675"),                    # 2.675
    list(        123456789,     0, "123456789"),                # 123456789
    list(                1,   -10, "0.0009765625"),             # 2^-10
    list( 4503599627370497,   -52, "1.0000000000000002"),       # 1 + 2^-52
    list( 9007199254740991,   -53, "0.9999999999999999"),       # 1 - 2^-53
    list(                1,   -52, "2.220446049250313e-16"),    # 2^-52
    list( -652483266641215,  -114, "-3.141592653589793e-20"),   # about -pi * 1e-20

    # Either side of the lower limit of plain notation, 0.000001.
    list( 5902958103587057,   -69, "0.00001"),                  # 1e-5
    list( 1821062574956607,   -67, "0.00001234"),               # 0.00001234
    list( 4722366482869645,   -72, "0.000001"),                 # 1e-6
    list( 2913700119930571,   -71, "0.000001234"),              # 0.000001234
    list(  589705514548347,   -69, "9.99e-7"),                  # 9.99e-7
    list( 2833419889721787,   -74, "1.5e-7"),                   # 1.5e-7
    list(-2833419889721787,   -74, "-1.5e-7"),                  # -1.5e-7
    list(  944473296573929,   -73, "1e-7"),                     # 1e-7

    # Either side of the upper limit of plain notation, 10^15.
    list(       6103515625,    14, "100000000000000"),          # 1e14
    list(  999999999999999,     0, "999999999999999"),          # 999999999999999
    list( 3950617248395059,    -5, "123456789012345.6"),        # 123456789012345.6
    list(      30517578125,    15, "1e15"),                     # 1e15
    list(      30517578125,    16, "2e15"),                     # 2e15
    list(   19290123283179,     6, "1.234567890123456e15"),     # 1234567890123456

    # Large values, where the double is a whole number with a long true expansion.
    list(  476837158203125,    21, "1e21"),                     # 1e21
    list( 2384185791015625,    22, "1e22"),                     # 1e22
    list( 2980232238769531,    25, "1e23"),                     # 1e23: a bound that reads back
    list(-2980232238769531,    25, "-1e23"),                    # -1e23
    list( 5147557589468029,   280, "1e100"),                    # 1e100
    list( 5043654821435445,   945, "1.5e300"),                  # 1.5e300
    list(                1,    53, "9.007199254740992e15"),     # 2^53
    list( 4503599627370497,     1, "9.007199254740994e15"),     # 2^53 + 2
    list(                1,    63, "9.223372036854776e18"),     # 2^63

    # A tie between two seventeen-digit candidates goes to the even digit:
    # the true values end ...624.25 and ...624.75.
    list( 4503599627370497,    -2, "1.1258999068426242e15"),    # 2^50 + 0.25
    list( 4503599627370499,    -2, "1.1258999068426248e15"),    # 2^50 + 0.75

    # At a power of two the doubles below are twice as dense, so the lower
    # midpoint is half as far away. Without that these two lose a digit each
    # and end ...047e-30 and ...094e-30, which read back as a neighbour.
    list(                1,   -98, "3.1554436208840472e-30"),   # 2^-98
    list(                1,   -97, "6.310887241768095e-30"),    # 2^-97

    # Just below a power of two, where the doubles above are twice as far apart.
    list( 9007199254740991,    -3, "1.1258999068426239e15"),    # 2^50 - 2^-3
    list( 9007199254740991,  -845, "3.839223843572815e-239"),   # 2^-792 - 2^-845

    # The limits of the format.
    list(                1, -1074, "5e-324"),                   # smallest subnormal
    list(               -1, -1074, "-5e-324"),
    list( 4503599627370495, -1074, "2.225073858507201e-308"),   # largest subnormal
    list(                1, -1022, "2.2250738585072014e-308"),  # smallest normal
    list( 9007199254740991,   971, "1.7976931348623157e308"),   # largest double
    list(-9007199254740991,   971, "-1.7976931348623157e308")
  )

  for (case in cases) {
    x <- case[[1L]] * 2^case[[2L]]
    expect_identical(number_text(x, use_true_minus = FALSE), case[[3L]])
  }
})

test_that("the examples in the design note come out as written", {
  expect_identical(
    number_text(c(0.015, 2, 1500000, 0.25, -0.5), use_true_minus = FALSE),
    c("0.015", "2", "1500000", "0.25", "-0.5")
  )
})

test_that("negative zero keeps its sign and zero has none", {
  expect_identical(number_text(0), "0")
  expect_identical(number_text(-0), paste0(true_minus, "0"))
  expect_identical(number_text(-0, use_true_minus = FALSE), "-0")
  expect_identical(number_text(c(0, -0, 0), use_true_minus = FALSE), c("0", "-0", "0"))
})

test_that("the minus sign is U+2212 by default, on the number and on the exponent", {
  small_negative <- -2833419889721787 * 2^-74 # -1.5e-7
  expect_identical(number_text(-2), paste0(true_minus, "2"))
  expect_identical(number_text(small_negative), paste0(true_minus, "1.5e", true_minus, "7"))
  expect_identical(Encoding(number_text(-2)), "UTF-8")

  # No hyphen anywhere unless it is asked for.
  expect_false(grepl("-", number_text(small_negative), fixed = TRUE))
  expect_identical(number_text(small_negative, use_true_minus = FALSE), "-1.5e-7")
  expect_identical(Encoding(number_text(small_negative, use_true_minus = FALSE)), "unknown")
})

test_that("a positive number never carries a sign and the exponent never a plus", {
  texts <- number_text(c(1, 0.5, 2^63, 2^-52, 2^1000), use_true_minus = FALSE)
  expect_false(any(grepl("[+-]", sub("e-", "e", texts, fixed = TRUE))))
  expect_false(any(grepl("+", texts, fixed = TRUE)))
})

test_that("the decimal mark is a full stop whatever R's own setting", {
  old <- options(OutDec = ",")
  on.exit(options(old))
  expect_identical(number_text(0.015), "0.015")
  expect_identical(number_text(1 / 3), "0.3333333333333333")
})

test_that("it is vectorised and takes integers", {
  expect_identical(number_text(1:3), c("1", "2", "3"))
  expect_identical(number_text(c(10L, -20L), use_true_minus = FALSE), c("10", "-20"))
  expect_identical(number_text(numeric(0)), character(0))
  expect_identical(number_text(integer(0)), character(0))
})

test_that("whole numbers and binary fractions read back to the same double", {
  # ONLY VALUES R'S OWN READER RECOVERS EXACTLY ARE USED HERE. `as.numeric()`
  # is not correctly rounded: on 2026-11-19, R 4.6.1 on Windows read "0.061657"
  # as the double one unit in the last place above 61657 / 10^6, where Python
  # reads it as that quotient. Eight of 128,574 such short decimals went wrong,
  # so they cannot be the test. A whole number, and a whole number over a power
  # of two up to 2^10, has a decimal expansion of at most fifteen digits that
  # is exactly the double, and R reads those without rounding at all.
  numerators <- seq(1, 99999, by = 7)
  for (power in 0:10) {
    x <- numerators / 2^power
    expect_identical(as.numeric(number_text(x, use_true_minus = FALSE)), x)
    expect_identical(as.numeric(number_text(-x, use_true_minus = FALSE)), -x)
  }
})

test_that("whole numbers up to 2^53 are written out in full below 10^15", {
  whole <- c(1, 9, 10, 99, 100, 12345, 2^31, 2^40, 10^14, 10^15 - 1)
  expect_identical(
    number_text(whole),
    c("1", "9", "10", "99", "100", "12345", "2147483648", "1099511627776",
      "100000000000000", "999999999999999")
  )
})

test_that("only finite numbers are accepted", {
  expect_error(number_text(NA_real_), "must be finite numbers")
  expect_error(number_text(NaN), "must be finite numbers")
  expect_error(number_text(Inf), "must be finite numbers")
  expect_error(number_text(-Inf), "must be finite numbers")
  expect_error(number_text(c(1, NA, 3)), "must be finite numbers")
  expect_error(number_text(NA_integer_), "must be finite numbers")
  expect_error(number_text("1"), "must be finite numbers")
  expect_error(number_text(TRUE), "must be finite numbers")
  expect_error(number_text(NULL), "must be finite numbers")
  expect_error(number_text(factor(1)), "must be finite numbers")
})

test_that("the binding itself refuses a value that is not finite", {
  expect_error(cpp_number_text(NaN, TRUE), "must be finite")
  expect_error(cpp_number_text(c(1, Inf), FALSE), "must be finite")
})

test_that("`use_true_minus` must be a single TRUE or FALSE", {
  expect_error(number_text(1, use_true_minus = NA), "must be TRUE or FALSE")
  expect_error(number_text(1, use_true_minus = c(TRUE, FALSE)), "must be TRUE or FALSE")
  expect_error(number_text(1, use_true_minus = "yes"), "must be TRUE or FALSE")
  expect_error(number_text(1, use_true_minus = 1), "must be TRUE or FALSE")
})
