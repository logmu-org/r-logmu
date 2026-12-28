# LogMu mortality experience analysis and model fitting
#
# This file is licensed to you under the Apache Licence 2.0.
#
# Copyright (c) Tim Gordon

# `fit_model()` is where the model syntax and the Newton-Raphson loop meet. The loop
# itself is tested in `test-veil_fit.R` against the engine entry point; what is
# tested here is everything R does around it -- the model, the Z scale, the
# result, the fitted mortality and the failure messages.
#
# THE ORACLES ARE ANALYTIC AND COME FROM `aev()`, which is a different recipe:
#
#   * one constant covariate       beta_hat = log(Aw / Ew) on the reference
#   * disjoint indicators          the same, group by group, with a DIAGONAL
#                                  variance of 1/A_j -- and at three terms that
#                                  is what witnesses the packed-triangle
#                                  convention, which two terms cannot see
#   * the fitted mortality         an A/E on it must come out at exactly one,
#                                  because the score is zero at the optimum

reference <- mortality_const(log_mu = -4)
basis <- settings()

fit_data <- exp_data(
  list(
    birth     = datey::datey(c(1945, 1950, 1955, 1940, 1948)),
    pension   = c(5000, 12000, 30000, 8000, 15000),
    male      = c(TRUE, FALSE, TRUE, FALSE, TRUE),
    E2R_start = datey::datey(rep(2015, 5)),
    E2R_end   = datey::datey(c(2020, 2020, 2018, 2020, 2019)),
    E2R_died  = c(FALSE, FALSE, TRUE, FALSE, TRUE)
  ),
  exp_start = datey::datey(2015),
  exp_end   = datey::datey(2020)
)

# Three groups, each with a death, so every coefficient is finite.
# Text reaches the engine encoded, with its categories declared.
groups <- category_domain(labels = c("a", "b", "c"))

group_data <- exp_data(
  list(
    birth     = datey::datey(c(1945, 1950, 1955, 1940, 1948, 1952, 1938, 1960, 1943)),
    group     = encode(c("a", "a", "a", "b", "b", "b", "c", "c", "c"), groups),
    pension   = c(5000, 12000, 30000, 8000, 15000, 22000, 4000, 9000, 40000),
    E2R_start = datey::datey(rep(2015, 9)),
    E2R_end   = datey::datey(c(2020, 2018, 2020, 2019, 2020, 2020, 2020, 2017, 2020)),
    E2R_died  = c(TRUE, FALSE, FALSE, TRUE, FALSE, TRUE, FALSE, TRUE, TRUE)
  ),
  exp_start = datey::datey(2015),
  exp_end   = datey::datey(2020)
)

intercept_model <- model(ref_mortality = reference, variables = variables(level = 1))

# The bound the stopping rule promises.
#
# The loop stops when the gain still available in L falls below `L_tolerance`, and
# that gain is `lambda^2 / (2 Omega Z)`. Converting to a distance in beta: the
# loss in L* from being off by d is `d^2 I* / 2` with `I* = Omega^-1 Ew`, so
#
#     d <= sqrt(2 L_tolerance Omega^2 Z / Ew)
#
# and `Ew` at the optimum is `Aw`. SO OMEGA AND Z DO MOVE WHERE THE LOOP STOPS,
# even though neither moves the maximum -- which is why two fits differing only
# in Z are NOT equal to the bit, and each is checked against the analytic answer
# within its own bound instead.
#
# NOT IN UNITS OF THE REPORTED STANDARD ERROR, which is a different quantity
# once the weight is not an indicator.
beta_bound <- function(A, L_tolerance = 1e-6, overdispersion = 1, Z = 1) {
  sqrt(2 * L_tolerance * overdispersion^2 * Z / A)
}

# ---- model() ---------------------------------------------------------------

test_that("model() holds a reference mortality and its variables", {
  m <- model(ref_mortality = reference, variables = variables(a = 1, b = .x))
  expect_true(is_model(m))
  expect_identical(length(m$variables), 2L)
  expect_identical(m$ref_mortality$kind, "obj")
})

test_that("model() takes a pronoun expression as its reference", {
  m <- model(ref_mortality = ~ -10.5 + 0.09 * .x, variables = variables(level = 1))
  expect_true(is_model(m))
  # Anything held fixed lives in the reference, which is already an offset, so
  # fixed effects need no feature of their own.
  expect_true(it_uses_t(m$ref_mortality))
})

test_that("model() refuses what it cannot fit", {
  expect_error(model(variables = variables(level = 1)), "`ref_mortality` is required")
  expect_error(model(ref_mortality = reference), "`variables` is required")
  expect_error(model(ref_mortality = reference, variables = variable(.x)),
               "must be a `variables` object")
  expect_error(model(ref_mortality = reference, variables = variables()),
               "at least one covariate")
  expect_error(model(ref_mortality = include_age(65, 95), variables = variables(level = 1)),
               "only reference `mortality` and `variation` objects")
})

# ---- the analytic oracle ---------------------------------------------------

test_that("one constant covariate finds log(A/E) on the reference", {
  # log mu = log mu_ref + beta, so L is maximised where exp(beta) Ew = Aw and
  # beta_hat = log(Aw / Ew) taken at beta = 0 -- which is exactly the A and the
  # E of an A/E on the reference mortality. A different recipe supplies it.
  a <- aev(fit_data, mortality = reference, weight = 1, overdispersion = 1, settings = basis)
  f <- fit_model(fit_data, intercept_model, weight = 1, overdispersion = 1, settings = basis)

  expect_true(is_fit(f))
  expect_lt(abs(unname(f$beta) - log(a$A / a$E)), beta_bound(a$A))
  expect_lte(f$predicted_gain, 1e-6)
})

test_that("the fitted mortality is a mortality that the data is neutral against", {
  # THE SCORE IS ZERO AT THE OPTIMUM, so `Ew` on the fitted mortality equals
  # `Aw`: an A/E on it must come out at one. That checks the coefficient, the
  # rebuilt AST and the mortality wrapper in a single statement, and it goes
  # back through the engine rather than through R arithmetic.
  f <- fit_model(fit_data, intercept_model, weight = 1, overdispersion = 1, settings = basis)

  expect_true(is_mortality(f$mortality))
  fitted <- f$mortality
  a <- aev(fit_data, mortality = fitted, weight = 1, overdispersion = 1, settings = basis)
  expect_equal(a$A / a$E, 1, tolerance = 1e-5)

  # And it says the same thing as the arithmetic, read directly.
  expect_equal(
    log_mu(fitted, list(birth = datey::datey(1950)), datey::datey(2018)),
    -4 + unname(f$beta)
  )
})

test_that("a fitted model serves as the reference of the next one", {
  # Layered fitting comes for nothing once the coefficients are numbers. Fitting
  # the same covariate again against the fitted mortality has nothing left to
  # find, so the second coefficient must be zero.
  first <- fit_model(fit_data, intercept_model, weight = 1, overdispersion = 1, settings = basis)
  again <- model(ref_mortality = first$mortality, variables = variables(level = 1))
  second <- fit_model(fit_data, again, weight = 1, overdispersion = 1, settings = basis)

  a <- aev(fit_data, mortality = reference, weight = 1, overdispersion = 1, settings = basis)
  expect_lt(abs(unname(second$beta)), 2 * beta_bound(a$A))
})

test_that("the variance and the penalty are what the A/E says they must be", {
  # For the intercept-only model both collapse onto the reference A/E:
  # Var(beta_hat) = Omega Ew^2 / Aw^2 = V / (A E), because Ew = Aw at the
  # maximum and V already carries Omega. With a lives weight that is 1 / A.
  a <- aev(fit_data, mortality = reference, weight = 1, overdispersion = 1, settings = basis)
  f <- fit_model(fit_data, intercept_model, weight = 1, overdispersion = 1, settings = basis)

  expect_equal(unname(f$variance[1, 1]), 1 / a$A, tolerance = 2 * beta_bound(a$A))

  # `p = k` EXACTLY where `w^2 = w`, so for lives, and then L_P is -AIC/2.
  expect_equal(f$p, 1)
  expect_equal(f$L_P, f$L - 1)
})

test_that("a time-varying covariate fits, and both score equations come out zero", {
  # AGE IS THE COMMONEST COVARIATE THERE IS -- Gompertz is `log mu = a + b x` --
  # and `.x` is a `durationy`, so this is the path where `X_j X_l` would ask for
  # `durationy * durationy` if the recipe did not coerce every term once.
  #
  # THE ORACLE IS BOTH SCORE EQUATIONS AT ONCE, and each is an A/E on the FITTED
  # mortality with a different weight. At the optimum every term's score is
  # zero, `Aw X_j = Ew X_j`, and an A/E weighted by `X_j` is exactly that ratio.
  # So the level term says an unweighted A/E is one, and the age term says an
  # age-weighted A/E is one. Nothing here recomputes what the fit computed.
  two_terms <- model(ref_mortality = reference, variables = variables(level = 1, age = .x))
  f <- fit_model(fit_data, two_terms, weight = 1, overdispersion = 1, settings = basis)

  expect_identical(length(f$beta), 2L)
  expect_true(all(is.finite(f$beta)))

  fitted <- f$mortality
  level_score <- aev(fit_data, mortality = fitted, weight = 1, overdispersion = 1, settings = basis)
  # `.x * 1` RATHER THAN `.x`, and the reason is worth stating: an A/E also forms
  # `V = Omega Ew^2`, and `durationy * durationy` is undefined, so a bare
  # duration cannot be an A/E weight. `fit_model()` itself has no such trouble -- its
  # recipe coerces every term through `ToDouble` once, which is exactly why age
  # works as a covariate.
  age_score <- aev(fit_data, mortality = fitted, weight = .x * 1, overdispersion = 1, settings = basis)

  expect_equal(level_score$A / level_score$E, 1, tolerance = 1e-4)
  expect_equal(age_score$A / age_score$E, 1, tolerance = 1e-4)

  # Two terms, so the variance has a genuine off-diagonal: age and level are
  # informative about each other, unlike the disjoint indicators below.
  expect_identical(dim(f$variance), c(2L, 2L))
  expect_false(f$variance[1, 2] == 0)
  expect_identical(f$variance[1, 2], f$variance[2, 1])
})

# ---- three terms, which is the smallest case that sees the packing ---------

test_that("disjoint indicators fit group by group, with a diagonal variance", {
  # Each group is its own intercept-only problem, so beta_j = log(A_j / E_j) and
  # the terms do not inform each other at all: the information is diagonal and
  # so is the variance, at 1 / A_j for a lives weight.
  #
  # THREE TERMS IS THE POINT. At two, the row-major and column-major upper
  # packings are the same sequence, so a transposed unpacking cannot be seen.
  terms <- variables(one = .i$group == "a", two = .i$group == "b", three = .i$group == "c")
  f <- fit_model(group_data, model(ref_mortality = reference, variables = terms), weight = 1, overdispersion = 1,
           settings = basis)

  groups <- c("a", "b", "c")
  per_group <- lapply(1:3, function(g) {
    aev(group_data, mortality = reference, weight = 1, overdispersion = 1,
        include = include(.i$group == groups[[g]]), settings = basis)
  })

  for (g in 1:3) {
    a <- per_group[[g]]
    expect_lt(abs(unname(f$beta[[g]]) - log(a$A / a$E)), beta_bound(a$A))

    # The variance is read AT beta_hat, so it carries the same first-order error
    # the stopping rule allows in beta.
    expect_equal(unname(f$variance[g, g]), 1 / a$A, tolerance = 2 * beta_bound(a$A))
  }

  off <- f$variance[upper.tri(f$variance)]
  expect_equal(off, rep(0, 3L))
  expect_equal(f$p, 3)
  expect_identical(dimnames(f$variance), list(c("one", "two", "three"),
                                              c("one", "two", "three")))
})

test_that("variables(.disjoint = TRUE) gives a BIT-IDENTICAL fit, by a shorter route", {
  # `variables(.disjoint = TRUE)` asserts something extra about the same terms, and the engine
  # verifies it against the data before compiling. What it then omits are
  # integrals that are identically zero, so the answer cannot move by so much as
  # a bit -- which is the strongest statement available and the reason the
  # structural witnesses in `test-veil_fit.R` exist at all.
  plain <- variables(one = .i$group == "a", two = .i$group == "b", three = .i$group == "c")
  asserted <- variables(.i$group == "a", .i$group == "b", .i$group == "c", .disjoint = TRUE)

  a <- fit_model(group_data, model(ref_mortality = reference, variables = plain), weight = 1, overdispersion = 1, settings = basis)
  b <- fit_model(group_data, model(ref_mortality = reference, variables = asserted), weight = 1, overdispersion = 1, settings = basis)

  expect_identical(unname(a$beta), unname(b$beta))
  expect_identical(a$L, b$L)
  expect_identical(a$p, b$p)
  expect_identical(unname(a$variance), unname(b$variance))
})

test_that("a false variables(.disjoint = TRUE) assertion stops the fit", {
  # R can only see that a term does not use `.t`; whether two terms overlap is a
  # property of the data, so the engine walks it once before compiling. A wrong
  # claim is an error rather than a quiet fallback to the full triangle: the
  # right answer computed anyway would leave the user believing something about
  # their data that is not true.
  overlapping <- variables(.i$group == "a", .i$group != "b", .disjoint = TRUE)
  m <- model(ref_mortality = reference, variables = overlapping)

  expect_error(fit_model(group_data, m, weight = 1, overdispersion = 1, settings = basis), "no individual is in more than one")
  expect_error(fit_model(group_data, m, weight = 1, overdispersion = 1, settings = basis), "terms 1 and 2 overlap")

  # The same terms without the claim are an ordinary, correct fit.
  honest <- variables(.i$group == "a", .i$group != "b")
  expect_true(is_fit(fit_model(group_data, model(ref_mortality = reference, variables = honest), weight = 1, overdispersion = 1,
                         settings = basis)))
})

test_that("disjointness survives multiplication by a shape, and is still verified", {
  # `I_j I_l = 0` implies `I_j phi * I_l phi = 0`, so the assertion carries
  # through `* shape` -- and the engine checks the terms it is actually given.
  shaped <- variables(.i$group == "a", .i$group == "b", .i$group == "c", .disjoint = TRUE) * variable(.x)
  expect_true(is_disjoint(shaped))

  f <- fit_model(group_data, model(ref_mortality = reference, variables = shaped), weight = 1, overdispersion = 1, settings = basis)
  expect_true(is_fit(f))

  plain <- variables(.i$group == "a", .i$group == "b", .i$group == "c") * variable(.x)
  g <- fit_model(group_data, model(ref_mortality = reference, variables = plain), weight = 1, overdispersion = 1, settings = basis)
  expect_identical(unname(f$beta), unname(g$beta))
})

test_that("residuals() on a fit says where residuals come from", {
  # Without a method `residuals()` falls through to `residuals.default`, which
  # returns a silent NULL. A fit keeps no data, so the answer is a message
  # pointing at `aev()` on the fitted mortality.
  f <- fit_model(fit_data, intercept_model, weight = 1, overdispersion = 1, settings = basis)
  expect_error(residuals(f), "keeps no data")
  expect_error(residuals(f), "aev\\(exp_data, mortality = fitted\\$mortality")
})

# ---- the Z scale -----------------------------------------------------------

test_that("the Z scale is exactly one where `w^2 = w`", {
  # MEASURED, NOT ASSUMED. There is no structural shortcut in R any more; Z is
  # read from the population pass in every case, and these are `expect_identical()`
  # because the engine's answer is 1 to the bit. That includes the bare logical
  # column, which R could never prove from the expression and the engine proves
  # from the data.
  expect_identical(fit_model(fit_data, intercept_model, weight = 1, overdispersion = 1, settings = basis)$Z, 1)
  expect_identical(fit_model(fit_data, intercept_model, weight = 1, overdispersion = 1, settings = basis)$Z, 1)
  expect_identical(
    fit_model(fit_data, intercept_model, weight = .i$pension > 10000, overdispersion = 1, settings = basis)$Z,
    1
  )
  expect_identical(fit_model(fit_data, intercept_model, weight = .i$male, overdispersion = 1, settings = basis)$Z, 1)
})

test_that("a fit makes exactly one pass outside the iteration, whatever the weight", {
  # ONE `cpp_veil_run()`, always: the header's population numbers and the
  # test-mortality A/E are two blocks of it. Z is then read from that run rather
  # than costing a run of its own, so the weighted case pays what it always did
  # and the unweighted case pays one pass for a header.
  count <- function(...) {
    runs <- 0L
    original <- cpp_veil_run
    local_mocked_bindings(
      cpp_veil_run = function(...) {
        runs <<- runs + 1L
        original(...)
      }
    )
    fit_model(fit_data, intercept_model, overdispersion = 1, settings = basis, ...)
    runs
  }

  expect_identical(count(weight = 1), 1L)
  expect_identical(count(weight = .i$pension), 1L)
  expect_identical(count(Z = 3, weight = .i$pension), 1L)
})

test_that("the engine makes `Ew^2 = Ew` exactly where `w^2 = w`", {
  # THIS IS WHAT `p = k` FOR AN INDICATOR WEIGHT RESTS ON, and it is the engine's
  # property rather than R's: `passFoldIndicatorSquares` rewrites `w * w` to `w`
  # wherever `w` is zero or one, sharing then makes `Ew^2` the same accumulator
  # as `Ew`, and the ratio is 1 to the bit rather than to a tolerance. R used to
  # carry a structural shortcut returning 1 for the first three cases below; it
  # was deleted on 2026-09-14 because the engine proves strictly more than it
  # could. IF THIS TEST EVER FAILS that shortcut is load-bearing again.
  zero_one_data <- exp_data(
    list(
      birth     = datey::datey(c(1945, 1950, 1955, 1940, 1948)),
      pension   = c(5000, 12000, 30000, 8000, 15000),
      male      = c(TRUE, FALSE, TRUE, FALSE, TRUE),
      flag      = c(1, 0, 1, 1, 0),
      half      = c(1, 0.5, 1, 1, 0),
      E2R_start = datey::datey(rep(2015, 5)),
      E2R_end   = datey::datey(c(2020, 2020, 2018, 2020, 2019)),
      E2R_died  = c(FALSE, FALSE, TRUE, FALSE, TRUE)
    ),
    exp_start = datey::datey(2015),
    exp_end   = datey::datey(2020)
  )
  columns <- exp_data_columns(zero_one_data)
  clicks <- time_scale_clicks(1 / 4)
  test_ast <- it_obj(mortality_default())

  measured <- function(weight_ast) {
    d <- fit_population(test_ast, weight_ast, NULL, columns, clicks, 1L)
    d$Ew2 / d$Ew
  }

  # What R could prove from the expression alone.
  expect_identical(measured(NULL), 1)
  expect_identical(measured(it_capture(quote(1), environment())), 1)
  expect_identical(measured(it_capture(quote(.i$pension > 10000), environment())), 1)

  # What only the engine can prove, because it needs the data: a bare logical
  # column, and a double column the scan finds holding nothing but 0 and 1.
  expect_identical(measured(it_capture(quote(.i$male), environment())), 1)
  expect_identical(measured(it_capture(quote(.i$flag), environment())), 1)

  # The controls. One value of 0.5 in an otherwise 0/1 column stops the fold,
  # and an amount weight is nowhere near 1, so none of the above is vacuous.
  expect_false(isTRUE(all.equal(measured(it_capture(quote(.i$half), environment())), 1)))
  expect_gt(measured(it_capture(quote(.i$pension), environment())), 100)
})

test_that("an amount weight uses the default mortality rather than refusing", {
  # It used to be an error. The default is fixed and shared, which is what Z
  # needs -- one yardstick beats a good one.
  f <- fit_model(fit_data, intercept_model, weight = .i$pension, overdispersion = 1, settings = basis)
  named <- fit_model(fit_data, intercept_model, weight = .i$pension, overdispersion = 1,
               test_mortality = mortality_default(), settings = basis)

  # THE SIGNATURE DEFAULT IS NEVER EVALUATED, so the default is named twice --
  # once for `?fit` and once in the code. This is what stops them drifting.
  expect_identical(f, named)
  expect_false(isTRUE(all.equal(f$Z, 1)))
})

test_that("an explicit Z wins even where the measurement would have given one", {
  # A caller forcing a common scale across a set of runs gets the number they
  # asked for rather than the 1 this particular run measures.
  f <- fit_model(fit_data, intercept_model, weight = 1, overdispersion = 1, Z = 4, settings = basis)
  expect_identical(f$Z, 4)
  expect_equal(f$p, 1 / 4)
})

test_that("a test mortality and an explicit Z are alternatives, not a pair", {
  expect_error(
    fit_model(fit_data, intercept_model, weight = .i$pension, overdispersion = 1,
        test_mortality = mortality_gompertz(), Z = 2, settings = basis),
    "Give either `test_mortality` or `Z`, not both"
  )
})

test_that("Z from a test mortality is V/E on a run pinned at overdispersion one", {
  # THE PIN MATTERS. The engine returns `V = Omega Ew^2` for the Omega of the
  # run that produced it, so only at Omega = 1 is `V/E` equal to `Ew^2/Ew`.
  # Using the fit's own Omega would scale L and p together -- invisible in any
  # ranking, and wrong in the calibration that says a change of one is
  # significant.
  test_mortality <- mortality_gompertz()
  scale <- aev(fit_data, mortality = test_mortality, weight = .i$pension, overdispersion = 1,
               settings = settings())
  expected <- scale$V / scale$E

  f <- fit_model(fit_data, intercept_model, weight = .i$pension, overdispersion = 3, test_mortality = test_mortality,
           settings = settings())

  expect_equal(f$Z, expected)

  # Not the same as reading it off a run at the fit's own overdispersion.
  wrong <- aev(fit_data, mortality = test_mortality, weight = .i$pension, overdispersion = 3,
               settings = settings())
  expect_false(isTRUE(all.equal(f$Z, wrong$V / wrong$E)))
})

test_that("Z as a number is taken as given", {
  f <- fit_model(fit_data, intercept_model, weight = .i$pension, overdispersion = 1, Z = 2500, settings = basis)
  expect_identical(f$Z, 2500)
})

test_that("Z rescales L and p but never beta", {
  # L = Z^-1 L*, and p = Z^-1 tr(J I^-1), so both scale together and the
  # argument of the maximum does not move at all.
  one <- fit_model(fit_data, intercept_model, weight = .i$pension, overdispersion = 1, Z = 1000, settings = basis)
  two <- fit_model(fit_data, intercept_model, weight = .i$pension, overdispersion = 1, Z = 2000, settings = basis)

  # Z scales the convergence test as well, so the two stop at slightly different
  # points. Each is checked against the analytic maximum within its own bound.
  weighted <- aev(fit_data, mortality = reference, weight = .i$pension, overdispersion = 1, settings = basis)
  target <- log(weighted$A / weighted$E)
  expect_lt(abs(unname(one$beta) - target), beta_bound(weighted$A, Z = 1000))
  expect_lt(abs(unname(two$beta) - target), beta_bound(weighted$A, Z = 2000))

  expect_equal(two$L, one$L / 2, tolerance = 1e-6)
  expect_equal(two$p, one$p / 2, tolerance = 1e-6)
})

test_that("a Z that is not a usable scale is refused", {
  # `Z` is an ordinary value rather than a pronoun expression, so all three
  # are now caught by the same check rather than the last one falling to the
  # parser.
  for (bad in list(0, -1, c(1, 2), NA_real_, Inf, "1")) {
    expect_error(fit_model(fit_data, intercept_model, weight = 1, overdispersion = 1, Z = bad, settings = basis),
                 "single positive finite number")
  }
})

# ---- overdispersion --------------------------------------------------------

test_that("overdispersion scales L and the variance but never beta", {
  # L* = Omega^-1 (Aw log mu - Ew), so Omega does not move the maximum; it
  # scales the likelihood, and it scales the sandwich variance once.
  one <- fit_model(fit_data, intercept_model, weight = 1, overdispersion = 1, settings = settings())
  two <- fit_model(fit_data, intercept_model, weight = 1, overdispersion = 2, settings = settings())

  # Omega does not move the maximum, but it does move where the loop stops:
  # the convergence test divides the gain still available by `Omega Z`, so a
  # larger Omega stops sooner. Each is checked against the analytic answer
  # within its own bound rather than against the other to the bit.
  a <- aev(fit_data, mortality = reference, weight = 1, overdispersion = 1, settings = basis)
  target <- log(a$A / a$E)
  expect_lt(abs(unname(one$beta) - target), beta_bound(a$A))
  expect_lt(abs(unname(two$beta) - target), beta_bound(a$A, overdispersion = 2))
  expect_equal(two$L, one$L / 2, tolerance = 1e-5)
  expect_equal(two$variance[1, 1], one$variance[1, 1] * 2, tolerance = 1e-5)

  # Omega cancels in `J I^-1`, so the penalty does not move.
  expect_equal(two$p, one$p, tolerance = 1e-5)
  expect_identical(two$overdispersion, 2)
})

test_that("weight and overdispersion are required, here as everywhere", {
  expect_error(fit_model(fit_data, intercept_model, weight = 1), "`overdispersion` is required")
  expect_error(fit_model(fit_data, intercept_model, overdispersion = 1), "`weight` is required")
  expect_error(fit_model(fit_data, intercept_model, weight = NULL, overdispersion = 1),
               "`weight` is required")
})

# ---- the iteration ---------------------------------------------------------

test_that("the answer does not depend on where beta started", {
  # The objective is strictly concave for a non-negative weight, so there is one
  # maximum and every start must reach it.
  a <- aev(fit_data, mortality = reference, weight = 1, overdispersion = 1, settings = basis)
  target <- log(a$A / a$E)

  for (start in list(0, 3, -3, 6)) {
    f <- fit_model(fit_data, intercept_model, weight = 1, overdispersion = 1, start = start, settings = basis)
    expect_lt(abs(unname(f$beta) - target), beta_bound(a$A))
  }
})

test_that("a start of the wrong shape is refused", {
  expect_error(fit_model(fit_data, intercept_model, weight = 1, overdispersion = 1, start = c(0, 0), settings = basis),
               "must be 1 finite number, one for each model term")
  expect_error(fit_model(fit_data, intercept_model, weight = 1, overdispersion = 1, start = NA_real_, settings = basis),
               "must be 1 finite number")
})

test_that("a tighter tolerance costs iterations and buys accuracy", {
  loose <- fit_model(fit_data, intercept_model, weight = 1, overdispersion = 1, L_tolerance = 1e-2, settings = basis)
  tight <- fit_model(fit_data, intercept_model, weight = 1, overdispersion = 1, L_tolerance = 1e-10, settings = basis)

  expect_lte(loose$iterations, tight$iterations)
  expect_lt(tight$predicted_gain, loose$predicted_gain)
  expect_lte(tight$predicted_gain, 1e-10)
})

test_that("the numerical-method arguments are passed through and checked", {
  # The ceiling on armijo is one half: that is exactly what a full Newton step
  # delivers on a quadratic, so anything at or above it rejects the full step
  # near the optimum and the iteration cannot finish.
  expect_error(fit_model(fit_data, intercept_model, weight = 1, overdispersion = 1, armijo = 0.5, settings = basis),
               "strictly between 0 and 0.5")
  expect_error(fit_model(fit_data, intercept_model, weight = 1, overdispersion = 1, armijo = 0, settings = basis),
               "strictly between 0 and 0.5")
  expect_error(fit_model(fit_data, intercept_model, weight = 1, overdispersion = 1, max_iterations = 0, settings = basis),
               "at least one")
})

test_that("a fit that runs out of iterations fails rather than returning", {
  # A fit returns a fit or it fails: not converged is also not a fit.
  expect_error(
    fit_model(fit_data, intercept_model, weight = 1, overdispersion = 1, start = 6, max_iterations = 2, settings = basis),
    "did not converge in 2 iterations"
  )
})

# ---- failure ---------------------------------------------------------------

test_that("a collinear model fails, naming the term and what it duplicates", {
  # THE PIVOT NAMES WHERE THE DEPENDENCY WAS DETECTED, NOT THE CULPRIT: with
  # terms 1 and 3 identical it is term 3 that cannot be added, because 1 and 2
  # are still independent between them. The message must therefore say what
  # term 3 is a combination of, never that term 3 is the bad one.
  terms <- variables(level = 1, male = .i$male, again = 1)
  m <- model(ref_mortality = reference, variables = terms)

  expect_error(fit_model(fit_data, m, weight = 1, overdispersion = 1, settings = basis), "not identifiable")
  expect_error(fit_model(fit_data, m, weight = 1, overdispersion = 1, settings = basis), "Term 3 \\(again\\)")
  expect_error(fit_model(fit_data, m, weight = 1, overdispersion = 1, settings = basis), "linear combination of the terms before it")

  # And it names the actual dependency: `again` is one times `level`.
  expect_error(fit_model(fit_data, m, weight = 1, overdispersion = 1, settings = basis), "\\[1\\] level")
})

test_that("include narrows the population the fit sees", {
  restricted <- fit_model(group_data, intercept_model, weight = 1, overdispersion = 1,
                    include = include(.i$group == "a"), settings = basis)
  a <- aev(group_data, mortality = reference, weight = 1, overdispersion = 1,
           include = include(.i$group == "a"), settings = basis)

  expect_lt(abs(unname(restricted$beta) - log(a$A / a$E)), beta_bound(a$A))

  whole <- fit_model(group_data, intercept_model, weight = 1, overdispersion = 1, settings = basis)
  expect_false(isTRUE(all.equal(unname(restricted$beta), unname(whole$beta))))
})

test_that("fit_model() refuses a breakdown-shaped include", {
  expect_error(
    fit_model(group_data, intercept_model, weight = 1, overdispersion = 1,
        include = includes(include(.i$group == "a"), include(.i$group == "b")),
        settings = basis),
    "takes a single `include`"
  )
})

# ---- the result ------------------------------------------------------------

test_that("coef() and vcov() give the fitted coefficients and their variance", {
  terms <- variables(one = .i$group == "a", two = .i$group == "b", three = .i$group == "c")
  f <- fit_model(group_data, model(ref_mortality = reference, variables = terms), weight = 1, overdispersion = 1, settings = basis)

  expect_identical(coef(f), f$beta)
  expect_identical(names(coef(f)), c("one", "two", "three"))
  expect_identical(vcov(f), f$variance)
  expect_identical(dim(vcov(f)), c(3L, 3L))
  expect_equal(vcov(f), t(vcov(f)))
})

test_that("an unnamed covariate is labelled by the expression the user wrote", {
  # Naming variables is not usual practice, so the label falls back to what
  # they actually wrote, which identifies the term better than `X1` would.
  f <- fit_model(fit_data, model(ref_mortality = reference, variables = variables(.i$male)), weight = 1, overdispersion = 1,
           settings = basis)
  expect_identical(names(coef(f)), ".i$male")
})

test_that("the coefficient table gives both widths, each defined", {
  # `std_error` is one standard deviation, `conf_95pc` the 95% half-width the
  # A/E charts draw -- the same multiplier, so the table and the chart agree.
  f <- fit_model(group_data, model(reference, variables(a = .i$group == "a", b = .i$group == "b")), weight = 1, overdispersion = 1,
           settings = basis)
  table <- fit_coefficient_table(f)

  expect_identical(names(table), c("estimate", "std_error", "conf_95pc"))
  expect_identical(rownames(table), c("a", "b"))
  expect_equal(table$estimate, unname(f$beta))
  expect_equal(table$std_error, unname(sqrt(diag(f$variance))))
  expect_equal(table$conf_95pc, aev_z_975 * table$std_error)
  expect_equal(table$conf_95pc / table$std_error, rep(1.9599639845400540, 2L))
})

test_that("summary() of a fit carries the tables and a fit prints as its summary", {
  f <- fit_model(group_data, model(reference, variables(a = .i$group == "a", b = .i$group == "b",
                                                  age = .x - 70)), weight = 1, overdispersion = 1,
           settings = basis)
  s <- summary(f)

  expect_s3_class(s, "summary.fit")
  expect_identical(s$coefficients, fit_coefficient_table(f))
  expect_identical(s$terms, 3L)
  expect_identical(s$L_P, f$L_P)

  # THE CORRELATION IS THE COVARIANCE SCALED BY ITS OWN STANDARD ERRORS: ones on
  # the diagonal, symmetric, and every entry within [-1, 1] whatever the units
  # of the coefficients -- a shift for `a`, per year for `age`.
  expect_equal(unname(diag(s$correlation)), rep(1, 3L))
  expect_equal(s$correlation, t(s$correlation))
  expect_true(all(abs(s$correlation) <= 1 + 1e-12))
  errors <- sqrt(diag(f$variance))
  expect_equal(s$correlation * outer(errors, errors), f$variance)
  expect_identical(dimnames(s$correlation), dimnames(f$variance))

  # One view: the fit prints exactly what its summary prints.
  expect_identical(capture.output(print(f)), capture.output(print(s)))
})

test_that("the correlation prints as a strictly lower triangle, and not for one term", {
  f <- fit_model(group_data, model(reference, variables(a = .i$group == "a", b = .i$group == "b",
                                                  age = .x - 70)), weight = 1, overdispersion = 1,
           settings = basis)
  printed <- capture.output(print(f))
  at <- which(printed == "correlation")
  expect_length(at, 1L)

  # Header row names the first two terms, rows are the last two; the upper
  # triangle and the diagonal are blank, so the `b` row has one number and the
  # `age` row two.
  expect_match(printed[[at + 1L]], "^ +a +b$")
  expect_match(printed[[at + 2L]], "^b +-?[0-9]\\.[0-9]{2} *$")
  expect_match(printed[[at + 3L]], "^age +-?[0-9]\\.[0-9]{2} +-?[0-9]\\.[0-9]{2}$")

  one <- fit_model(fit_data, intercept_model, weight = 1, overdispersion = 1, settings = basis)
  expect_false(any(capture.output(print(one)) == "correlation"))
})

test_that("the sign in the header is a real plus-minus only where the session can show it", {
  # `\u00b1` where the session is UTF-8, which R 4.2+ is on every platform; the
  # ASCII fallback is what a C-locale check box sees. Both branches are exercised
  # by mocking the locale query rather than by changing the locale.
  local_mocked_bindings(l10n_info = function() list(`UTF-8` = TRUE), .package = "base")
  expect_identical(plus_minus(), "\u00b1")
  expect_match(capture.output(print(fit_model(fit_data, intercept_model, weight = 1, overdispersion = 1, settings = basis))),
               "\u00b1 [0-9.]+ \\(1 sd\\)", all = FALSE)

  local_mocked_bindings(l10n_info = function() list(`UTF-8` = FALSE), .package = "base")
  expect_identical(plus_minus(), "+/-")
  expect_match(capture.output(print(fit_model(fit_data, intercept_model, weight = 1, overdispersion = 1, settings = basis))),
               "\\+/- [0-9.]+ \\(1 sd\\)", all = FALSE)
})

test_that("a fit prints its estimates, its scale and its cost", {
  f <- fit_model(fit_data, intercept_model, weight = 1, overdispersion = 1, settings = basis)
  printed <- paste(capture.output(print(f)), collapse = "\n")

  expect_match(printed, "<fit: 1 term")
  expect_match(printed, "estimate")
  expect_match(printed, "std_error")
  expect_match(printed, "conf_95pc")
  expect_match(printed, "(1 sd) or", fixed = TRUE)
  expect_match(printed, "(95%), at overdispersion 1", fixed = TRUE)
  # A lone fit shows the three likelihood numbers unshifted, with `k`.
  expect_match(printed, "L -[0-9.]+   p [0-9.]+   L_P -[0-9.]+   k 1")
  # The Z scale is reported because it is the unit the numbers are quoted in.
  expect_match(printed, "Z 1")
  # And the header, which is shared with a comparison.
  expect_match(printed, "deaths, ")
  expect_match(printed, "test mortality  logmu default")
})

test_that("a model prints its reference and its terms", {
  printed <- paste(capture.output(print(intercept_model)), collapse = "\n")
  expect_match(printed, "<model: 1 term>")
  expect_match(printed, "reference: <mortality_const>")
  expect_match(printed, "level")
})

test_that("a model may carry a name, and its fit and fitted mortality carry it on", {
  named <- model(ref_mortality = reference, variables = variables(level = 1),
                 name = "flat level")
  expect_identical(name(named), "flat level")
  expect_null(name(intercept_model))

  printed <- paste(capture.output(print(named)), collapse = "\n")
  expect_match(printed, "name:      flat level", fixed = TRUE)
  unnamed <- paste(capture.output(print(intercept_model)), collapse = "\n")
  expect_false(grepl("name:", unnamed, fixed = TRUE))

  f <- fit_model(group_data, named, weight = 1, overdispersion = 1, settings = basis)
  expect_identical(summary(f)$name, "flat level")
  expect_identical(name(f$mortality), "flat level")
  printed <- paste(capture.output(print(f)), collapse = "\n")
  expect_match(printed, "model           flat level", fixed = TRUE)

  # An unnamed model's fit says nothing about a name, and its mortality has none.
  g <- fit_model(group_data, intercept_model, weight = 1, overdispersion = 1, settings = basis)
  expect_null(summary(g)$name)
  expect_null(attr(g$mortality, "name", exact = TRUE))
  expect_false(grepl("model    ", paste(capture.output(print(g)), collapse = "\n"),
                     fixed = TRUE))
})

test_that("a model's name must be a valid name", {
  expect_error(model(ref_mortality = reference, variables = variables(level = 1),
                     name = ""),
               "`name` must be a valid name")
  expect_error(model(ref_mortality = reference, variables = variables(level = 1),
                     name = c("a", "b")),
               "`name` must be a valid name")
  expect_error(model(ref_mortality = reference, variables = variables(level = 1),
                     name = "level "),
               "`name` must be a valid name")
})

# ---- terms from a breakdown ---------------------------------------------------

test_that("a breakdown by category is fitted as the terms it is", {
  by_hand <- variables(a = .i$group == "a", b = .i$group == "b", c = .i$group == "c",
                       .disjoint = TRUE)
  by_breakdown <- variables(by_category(.i$group, .source = groups))

  # Marked disjoint without being told, and the engine's own check agrees.
  expect_true(is_disjoint(by_breakdown))

  hand <- fit_model(group_data, model(reference, by_hand), weight = 1, overdispersion = 1)
  breakdown <- fit_model(group_data, model(reference, by_breakdown), weight = 1,
                         overdispersion = 1)
  expect_identical(unname(coef(breakdown)), unname(coef(hand)))
  expect_identical(breakdown$L_P, hand$L_P)
  expect_identical(names(by_breakdown), c("a", "b", "c"))
})

test_that("a category with nobody in it is not identifiable, and the fit drops nothing", {
  # A FIT NEVER DROPS OR ADDS TERMS. The term for the empty category is zero
  # for everybody, so its coefficient is not determined, and that is reported
  # as any other unidentifiable model is.
  wide <- category_domain(labels = c("a", "b", "c", "d"))
  data <- exp_data(
    list(
      birth     = datey::datey(c(1945, 1950, 1955, 1940, 1948, 1952)),
      group     = encode(c("a", "a", "b", "b", "c", "c"), wide),
      E2R_start = datey::datey(rep(2015, 6)),
      E2R_end   = datey::datey(c(2020, 2018, 2019, 2020, 2020, 2017)),
      E2R_died  = c(FALSE, TRUE, TRUE, FALSE, FALSE, TRUE)
    ),
    exp_start = datey::datey(2015),
    exp_end   = datey::datey(2020)
  )
  m <- model(reference, variables(by_category(.i$group, .source = wide)))

  expect_identical(length(m$variables), 4L)
  expect_error(fit_model(data, m, weight = 1, overdispersion = 1), "not identifiable")
  expect_error(fit_model(data, m, weight = 1, overdispersion = 1), "Term 4 \\(d\\)")

  # NOT A FAILURE OF THE BATCH, and the comparison keeps the row.
  b <- suppressWarnings(batch(
    .exp_data = data, .weight = 1, .overdispersion = 1,
    empty = fit_model(model = m),
    level = fit_model(model = model(reference, variables(level = 1)))))
  expect_s3_class(b$empty, "fit_failure")
  expect_identical(b$empty$status, "not_identifiable")
  expect_true(is_fit(b$level))

  comparison <- suppressWarnings(compare_models(
    data, list(empty = m, level = model(reference, variables(level = 1))),
    weight = 1, overdispersion = 1))
  expect_identical(comparison$table["empty", "status"], "not_identifiable")
  expect_identical(rownames(comparison$table)[[1L]], "level")
})
