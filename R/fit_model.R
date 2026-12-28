# LogMu mortality experience analysis and model fitting
#
# This file is licensed to you under the Apache Licence 2.0.
#
# Copyright (c) Tim Gordon

# ============================================================================
# fit -- maximum weighted log-likelihood for a proportional hazards model
# ============================================================================
#
# The whole iteration lives in the engine (`src/veil/FitLoop.hpp`), deliberately,
# so a front end in another language gets the loop rather than a
# reimplementation of it. Everything here turns a `model` and a dataset into the
# arguments `cpp_veil_fit_run` wants, works out Z, and reads the answer back.

fit_class <- "fit"

# The defaults of the numerical method, named once so the documentation and the
# signature cannot drift apart.
default_L_tolerance <- 1e-6
default_armijo <- 1e-4
default_max_iterations <- 25L
default_max_halvings <- 30L

#' Fit a mortality model by maximum weighted log-likelihood
#'
#' @description
#' Estimates the coefficients of a [model()] against experience data, by
#' Newton-Raphson on the weighted log-likelihood
#' \deqn{L^* = \Omega^{-1}(\mathrm{A}w\log\mu - \mathrm{E}w).}
#'
#' A fit returns a fit or it fails. A model that does not converge, or whose
#' information matrix cannot be factored, raises an error carrying the
#' diagnosis rather than returning a number nobody should use.
#'
#' @details
#' # The Z scale
#'
#' Results are reported on the \eqn{L = Z^{-1}L^*} scale, where
#' \eqn{Z = \mathrm{E}w^2/\mathrm{E}w} on a test mortality. \eqn{Z} is a change
#' of units, chosen so that one parameter costs about one unit of \eqn{L}, and
#' it must be the same for every model being compared -- otherwise the
#' penalised log-likelihoods are not on one scale and the comparison means
#' nothing.
#'
#' It is set in one of two ways, never from the model's own reference mortality,
#' and they are alternatives rather than a pair:
#'
#' - `test_mortality` names the mortality \eqn{Z} is measured on, over this same
#'   data, weight and include. It defaults to [mortality_default()], and a fixed
#'   shared choice is worth more here than a good one, since \eqn{Z}'s job is to
#'   be one yardstick.
#' - `Z` gives \eqn{Z} directly as a number, skipping the measurement.
#'   This is what model selection needs, the caller having obtained it once and
#'   passed it to every candidate, and [compare_models()] does exactly that.
#'
#' Where the weight is 1, i.e. lives, or takes only the values 0 and
#' 1 -- a logical expression, or a column holding nothing but zeros and ones --
#' \eqn{w^2 = w} makes \eqn{Z} exactly one. The engine recognises such a weight
#' and accumulates \eqn{\mathrm{E}w^2} as \eqn{\mathrm{E}w} itself, so the
#' measured \eqn{Z} is one to the last bit rather than to a tolerance. The
#' measurement is made regardless, since the same pass over the data supplies
#' the population figures that `print()` reports.
#'
#' # Convergence
#'
#' The iteration stops when the gain in \eqn{L} still available falls below
#' `L_tolerance`, which is a forward-looking test: it measures the distance left to
#' the optimum rather than the size of the last step, so it is not fooled by a
#' damped step or by a model whose maximum does not exist. Stopping within
#' \eqn{\epsilon} of the maximum leaves the coefficients within
#' \eqn{\sqrt{2\epsilon/I}} of theirs.
#'
#' @param exp_data The experience data.
#' @param model The [model()] to fit.
#' @param weight A pronoun expression for the weight \eqn{w}, or a `variable`.
#'   Required. Give `weight = 1` for lives. Weights must not be negative.
#' @param overdispersion The overdispersion \eqn{\Omega}: a single positive
#'   number, or the result of [measure_overdispersion()]. Required. See
#'   [aev()].
#' @param include An `include` restricting the population, or `NULL` for all of
#'   it.
#' @param val_relevance,val_distance A pronoun expression for the second
#'   weighting factor, in either spelling. At most one may be given.
#' @param test_mortality The mortality on which the \eqn{Z} scale is measured.
#'   See Details.
#' @param Z The \eqn{Z} scale as a single positive number, given instead
#'   of a `test_mortality` rather than as well as one.
#' @param settings A [settings()] object carrying `time_scale` or
#'   `time_scale_override`.
#' @param time_scale,time_scale_override The integration interval: `time_scale`
#'   is the coarsest allowed, and is refined to the scale the model, the weights
#'   and the test mortality declare, while `time_scale_override` is the interval
#'   itself. Give one or the other. Given directly, either replaces whichever
#'   `settings` holds. See [settings()].
#' @param start Starting coefficients, one per model term. Defaults to zeros.
#' @param L_tolerance The convergence tolerance, as a gain in \eqn{L}. One unit of
#'   \eqn{L} is about what one parameter costs.
#' @param armijo The fraction of the linearly predicted gain a damped step must
#'   actually deliver to be accepted. Must lie strictly between 0 and 0.5.
#' @param max_iterations The most Newton steps to take.
#' @param max_halvings The most times one step may be halved before the fit is
#'   abandoned.
#' @param threads The number of worker threads.
#' @param x,object A `fit`.
#' @param ... Ignored.
#' @returns
#' `fit_model()` returns a `fit`, whose fields are `beta`, `mortality` (the fitted
#' model as a `mortality`), `variance`, `L`, `p`, `L_P`, `Z`, `overdispersion`,
#' `time_scale` (the integration interval the fit used, as a `durationy`),
#' `population` (the population and test-mortality numbers `print()` reports),
#' `arguments` (the include, weight and relevance the fit was run with, kept so
#' that [diagnose()] can reuse them), `labels` (what was written for the include,
#' the weight and the test mortality), `iterations`, `evaluations`,
#' `predicted_gain` and `model`.
#'
#' A fit that does not converge raises an error of class `fit_failure`, whose
#' `status` field is the engine's word for what happened (`not_identifiable`,
#' `not_finite`, `did_not_converge` or `step_collapsed`). Inside [batch()] the
#' error is held as the element's result rather than raised.
#'
#' `is_fit()` returns a scalar `logical`.
#'
#' `coef()` returns the fitted coefficients as a named numeric vector, and
#' `vcov()` their variance-covariance matrix.
#'
#' `residuals()` stops with a message: a `fit` keeps no data, so residuals come
#' from an [aev()] on the fitted mortality.
#'
#' `summary()` returns a `summary.fit`: the `coefficients` table (`estimate`,
#' `std_error` for one standard deviation and `conf_95pc` for the 95% half-width),
#' the `correlation` matrix of the estimates, and the header's numbers. A fit
#' prints as its summary.
#' @examples
#' data <- exp_data(
#'   list(
#'     birth     = datey::datey(c(1945, 1950, 1955, 1940, 1948)),
#'     male      = c(TRUE, FALSE, TRUE, FALSE, TRUE),
#'     E2R_start = datey::datey(rep(2015, 5)),
#'     E2R_end   = datey::datey(c(2020, 2020, 2018, 2020, 2019)),
#'     E2R_died  = c(FALSE, FALSE, TRUE, FALSE, TRUE)
#'   ),
#'   exp_start = datey::datey(2015),
#'   exp_end   = datey::datey(2020)
#' )
#'
#' m <- model(ref_mortality = mortality_gompertz(), variables = variables(level = 1))
#' fit_model(data, m, weight = 1, overdispersion = 1)
#' @name fit_model
NULL

#' @rdname fit_model
#' @export
fit_model <- function(exp_data,
                model,
                weight,
                overdispersion,
                include = NULL,
                val_relevance = NULL,
                val_distance = NULL,
                test_mortality = mortality_default(),
                Z = NULL,
                settings = NULL,
                time_scale = NULL,
                time_scale_override = NULL,
                start = NULL,
                L_tolerance = default_L_tolerance,
                armijo = default_armijo,
                max_iterations = default_max_iterations,
                max_halvings = default_max_halvings,
                threads = cpp_veil_default_threads()) {

  ensure_is_exp_data(exp_data)
  if (missing(model)) stop("`model` is required.", call. = FALSE)
  ensure_is_model(model)
  ensure_weight_and_overdispersion(missing(weight), missing(overdispersion))

  resolved <- resolve_settings(settings, overdispersion, time_scale, time_scale_override)

  # CAPTURED FROM THE CALLER'S FRAME, as `aev()` does it.
  caller <- parent.frame()
  weight_ast <- required_weight_ast(substitute(weight), caller)
  relevance_ast <- aev_optional_ast(substitute(val_relevance), missing(val_relevance), caller)
  distance_ast <- aev_optional_ast(substitute(val_distance), missing(val_distance), caller)
  test <- fit_test_mortality(substitute(test_mortality), missing(test_mortality), Z, caller)

  resolved <- refine_step(resolved, model, weight_ast, relevance_ast, distance_ast, test$ast)

  plan <- fit_plan(model, include, substitute(include), weight_ast, relevance_ast,
                   distance_ast, test, substitute(test_mortality), Z, resolved,
                   fit_method(start, L_tolerance, armijo, max_iterations, max_halvings))

  run_plan_alone(plan, exp_data, resolved$time_scale_clicks, threads)
}

# THE SEAM `batch()` RUNS THROUGH, as `aev_plan()` is for an A/E, with one step
# more. An A/E plan is its specifications and a finaliser; a fitting plan adds
# `fits`, which turns the population pass's results into the fits to be run.
# `run_plans()` then runs every plan's fits in ONE engine call, so that they
# share each walk of the data, and hands each finaliser its own runs back.
#
# `fit_model()` above is the degenerate batch of one, so a batched fit and a lone one
# cannot drift apart.
#
# A FAILURE IS RAISED AS A `fit_failure` CONDITION. A lone `fit_model()` lets it
# propagate, which is the ordinary error it always was; `batch()` catches that
# class and no other, so the element holds the diagnosis and the rest of the
# batch survives, while an interrupt or a malformed argument still stops it.
fit_plan <- function(model, include, include_expr, weight_ast, relevance_ast,
                     distance_ast, test, test_expr, Z, resolved, method) {

  ensure_single_include(include, "A fit is one model over one population.")

  labels <- fit_call_labels(test_expr, test$name, include_expr, include, weight_ast)
  arguments <- fit_arguments(include, weight_ast, relevance_ast, distance_ast, resolved)

  list(
    specs = fit_population_specs(test$ast, weight_ast, include),
    fits = function(results) {
      scale <- resolve_Z(Z, fit_population_read(results))
      list(fit_engine_spec(model, include, weight_ast, relevance_ast, distance_ast,
                           resolved, scale, method))
    },
    finalise = function(results, runs) {
      population <- fit_population_read(results)
      scale <- resolve_Z(Z, population)
      run <- runs[[1L]]

      if (!identical(run$status, "converged")) {
        stop(fit_failure(run, model, method$L_tolerance))
      }

      new_fit(run, model, scale, resolved$overdispersion, population, arguments, labels)
    }
  )
}

# The numerical method's arguments, carried together because nothing but the
# engine call reads them.
fit_method <- function(start, L_tolerance, armijo, max_iterations, max_halvings) {
  list(start = start, L_tolerance = L_tolerance, armijo = armijo,
       max_iterations = max_iterations, max_halvings = max_halvings)
}

# A plan run on its own, by the same runner `batch()` uses for several.
run_plan_alone <- function(plan, exp_data, time_scale_clicks, threads) {
  run_plans(list(plan), exp_data_columns(exp_data), time_scale_clicks,
            as.integer(threads))[[1L]]
}

# Runs plans over one dataset at one time scale and returns each one's result.
#
# TWO ENGINE CALLS, HOWEVER MANY PLANS. The first crosses the data once for
# every plan's specifications. The second runs every fit any plan asked for --
# a fit's one model, a comparison's every candidate -- in a single
# `cpp_veil_fit_runs()`, where they share each walk of the data and so keep the
# whole thread pool busy on a dataset too small for one fit to fill it. Nothing
# is fitted until every plan has said what it wants fitted, so an unusable Z in
# any of them fails the call before the expensive part starts.
#
# Results come back in the order the specifications went in, so each plan takes
# as many as it asked for. `hold_failures` is `batch()`'s: a `fit_failure` from
# a finaliser becomes that plan's result rather than ending the run.
run_plans <- function(plans, columns, time_scale_clicks, threads, hold_failures = FALSE) {
  specs <- lapply(plans, function(plan) plan$specs)
  run <- cpp_veil_run(unlist(specs, recursive = FALSE), columns, time_scale_clicks,
                      FALSE, threads)
  results <- split_by_lengths(run$results, lengths(specs))

  fits <- lapply(seq_along(plans), function(at) {
    if (is.null(plans[[at]]$fits)) list() else plans[[at]]$fits(results[[at]])
  })
  wanted <- unlist(fits, recursive = FALSE)
  runs <- if (length(wanted) == 0L) {
    list()
  } else {
    cpp_veil_fit_runs(wanted, columns, time_scale_clicks, threads)
  }
  runs <- split_by_lengths(runs, lengths(fits))

  lapply(seq_along(plans), function(at) {
    finish <- function() plans[[at]]$finalise(results[[at]], runs[[at]])
    if (hold_failures) tryCatch(finish(), fit_failure = function(failure) failure) else finish()
  })
}

# `x` cut into consecutive pieces of the given lengths.
split_by_lengths <- function(x, sizes) {
  ends <- cumsum(sizes)
  lapply(seq_along(sizes), function(at) x[seq_len(sizes[[at]]) + ends[[at]] - sizes[[at]]])
}

# `include` is a single `include` for anything that fits, since every candidate
# is fitted over one population. `why` finishes the sentence for the caller.
ensure_single_include <- function(include, why) {
  if (is.null(include)) return(invisible(NULL))
  if (is_includes(include)) {
    stop("`include` takes a single `include`. ", why, call. = FALSE)
  }
  ensure_is_include(include)
}

# The error a fit raises when it does not converge, as a condition of its own
# class so that `batch()` can hold it on the element rather than lose the batch.
# `status` is the engine's own word for what happened.
fit_failure <- function(run, model, L_tolerance) {
  structure(
    class = c("fit_failure", "error", "condition"),
    list(message = fit_failure_message(run, model, L_tolerance),
         call = NULL,
         status = run$status)
  )
}

# One model as the engine wants it, for `cpp_veil_fit_runs()`. The run comes
# back with NO INTERPRETATION OF THE ANSWER: the status is as the engine set it,
# because the two callers do different things with a failure -- `fit_model()` raises,
# and `compare_models()` records it and ranks the rest. The dataset, the time
# scale and the thread count are the run's, not the model's, so they are not
# here.
fit_engine_spec <- function(model, include, weight_ast, relevance_ast, distance_ast,
                            resolved, z_value, method) {

  terms <- model_term_asts(model)

  list(
    mortality = model$ref_mortality,
    terms = terms,
    weight = weight_ast,
    val_relevance = relevance_ast,
    val_distance = distance_ast,
    include = include,
    start = fit_start(method$start, length(terms)),
    max_iterations = as.integer(method$max_iterations),
    tolerance = as.double(method$L_tolerance),
    armijo = as.double(method$armijo),
    max_halvings = as.double(method$max_halvings),
    overdispersion = resolved$overdispersion,
    z_scale = z_value,

    # THE ASSERTION TRAVELS, THE VERIFICATION HAPPENS IN THE ENGINE. R can prove a `disjoint()` term
    # does not vary with time and nothing more -- a column's type is unknown until the data arrives.
    # The engine walks the data once before compiling and refuses a claim that does not hold, which
    # is what earns the right to leave the off-diagonal integrals out of the block entirely.
    disjoint = is_disjoint(model$variables)
  )
}

# The starting coefficients. Zeros unless the user says otherwise -- an
# A/E-based warm start was considered and withdrawn, because the level is
# carried across age-based terms in a realistic model and a flat scaling is not
# what anybody fits.
fit_start <- function(start, terms) {
  if (is.null(start)) return(rep(0, terms))
  if (!is_pure_numeric(start) || length(start) != terms || !all(is.finite(start))) {
    stop(sprintf("`start` must be %d finite number%s, one for each model term.",
                 terms, if (terms == 1L) "" else "s"),
         call. = FALSE)
  }
  as.double(start)
}

# The test mortality as an AST, and the refusal of the contradictory pair.
#
# `missing()` RATHER THAN A VALUE TEST, and the signature default is therefore
# never evaluated: `substitute()` on an unsupplied argument yields the default
# EXPRESSION, which would have to be evaluated in the caller's frame, where
# `default_mortality` need not be visible at all if the user called
# `logmu::fit_model()` without attaching the package. So the default is named twice, in
# the signature for `?fit` and here for the code, and a test pins the two as
# giving identical results.
#
# THE NAME IS TAKEN HERE, FROM THE VALUE, because the AST cannot carry it. A
# mortality written as a pronoun expression, which includes every Gompertz, is
# SPLICED into the tree rather than kept as an obj leaf, and its name goes with
# it. So where the whole argument is one object -- a variable, or a call with no
# pronouns in it -- it is evaluated once, here, and the AST is built from that
# value by the route `it_fold()` and `it_resolve_symbol()` take, which gives the
# identical tree. Anything else, such as `m + 0.1`, has no single name and goes
# through `it_capture()` as before.
fit_test_mortality <- function(expr, absent, Z, caller) {
  if (!absent && !is.null(Z)) {
    stop("Give either `test_mortality` or `Z`, not both. They are two ways of ",
         "saying the same thing: `Z` IS the number a test mortality would be ",
         "used to work out.", call. = FALSE)
  }
  if (absent) {
    value <- mortality_default()
    return(list(ast = it_obj(value), name = name(value)))
  }

  bare <- expr
  while (is.call(bare) && identical(bare[[1L]], quote(`(`)) && length(bare) == 2L) {
    bare <- bare[[2L]]
  }
  one_object <- if (is.symbol(bare)) {
    !startsWith(as.character(bare), ".")
  } else {
    is.call(bare) && !it_is_dynamic_expr(bare, caller)
  }

  if (one_object) {
    it_check_forbidden(expr)
    value <- tryCatch(
      eval(bare, envir = caller),
      error = function(err) {
        stop(sprintf("Could not evaluate `test_mortality` (`%s`): %s",
                     it_short_deparse(bare), conditionMessage(err)),
             call. = FALSE)
      }
    )
    return(list(ast = it_classify_value(value, bare), name = name(value)))
  }

  ast <- it_capture(expr, caller)
  list(ast = ast, name = if (identical(ast$kind, "obj")) name(ast$value) else NULL)
}

# The diagnostic pass, and the ONLY pass either front end makes outside the fit.
#
# TWO BLOCKS IN ONE CALL, because `cpp_veil_run()` takes a list of them and the
# engine crosses the data once for the whole list. The first is the test
# mortality under the user's own weight and include, which supplies Z and the
# crude A/E; the second is an unweighted A/E on `log mu = 0`, where `mu = 1`
# makes `A` the death count and `E` the person-years exactly.
#
# PINNED AT `overdispersion = 1`. The engine returns `V = Omega Ew^2` for the
# Omega of the run, so only here is `V` equal to `Ew^2`, which is what Z needs.
# Anything wanting the user's Omega scales it afterwards -- see the header, where
# the confidence interval does exactly that.
#
# SPLIT INTO ITS SPECIFICATIONS AND ITS READING, so that in a batch the two
# blocks join the crossing every other analysis shares; `fit_population()` is
# the two run together.
fit_population <- function(test_ast, weight_ast, include, columns,
                           time_scale_clicks, threads) {
  run <- cpp_veil_run(
    fit_population_specs(test_ast, weight_ast, include),
    columns,
    time_scale_clicks,
    FALSE,
    as.integer(threads)
  )
  fit_population_read(run$results)
}

fit_population_specs <- function(test_ast, weight_ast, include) {
  ensure_mortality_leaves(test_ast)

  block <- function(mortality, weight) {
    list(mortality = mortality, weight = weight, val_relevance = NULL,
         val_distance = NULL, include = include, overdispersion = 1)
  }

  list(block(test_ast, weight_ast), block(it_lit(0), NULL))
}

fit_population_read <- function(results) {
  on_test <- results[[1L]]
  span <- results[[2L]]

  list(Aw = on_test$A, Ew = on_test$E, Ew2 = on_test$V,
       deaths = span$A, exposure = span$E)
}

# The Z scale, from the diagnostic pass rather than from a pass of its own.
#
# ALWAYS MEASURED, AND EXACTLY 1 WHERE `w^2 = w`. There used to be a structural
# shortcut here that returned 1 for no weight, the literal 1 or a provable
# indicator without reading the measurement. It went because the engine already
# does the same thing, and does it better: `passFoldIndicatorSquares` rewrites
# `w * w` to `w` wherever `w` is zero or one -- including a bare logical column,
# which R cannot see from the expression -- and sharing then makes `Ew^2` the
# same accumulator as `Ew`, so the ratio is 1 to the bit. `test-fit_model.R` holds that
# identity to `expect_identical()`; if it ever fails, the exactness of `p = k`
# for an indicator weight has gone and a shortcut here would be needed again.
#
# NEVER FROM THE MODEL'S OWN REFERENCE MORTALITY. Candidates may differ in their
# reference, so a Z taken from it would move with the candidate and destroy the
# comparability it exists to provide.
resolve_Z <- function(Z, population) {

  # AN EXPLICIT SCALE WINS, so that a caller forcing a common scale across a set
  # of runs gets the number they asked for even where this one measured 1.
  if (!is.null(Z)) {
    if (!is_single_pure_finite_numeric(Z) || Z <= 0) {
      stop("`Z` must be a single positive finite number.", call. = FALSE)
    }
    return(as.double(Z))
  }

  value <- population$Ew2 / population$Ew
  if (!is_single_pure_finite_numeric(value) || value <= 0) {
    stop("The test mortality gave a Z of ", format(value), ", which cannot be used as a ",
         "scale. It is `Ew^2/Ew` over this data, so an empty or zero-weighted ",
         "population is the usual cause.", call. = FALSE)
  }
  value
}

# ---- the header ------------------------------------------------------------

# WHAT THE USER WROTE, not what the object is. `it_deparse()` renders an obj leaf
# as `<mortality_expr>`, which identifies nothing; the expression they typed --
# `mortality_gompertz()`, `reference`, `include(.i$group == "a")` -- identifies
# it exactly. The weight is the exception: it was parsed, so its AST deparses
# back to the pronoun expression itself.
#
# THE TEST MORTALITY IS LABELLED BY ITS NAME where it has one, and by what was
# typed otherwise: `S4PMA` says more than `tables$pensioners`, and far more
# than an inline `mortality_gompertz(-3.8, 0.1, ...)` cut to sixty characters.
# The default needs no case of its own: `mortality_default()` is named, so it
# reads the same whether the user left `test_mortality` out or passed it. The
# name comes from `fit_test_mortality()`, which explains why the AST cannot
# supply it.
fit_call_labels <- function(test_expr, test_name, include_expr, include, weight_ast) {
  list(
    test_mortality = test_name %||% it_short_deparse(test_expr),
    include = if (is.null(include)) "all records" else it_short_deparse(include_expr),
    weight = if (is.null(weight_ast)) "lives" else it_deparse(weight_ast)
  )
}

# THE SIGN IS `\u00b1` WHERE THE SESSION CAN SHOW IT, and `+/-` where it cannot.
# The escape keeps this file ASCII, which CRAN checks for. The stand-in and the
# test of what the session can show are `display_text()`'s, which keys on
# `l10n_info()` rather than on the platform, because a C-locale check box on
# any platform would otherwise print a mojibake sign.
plus_minus <- function() {
  display_text("\u00b1")
}

# The arguments a fit or a comparison was run with, kept on the object as the
# captured ASTs so that `diagnose()` can reuse them as its defaults.
fit_arguments <- function(include, weight_ast, relevance_ast, distance_ast, resolved) {
  list(include = include,
       weight = weight_ast,
       val_relevance = relevance_ast,
       val_distance = distance_ast,
       time_scale_clicks = resolved$time_scale_clicks)
}

# The block both `print.fit()` and `print.model_comparison()` open with.
#
# WHAT IT IS FOR: judging whether to believe the numbers underneath it. A fit on
# nine deaths and a fit on nine thousand print identically without it, and the
# death count is the first thing anyone should want.
#
# THE CONFIDENCE INTERVAL CARRIES THE USER'S OMEGA AND Z DOES NOT, which looks
# inconsistent and is not. Z must be `Ew^2/Ew`, so it comes from the run pinned
# at `Omega = 1`. The interval is a statement about the data, and quoting it at
# `Omega = 1` would understate it by `sqrt(Omega)` -- around 40% to 70% at the
# overdispersions usual in this work. So the interval scales and Z does not, and
# the line says which it is quoted at.
cat_analysis_header <- function(x) {
  d <- x$population
  number <- function(v) format(v, digits = 5L)

  cat(sprintf("  include         %s\n", x$labels$include))
  cat(sprintf("  weight          %s\n", x$labels$weight))
  cat(sprintf("  data            %s deaths, %s years of exposure\n",
              number(d$deaths), number(d$exposure)))
  cat(sprintf("  test mortality  %s\n", x$labels$test_mortality))
  cat(sprintf("                  Aw %s   Ew %s   Ew^2 %s   Z %s\n",
              number(d$Aw), number(d$Ew), number(d$Ew2), number(x$Z)))
  # BOTH WIDTHS, EACH LABELLED. A `+/-` with no definition is a perpetual risk,
  # so the line says which it is quoting: one standard deviation, which is
  # `sqrt(V)/E` as the A/E accessors define it, and the 95% half-width that the
  # charts draw, which is the same number times `aev_z_975`.
  sd <- sqrt(x$overdispersion * d$Ew2) / d$Ew
  pm <- plus_minus()
  cat(sprintf("                  log A/E %s %s %s (1 sd) or %s %s (95%%), at overdispersion %s\n",
              number(log(d$Aw / d$Ew)), pm, number(sd), pm, number(aev_z_975 * sd),
              number(x$overdispersion)))
  cat(sprintf("  overdispersion  %s\n", number(x$overdispersion)))
  cat(sprintf("  time scale      %s\n", step_text(as.integer(unclass(x$time_scale)))))
  invisible(x)
}

# ---- failure ---------------------------------------------------------------
#
# FAILURE, NOT A WARNING. A warning is easily ignored, and a model whose
# information matrix is singular has no answer at all rather than one we did not
# reach: the coefficient along the null direction is not determined by the data,
# so any number returned would be arbitrary. Once refusing is the behaviour the
# message is the whole of the user's experience, so each one names what happened
# and what to do about it.

fit_failure_message <- function(run, model, L_tolerance) {
  switch(run$status,
    not_identifiable = fit_collinearity_message(run, model),
    not_finite = paste0(
      "The fit did not converge: the log-likelihood stopped being finite. ",
      "`Ew` overflows once a linear predictor reaches about 709, so a covariate on a ",
      "very large scale, or a `start` far from the data, is the usual cause."),
    did_not_converge = sprintf(
      paste0("The fit did not converge in %d iteration%s; the gain still available was %s ",
             "against an `L_tolerance` of %s. Raise `max_iterations`, or check that the model ",
             "is identifiable."),
      run$iterations, if (identical(run$iterations, 1L)) "" else "s",
      format(run$predicted_gain), format(L_tolerance)),
    step_collapsed = paste0(
      "The fit did not converge: a Newton step was halved to nothing without improving ",
      "the log-likelihood. That usually means the model is very nearly unidentifiable."),
    sprintf("The fit did not converge (%s).", run$status)
  )
}

# THE PIVOT INDEX NAMES WHERE THE DEPENDENCY WAS DETECTED, NOT THE CULPRIT --
# with terms 1 and 3 identical the failure is reported at 3, because 1 and 2 are
# still independent. So the message must never say "this term is bad"; it says
# which term could not be added, and, from the dependency the factorisation
# recovers, what it is a combination of.
fit_collinearity_message <- function(run, model) {
  labels <- model_term_labels(model)
  failed <- run$failed_parameter + 1L

  if (failed < 1L || failed > length(labels)) {
    return("The model is not identifiable: the information matrix is singular.")
  }

  head <- sprintf(paste0("The model is not identifiable. Term %d (%s) is a linear ",
                         "combination of the terms before it, so its coefficient is not ",
                         "determined by the data."),
                  failed, labels[[failed]])

  weights <- run$dependency
  earlier <- seq_len(min(length(weights), failed - 1L))
  if (length(earlier) < 1L) {
    return(paste0(head, " It is constant, or zero, over the included population."))
  }
  if (!all(is.finite(weights[earlier]))) return(head)

  parts <- sprintf("%s * [%d] %s", format(weights[earlier], digits = 4L),
                   earlier, labels[earlier])
  paste0(head, " It equals ", paste(parts, collapse = " + "), ".")
}

# ---- the result ------------------------------------------------------------

new_fit <- function(run, model, Z, overdispersion, population, arguments, call_labels) {
  labels <- model_term_labels(model)

  beta <- run$beta
  names(beta) <- labels

  # THE FITTED MODEL IS A `mortality`, and it is a FIELD rather than the object
  # itself, so the fit's convergence, variance and diagnostics stay separate
  # from the thing you hand on. Once the coefficients are numbers,
  # `log mu^ref + sum beta_j X_j` is a complete specification, which is what
  # gives layered fitting for nothing.
  fitted <- mortality_from_ast(fitted_mortality_ast(model, run$beta))
  # NAMED AS THE MODEL WAS, the way every mortality constructor names its
  # result, so the fitted mortality handed on as a `ref_mortality` still says
  # where it came from.
  name(fitted) <- name(model)

  # A PENALTY EARNED BEFORE THE FIT IS PART OF `p`, so that `L - L_P = p` holds
  # for every fit and a comparison needs no special case. It is kept beside `p`
  # as well, so the part the fit measured can still be read.
  carried <- additional_penalty(model)
  penalty <- run$penalty + carried

  structure(
    list(
      beta = beta,
      mortality = fitted,
      variance = unpack_triangle(run$variance, length(labels), labels),
      L = run$log_likelihood,
      p = penalty,
      additional_penalty = carried,

      # L_P = L(beta_hat) - p, which is what models are compared on. Where the
      # weight is an indicator and nothing was carried, `p` is exactly the
      # number of terms, and this is then -AIC/2.
      L_P = run$log_likelihood - penalty,

      # REPORTED, because it is the unit every one of these numbers is quoted
      # in. An unusual portfolio or a changed test mortality is then visible
      # rather than silent.
      Z = Z,
      overdispersion = overdispersion,

      # THE INTEGRATION INTERVAL THE FIT USED, which may be finer than the one
      # asked for: a run is refined to the scale its objects declare.
      time_scale = durationy_from_clicks(arguments$time_scale_clicks),

      # THE HEADER'S RAW MATERIAL, carried so that printing needs no data. A fit
      # does not retain `exp_data`, deliberately, so anything the header says
      # about the population has to be measured while the data is still to hand.
      population = population,

      # WHAT THE FIT WAS RUN WITH, as captured ASTs rather than as text, so that
      # `diagnose()` can run an A/E over the same population under the same
      # weight without the user restating either. `labels` is the same thing as
      # text, for printing.
      arguments = arguments,
      labels = call_labels,

      iterations = run$iterations,
      evaluations = run$evaluations,
      predicted_gain = run$predicted_gain,
      model = model
    ),
    class = fit_class
  )
}

# `log mu^ref + sum_j beta_j X_j`, with the coefficients now numbers. Built as
# nodes rather than re-parsed, exactly as the covariate algebra builds its
# products: both sides are already the trees the front end produces.
fitted_mortality_ast <- function(model, beta) {
  ast <- model$ref_mortality
  terms <- model_term_asts(model)
  for (j in seq_along(terms)) {
    ast <- it_call("+", list(ast, it_call("*", list(it_lit(beta[[j]]), terms[[j]]))))
  }
  ast
}

# The engine packs symmetric matrices as an UPPER triangle, row-major, which is
# `packedTriangleIndex` and the only such convention in the package.
unpack_triangle <- function(packed, terms, labels) {
  out <- matrix(NA_real_, nrow = terms, ncol = terms, dimnames = list(labels, labels))
  if (length(packed) != terms * (terms + 1L) / 2L) return(out)

  at <- 1L
  for (row in seq_len(terms)) {
    for (column in row:terms) {
      out[row, column] <- packed[[at]]
      out[column, row] <- packed[[at]]
      at <- at + 1L
    }
  }
  out
}

#' @rdname fit_model
#' @export
is_fit <- function(x) inherits(x, fit_class)

#' @rdname fit_model
#' @export
coef.fit <- function(object, ...) object$beta

#' @rdname fit_model
#' @export
vcov.fit <- function(object, ...) object$variance

# A FIT KEEPS NO DATA, deliberately, so it cannot produce residuals -- and
# without this method `residuals()` falls through to `residuals.default`, which
# returns `object$residuals`, which is a silent `NULL`. The message says where
# residuals actually come from: an A/E on the fitted mortality, over whatever
# breakdown of the data is wanted.
#' @rdname fit_model
#' @export
residuals.fit <- function(object, ...) {
  stop("A `fit` keeps no data, so it has no residuals of its own. Run an A/E on ",
       "the fitted mortality over the breakdown you want, e.g. ",
       "`aev(exp_data, mortality = fitted$mortality, breakdown = ...)`, and take ",
       "the residuals from that.", call. = FALSE)
}

# NO `logLik()` METHOD, DELIBERATELY. It would make `AIC()` work and give the
# wrong answer: `AIC()` penalises by the number of parameters, where the right
# penalty here is `p = Z^-1 tr(J I^-1)`, which equals the term count only when
# the weight is an indicator. Compare models on `L_P`.

# The coefficient table `print()` shows. `std_error` is one standard deviation,
# as R's `summary()` methods mean by the term; `conf_95pc` is the 95% half-width,
# `aev_z_975` times that, so the two `+/-` figures a reader might want are both
# on the page and both named -- the same principle as the header line.
fit_coefficient_table <- function(x) {
  errors <- unname(sqrt(diag(x$variance)))
  data.frame(estimate = unname(x$beta), std_error = errors,
             conf_95pc = aev_z_975 * errors, row.names = names(x$beta))
}

# The correlation matrix of the coefficient estimates: the covariance with each
# entry divided by its two standard errors, so every off-diagonal lies in
# [-1, 1] whatever units the coefficients carry -- a shift for an indicator, per
# year for an age slope. With the `std_error` column it holds the whole of
# `vcov()` and nothing is lost; what it adds is the reading, which is how the
# estimation errors move together. Computed by hand rather than by
# `stats::cov2cor()` to keep `stats` out of the imports for one line.
fit_correlation <- function(x) {
  errors <- sqrt(diag(x$variance))
  x$variance / outer(errors, errors)
}

# The strictly lower triangle, two decimals, nothing above the diagonal and no
# diagonal of ones. A one-term fit has nothing to show and prints nothing.
cat_correlation <- function(correlation) {
  k <- nrow(correlation)
  if (k < 2L) return(invisible(NULL))

  shown <- formatC(correlation, format = "f", digits = 2L)
  shown[upper.tri(shown, diag = TRUE)] <- ""
  shown <- shown[-1L, -k, drop = FALSE]
  dimnames(shown) <- list(rownames(correlation)[-1L], colnames(correlation)[-k])

  cat("\ncorrelation\n")
  print(shown, quote = FALSE, right = TRUE)
  invisible(NULL)
}

#' @rdname fit_model
#' @export
summary.fit <- function(object, ...) {
  structure(
    list(
      name = name(object$model),
      terms = length(object$beta),
      iterations = object$iterations,
      evaluations = object$evaluations,
      labels = object$labels,
      population = object$population,
      Z = object$Z,
      overdispersion = object$overdispersion,
      time_scale = object$time_scale,
      coefficients = fit_coefficient_table(object),
      correlation = fit_correlation(object),
      L = object$L,
      p = object$p,
      additional_penalty = object$additional_penalty %||% 0,
      L_P = object$L_P
    ),
    class = "summary.fit"
  )
}

#' @rdname fit_model
#' @export
print.summary.fit <- function(x, ...) {
  cat(sprintf("<fit: %d term%s, %d iteration%s, %d walk%s of the data>\n",
              x$terms, if (x$terms == 1L) "" else "s",
              x$iterations, if (identical(x$iterations, 1L)) "" else "s",
              x$evaluations, if (identical(x$evaluations, 1L)) "" else "s"))

  if (!is.null(x$name)) cat(sprintf("  model           %s\n", x$name))
  cat_analysis_header(x)

  cat("\n")
  print(x$coefficients, digits = 4L)
  cat_correlation(x$correlation)

  # NOT DEDUCTED HERE. A lone fit has no maximum to take away, so these are the
  # values themselves; only a comparison shifts them.
  cat(sprintf("\nL %s   p %s   L_P %s   k %d\n",
              format(x$L), format(x$p), format(x$L_P), x$terms))
  if (isTRUE(x$additional_penalty != 0)) {
    cat(sprintf("p includes an additional penalty of %s\n", format(x$additional_penalty)))
  }
  invisible(x)
}

# A FIT PRINTS AS ITS SUMMARY. There is nothing a fit could hold back that a
# summary would then reveal, so the two are one view; `summary()` exists to be
# computed on -- `summary(f)$coefficients`, `summary(f)$correlation` -- rather
# than to say more.
#' @rdname fit_model
#' @export
print.fit <- function(x, ...) {
  print(summary(x))
  invisible(x)
}
