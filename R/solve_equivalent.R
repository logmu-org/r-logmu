# LogMu mortality experience analysis and model fitting
#
# This file is licensed to you under the Apache Licence 2.0.
#
# Copyright (c) Tim Gordon

# ============================================================================
# solve_equivalent -- the scaling of one mortality that matches another's PV
# ============================================================================
#
# THE EQUATION IS SOLVED IN LOGS: g(u) = log PV(exp(u)) - log PV_target, with
# u = log s. Both logs are natural here. A scaling is a multiple, so equal
# steps in u are equal proportionate changes in s, and log PV is close to
# linear in u over any range that arises, which is what makes a secant step
# land so near the answer.
#
# THE METHOD IS THE SECANT RULE, KEPT INSIDE A BRACKET ONCE THERE IS ONE. Each
# trial is a pass over the data, so the count of trials is the cost, and a
# secant step needs no derivative. Until two trials disagree in sign the step
# is limited in size; from then on a step that would leave the bracket is
# replaced by its middle.
#
# TWO THINGS STOP THE SEARCH EARLY. The scaling is kept between 1 / max_scaling
# and max_scaling: a step that would leave that range goes to its edge, and if
# the answer is still beyond the edge the search stops there and says how far
# apart the two present values are. And every trial must keep the direction the
# first two set, because a present value that rises in one place and falls in
# another may be matched by more than one scaling.

# The largest factor s may move by in one step before the answer is bracketed.
solve_equivalent_longest_step <- log(4)

solve_equivalent_check_start <- function(start, max_scaling) {
  if (!is_pure_numeric(start) || !length(start) %in% c(1L, 2L) ||
      !all(is.finite(start)) || any(start <= 0)) {
    stop("`start` must be one or two positive numbers.", call. = FALSE)
  }
  if (any(start > max_scaling) || any(start < 1 / max_scaling)) {
    stop("`start` must lie between ", format(1 / max_scaling, digits = 7L), " and ",
         format(max_scaling, digits = 7L), ", the range `max_scaling` allows.",
         call. = FALSE)
  }
  points <- if (length(start) == 1L) c(1, start) else as.double(start)
  if (points[1L] == points[2L]) {
    stop(if (length(start) == 1L) {
      "`start` cannot be 1, because the first trial is always at 1. "
    } else {
      "The two values of `start` must differ. "
    }, call. = FALSE)
  }
  points
}

#' Find the scaling of a mortality that gives the same present value as another
#'
#' @description
#' `solve_equivalent()` finds the number \eqn{s} for which a mortality scaled
#' by \eqn{s} gives the same total present value over valuation data as a
#' target mortality:
#'
#' \deqn{\sum_i \mathrm{PV}_i\big(m(s)\big)=\sum_i \mathrm{PV}_i\big(m^\ast\big)}
#'
#' You say what scaling means by writing \eqn{m(s)} as a function, and what
#' present value means by writing the metric as a function of a mortality:
#'
#' ```r
#' scaled_mortality <- function(s) q_scaled(S4PMA, s) + CMI_2024_M
#' pension_value <- function(mortality) {
#'   pv_metric(.i$pension * annuity(mortality, net_discount = 0.02))
#' }
#' s <- solve_equivalent(val_data, pension_value, scaled_mortality, fitted_mortality)
#' ```
#'
#' @details
#' **`pv_metric` here is a function, not a `pv_metric`.** It takes a mortality
#' and returns the [pv_metric()] to be matched. It is called once with
#' `target_mortality` and once for each trial of \eqn{s}.
#'
#' `scaled_mortality` takes one positive number and returns a `mortality`. The
#' usual choices scale a base table before it is projected, as above, so that
#' the answer reads as 'a percentage of the table, with the projection'. Any
#' function of one number will do, provided the present value moves steadily
#' in one direction as the number rises.
#'
#' The search stops when
#' \eqn{|\log(\mathrm{PV}(s)/\mathrm{PV}^\ast)|\le} `pv_tolerance`, so the two
#' totals agree to that proportion. It is a secant search on the log of the
#' present value against \eqn{\log s}, and usually needs four or five trials.
#' Each trial is one pass over the data for each [annuity()] in the metric.
#'
#' Every trial and the target use the same step of integration, fixed before
#' the first trial as [pv()] would choose it for the target and the two
#' starting points together. It is an error if a later trial of
#' `scaled_mortality` declares a finer scale than that step. Give
#' `time_scale_override` to set the declared scales aside.
#'
#' The search keeps \eqn{s} between `1 / max_scaling` and `max_scaling`. A
#' scaling beyond that range says that the two mortalities are not comparable,
#' or that something is wrong with what was given. If the answer lies beyond
#' the range, the error says how far apart the two present values are at its
#' edge.
#'
#' It is also an error if the present values are not positive, if the present
#' value does not respond to \eqn{s}, if it rises with \eqn{s} in one place
#' and falls in another, or if `max_iterations` trials are not enough.
#'
#' The answer is as approximate as the present values are. See [pv_metric()].
#'
#' @param val_data Valuation data, as made by [val_data()].
#' @param pv_metric A function of one `mortality` that returns a `pv_metric`.
#' @param scaled_mortality A function of one positive number that returns a
#'   `mortality`.
#' @param target_mortality The `mortality` whose present value is to be
#'   matched.
#' @param include An optional `include` choosing the individuals to value.
#' @param pv_tolerance How closely the two present values must agree, as a
#'   proportion.
#' @param start Where the search starts. One number is the second trial, the
#'   first being at 1. Two numbers are the first and second trials. Each must
#'   lie in the range `max_scaling` allows.
#' @param max_scaling The largest scaling allowed, a number above 1. The
#'   smallest allowed is `1 / max_scaling`.
#' @param max_iterations The most trials allowed after the first two.
#' @inheritParams pv
#' @returns A single `double`: the scaling \eqn{s}.
#' @seealso [pv()], [pv_metric()], [annuity()], [q_scaled()]
#' @examples
#' data <- val_data(
#'   list(
#'     birth = datey::datey(c(1950, 1955, 1960)),
#'     pension = c(12000, 8000, 15000)
#'   ),
#'   as_at = datey::datey(2025)
#' )
#' pension_value <- function(mortality) {
#'   pv_metric(.i$pension * annuity(mortality, net_discount = log1p(0.02)))
#' }
#'
#' # What multiple of a reference force of mortality matches a target?
#' scaled_mortality <- function(s) mortality_gompertz(log_mu_0 = -3.8 + log(s))
#' target_mortality <- mortality_gompertz(log_mu_0 = -3.6, slope_x = 0.095)
#'
#' s <- solve_equivalent(data, pension_value, scaled_mortality, target_mortality)
#' s
#'
#' # The two present values now agree.
#' pv(data, pension_value(scaled_mortality(s)))
#' pv(data, pension_value(target_mortality))
#' @export
solve_equivalent <- function(val_data,
                             pv_metric,
                             scaled_mortality,
                             target_mortality,
                             include = NULL,
                             pv_tolerance = 1e-8,
                             start = 1.1,
                             max_scaling = 10,
                             max_iterations = 50,
                             settings = NULL,
                             time_scale = NULL,
                             time_scale_override = NULL,
                             threads = cpp_veil_default_threads()) {
  pv_check_data(val_data)
  pv_check_include(include)

  if (!is.function(pv_metric)) {
    stop("`pv_metric` must be a function of a mortality that returns a `pv_metric`, ",
         "such as `function(mortality) pv_metric(.i$pension * annuity(mortality, ",
         "net_discount = 0.02))`.", call. = FALSE)
  }
  if (!is.function(scaled_mortality)) {
    stop("`scaled_mortality` must be a function of one number that returns a ",
         "`mortality`, such as `function(s) q_scaled(table, s) + projection`.",
         call. = FALSE)
  }
  if (!is_mortality(target_mortality)) {
    stop("`target_mortality` must be a `mortality`.", call. = FALSE)
  }
  if (!is_single_pure_finite_numeric(pv_tolerance) || pv_tolerance <= 0) {
    stop("`pv_tolerance` must be a single positive number.", call. = FALSE)
  }
  if (!is_single_pure_finite_numeric(max_iterations) || max_iterations < 1) {
    stop("`max_iterations` must be a single number of at least 1.", call. = FALSE)
  }
  if (!is_single_pure_finite_numeric(max_scaling) || max_scaling <= 1) {
    stop("`max_scaling` must be a single number above 1.", call. = FALSE)
  }
  points <- solve_equivalent_check_start(start, max_scaling)
  limit <- log(max_scaling)
  threads <- as.integer(threads)

  metric_of <- function(mortality, what) {
    metric <- pv_metric(mortality)
    if (!is_pv_metric(metric)) {
      stop("`pv_metric` must return a `pv_metric`, and for ", what,
           " it did not.", call. = FALSE)
    }
    metric
  }
  metric_at <- function(s) {
    mortality <- scaled_mortality(s)
    if (!is_mortality(mortality)) {
      stop("`scaled_mortality` must return a `mortality`, and for ",
           format(s, digits = 7L), " it did not.", call. = FALSE)
    }
    metric_of(mortality, paste0("the mortality scaled by ", format(s, digits = 7L)))
  }

  target_metric <- metric_of(target_mortality, "`target_mortality`")
  first_metrics <- lapply(points, metric_at)

  # ONE STEP FOR EVERY TOTAL, fixed here. A difference in step between the two
  # sides would be read as a difference in mortality.
  step <- refine_step(
    pv_resolve_step(settings, time_scale, time_scale_override),
    pv_metric_mortalities(target_metric),
    lapply(first_metrics, pv_metric_mortalities))
  clicks <- step$time_scale_clicks

  # A LATER TRIAL MUST NOT ASK FOR A FINER STEP THAN THE ONE FIXED ABOVE. The
  # step cannot change part-way, and integrating a mortality on a coarser step
  # than it declares would be wrong without saying so. An override sets the
  # declared scales aside, so there is nothing to check under one.
  trial_metric_at <- function(s) {
    metric <- metric_at(s)
    needed <- required_time_scale_clicks(pv_metric_mortalities(metric))
    if (!step$time_scale_exact && needed < clicks) {
      stop("The mortality scaled by ", format(s, digits = 7L), " declares a time scale of ",
           step_text(needed), ", finer than the ", step_text(clicks),
           " fixed from the target and the starting trials. Give `time_scale` or ",
           "`time_scale_override` to set the step.", call. = FALSE)
    }
    metric
  }

  log_total <- function(metric, what) {
    total <- pv_total(val_data, metric, include, clicks, threads)
    if (!is.finite(total) || total <= 0) {
      stop("The present value for ", what, " is ", format(total, digits = 7L),
           ". It must be positive to be matched.", call. = FALSE)
    }
    log(total)
  }

  log_target <- log_total(target_metric, "`target_mortality`")
  gap <- function(u, metric = trial_metric_at(exp(u))) {
    log_total(metric, paste0("a scaling of ", format(exp(u), digits = 7L))) - log_target
  }

  earlier <- log(points[1L])
  earlier_gap <- gap(earlier, first_metrics[[1L]])
  if (abs(earlier_gap) <= pv_tolerance) return(exp(earlier))

  latest <- log(points[2L])
  latest_gap <- gap(latest, first_metrics[[2L]])
  if (abs(latest_gap) <= pv_tolerance) return(exp(latest))

  # EVERY TRIAL SO FAR, to hold each new one to the direction the first two
  # set. Taken in order of scaling, the gaps must all move the same way.
  tried <- c(earlier, latest)
  tried_gaps <- c(earlier_gap, latest_gap)
  check_direction <- function() {
    order_of <- order(tried)
    moves <- sign(diff(tried_gaps[order_of]))
    if (any(moves > 0) && any(moves < 0)) {
      scalings <- exp(tried[order_of])
      turn <- which(moves != moves[1L])[1L]
      stop("The present value rises with the scaling in one place and falls in ",
           "another: its direction changes near a scaling of ",
           format(scalings[turn], digits = 7L),
           ". More than one scaling may match, so none is returned.", call. = FALSE)
    }
  }

  # The two trials nearest the answer on either side, once there are such.
  below <- NULL
  above <- NULL
  note_side <- function(u, value) {
    if (value < 0) below <<- u else above <<- u
  }
  if (sign(earlier_gap) != sign(latest_gap)) {
    note_side(earlier, earlier_gap)
    note_side(latest, latest_gap)
  }

  for (iteration in seq_len(max_iterations)) {
    slope <- (latest_gap - earlier_gap) / (latest - earlier)
    if (!is.finite(slope) || abs(slope) < 1e-12) {
      stop("The present value does not respond to the scaling near ",
           format(exp(latest), digits = 7L), ", so no equivalent scaling can be found.",
           call. = FALSE)
    }

    trial <- latest - latest_gap / slope
    if (is.null(below) || is.null(above)) {
      move <- trial - latest
      if (abs(move) > solve_equivalent_longest_step) {
        trial <- latest + sign(move) * solve_equivalent_longest_step
      }
    } else if (trial <= min(below, above) || trial >= max(below, above)) {
      trial <- 0.5 * (below + above)
    }

    # A step out of the allowed range goes to its edge. If the last trial was
    # already at that edge, the answer lies beyond it.
    if (abs(trial) > limit) {
      trial <- sign(trial) * limit
      if (trial == latest) {
        stop("No equivalent scaling was found between ",
             format(1 / max_scaling, digits = 7L), " and ",
             format(max_scaling, digits = 7L), ". At a scaling of ",
             format(exp(latest), digits = 7L), " the present value is still ",
             format(100 * abs(expm1(latest_gap)), digits = 3L), "% ",
             if (latest_gap > 0) "above" else "below",
             " the target's. Check the two mortalities, or raise `max_scaling`.",
             call. = FALSE)
      }
    }

    trial_gap <- gap(trial)
    if (abs(trial_gap) <= pv_tolerance) return(exp(trial))

    tried <- c(tried, trial)
    tried_gaps <- c(tried_gaps, trial_gap)
    check_direction()

    if (is.null(below) || is.null(above)) {
      if (sign(trial_gap) != sign(latest_gap)) {
        note_side(latest, latest_gap)
        note_side(trial, trial_gap)
      }
    } else {
      note_side(trial, trial_gap)
    }

    earlier <- latest
    earlier_gap <- latest_gap
    latest <- trial
    latest_gap <- trial_gap
  }

  stop("No equivalent scaling was found in ", max_iterations, " trials. The last was ",
       format(exp(latest), digits = 7L), ", where the present values differ by a ",
       "proportion of ", format(abs(latest_gap), digits = 3L), ".", call. = FALSE)
}
