# LogMu mortality experience analysis and model fitting
#
# This file is licensed to you under the Apache Licence 2.0.
#
# Copyright (c) Tim Gordon

# ============================================================================
# time_scale -- the time scale an object declares, and the step of a run
# ============================================================================
#
# Every item declares the coarsest integration step that is safe for it. A run
# then integrates at the finest scale declared by anything it reads, unless the
# user says otherwise.
#
# ONE YEAR IS THE NEUTRAL VALUE. It is the coarsest permitted step, so an item
# declaring it never refines a run. That is what a table declares, being data
# on an annual grid, and what anything that does not depend on time declares,
# having nothing to constrain.

#' The time scale an object declares
#'
#' @description
#' Every **logmu** object that can be integrated over time declares a time
#' scale: the coarsest integration step that is safe for it. `time_scale()`
#' reads it.
#'
#' |Object|Declared time scale|
#' |:-----|:------------------|
#' |A [mortality_table()], a [base_table()] or a projection table|1 year, its grid|
#' |A [variation_table()]|Its period grid|
#' |An expression, such as a [mortality()], a [variable()] or a [variation()]|The finest scale among the objects it refers to|
#' |Anything that does not depend on time|1 year|
#'
#' The pronoun `.t` on its own declares 1 year. A [model()] declares the finest
#' scale of its reference mortality and its covariates.
#'
#' **logmu** assumes that data on a grid is smooth at the scale of that grid.
#' The declared scale says where the data sits, not how smooth it is. A
#' monthly series that alternates in sign is not smooth at a monthly scale, and
#' it is for you to smooth it or to supply it on a finer grid.
#'
#' # How a run uses it
#'
#' An analysis integrates at one step. The step a run needs is the finest
#' scale declared by anything it integrates, and you control it with one of
#' two arguments (see [settings()]):
#'
#' - `time_scale` means 'at most'. The step is the finer of this value and the
#'   scale the run needs.
#' - `time_scale_override` means 'exactly'. The step is this value, whatever
#'   the objects declare.
#'
#' @param x An object.
#' @returns A `durationy`: 1, 1/4, 1/12 or 1/60 of a year.
#' @examples
#' time_scale(mortality_table(x_start = 70, t_start = 2020, q = matrix(0.01)))
#'
#' winter <- variation_table(
#'   x_start = 70,
#'   t_start = 2020 + 1 / 24,
#'   time_scale = 1 / 12,
#'   recurring_log_variation = matrix(0.1 * cos(2 * pi * (1:12 - 0.5) / 12), nrow = 1)
#' )
#' time_scale(winter)
#'
#' # An expression takes the finest scale among the objects it refers to.
#' time_scale(mortality_const(log_mu = -4) + winter)
#' @export
time_scale <- function(x) UseMethod("time_scale")

#' @rdname time_scale
#' @usage NULL
#' @export
time_scale.default <- function(x) {
  stop("`time_scale()` needs a logmu object that can be integrated over time, ",
       "such as a `mortality`, a `variable` or a `variation`.", call. = FALSE)
}

# An expression carries its tree, and takes the finest scale among the objects
# the tree refers to. Anything else that reaches here is constant in time or a
# function of the individual alone: a constant mortality, an include.
#' @rdname time_scale
#' @usage NULL
#' @export
time_scale.logmu_function <- function(x) {
  if (is.list(x) && is_it_node(unclass(x)[["ast"]])) {
    return(durationy_from_clicks(it_time_scale_clicks(unclass(x)[["ast"]])))
  }
  durationy_from_clicks(year_clicks())
}

#' @rdname time_scale
#' @usage NULL
#' @export
time_scale.covariates <- function(x) {
  durationy_from_clicks(required_time_scale_clicks(
    lapply(unclass(x), function(term) term$ast)))
}

#' @rdname time_scale
#' @usage NULL
#' @export
time_scale.model <- function(x) {
  durationy_from_clicks(required_time_scale_clicks(x$ref_mortality, x$covariates))
}

#' @rdname time_scale
#' @usage NULL
#' @export
time_scale.base_table <- function(x) durationy_from_clicks(year_clicks())

#' @rdname time_scale
#' @usage NULL
#' @export
time_scale.projection_table <- function(x) durationy_from_clicks(year_clicks())

# ---- clicks ----------------------------------------------------------------

year_clicks <- function() as.integer(unclass(datey::durationy(1)))

durationy_from_clicks <- function(clicks) {
  datey::durationy(clicks / as.double(year_clicks()))
}

# The scale a tree needs: the finest declared by any object it refers to. The
# pronoun `.t` asks for nothing finer than a year, so a tree with no object in
# it needs a year.
it_time_scale_clicks <- function(node) {
  required_time_scale_clicks(it_obj_leaves(node))
}

# The scale a run needs: the finest declared by anything handed in. Each
# argument is a tree, an object, a plain list of either, or `NULL` for an
# argument the user left out.
required_time_scale_clicks <- function(...) {
  finest <- function(x) {
    if (is.null(x)) return(year_clicks())
    if (is_it_node(x)) return(it_time_scale_clicks(x))
    if (is.list(x) && !is.object(x)) {
      return(min(year_clicks(), vapply(x, finest, integer(1L))))
    }
    as.integer(unclass(time_scale(x)))
  }
  finest(list(...))
}

# ---- the step of a run -----------------------------------------------------

# Which of the two arguments was given, as the step it names and whether that
# step is exact. `NULL` where neither was.
#
# BOTH IN ONE PLACE IS AN ERROR, because they are two answers to one question
# and nothing sensible follows from holding both.
step_choice <- function(time_scale, time_scale_override) {
  if (!is.null(time_scale) && !is.null(time_scale_override)) {
    stop("Give either `time_scale` or `time_scale_override`, not both. ",
         "`time_scale` is the coarsest step allowed and `time_scale_override` ",
         "is the step itself.", call. = FALSE)
  }
  if (!is.null(time_scale_override)) {
    return(list(clicks = time_scale_clicks(time_scale_override, "time_scale_override"),
                exact = TRUE))
  }
  if (!is.null(time_scale)) {
    return(list(clicks = time_scale_clicks(time_scale), exact = FALSE))
  }
  NULL
}

# The step choice of a run from the three places it may be given: the call, a
# `settings` object, or `fallback`. A value in the call replaces whichever of
# the two the `settings` holds.
resolve_step <- function(settings, time_scale, time_scale_override, fallback) {
  given <- step_choice(time_scale, time_scale_override)
  if (!is.null(given)) return(given)
  if (!is.null(settings)) {
    return(list(clicks = settings$time_scale_clicks,
                exact = isTRUE(settings$time_scale_exact)))
  }
  fallback
}

# The step a run uses, written back into `resolved$time_scale_clicks`, which is
# what everything downstream reads.
#
# REFINED WITHOUT A WARNING under `time_scale`: the step is the finer of the
# user's value and the scale the run needs. LEFT ALONE under
# `time_scale_override`, which exists to set the declared scales aside.
#
# `...` is everything the run integrates, in any form
# `required_time_scale_clicks()` takes.
refine_step <- function(resolved, ...) {
  if (!resolved$time_scale_exact) {
    resolved$time_scale_clicks <-
      min(resolved$time_scale_clicks, required_time_scale_clicks(...))
  }
  resolved
}

# A step as text: `1 year`, `1/12 year`.
step_text <- function(clicks) {
  per_year <- year_clicks() %/% clicks
  if (per_year == 1L) "1 year" else paste0("1/", per_year, " year")
}
