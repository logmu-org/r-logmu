# LogMu mortality experience analysis and model fitting
#
# This file is licensed to you under the Apache Licence 2.0.
#
# Copyright (c) Tim Gordon

# ============================================================================
# variation -- a relative mortality pattern that sits on top of a mortality
# ============================================================================
#
# A variation is an addition in log mu space. It has two members, in the
# relation `mortality_table` and an expression mortality have to `mortality`:
#
#   variation_table   age-period data on a grid of 1, 1/4, 1/12 or 1/60 year
#   variation_expr    algebra over other variations
#
# INSIDE A PRONOUN EXPRESSION A VARIATION IS AN ORDINARY LEAF, one more object
# that gives a number per time, as a table is. So `mortality + variation` is
# the existing expression mortality and no combined class exists. What the
# type adds is the object-level `+`, the library type, the data on a grid finer
# than a year and a statement of intent: that the pattern averages nil over
# time. That promise is the supplier's and is not checked.

variation_class <- c("variation", "logmu_function")
variation_table_class <- c("variation_table", "variation", "logmu_function")
variation_expr_class <- c("variation_expr", "variation", "logmu_function")

#' Mortality variation within and between years
#'
#' @description
#' Standard mortality is published on an annual scale and is assumed smooth at
#' that scale. Actual mortality is not: it is higher in winter than in summer,
#' and some years are worse than others. A `variation` holds that pattern. It
#' is a *relative* pattern, an addition to \eqn{\log\mu}{log mu}, that sits on
#' top of a mortality:
#'
#' ```r
#' mortality + variation
#' ```
#'
#' The result is a `mortality`, and can be used wherever one can.
#'
#' A variation is intended to average nil over time, so that the mortality
#' underneath it keeps its meaning. That is a promise made by whoever supplies
#' the variation. **logmu** does not check it.
#'
#' There are two kinds:
#'
#' - [variation_table()] holds age-period data on a grid of 1, 1/4, 1/12 or
#'   1/60 of a year.
#' - `variation()` builds a variation from a pronoun expression over other
#'   variations. Use it to select between variations by an individual's data,
#'   or to damp or amplify one.
#'
#' # Using a variation
#'
#' At the level of objects, `+` is defined as follows.
#'
#' |Expression|Result|
#' |:---------|:-----|
#' |`mortality + variation`, in either order|A `mortality`|
#' |`variation + variation`|A `variation`|
#'
#' Inside a pronoun expression a variation is an ordinary object that gives a
#' number at each time, so these three mean the same thing:
#'
#' ```r
#' table + variation(0.5 * winter)
#' mortality(table + 0.5 * winter)
#' mortality(table + variation(0.5 * winter))
#' ```
#'
#' The expression language is the one a [mortality()] uses. What differs is
#' which operations make sense. Multiplying a variation by a number damps or
#' amplifies it, which is useful: variation measured on a national population
#' probably overstates the variation among pensioners with large pensions.
#' Adding a constant to a variation breaks the promise that it averages nil.
#' Neither is checked.
#'
#' A variation usually belongs with one mortality projection, because it is
#' what was left over when observed mortality was compared with that
#' projection. **logmu** cannot check that you have paired them correctly.
#'
#' # Time scale
#'
#' A variation declares the [time_scale()] of its grid, and a run that reads
#' one integrates at least that finely unless you give
#' `time_scale_override`. **logmu** assumes the data is smooth at the scale of
#' its grid. `log_variation()` lets you look:
#'
#' ```r
#' second_difference <- diff(log_variation(winter, .i, .t), differences = 2)
#' ```
#'
#' where `.t` holds successive nodes of the grid. For a run at the step of the
#' grid, the error in the expected deaths of one integration interval is at
#' most an eighth of the second difference, as a proportion.
#'
#' For testing and understanding, `log_variation()` evaluates a variation in
#' plain R, as [log_mu()] does a mortality. Do *not* use it where performance
#' matters.
#'
#' @param expr A pronoun expression over `variation` objects, optionally a `~`
#'   formula.
#' @param x The `variation` object, or for `is_variation()` any object.
#' @param .i A list of named columns, of which `birth` is a `datey`.
#' @param .t A vector of `datey` representing time.
#' @returns
#' `variation()` returns a `variation`.
#'
#' `is_variation()` returns a scalar `logical`.
#'
#' `log_variation()` returns a vector of additions to \eqn{\log\mu}{log mu} at
#' `.t`.
#' @examples
#' # A seasonal pattern at one age: mortality is highest in mid-January.
#' months <- (1:12 - 0.5) / 12
#' winter <- variation_table(
#'   x_start = 70,
#'   t_start = 2020 + 1 / 24,
#'   time_scale = 1 / 12,
#'   recurring_log_variation = matrix(0.1 * cos(2 * pi * months), nrow = 1),
#'   name = "winter"
#' )
#'
#' .i <- list(birth = datey::datey(1950))
#' .t <- datey::datey(2026 + months)
#' log_variation(winter, .i, .t)
#' mean(log_variation(winter, .i, .t))
#'
#' # Half the pattern.
#' damped <- variation(0.5 * winter)
#' log_variation(damped, .i, .t)
#'
#' # On top of a mortality.
#' base <- mortality_const(log_mu = -4)
#' log_mu(base + damped, .i, .t)
#' @name variation
NULL

#' @rdname variation
#' @export
variation <- function(expr) {
  variation_from_ast(it_capture(substitute(expr), parent.frame()))
}

variation_from_ast <- function(ast) {
  # A bare reference to a variation table needs no wrapping.
  if (identical(ast$kind, "obj") && is_variation(ast$value)) return(ast$value)

  for (leaf in it_obj_leaves(ast)) {
    if (!is_variation(leaf)) {
      stop("A `variation` expression may only reference `variation` objects; got a `",
           class(leaf)[[1L]], "`.", call. = FALSE)
    }
  }
  new_variation_expr(ast)
}

new_variation_expr <- function(ast) {
  structure(list(ast = ast), class = variation_expr_class)
}

#' @rdname variation
#' @export
is_variation <- function(x) inherits(x, "variation")

ensure_is_variation <- function(x) {
  if (!is_variation(x)) {
    arg_name <- deparse(substitute(x))
    stop("The argument `", arg_name, "` must be a `variation`.", call. = FALSE)
  }
}

#' @rdname variation
#' @export
log_variation <- function(x, .i, .t) UseMethod("log_variation")

#' @rdname variation
#' @export
log_variation.default <- function(x, .i, .t) {
  arg_name <- deparse(substitute(x))
  stop("S3 function `log_variation` is not implemented for `", arg_name, "`.", call. = FALSE)
}

#' @rdname variation
#' @export
log_variation.variation_expr <- function(x, .i, .t) {
  it_eval(x$ast, .i, .t, obj_fn = log_value_of_leaf)
}

# What an object leaf adds to log mu at `.i` and `.t`, for the plain-R
# evaluation of a mortality or a variation expression: a mortality its log mu,
# a variation its log variation.
log_value_of_leaf <- function(leaf, .i, .t) {
  if (is_variation(leaf)) log_variation(leaf, .i, .t) else log_mu(leaf, .i, .t)
}

#' @export
#' @noRd
print.variation_expr <- function(x, ...) {
  cat(sprintf("<variation_expr%s> %s\n",
              if (is.null(name(x))) "" else paste0(": ", display_text(name(x))),
              it_deparse(x$ast)))
  invisible(x)
}

# ---- the object-level `+` --------------------------------------------------
#
# `mortality + variation` IS EXACTLY `mortality(m + v)`, and
# `variation + variation` exactly `variation(v + w)`: the sum is built as the
# tree the parser would have built, so the two spellings cannot drift.
# `mortality + mortality` is not a sum that means anything and is refused by
# `Ops.logmu_function`, which never sends it here.

variation_add <- function(e1, e2) {
  addable <- function(x) is_mortality(x) || is_variation(x)
  if (!addable(e1) || !addable(e2)) {
    stop("`+` adds a `variation` to a `mortality` or to another `variation`. ",
         "To scale a variation, write `variation(0.5 * v)`.", call. = FALSE)
  }

  # An expression is spliced and anything else is kept as a leaf, which is the
  # rule `it_classify_value()` applies to an object named in an expression.
  ast <- it_call("+", list(it_classify_value(e1, quote(e1)),
                           it_classify_value(e2, quote(e2))))

  if (is_variation(e1) && is_variation(e2)) new_variation_expr(ast) else new_mortality_expr(ast)
}
