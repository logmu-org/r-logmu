# LogMu mortality experience analysis and model fitting
#
# This file is licensed to you under the Apache Licence 2.0.
#
# Copyright (c) Tim Gordon

# ============================================================================
# variables -- the right-hand side of a fitted model
# ============================================================================
#
# A model is written
#
#     log mu = log mu^ref + beta_1 X^(1) + beta_2 X^(2) + ...
#
# and `variables()` is how the X terms are given. The coefficients are the
# fitter's; nothing here names or supplies one.
#
# WHY A CONSTRUCTOR AND NOT `list(...)`. A bare `list(.i$is_male, ...)` cannot
# work: `.i` is not an exported object, so the pronoun exists only inside
# non-standard evaluation, and `Ops.logmu_function` deliberately refuses every
# operator but `&` because operators are meant to be written INSIDE a pronoun
# expression rather than between objects. Making the list form work would need
# `.i` exported and an object-level meaning for `!`, `&`, `==` and `*` -- which
# would leave the pronoun language existing in two forms, with two code paths
# that have to agree. `variables()` captures its arguments unevaluated, so
# every operator means exactly what it means inside `aev()`: same parser, same
# path, no new semantics. It also matches `include()`, `include_band()`, `include_category()`
# and `includes()`, which are all built this way.
#
# NAMES ARE OPTIONAL AND ARE NOT REQUIRED ANYWHERE. Naming variables is not
# usual practice and is a place for an error to hide; they are carried when
# given and ignored otherwise.

variables_class <- c("variables", "logmu_function")

# The items are `variable` objects and the object IS the list, which is what
# makes `length()`, `[[`, printing and `c()` work without writing any of them.
#
# `disjoint` records that the members are mutually exclusive, either PROVED by
# construction or ASSERTED by the user -- see `variables()`. It survives
# multiplication by a shape, because if `I^(j) I^(l) = 0` then
# `I^(j) phi * I^(l) phi = 0` too.
new_variables <- function(items, disjoint = FALSE) {
  items <- unname(items)
  named <- vapply(items, covariate_name_of, character(1L))
  if (any(nzchar(named))) names(items) <- named
  structure(items, disjoint = disjoint, class = variables_class)
}

# A name rides on the item rather than on the list, so it survives the algebra:
# a Cartesian product has to build new names from the two it came from, and a
# names attribute on the outer list would be lost the moment anything rebuilt.
# It is the item's own `name`, set through the setter so that a product name
# built below is checked by the same rule as one the user wrote.
label_covariate <- function(x, name) {
  if (is.null(name) || !nzchar(name)) return(x)
  name(x) <- name
  x
}

covariate_name_of <- function(x) name(x) %||% ""

# The constructors whose result is a whole group of terms. A call to one of
# them is evaluated; any other call is a pronoun expression and is parsed.
group_constructors <- c("variables", "includes", "by_category", "by_value", "by_age",
                        "by_period", "by_duration")

is_group_constructor_call <- function(argument) {
  if (!is.call(argument)) return(FALSE)
  head <- argument[[1L]]
  if (is.call(head) && identical(head[[1L]], quote(`::`))) head <- head[[3L]]
  is.symbol(head) && as.character(head) %in% group_constructors
}

# The terms of an `includes`, which must all be indicators.
#
# AN INCLUDE THAT DEPENDS ON TIME IS NOT A VARIABLE. An age band is 1 while the
# individual is in it and 0 before and after, and a variable must be smooth in
# time because the numerical integration relies on it. An indicator is a
# function of the individual alone, which is why it is both an include and a
# variable, and it is the only kind of include that can be a model term.
includes_as_terms <- function(value) {
  items <- unname(unclass(value))
  for (i in seq_along(items)) {
    if (!is_indicator(items[[i]])) {
      stop(sprintf(paste0("Element %d of the `includes` is not an indicator, so it cannot be a ",
                          "model term. An include that depends on time is not a variable; ",
                          "only one that is all or nothing for each individual is."), i),
           call. = FALSE)
    }
  }
  items
}

# Capture one unevaluated argument as a variable.
#
# A SYMBOL BOUND TO A `variables` OR AN `includes` IS SPLICED, and so is a call
# to one of the group constructors. Everything else goes through
# `it_capture()`, which already splices a symbol bound to a `variable` and
# parses a `~` formula, so no separate path is needed for either. No other call
# is tried, so nothing that could be a pronoun expression is evaluated by
# accident.
#
# `proved` says that the group came with its disjointness already established.
capture_covariate_argument <- function(argument, env) {
  value <- if (is.symbol(argument)) {
    tryCatch(eval(argument, env), error = function(e) NULL)
  } else if (is_group_constructor_call(argument)) {
    eval(argument, env)
  }
  if (is_variables(value)) {
    return(list(items = unname(unclass(value)), spliced = TRUE, proved = is_disjoint(value)))
  }
  if (is_includes(value)) {
    return(list(items = includes_as_terms(value), spliced = TRUE,
                proved = is_disjoint_includes(value)))
  }
  list(items = list(it_specialise(it_capture(argument, env))), spliced = FALSE, proved = FALSE)
}

build_variables <- function(arguments, env) {
  given <- names(arguments)
  if (!is.null(given)) ensure_are_valid_names(given[nzchar(given)], "names")
  items <- list()
  proved <- FALSE

  for (i in seq_along(arguments)) {
    label <- if (!is.null(given) && nzchar(given[[i]])) given[[i]] else NULL
    captured <- capture_covariate_argument(arguments[[i]], env)

    # A label on a spliced group would have to be shared by all of it, which is
    # the two-level naming `includes` needs and a covariate list does not.
    # Judged by whether it WAS a splice rather than by how many it brought: a
    # group of one is still a group, and naming it is still the wrong thing.
    if (!is.null(label)) {
      if (captured$spliced) {
        stop(sprintf("`%s` names a group of %d variables; name them individually.",
                     label, length(captured$items)),
             call. = FALSE)
      }
      captured$items[[1L]] <- label_covariate(captured$items[[1L]], label)
    }
    items <- c(items, captured$items)

    # PROVED ONLY FOR ONE GROUP ON ITS OWN. Two groups that are each exclusive
    # say nothing about each other, and neither does a group beside a term.
    proved <- length(arguments) == 1L && captured$proved
  }

  list(items = items, proved = proved)
}

#' Variables: the fitted terms of a mortality model
#'
#' @description
#' `variables()` collects the \eqn{X} terms of a proportional hazards model,
#' \eqn{\log\mu = \log\mu^{\mathrm{ref}} + \sum_j \beta_j X^{(j)}}. Each
#' argument is a pronoun expression, and the coefficients belong to the fit.
#'
#' Multiplying by a variable distributes over the list, which is how the common
#' shape \eqn{X^{(k)} = I^{(k)} \varphi} is written: a set of indicators times a
#' shared age shape. Multiplying two lists gives their Cartesian product. Join
#' two lists with `c()`, or by writing one inside another.
#'
#' @section Groups from a breakdown:
#' An [includes()] may be given in place of the terms, provided every element
#' is an [indicator()]. Each element becomes one term and keeps its name, so
#' `variables(by_category(.i$sex, .source = data))` is one term for each sex.
#'
#' An include that depends on time, such as an age band, is refused. A variable
#' must be smooth in time, and a term that is 1 inside a band and 0 outside it
#' is not.
#'
#' @section Disjoint terms:
#' Terms are disjoint when no individual has more than one of them non-zero.
#' That is worth knowing: where it holds, every off-diagonal entry of the
#' information matrix is zero, and the fit does far less work. It makes no
#' difference to the answer.
#'
#' `.disjoint = NULL`, the default, works it out. The terms are treated as
#' disjoint only where that is proved, which is a single [by_category()] set
#' built with its own `.disjoint` check on, or a single `variables` already
#' marked disjoint.
#'
#' `.disjoint = TRUE` is your assertion for terms written by hand. The fit
#' verifies it on the data before it starts and refuses if two terms overlap.
#' Every term must be free of `.t`.
#'
#' `.disjoint = FALSE` never treats the terms as disjoint.
#'
#' @param ... Pronoun expressions, optionally named. A `variables` object or an
#'   `includes` of indicators is spliced in.
#' @param .disjoint `NULL` to work it out, `TRUE` to assert that the terms are
#'   disjoint, or `FALSE`. See *Disjoint terms*.
#' @param x An object.
#' @returns
#' `variables()` returns a `variables`.
#'
#' `is_variables()` returns a scalar `logical`.
#'
#' `is_disjoint()` returns a scalar `logical` saying whether the terms are
#' taken to be mutually exclusive.
#' @examples
#' age_shape <- variable(.x)
#' variables(.i$sex == "M", .i$sex == "F", .disjoint = TRUE) * age_shape
#' @name variables
NULL

#' @rdname variables
#' @export
variables <- function(..., .disjoint = NULL) {
  if (!is.null(.disjoint) && !is_single_valid_logical(.disjoint)) {
    stop("`.disjoint` must be `NULL`, `TRUE` or `FALSE`.", call. = FALSE)
  }
  built <- build_variables(match.call(expand.dots = FALSE)$..., parent.frame())
  items <- built$items

  if (!isTRUE(.disjoint)) {
    return(new_variables(items, disjoint = is.null(.disjoint) && built$proved))
  }

  # WHAT R CAN CHECK, AND WHAT IT CANNOT. Whether a column holds a logical is
  # not known until the data arrives, so `.i$is_male` reaches here as a
  # `static_variable` and nothing here can prove it is an indicator -- the same
  # split as time-invariance being checked in R and category-ness in the engine.
  #
  # What R can prove is that a term uses `.t`, and a time-varying member is
  # refused. The whole point of the pattern is an indicator on the INDIVIDUAL
  # times a shape over time: a membership that moved during an individual's
  # exposure would not hoist out of the integral, and the saving would be lost
  # along with the meaning.
  for (i in seq_along(items)) {
    if (!is_static_variable(items[[i]])) {
      stop(sprintf(paste0("With `.disjoint = TRUE` every term must be an indicator that does ",
                          "not vary with time; term %d uses `.t`."), i),
           call. = FALSE)
    }
  }

  new_variables(items, disjoint = TRUE)
}

#' @rdname variables
#' @export
is_variables <- function(x) inherits(x, "variables")

#' @rdname variables
#' @export
is_disjoint <- function(x) isTRUE(attr(x, "disjoint"))

ensure_is_variables <- function(x) {
  if (!is_variables(x)) {
    stop(sprintf("`%s` must be a `variables` object.",
                 deparse(substitute(x))), call. = FALSE)
  }
  x
}

# ---- the algebra -----------------------------------------------------------
#
# THE PRODUCT OF TWO ASTs IS BUILT DIRECTLY rather than by re-parsing, because
# there is nothing to parse: both sides are already the trees the front end
# produces, and `it_specialise()` then re-derives the narrowest type for the
# result. A product of two indicators is an indicator; of a static variable and
# a time-varying one, time-varying.

multiply_asts <- function(left, right) {
  it_specialise(it_call("*", list(left$ast, right$ast)))
}

# One covariate times one scalar function, keeping the covariate's name.
scale_covariate <- function(item, factor) {
  label_covariate(multiply_asts(item, factor), covariate_name_of(item))
}

# Every covariate times the same scalar function. THE DISJOINTNESS SURVIVES:
# a common factor cannot make two mutually exclusive terms overlap.
distribute_over <- function(group, factor) {
  new_variables(lapply(unclass(group), scale_covariate, factor = factor),
                 disjoint = is_disjoint(group))
}

# THE CARTESIAN PRODUCT, which is what crossing two breakdowns means: region by
# sex is every region with every sex.
#
# THE RESULT IS DISJOINT IF EITHER SIDE IS. If no individual is in two regions
# then no individual is in two region-sex cells, whatever the sexes do. Only one
# side needs to separate them.
cross_variables <- function(left, right) {
  items <- list()
  for (a in unclass(left)) {
    for (b in unclass(right)) {
      # NAMED ONLY WHEN BOTH SIDES ARE. Joining a name to an empty one would give
      # every product of that row the same label -- `male` crossed with two
      # unnamed smoking states would be `male` twice -- which is worse than no
      # name at all, since a name is meant to identify one coefficient.
      leftName <- covariate_name_of(a)
      rightName <- covariate_name_of(b)
      name <- if (nzchar(leftName) && nzchar(rightName)) {
        paste(leftName, rightName, sep = ".")
      } else {
        ""
      }
      items <- c(items, list(label_covariate(multiply_asts(a, b), name)))
    }
  }
  new_variables(items, disjoint = is_disjoint(left) || is_disjoint(right))
}

# A plain number is a rescaling of every term, which is meaningful and free.
as_scalar_function <- function(x, side) {
  if (is_variables(x)) return(NULL)
  if (is_variable(x)) return(x)
  if (is.numeric(x) && length(x) == 1L && !is.na(x)) {
    return(it_specialise(it_lit(as.double(x))))
  }
  stop(sprintf(paste0("The %s of `*` must be a `variables`, a `variable` or a single ",
                      "number."), side),
       call. = FALSE)
}

variables_multiply <- function(e1, e2) {
  if (is_variables(e1) && is_variables(e2)) return(cross_variables(e1, e2))
  if (is_variables(e1)) return(distribute_over(e1, as_scalar_function(e2, "right side")))
  distribute_over(e2, as_scalar_function(e1, "left side"))
}

# ---- base methods ----------------------------------------------------------

#' @export
#' @noRd
c.variables <- function(...) {
  parts <- list(...)
  for (part in parts) ensure_is_variables(part)

  # DISJOINTNESS IS A PROPERTY OF A GROUP AND DOES NOT COMPOSE. Two internally
  # exclusive sets say nothing about each other, so a concatenation asserts
  # nothing -- exactly as `includes()` composes separately-built includes and
  # checks nothing across them. Claiming otherwise would be asserting something
  # nobody stated and the engine would then not check.
  new_variables(unlist(lapply(parts, function(p) unname(unclass(p))), recursive = FALSE),
                 disjoint = FALSE)
}

#' @export
#' @noRd
`[.variables` <- function(x, i) new_variables(unclass(x)[i], disjoint = is_disjoint(x))

#' @export
#' @noRd
print.variables <- function(x, ...) {
  cat(sprintf("<variables: %d term%s%s>\n",
              length(x), if (length(x) == 1L) "" else "s",
              if (is_disjoint(x)) ", disjoint" else ""))
  labels <- names(x)
  for (i in seq_along(x)) {
    label <- if (!is.null(labels) && nzchar(labels[[i]])) paste0(labels[[i]], ": ") else ""
    cat(sprintf("  [%d] %s%s\n", i, label, it_deparse(unclass(x)[[i]]$ast)))
  }
  invisible(x)
}
