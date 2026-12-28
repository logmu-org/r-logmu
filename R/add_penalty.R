# LogMu mortality experience analysis and model fitting
#
# This file is licensed to you under the Apache Licence 2.0.
#
# Copyright (c) Tim Gordon

# add_penalty -- a model that carries a penalty earned before the fit
#
# A PENALTY IS A PLAIN NUMBER IN THE UNITS OF A FIT'S `p`, i.e. already divided
# by the overdispersion and by Z. That is what lets it be carried from one step
# to the next without the weight that produced it.
#
# THE MODEL ITSELF IS NOT CHANGED. A penalty belongs to the meeting of a model
# and the data its form was chosen on, so it is attached where the two meet and
# the plain model stays usable on other data.

penalised_model_class <- c("penalised_model", "model")

#' Carry a penalty to the fit of a model
#'
#' @description
#' `add_penalty()` attaches a penalty to a [model()], for a choice that was made
#' from the data before the model is fitted to that same data. The usual case
#' is a model whose terms are clusters found by [cluster_categories()]: the
#' search for the clusters used the data, and a fit that ignored that would be
#' flattered in any comparison.
#'
#' The result is a `penalised_model`, which is a `model` and is accepted
#' wherever a model is. A fit adds the penalty to its own `p`, so `L_P` is
#' lower by that amount, and prints it on a line of its own.
#'
#' Use it only where the model is fitted to the data that the choice was made
#' on. Clusters found on other data have earned no penalty on this data, and
#' the plain model is then the right one to fit.
#'
#' @details
#' A penalty is in the units of `p` in a fit, i.e. divided by the
#' overdispersion and by `Z`. The `additional_penalty` of a clustering is
#' already so. If the fit uses a different weight from the clustering then the
#' penalty is added as it stands, which is an approximation.
#'
#' @param model A [model()].
#' @param ... The penalties to add: any number of `clustering` objects, whose
#'   `additional_penalty` is used, and single non-negative numbers. They are
#'   summed, and added to any penalty the model already carries.
#' @param x An object.
#' @returns
#' `add_penalty()` returns a `penalised_model`, which is also a `model`.
#'
#' `additional_penalty()` returns the penalty a model carries, zero for a plain
#' model.
#'
#' `is_penalised_model()` returns a scalar `logical`.
#' @examples
#' plain <- model(mortality_gompertz(), variables(level = 1))
#' penalised <- add_penalty(plain, 2.5)
#' penalised
#' additional_penalty(penalised)
#' additional_penalty(plain)
#' @export
add_penalty <- function(model, ...) {
  if (missing(model)) stop("`model` is required.", call. = FALSE)
  ensure_is_model(model)

  penalties <- list(...)
  if (length(penalties) == 0L) {
    stop("Give one or more penalties: a `clustering`, or a number.", call. = FALSE)
  }
  amounts <- vapply(seq_along(penalties), function(at) {
    penalty <- penalties[[at]]
    if (is_clustering(penalty)) return(as.double(penalty$additional_penalty))
    if (is_single_pure_finite_numeric(penalty) && penalty >= 0) return(as.double(penalty))
    stop(sprintf(paste0("Penalty %d must be a `clustering` or a single non-negative number."),
                 at),
         call. = FALSE)
  }, numeric(1L))
  if (!all(is.finite(amounts))) {
    stop("A penalty is not finite, so it cannot be carried.", call. = FALSE)
  }

  model$additional_penalty <- additional_penalty(model) + sum(amounts)
  class(model) <- penalised_model_class
  model
}

#' @rdname add_penalty
#' @export
additional_penalty <- function(x) {
  ensure_is_model(x)
  unclass(x)$additional_penalty %||% 0
}

#' @rdname add_penalty
#' @export
is_penalised_model <- function(x) inherits(x, "penalised_model")

#' @rdname add_penalty
#' @export
print.penalised_model <- function(x, ...) {
  NextMethod()
  cat(sprintf("  additional penalty: %s\n", format(additional_penalty(x), digits = 5L)))
  invisible(x)
}
