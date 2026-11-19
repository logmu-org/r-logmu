# LogMu mortality experience analysis and model fitting
#
# This file is licensed to you under the Apache Licence 2.0.
#
# Copyright (c) Tim Gordon

###### Typing ######

# A SIBLING OF `static_variable`, NOT A CHILD. A `variable` is real-valued, so
# a child would be accepted wherever a weight is, and a postcode code used as a
# weight is nonsense. `indicator` is the one class that is both: a two-level
# category whose 0/1 values mean something as a weight.
categorical_variable_class <- c("categorical_variable", "logmu_function")

#' Categorical variables: a category of an individual
#'
#' @description
#' A `categorical_variable` is a time-invariant function of an individual's
#' facts whose value is a category: a code in a [categorical()] domain, or in a
#' naxp. It is written with the data pronouns, like a [variable], and is used
#' wherever a category is wanted, for example compared with a label as in
#' `cluster == "high"`.
#'
#' It is a field holding encoded values, a category map applied to a pronoun
#' expression, or a choice between those with `if` or `ifelse()`. Where it
#' applies a map with categorical values, [variable()] infers it without being
#' asked. A plain field learns its domain only when the data is read, so the
#' constructor is how a field is declared to be categorical.
#'
#' A `categorical_variable` is not a `variable`, so it cannot be used as a
#' weight. An [indicator] is both, being a category with two values.
#'
#' `value()` evaluates it against an individual's facts `.i`, giving a
#' `categorical_encoded` or `naxp_encoded` vector.
#'
#' @param expr A pronoun expression, optionally written as a `~` formula.
#' @param x An object.
#' @returns
#' `categorical_variable()` returns a `categorical_variable`.
#'
#' `is_categorical_variable()` returns a scalar `logical`.
#' @examples
#' types <- categorical(3, name = "types")
#' clusters <- categorical(labels = c("low", "high", "unknown"), name = "clusters")
#' to_cluster <- category_map(
#'   keys = categorical_encoded(c(1, 2), types),
#'   values = encode(c("low", "high"), clusters),
#'   undefined = encode("unknown", clusters)
#' )
#'
#' cluster <- variable(to_cluster(.i$type))
#' cluster
#' value(cluster, .i = list(type = categorical_encoded(c(1, 3), types)))
#'
#' # A field declared categorical.
#' categorical_variable(.i$sex)
#' @name categorical_variable
NULL

new_categorical_variable <- function(ast) {
  structure(list(ast = ast), class = categorical_variable_class)
}

# Whether `node` provably gives a category: a categorical or naxp map applied to
# something, an encoded literal, or a choice between those. A field cannot be
# proved one until the data is read.
it_is_categorical <- function(node) {
  switch(node$kind,
    lit = is_categorical_encoded(node$value) || is_naxp_encoded(node$value),
    call = {
      if (identical(node$fn, "map_lookup")) {
        map_value_type(node$args[[1L]]$value) %in% c("categorical", "naxp")
      } else if (node$fn %in% c("if", "ifelse")) {
        it_is_categorical(node$args[[2L]]) && it_is_categorical(node$args[[3L]])
      } else {
        FALSE
      }
    },
    FALSE
  )
}

# Whether `node` may give a category: what `it_is_categorical()` proves, and a
# field, whose type the data settles.
it_may_be_categorical <- function(node) {
  switch(node$kind,
    field = TRUE,
    call = {
      if (node$fn %in% c("if", "ifelse")) {
        it_may_be_categorical(node$args[[2L]]) && it_may_be_categorical(node$args[[3L]])
      } else {
        it_is_categorical(node)
      }
    },
    it_is_categorical(node)
  )
}

#' @rdname categorical_variable
#' @export
categorical_variable <- function(expr) {
  ast <- it_capture(substitute(expr), parent.frame())
  if (it_uses_t(ast)) {
    stop("A `categorical_variable` must not depend on time `.t`.", call. = FALSE)
  }
  if (!it_may_be_categorical(ast)) {
    stop("A `categorical_variable` must be a field, a categorical map applied to a pronoun ",
         "expression, or a choice between those; got `", it_deparse(ast), "`.", call. = FALSE)
  }
  new_categorical_variable(ast)
}

#' @rdname categorical_variable
#' @export
is_categorical_variable <- function(x) inherits(x, "categorical_variable")

#' @rdname variable
#' @export
value.categorical_variable <- function(x, .i, .t = NULL, ...) it_eval(x$ast, .i)

#' @export
#' @noRd
print.categorical_variable <- function(x, ...) {
  cat(sprintf("<categorical_variable> %s\n", it_deparse(x$ast)))
  invisible(x)
}
