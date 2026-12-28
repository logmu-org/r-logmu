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
category_class <- c("category", "logmu_function")

#' Categorical variables: a category of an individual
#'
#' @description
#' A `category` is a time-invariant function of an individual's
#' facts whose value is a category: a code in a [category_domain()] domain, or in a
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
#' A `category` is not a `variable`, so it cannot be used as a
#' weight. An [indicator] is both, being a category with two values.
#'
#' `value()` evaluates it against an individual's facts `.i`, giving a
#' `category_codes` or `naxp_encoded` vector.
#'
#' @param expr A pronoun expression, optionally written as a `~` formula.
#' @param x An object.
#' @returns
#' `category()` returns a `category`.
#'
#' `is_category()` returns a scalar `logical`.
#' @examples
#' types <- category_domain(3, name = "types")
#' clusters <- category_domain(labels = c("low", "high", "unknown"), name = "clusters")
#' to_cluster <- category_map(
#'   keys = category_codes(c(1, 2), types),
#'   values = encode(c("low", "high"), clusters),
#'   undefined = encode("unknown", clusters)
#' )
#'
#' cluster <- variable(to_cluster(.i$type))
#' cluster
#' value(cluster, .i = list(type = category_codes(c(1, 3), types)))
#'
#' # A field declared categorical.
#' category(.i$sex)
#' @name category
NULL

new_category <- function(ast) {
  structure(list(ast = ast), class = category_class)
}

# Whether `node` provably gives a category: a categorical or naxp map applied to
# something, an encoded literal, or a choice between those. A field cannot be
# proved one until the data is read.
it_is_category <- function(node) {
  switch(node$kind,
    lit = is_category_codes(node$value) || is_naxp_encoded(node$value),
    call = {
      if (identical(node$fn, "map_lookup")) {
        map_value_type(node$args[[1L]]$value) %in% c("category", "naxp")
      } else if (node$fn %in% c("if", "ifelse")) {
        it_is_category(node$args[[2L]]) && it_is_category(node$args[[3L]])
      } else {
        FALSE
      }
    },
    FALSE
  )
}

# The domain of the categories `node` gives, where that is known before any
# data is read: a map with category values applied to something, an encoded
# literal, or a choice between two of the same domain. `NULL` otherwise, and
# for a naxp, whose values cannot be listed.
it_category_domain <- function(node) {
  found <- switch(node$kind,
    lit = if (is_category_codes(node$value)) domain(node$value),
    call = {
      if (identical(node$fn, "map_lookup")) {
        map <- node$args[[1L]]$value
        if (identical(map_value_type(map), "category")) domain(map_values(map))
      } else if (node$fn %in% c("if", "ifelse")) {
        yes <- it_category_domain(node$args[[2L]])
        no <- it_category_domain(node$args[[3L]])
        if (!is.null(yes) && !is.null(no) && same_domain(yes, no)) yes
      }
    },
    NULL
  )
  if (is_category_domain(found)) found else NULL
}

# Whether `node` may give a category: what `it_is_category()` proves, and a
# field, whose type the data settles.
it_may_be_category <- function(node) {
  switch(node$kind,
    field = TRUE,
    call = {
      if (node$fn %in% c("if", "ifelse")) {
        it_may_be_category(node$args[[2L]]) && it_may_be_category(node$args[[3L]])
      } else {
        it_is_category(node)
      }
    },
    it_is_category(node)
  )
}

#' @rdname category
#' @export
category <- function(expr) {
  ast <- it_capture(substitute(expr), parent.frame())
  if (it_uses_t(ast)) {
    stop("A `category` must not depend on time `.t`.", call. = FALSE)
  }
  if (!it_may_be_category(ast)) {
    stop("A `category` must be a field, a categorical map applied to a pronoun ",
         "expression, or a choice between those; got `", it_deparse(ast), "`.", call. = FALSE)
  }
  new_category(ast)
}

#' @rdname category
#' @export
is_category <- function(x) inherits(x, "category")

#' @rdname variable
#' @export
value.category <- function(x, .i, .t = NULL, ...) it_eval(x$ast, .i)

#' @export
#' @noRd
print.category <- function(x, ...) {
  cat(sprintf("<category> %s\n", it_deparse(x$ast)))
  invisible(x)
}
