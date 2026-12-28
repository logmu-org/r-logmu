# LogMu mortality experience analysis and model fitting
#
# This file is licensed to you under the Apache Licence 2.0.
#
# Copyright (c) Tim Gordon

#' Define a `mortality` from a pronoun expression
#'
#' @description
#' Builds a `mortality` from a pronoun expression for \eqn{\log\mu}. Concrete
#' `mortality` objects may appear in the expression -- each contributes its own
#' \eqn{\log\mu} at the individual and time -- so you can
#'
#' - select between mortalities with `ifelse()` (the condition must be
#'   time-invariant, as for any conditional),
#' - scale or adjust a mortality (adding in \eqn{\log\mu} is multiplying
#'   \eqn{\mu}),
#' - add a [variation], which contributes what it adds to \eqn{\log\mu}, or
#' - write a closed-form law directly from the pronouns.
#'
#' A bare reference to a concrete `mortality` is returned unchanged.
#'
#' @param expr A pronoun expression for \eqn{\log\mu}, optionally a `~` formula.
#' @returns A `mortality`.
#' @examples
#' base <- mortality_const(log_mu = -4)
#' mortality(base + 0.05)   # scale mu up by exp(0.05)
#' @export
mortality <- function(expr) {
  mortality_from_ast(it_capture(substitute(expr), parent.frame()))
}

# The body of `mortality()`, shared with `model()` and with the mortality a
# `fit_model()` hands back. All three build a mortality from an AST captured
# elsewhere, so there is one rule about what may appear in one rather than three
# that have to agree.
mortality_from_ast <- function(ast) {
  # A bare reference to a concrete mortality needs no wrapping.
  if (identical(ast$kind, "obj") && is_mortality(ast$value)) return(ast$value)

  ensure_mortality_leaves(ast)
  new_mortality_expr(ast)
}

# Every concept object referenced must itself be a mortality, or a variation
# to add to one.
ensure_mortality_leaves <- function(ast) {
  for (leaf in it_obj_leaves(ast)) {
    if (!is_mortality(leaf) && !is_variation(leaf)) {
      stop("A `mortality` expression may only reference `mortality` and `variation` ",
           "objects; got a `", class(leaf)[[1L]], "`.", call. = FALSE)
    }
  }
  invisible(ast)
}

new_mortality_expr <- function(ast) {
  structure(list(ast = ast), class = mortality_expr_class)
}

#' @export
#' @noRd
print.mortality_expr <- function(x, ...) {
  cat(sprintf("<mortality_expr%s> %s\n",
              if (is.null(name(x))) "" else paste0(": ", display_text(name(x))),
              it_deparse(x$ast)))
  invisible(x)
}

#' @rdname mortality
#' @export
log_mu.mortality_expr <- function(x, .i, .t) {
  it_eval(x$ast, .i, .t, obj_fn = log_value_of_leaf)
}

# THE EXPRESSION IS WALKED. A mortality leaf gives its own terminal date and
# everything else gives none: a variation has no terminal age, and neither has
# a number, a field or `.t`. A select takes the terminal date of the branch
# each individual is given, and any other operation the earliest of those it
# reads, since the expression has no value once one of its mortalities has run
# out. So the terminal date of `table + variation` is the table's.
#' @rdname mortality
#' @export
terminal.mortality_expr <- function(x, .i) {
  it_terminal(x$ast, .i)
}

it_terminal <- function(node, .i) {
  none <- no_terminal(.i)
  switch(node$kind,
    obj = if (is_mortality(node$value)) terminal(node$value, .i) else none,
    call = {
      if (identical(node$fn, "map_lookup")) return(none)
      if (node$fn %in% c("if", "ifelse")) {
        # The condition does not vary with time, so it is evaluated once for
        # each individual, as `it_eval()` evaluates it.
        cond <- as.logical(it_eval(node$args[[1L]], .i = .i))
        return(it_select(cond, it_terminal(node$args[[2L]], .i),
                         it_terminal(node$args[[3L]], .i)))
      }
      result <- none
      for (arg in node$args) result <- pmin(result, it_terminal(arg, .i))
      result
    },
    none
  )
}
