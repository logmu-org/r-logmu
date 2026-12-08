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
#'   \eqn{\mu}), or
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
# `fit()` hands back. All three build a mortality from an AST captured
# elsewhere, so there is one rule about what may appear in one rather than three
# that have to agree.
mortality_from_ast <- function(ast) {
  # A bare reference to a concrete mortality needs no wrapping.
  if (identical(ast$kind, "obj") && is_mortality(ast$value)) return(ast$value)

  ensure_mortality_leaves(ast)
  new_mortality_expr(ast)
}

# Every concept object referenced must itself be a mortality.
ensure_mortality_leaves <- function(ast) {
  for (leaf in it_obj_leaves(ast)) {
    if (!is_mortality(leaf)) {
      stop("A `mortality` expression may only reference `mortality` objects; got a `",
           class(leaf)[[1L]], "`.", call. = FALSE)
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
  it_eval(x$ast, .i, .t, obj_fn = function(o, .i, .t) log_mu(o, .i, .t))
}

# Only an expression whose every mortality has no terminal age is handled so
# far. One that refers to a table needs the expression walked -- a select
# takes its branch's terminal date, arithmetic the earlier of those it reads --
# and that belongs with the base and projection tables.
#' @rdname mortality
#' @export
terminal.mortality_expr <- function(x, .i) {
  result <- no_terminal(.i)
  for (leaf in it_obj_leaves(x$ast)) {
    if (!identical(terminal(leaf, .i), result)) {
      stop(
        "`terminal()` does not yet support a `mortality` expression that ",
        "refers to a mortality with a terminal age, such as a `mortality_table`.",
        call. = FALSE
      )
    }
  }
  result
}
