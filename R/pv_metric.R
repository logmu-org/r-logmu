# LogMu mortality experience analysis and model fitting
#
# This file is licensed to you under the Apache Licence 2.0.
#
# Copyright (c) Tim Gordon

pv_metric_class <- "pv_metric"

# ============================================================================
# pv_metric -- a present value for one individual, as a function of `.i`
# ============================================================================
#
# WHAT IS HELD. A `pv_metric` is a list of TERMS and nothing else. Each term is
# one annuity and what multiplies it:
#
#   sign        : +1 or -1
#   coefficient : a pronoun AST in `.i`, or NULL for 1
#   annuity     : mortality, net_discount, start_age (an AST or NULL),
#                 pre_start_mortality (a mortality or NULL), max_age (years)
#
# and the value of the metric for an individual is the sum over the terms of
# sign * coefficient * annuity. That is every form the agreed interface can
# write: an amount times an annuity, and sums and differences of those.
#
# WHY A SUM OF TERMS RATHER THAN A FREE EXPRESSION. Each term is one pass over
# the data with the amount as the weight, so the engine that integrates an
# exposure integrates an annuity unchanged. A product of two annuities, or a
# function of one, has no such form and is refused where it is written.
#
# THE SIGN IS HELD APART from the coefficient so that the weight the engine is
# given is the amount the user wrote, and a subtraction happens once, on the
# total, in R.
#
# PRESENT VALUES STAND OUTSIDE THE STATISTICAL PART OF LOGMU (Tim, 2026-12-28).
# They are approximate and comparative, so the smoothness a `variable` must
# have does not arise: nothing here is a `variable`, a weight of an
# experience analysis or a model term.

new_pv_metric <- function(terms) {
  structure(list(terms = terms), class = pv_metric_class)
}

pv_pronouns <- c(".i", ".t", ".b", ".x")

pv_refuse <- function(...) stop(..., call. = FALSE)

pv_not_a_sum <- function() {
  pv_refuse("A `pv_metric` must be an amount times an `annuity()`, or a sum or ",
            "difference of those.")
}

# The amount an annuity is multiplied by, as a tree.
pv_coefficient <- function(e, env) {
  ast <- it_capture(e, env)
  if (it_uses_t(ast)) {
    pv_refuse("The amount an `annuity()` is multiplied by must not depend on time `.t`. ",
              "It is valued at the `as_at` date of the data.")
  }
  ast
}

pv_scale_terms <- function(terms, ast, divide = FALSE) {
  lapply(terms, function(term) {
    term$coefficient <- if (divide) {
      it_call("/", list(if (is.null(term$coefficient)) it_lit(1) else term$coefficient, ast))
    } else if (is.null(term$coefficient)) {
      ast
    } else {
      it_call("*", list(term$coefficient, ast))
    }
    term
  })
}

pv_negate_terms <- function(terms) {
  lapply(terms, function(term) {
    term$sign <- -term$sign
    term
  })
}

# The terms an expression stands for, or NULL where it holds no annuity and so
# can only be an amount.
#
# AN `annuity(...)` CALL IS EVALUATED WHERE IT IS WRITTEN. `annuity()` captures
# its own `start_age`, so evaluating the call in the user's frame is all that
# is needed, and the same function serves a user who calls it directly.
pv_walk <- function(e, env) {
  if (is.call(e)) {
    head <- it_call_name(e)

    if (identical(head, "(")) return(pv_walk(e[[2L]], env))

    if (head %in% c("annuity", "logmu::annuity")) {
      value <- eval(e, env)
      return(value$terms)
    }

    if (head %in% c("+", "-")) {
      parts <- lapply(as.list(e)[-1L], pv_walk, env = env)
      held <- !vapply(parts, is.null, logical(1L))
      if (!any(held)) return(NULL)
      if (!all(held)) {
        pv_refuse("An amount cannot be added to or taken from an `annuity()`: ",
                  "every part of a `pv_metric` must be multiplied by one.")
      }
      if (length(parts) == 1L) {
        return(if (identical(head, "-")) pv_negate_terms(parts[[1L]]) else parts[[1L]])
      }
      return(c(parts[[1L]],
               if (identical(head, "-")) pv_negate_terms(parts[[2L]]) else parts[[2L]]))
    }

    if (identical(head, "*") && length(e) == 3L) {
      left <- pv_walk(e[[2L]], env)
      right <- pv_walk(e[[3L]], env)
      if (is.null(left) && is.null(right)) return(NULL)
      if (!is.null(left) && !is.null(right)) {
        pv_refuse("A `pv_metric` cannot multiply one `annuity()` by another.")
      }
      if (is.null(right)) return(pv_scale_terms(left, pv_coefficient(e[[3L]], env)))
      return(pv_scale_terms(right, pv_coefficient(e[[2L]], env)))
    }

    if (identical(head, "/") && length(e) == 3L) {
      left <- pv_walk(e[[2L]], env)
      right <- pv_walk(e[[3L]], env)
      if (!is.null(right)) pv_refuse("A `pv_metric` cannot divide by an `annuity()`.")
      if (is.null(left)) return(NULL)
      return(pv_scale_terms(left, pv_coefficient(e[[3L]], env), divide = TRUE))
    }
  }

  # Anything else that mentions no pronoun is ordinary R, so it has a value,
  # and that value may be a metric built earlier.
  if (!any(pv_pronouns %in% all.names(e))) {
    value <- eval(e, env)
    if (is_pv_metric(value)) return(value$terms)
    return(NULL)
  }

  if (is.call(e) && any(c("annuity", "pv_metric") %in% all.names(e))) pv_not_a_sum()
  NULL
}

#' Define a present value for an individual
#'
#' @description
#' `pv_metric()` captures a present value for one individual as a pronoun
#' expression in `.i`: an amount times an [annuity()], or a sum or difference of
#' those. The result is a `pv_metric`, which [pv()] totals over valuation data
#' and [solve_equivalent()] matches between two mortalities.
#'
#' ```r
#' pension_value <- pv_metric(.i$pension * annuity(S4PMA_2025, net_discount = 0.02))
#' ```
#'
#' @details
#' **Present values in logmu are approximate and comparative.** logmu is not a
#' valuation system. A present value here exists so that two mortalities can be
#' compared on the same liabilities, and it is calculated to be fast rather
#' than exact. Its absolute level should not be relied on.
#'
#' The amount is any expression in the fields of `.i`. It must not use `.t`,
#' because the individual is valued at the [as_at()] date of the data.
#'
#' A `pv_metric` is restricted to sums and differences of amounts times
#' annuities, such as
#'
#' ```r
#' pv_metric(
#'   .i$pension * annuity(member_mortality, net_discount = 0.02) +
#'     0.5 * .i$pension * annuity(spouse_mortality, net_discount = 0.02)
#' )
#' ```
#'
#' An annuity may not be multiplied by another annuity or passed to a function.
#'
#' To compare mortalities, write the metric as a function of the mortality:
#'
#' ```r
#' pension_value <- function(mortality) {
#'   pv_metric(.i$pension * annuity(mortality, net_discount = 0.02))
#' }
#' ```
#'
#' That function is what [solve_equivalent()] takes.
#'
#' `value()` works a `pv_metric` out for the individuals in `.i` in plain R,
#' with `.t` the valuation date. It follows the same rule of integration as
#' [pv()] and is there for testing and teaching. It is slow. If `.i` has a
#' `count` column, each row's value is multiplied by its count, as in [pv()],
#' so the values add up to the total [pv()] gives.
#'
#' @param expr A pronoun expression: an amount times an [annuity()], or a sum
#'   or difference of those.
#' @param x For `is_pv_metric()`, any object. For `value()`, a `pv_metric`.
#' @param .i A list of fields for one individual or for several, including
#'   `birth`.
#' @param .t The valuation date, a single `datey`.
#' @param ... Not used.
#' @param time_scale,time_scale_override The step of integration, as for
#'   [pv()]: `time_scale` is the coarsest step allowed and is made finer where
#'   a mortality in the metric declares a finer scale, while
#'   `time_scale_override` is the step itself. Give one or the other. With
#'   neither, the step is the one [pv()] would choose.
#' @returns `pv_metric()` returns a `pv_metric`. `is_pv_metric()` returns a
#'   scalar `logical`. `value()` returns a `double` for each individual in `.i`.
#' @seealso [annuity()], [pv()], [solve_equivalent()]
#' @examples
#' mortality <- mortality_gompertz()
#' pension_value <- pv_metric(.i$pension * annuity(mortality, net_discount = 0.02))
#' pension_value
#'
#' # One individual, valued in plain R.
#' value(
#'   pension_value,
#'   .i = list(birth = datey::datey(1960), pension = 10000),
#'   .t = datey::datey(2025)
#' )
#' @export
pv_metric <- function(expr) {
  terms <- pv_walk(substitute(expr), parent.frame())
  if (is.null(terms)) pv_not_a_sum()
  new_pv_metric(terms)
}

#' @rdname pv_metric
#' @export
is_pv_metric <- function(x) inherits(x, pv_metric_class)

ensure_is_pv_metric <- function(x) {
  if (is.function(x)) {
    stop("`pv_metric` must be a `pv_metric`, and this is a function. ",
         "Call it with a mortality first.", call. = FALSE)
  }
  if (!is_pv_metric(x)) {
    stop("`pv_metric` must be a `pv_metric`, as made by `pv_metric()`.", call. = FALSE)
  }
}

# ============================================================================
# annuity
# ============================================================================

#' An annuity on a mortality, for use in a present value
#'
#' @description
#' `annuity()` is the present value of 1 a year paid continuously while an
#' individual is alive, valued at the [as_at()] date of the data. It is written
#' inside [pv_metric()], multiplied by an amount:
#'
#' ```r
#' pv_metric(.i$pension * annuity(mortality, net_discount = 0.02))
#' ```
#'
#' `minimal_mortality()` is a constant mortality so light that survival under
#' it is 1 to the precision of a `double`. It is the usual
#' `pre_start_mortality` where deaths before the start age are to be ignored.
#'
#' @details
#' **The rate is a force of interest.** `net_discount` is the continuously
#' compounded rate \eqn{\delta}, net of any increases to the payments, so a
#' payment at time \eqn{t} is discounted by \eqn{e^{-\delta t}}. For an annual
#' effective rate \eqn{i} give `log1p(i)`, and for a discount rate \eqn{i} net
#' of increases at \eqn{g} give `log1p(i) - log1p(g)`. It may be zero or
#' negative.
#'
#' **The annuity is approximate.** See [pv_metric()]. For an individual born at
#' \eqn{b} and valued at \eqn{a} it is
#'
#' \deqn{D\int_{\nu}^{\tau}\exp\Big(-\int_{\nu}^{t}(\mu_s+\delta)\,ds\Big)dt}
#'
#' where \eqn{\nu} is the later of \eqn{a} and the date the individual reaches
#' `start_age`, \eqn{\tau} is the earlier of the date the mortality ends and
#' the date the individual reaches `max_age`, and
#'
#' \deqn{D=\exp\Big(-\int_{a}^{\nu}(\mu^{\mathrm{pre}}_s+\delta)\,ds\Big)}
#'
#' allows for survival and discounting before the payments start. Both
#' integrals use the midpoint rule on the step of the calculation.
#'
#' With no `start_age` the payments start at once and \eqn{D=1}.
#'
#' An individual already older than `max_age`, or than the last age of the
#' mortality, has an annuity of zero.
#'
#' @param mortality A `mortality`: the mortality once payments have started.
#' @param net_discount The force of interest \eqn{\delta}, a single number.
#'   Required.
#' @param start_age The age at which payments start, as a number of years or an
#'   expression in `.i` such as `.i$normal_retirement_age`. `NULL`, the default,
#'   starts them at the valuation date.
#' @param pre_start_mortality The mortality before `start_age`. Required when
#'   `start_age` is given, and not allowed otherwise. Give
#'   `minimal_mortality()` to ignore deaths before the start age.
#' @param max_age The age at which payments stop if the mortality has not ended
#'   by then, in years.
#' @returns `annuity()` returns a `pv_metric` with an amount of 1.
#'   `minimal_mortality()` returns a `mortality` named `minimal`.
#' @seealso [pv_metric()], [pv()], [solve_equivalent()]
#' @examples
#' mortality <- mortality_gompertz()
#'
#' # In payment, at 2% a year.
#' annuity(mortality, net_discount = log1p(0.02))
#'
#' # Deferred to an age held in the data, ignoring deaths before then.
#' pv_metric(
#'   .i$pension * annuity(
#'     mortality,
#'     net_discount = log1p(0.02),
#'     start_age = .i$retirement_age,
#'     pre_start_mortality = minimal_mortality()
#'   )
#' )
#' @export
annuity <- function(mortality,
                    net_discount,
                    start_age = NULL,
                    pre_start_mortality = NULL,
                    max_age = 125) {
  if (missing(mortality) || !is_mortality(mortality)) {
    stop("`mortality` must be a `mortality`.", call. = FALSE)
  }
  if (missing(net_discount)) {
    stop("`net_discount` is required and has no default. It is the force of ",
         "interest: give `log1p(i)` for an annual rate `i`.", call. = FALSE)
  }
  if (!is_single_pure_finite_numeric(net_discount)) {
    stop("`net_discount` must be a single finite number.", call. = FALSE)
  }
  if (datey::is_durationy(max_age)) max_age <- as.double(max_age)
  if (!is_single_pure_finite_numeric(max_age) || max_age <= 0) {
    stop("`max_age` must be a single positive number of years.", call. = FALSE)
  }

  # A name holding NULL is no start age, as a literal NULL is.
  caller <- parent.frame()
  start_age_expr <- substitute(start_age)
  start_age_ast <- NULL
  absent <- is.null(start_age_expr) ||
    (!any(pv_pronouns %in% all.names(start_age_expr)) && is.null(eval(start_age_expr, caller)))
  if (!absent) {
    start_age_ast <- it_capture(start_age_expr, caller)
    if (it_uses_t(start_age_ast)) {
      stop("`start_age` must not depend on time `.t`.", call. = FALSE)
    }
  }

  if (is.null(start_age_ast)) {
    if (!is.null(pre_start_mortality)) {
      stop("`pre_start_mortality` was given without a `start_age`.", call. = FALSE)
    }
  } else if (is.null(pre_start_mortality)) {
    stop("`pre_start_mortality` is required when `start_age` is given. Give ",
         "`minimal_mortality()` to ignore deaths before the start age.", call. = FALSE)
  } else if (!is_mortality(pre_start_mortality)) {
    stop("`pre_start_mortality` must be a `mortality`.", call. = FALSE)
  }

  new_pv_metric(list(list(
    sign = 1,
    coefficient = NULL,
    annuity = list(
      mortality = mortality,
      net_discount = as.double(net_discount),
      start_age = start_age_ast,
      pre_start_mortality = pre_start_mortality,
      max_age = as.double(max_age)
    )
  )))
}

# WHY -50. Survival over t years is exp(-mu t). A double just below 1 is
# 1 - 1.1e-16, so the survival is exactly 1 once mu t is under half of that,
# and with log mu = -50 it is under 6e-19 for any t a datey can span (3000
# years). The answer is then the one 'no mortality' would give while mu stays
# positive, which every mortality must be. -45 was tried first and is not
# enough: it gives 1 - 1.1e-16 over 3000 years.
minimal_log_mu <- -50

#' @rdname annuity
#' @export
minimal_mortality <- function() {
  mortality_const(log_mu = minimal_log_mu, name = "minimal")
}

# ============================================================================
# Printing
# ============================================================================

pv_mortality_text <- function(x) {
  if (!is.null(name(x))) return(display_text(name(x)))
  if (inherits(x, "mortality_const")) {
    return(paste0("mortality_const(log_mu = ", format(unclass(x), digits = 5L), ")"))
  }
  paste0("<", class(x)[1L], ">")
}

pv_term_text <- function(term) {
  a <- term$annuity
  parts <- c(
    pv_mortality_text(a$mortality),
    paste0("net_discount = ", format(a$net_discount, digits = 7L)),
    if (!is.null(a$start_age)) paste0("start_age = ", it_deparse(a$start_age)),
    if (!is.null(a$pre_start_mortality)) {
      paste0("pre_start_mortality = ", pv_mortality_text(a$pre_start_mortality))
    },
    paste0("max_age = ", format(a$max_age))
  )
  paste0(
    if (term$sign < 0) "- " else "+ ",
    if (!is.null(term$coefficient)) paste0("(", it_deparse(term$coefficient), ") * "),
    "annuity(", paste(parts, collapse = ", "), ")"
  )
}

#' @export
#' @noRd
print.pv_metric <- function(x, ...) {
  count <- length(x$terms)
  cat(sprintf("<pv_metric> %d %s\n", count, if (count == 1L) "term" else "terms"))
  for (term in x$terms) cat("  ", pv_term_text(term), "\n", sep = "")
  invisible(x)
}

# ============================================================================
# What a term integrates, shared by the engine route and the plain R route
# ============================================================================

# The mortalities a metric reads, for the step of a run.
pv_metric_mortalities <- function(metric) {
  found <- list()
  for (term in metric$terms) {
    found <- c(found, list(term$annuity$mortality))
    if (!is.null(term$annuity$pre_start_mortality)) {
      found <- c(found, list(term$annuity$pre_start_mortality))
    }
  }
  found
}

# A mortality as the tree the engine reads.
pv_mortality_ast <- function(x) {
  ast <- if (is.list(x)) unclass(x)[["ast"]] else NULL
  if (is_it_node(ast)) ast else it_obj(x)
}

# The rows of a set of columns, keeping what each column is.
pv_rows <- function(columns, keep) {
  if (all(keep)) return(columns)
  lapply(columns, function(column) {
    kept <- column[keep]
    attributes(kept) <- attributes(column)
    kept
  })
}

pv_start_ages <- function(ast, columns, count) {
  ages <- it_eval(ast, .i = columns)
  if (datey::is_durationy(ages)) ages <- as.double(ages)
  if (!is.numeric(ages) || !length(ages) %in% c(1L, count)) {
    stop("`start_age` must give a number of years for each individual.", call. = FALSE)
  }
  if (anyNA(ages)) {
    stop("`start_age` is missing for ",
         describe_rows(rep_len(is.na(ages), count)), ".", call. = FALSE)
  }
  rep_len(as.double(ages), count)
}

# Where one term's annuity runs for each individual, and what is known about
# the time before it starts.
#
#   start, end : the limits of the integral, as dateys
#   live       : whether there is anything to integrate
#   deferral   : years from the valuation date to `start`
pv_term_window <- function(term, columns, valuation) {
  a <- term$annuity
  birth <- get_birth_dateys_from_.i(columns)
  count <- length(birth)

  start <- rep(valuation, count)
  if (!is.null(a$start_age)) {
    ages <- pv_start_ages(a$start_age, columns, count)
    start <- pmax(start, birth + datey::durationy(ages))
  }

  end <- pmin(terminal(a$mortality, columns), birth + datey::durationy(a$max_age))

  list(
    start = start,
    end = end,
    live = start < end,
    deferral = as.double(start - valuation)
  )
}

# The factor for survival and discounting before the payments start, given the
# integral of the pre-start mortality where one had to be worked out.
#
# A CONSTANT PRE-START MORTALITY IS CLOSED FORM, which covers
# `minimal_mortality()`, the usual case, without a pass over the data.
pv_pre_start_factor <- function(term, window, hazard_integral) {
  a <- term$annuity
  if (is.null(a$start_age)) return(rep(1, length(window$deferral)))
  if (inherits(a$pre_start_mortality, "mortality_const")) {
    mu <- exp(unclass(a$pre_start_mortality))
    return(exp(-(mu + a$net_discount) * window$deferral))
  }
  exp(-(hazard_integral + a$net_discount * window$deferral))
}

# Whether the integral of the pre-start mortality has to be worked out.
pv_needs_pre_start_integral <- function(term) {
  a <- term$annuity
  !is.null(a$start_age) && !inherits(a$pre_start_mortality, "mortality_const")
}

# Where the pre-start integral runs: from the valuation date to the start, or
# to the end of the pre-start mortality if that comes first. An individual who
# outlives the pre-start mortality before the start has no chance of reaching
# it, which is an infinite integral.
pv_pre_start_window <- function(term, window, columns, valuation) {
  ends <- terminal(term$annuity$pre_start_mortality, columns)
  count <- length(window$deferral)
  list(
    start = rep(valuation, count),
    end = pmin(window$start, ends),
    live = window$deferral > 0 & ends > valuation,
    outlived = window$deferral > 0 & ends < window$start
  )
}

# ============================================================================
# The plain R route: value()
# ============================================================================

# Walks every individual's time grid in R, as `simulate_exp_data()` does and as
# `TimeGrid.hpp` does: full steps from `from` sampled at their midpoints, then
# whatever is left to `to` sampled at its own midpoint.
#
# `annuity = TRUE` gives the integral of exp(-acc), where acc is the running
# integral of mu + delta to the sample point. `annuity = FALSE` gives the
# integral of mu alone.
pv_reference_walk <- function(mortality, columns, from, to, clicks, delta, annuity) {
  from <- as.double(unclass(from))
  to <- as.double(unclass(to))
  count <- length(from)
  clicks <- as.double(clicks)
  clicks_per_year <- as.double(year_clicks())

  running <- numeric(count)
  total <- numeric(count)

  step <- 0
  repeat {
    begin <- from + step * clicks
    active <- which(begin < to)
    if (length(active) == 0L) break

    begin <- begin[active]
    end <- pmin(begin + clicks, to[active])
    width <- (end - begin) / clicks_per_year
    mid <- simulate_midpoint(begin, end)

    .i <- lapply(columns, function(column) column[active])
    mu <- exp(log_mu(mortality, .i, simulate_datey(mid)))

    if (annuity) {
      hazard <- mu + delta
      total[active] <- total[active] + exp(-(running[active] + hazard * (0.5 * width))) * width
      running[active] <- running[active] + hazard * width
    } else {
      total[active] <- total[active] + mu * width
    }

    step <- step + 1
  }

  total
}

pv_reference_term <- function(term, columns, valuation, clicks) {
  a <- term$annuity
  window <- pv_term_window(term, columns, valuation)
  count <- length(window$live)

  hazard_integral <- numeric(count)
  if (pv_needs_pre_start_integral(term)) {
    pre <- pv_pre_start_window(term, window, columns, valuation)
    rows <- which(pre$live)
    if (length(rows) > 0L) {
      hazard_integral[rows] <- pv_reference_walk(
        a$pre_start_mortality, pv_rows(columns, pre$live),
        pre$start[rows], pre$end[rows], clicks, 0, annuity = FALSE)
    }
    hazard_integral[pre$outlived] <- Inf
  }
  factor <- pv_pre_start_factor(term, window, hazard_integral)

  annuities <- numeric(count)
  rows <- which(window$live)
  if (length(rows) > 0L) {
    annuities[rows] <- pv_reference_walk(
      a$mortality, pv_rows(columns, window$live),
      window$start[rows], window$end[rows], clicks, a$net_discount, annuity = TRUE)
  }

  amount <- if (is.null(term$coefficient)) 1 else it_eval(term$coefficient, .i = columns)
  term$sign * as.double(amount) * factor * annuities
}

#' @rdname pv_metric
#' @export
value.pv_metric <- function(x,
                            .i,
                            .t = NULL,
                            ...,
                            time_scale = NULL,
                            time_scale_override = NULL) {
  if (!is_single_valid_datey(.t)) {
    stop("`.t` must be a single valid `datey`: the valuation date.", call. = FALSE)
  }
  columns <- unclass(.i)
  attributes(columns) <- list(names = names(columns))
  get_birth_dateys_from_.i(columns)

  # The same rule as `pv()`, so the two routes land on the same step.
  clicks <- refine_step(
    pv_resolve_step(NULL, time_scale, time_scale_override),
    pv_metric_mortalities(x))$time_scale_clicks

  values <- numeric(length(columns[["birth"]]))
  for (term in x$terms) {
    values <- values + pv_reference_term(term, columns, .t, clicks)
  }

  # A row with a count stands for that many identical rows. `.i` need not be a
  # `val_data`, so the count is checked here by the code that checks it there.
  if (!is.null(columns[["count"]])) {
    check_column_is_valid(columns, "count")
    values <- values * as.double(columns[["count"]])
  }
  values
}
