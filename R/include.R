# LogMu mortality experience analysis and model fitting
#
# This file is licensed to you under the Apache Licence 2.0.
#
# Copyright (c) Tim Gordon

###### Typing ######

include_class <- c("include", "logmu_function")

#' Includes: a single time interval per individual
#'
#' @description
#' An `include` maps each individual to a single clopen time interval
#' \eqn{[\nu, \tau)} of exposure to count. To guarantee the interval is always
#' a single, well-defined period, includes are built only through these
#' constructors -- never from raw `.t` expressions.
#'
#' The whole family is one construct with three shorthands:
#'
#' * [include_band()] and [by_value()] band any permitted variable.
#' * [include_age()] and [by_age()] are shorthand for banding `.x`, i.e. `.t - .b`.
#' * [include_duration()] and [by_duration()] are shorthand for banding `.t` minus an
#'   origin, e.g. `.t - .i$entry`. [include_age()] is the special case whose origin is
#'   birth.
#' * [include_period()] and [by_period()] are shorthand for banding `.t`.
#'
#' Every singular constructor returns one `include`; every plural constructor
#' returns an [includes()], even when it holds a single band. So no
#' constructor's return type depends on which arguments were supplied.
#'
#' Banding cuts a variable at edges, so it suits a continuous one. A discrete
#' field is divided by [include_category()] and [by_category()] instead, which follow
#' the same singular and plural rule.
#'
#' @section What may be banded:
#' The banded variable must be **increasing in `.t` at unit slope**, which
#' permits exactly three shapes:
#'
#' * a time-invariant variable, e.g. `.i$pension` -- this *gates* exposure,
#'   since the individual is in one band throughout;
#' * `.t` itself -- this *clips* exposure to calendar bounds;
#' * `.t` minus a time-invariant `datey` expression, e.g. `.t - .i$retirement`,
#'   `.t - min(.i$entry, .i$retirement)` (and `.x`, which is `.t - .b`) -- this
#'   clips exposure to bounds measured from that origin.
#'
#' A decreasing expression such as `2020 - .t` is refused: it would flip the
#' band to `(a, b]`, so adjacent bands would either double-count or drop an
#' instant.
#'
#' @section Band edges:
#' The edges are `c(from, thresholds, to)`. `from` and `to` must always be
#' given: `from = -Inf` means no lower limit and `to = Inf` no upper limit.
#' `NULL` and `NaN` are errors. `width` generates the interior thresholds from
#' `from` and `to`, which must then both be finite, and must divide `to - from`
#' exactly. `width` and `thresholds` cannot both be given.
#'
#' Dates run from year `r datey::valid_years_start` to
#' `r datey::valid_years_end`, so for a band of `.t` an infinite edge is that
#' limit, and for a band of `.t` minus an origin it is the widest duration
#' between two dates. An edge given as one of those limits is treated as
#' infinite, so `include_period(1000, 2027)` and `include_period(-Inf, 2027)`
#' are the same band. A finite edge beyond the limits is an error. For a band
#' of any other variable an infinite edge is no limit at all.
#'
#' At least one edge of a band must be finite: a band that excludes nothing is
#' refused.
#'
#' So `by_age(65, 95, width = 5)` gives six bands and excludes the outside,
#' while `by_value(.i$pension, -Inf, Inf, thresholds = c(5000, 10000, 20000))`
#' gives four bands open at both ends. `include_age(75, Inf)` is everyone aged
#' 75 and over.
#'
#' @section Band names:
#' A band with no lower limit is named after its upper edge, e.g. `< 70`, and
#' one with no upper limit after its lower edge with a greater-than-or-equal
#' sign. Any other band is named after both edges, e.g. `70-80`. A band of `.t`
#' is named after its years when both edges are starts of years, e.g.
#' `2010-2015`, and after its dates otherwise, e.g. `2010-07-02 to 2015-01-01`.
#'
#' @section Missing values:
#' A `NaN` banded variable compares `FALSE` against every threshold, following
#' IEEE 754, so such a record falls in no band and is simply absent. Note that
#' base R differs here: `NaN < 5` is `NA` in R, which needs a third logical
#' state **logmu** does not have.
#'
#' @section Combining:
#' Includes (and indicators) combine with `&`, which intersects: the result
#' selects the time within *both* operands. Internally an include is a
#' conjunction of terms -- interval bounds plus indicator gates -- resolved
#' together by [period_included()].
#'
#' `period_included()` resolves the interval for a single individual's facts
#' `.i`. It is the plain-R reference path for testing and understanding, not
#' the performance path. An offset that is `NA` yields the empty interval.
#'
#' @param variable A pronoun expression to band. See *What may be banded*.
#' @param since The origin a duration is measured from: a time-invariant
#'   `datey` expression, e.g. `.i$entry` or `min(.i$entry, .i$retirement)`.
#' @param from,to Outer band edges, or `-Inf` and `Inf` for no limit. Both
#'   must be given. Dates (`datey`, or numbers converted by [datey::datey()])
#'   when banding `.t`; durations (`durationy`, or numbers converted by
#'   [datey::durationy()]) when banding `.t` minus an origin; ordinary numbers
#'   otherwise.
#' @param width The width of each band. Requires a finite `from` and `to`, and must
#'   divide `to - from` exactly.
#' @param thresholds Interior band edges, given explicitly instead of `width`.
#' @param expr A time-invariant pronoun expression.
#' @param x An `include`.
#' @param .i A named list of scalar facts.
#' @returns
#' `include_band()`, `include_age()`, `include_duration()` and `include_period()` return an `include`;
#' `include()` returns an `indicator`, which is also an `include`.
#'
#' `by_value()`, `by_age()`, `by_duration()` and `by_period()` return an `includes`.
#'
#' `is_include()` returns a scalar `logical`.
#'
#' `period_included()` returns a `datey_interval`.
#' @examples
#' period_included(include_period(2010, 2020), .i = list())
#' period_included(include_age(65, 95), .i = list(birth = datey::datey(1950)))
#' period_included(include_age(65, 95) & include_period(2010, 2040),
#'                 .i = list(birth = datey::datey(1950)))
#'
#' # Six age bands, outside excluded.
#' by_age(65, 95, width = 5)
#'
#' # Four amount bands, open at both ends.
#' by_value(.i$pension, -Inf, Inf, thresholds = c(5000, 10000, 20000))
#'
#' # Duration since an origin other than birth.
#' by_duration(.i$retirement, 0, 10, width = 5)
#'
#' # The origin may be computed, not only a bare field.
#' include_band(.t - min(.i$entry, .i$retirement), 0, 5)
#' @name include
NULL

# An include is a conjunction of terms. Each term is one of:
#   absolute : calendar bounds        (from, to are datey)
#   offset   : bounds offset by an expression (from, to are durationy; the
#              offset is a time-invariant datey AST, not necessarily a field)
#   gate     : an indicator that must hold (ast is a pronoun AST)
# `period_included()` resolves them together: the interval is the intersection
# of the bounds, gated by the indicators. Either bound of an interval term may
# be NULL, meaning unbounded on that side.
#
# `group_name` and `name` are the two label levels: a 15-element breakdown of
# ages, periods and amounts has to tell a chart which six are the ages, so a
# single flat name is not enough. `name` becomes the list name once the include
# is collected into an `includes`. Both are NULL for a hand-built include.
#
# BOTH LEVELS ARE ATTRIBUTES, set through the `name<-` and `group_name<-`
# setters so that every label -- the user's and the ones `by_value()` and
# `by_category()` generate -- is checked by the one rule in `is_valid_name()`.
new_include <- function(terms, group_name = NULL, name = NULL) {
  x <- structure(list(terms = terms), class = include_class)
  group_name(x) <- group_name
  name(x) <- name
  x
}

absolute_term  <- function(from, to)         list(kind = "absolute", from = from, to = to)
offset_term    <- function(offset, from, to) list(kind = "offset", offset = offset, from = from, to = to)
gate_term      <- function(ast)              list(kind = "gate", ast = ast)

# ---- what may be banded ----------------------------------------------------

# The AST for `.x`, which is what `include_age()` and `by_age()` band. `it_build_ast`
# desugars a written `.x` to exactly this, so the two routes agree by
# construction rather than by coincidence.
band_age_ast <- function() it_call("-", list(it_time(), it_field("birth")))

# Classify a banded variable into the term kind it produces. The permitted
# shapes are the three that are increasing in `.t` at unit slope; anything else
# would not resolve to a single clopen interval.
band_variable <- function(ast) {
  if (!it_uses_t(ast)) return(list(kind = "static", ast = ast))

  if (identical(ast$kind, "time")) return(list(kind = "absolute"))

  # `.t` minus ANY time-invariant expression, not just a bare field. The origin
  # a duration is measured from is as much a computed thing as anything else --
  # `.t - min(.i$entry, .i$retirement)` is a perfectly ordinary duration -- and
  # a user who has written `.t - .i$entry` is entitled to be surprised that the
  # other is refused. Its `datey`-ness is checked where it is resolved, since
  # that needs the data.
  if (identical(ast$kind, "call") &&
      identical(ast$fn, "-") &&
      length(ast$args) == 2L &&
      identical(ast$args[[1L]]$kind, "time") &&
      !it_uses_t(ast$args[[2L]])) {
    return(list(kind = "offset", offset = ast$args[[2L]]))
  }

  stop("A banded variable must be time-invariant, `.t`, or `.t` minus a ",
       "time-invariant expression (such as `.x`, `.t - .i$retirement` or ",
       "`.t - min(.i$entry, .i$retirement)`).",
       call. = FALSE)
}

# ---- edges -----------------------------------------------------------------

# Band edges are computed in numeric years and converted back to the term's own
# type as each term is built. `as.numeric()` on a datey gives the year and on a
# durationy the count of years, so a user may supply either form.
band_bound_years <- function(x, what, may_be = NULL) {
  if (is.null(x)) {
    stop("`", what, "` must not be `NULL`. Use `-Inf` or `Inf` for no limit.", call. = FALSE)
  }
  if (datey::is_datey(x) || datey::is_durationy(x)) x <- as.numeric(x)
  if (!is.null(may_be) && is_pure_numeric(x) && identical(as.numeric(x), may_be)) return(may_be)
  if (!is_single_pure_finite_numeric(x)) {
    stop("`", what, "` must be a single finite number, `datey` or `durationy`",
         if (is.null(may_be)) "." else paste0(", or `", may_be, "` for no limit."),
         call. = FALSE)
  }
  as.numeric(x)
}

# The full edge list, infinite at either end meaning no limit. One rule covers
# every constructor: `c(from, thresholds, to)`, with `width` generating the
# interior thresholds.
band_edges <- function(from, to, width, thresholds) {
  if (!is.null(width) && !is.null(thresholds)) {
    stop("Give either `width` or `thresholds`, not both.", call. = FALSE)
  }

  if (!is.null(width)) {
    if (is.infinite(from) || is.infinite(to)) {
      stop("`width` needs a finite `from` and `to`.", call. = FALSE)
    }
    width <- band_bound_years(width, "width")
    if (width <= 0) stop("`width` must be positive.", call. = FALSE)

    steps <- (to - from) / width
    # Refused rather than rounded: a silent short final band is a reporting trap
    # once it reaches a chart axis.
    if (!isTRUE(all.equal(steps, round(steps))) || round(steps) < 1L) {
      stop("`width` must divide `to - from` exactly.", call. = FALSE)
    }
    # length.out rather than a `seq()` step, so the last edge is exactly `to`.
    return(seq(from, to, length.out = round(steps) + 1L))
  }

  if (is.null(thresholds)) return(c(from, to))

  thresholds <- vapply(thresholds, band_bound_years, numeric(1L), what = "thresholds")
  c(from, thresholds, to)
}

# An edge given as a limit of what a datey or a durationy can hold is the same
# edge as an infinity, so it is made one here and every later step sees one form.
band_open_limits <- function(edges, kind) {
  limits <- switch(kind,
    absolute = c(datey::valid_years_start, datey::valid_years_end),
    offset = c(-1, 1) * (datey::valid_years_end - datey::valid_years_start),
    return(edges)
  )
  edges[edges == limits[[1L]]] <- -Inf
  edges[edges == limits[[2L]]] <- Inf
  edges
}

band_check_increasing <- function(edges) {
  if (any(diff(edges) <= 0)) {
    stop("Band edges must be strictly increasing.", call. = FALSE)
  }
  if (!any(is.finite(edges))) {
    stop("A band needs at least one finite edge.", call. = FALSE)
  }
}

# ---- terms and labels ------------------------------------------------------

# AN INFINITE EDGE OF A DATE OR A DURATION IS THE LIMIT OF WHAT A DATEY CAN
# HOLD, so the engine is always given a real bound. No date lies beyond the
# valid years, and no two dates are further apart than their span.
band_date_edge <- function(year) {
  if (is.infinite(year)) {
    year <- if (year < 0) datey::valid_years_start else datey::valid_years_end
  }
  get_single_valid_datey(year)
}

band_duration_edge <- function(years) {
  if (is.infinite(years)) {
    years <- sign(years) * (datey::valid_years_end - datey::valid_years_start)
  }
  get_single_valid_durationy(years)
}

# Whether a stored bound is one of those limits, and so no limit at all.
band_edge_is_limit <- function(edge) {
  if (is.null(edge)) return(TRUE)
  span <- datey::valid_years_end - datey::valid_years_start
  years <- as.numeric(edge)
  if (datey::is_durationy(edge)) return(abs(years) == span)
  years == datey::valid_years_start || years == datey::valid_years_end
}

band_term <- function(variable, lo, hi) {
  switch(variable$kind,
    absolute = absolute_term(band_date_edge(lo), band_date_edge(hi)),
    offset = offset_term(variable$offset, band_duration_edge(lo), band_duration_edge(hi)),
    static = gate_term(band_gate_ast(variable$ast, lo, hi))
  )
}

# A banded time-invariant variable gates exposure rather than clipping it, so
# it lowers to the clopen comparison written out. Only the finite bounds
# appear, so a side with no limit costs nothing at all.
band_gate_ast <- function(ast, lo, hi) {
  lower <- if (is.infinite(lo)) NULL else it_call(">=", list(ast, it_lit(lo)))
  upper <- if (is.infinite(hi)) NULL else it_call("<", list(ast, it_lit(hi)))
  if (is.null(lower)) return(upper)
  if (is.null(upper)) return(lower)
  it_call("&", list(lower, upper))
}

band_number <- function(x) format(x, trim = TRUE, scientific = FALSE)

# The group name for a banded expression. `.i$pension` reads better as
# `pension` once it reaches a chart axis, and the pronoun carries no
# information a reader of the chart wants.
band_group_name <- function(q) sub("^\\.i\\$", "", deparse1(q))

# A date without its day fraction when that is zero, which is the usual case.
band_date_text <- function(date) {
  if (datey::to_ymdf(date)$day_fraction == 0) {
    return(format(date, include_day_fraction = FALSE))
  }
  format(date)
}

band_at_least <- "\u2265 "

# A year number is the start of a year exactly when it is whole, because
# `datey(2010)` is 2010-01-01.0. Only a band with two such edges is named after
# its years; any other band of `.t` is named after its dates.
band_name <- function(lo, hi, kind) {
  whole_years <- is.finite(lo) && is.finite(hi) && lo == floor(lo) && hi == floor(hi)
  text <- if (identical(kind, "absolute") && !whole_years) {
    function(x) band_date_text(band_date_edge(x))
  } else {
    band_number
  }
  if (is.infinite(lo)) return(paste0("< ", text(hi)))
  if (is.infinite(hi)) return(paste0(band_at_least, text(lo)))
  if (identical(kind, "absolute") && !whole_years) return(paste0(text(lo), " to ", text(hi)))
  paste0(band_number(lo), "-", band_number(hi))
}

# ---- the general constructors ----------------------------------------------

build_band <- function(ast, group_name, from, to, width, thresholds) {
  variable <- band_variable(ast)
  from <- band_bound_years(from, "from", may_be = -Inf)
  to <- band_bound_years(to, "to", may_be = Inf)

  edges <- band_open_limits(band_edges(from, to, width, thresholds), variable$kind)
  band_check_increasing(edges)

  lapply(seq_len(length(edges) - 1L), function(i) {
    lo <- edges[[i]]
    hi <- edges[[i + 1L]]
    new_include(list(band_term(variable, lo, hi)), group_name, band_name(lo, hi, variable$kind))
  })
}

# One band, and exactly one: a singular constructor with thresholds would be a
# contradiction, so it takes only the outer edges.
build_one_band <- function(ast, group_name, from, to) {
  build_band(ast, group_name, from, to, NULL, NULL)[[1L]]
}

#' @rdname include
#' @export
include_band <- function(variable, from, to) {
  q <- substitute(variable)
  build_one_band(it_capture(q, parent.frame()), band_group_name(q), from, to)
}

#' @rdname include
#' @export
by_value <- function(variable, from, to, width = NULL, thresholds = NULL) {
  q <- substitute(variable)
  new_includes(build_band(it_capture(q, parent.frame()), band_group_name(q),
                          from, to, width, thresholds))
}

#' @rdname include
#' @export
include_age <- function(from, to) build_one_band(band_age_ast(), "age", from, to)

#' @rdname include
#' @export
by_age <- function(from, to, width = NULL, thresholds = NULL) {
  new_includes(build_band(band_age_ast(), "age", from, to, width, thresholds))
}

# `include_duration()` and `by_duration()` band the time since an origin, so they build
# the same `.t - origin` shape `include_band()` already takes. `include_age()` is the special
# case whose origin is birth.
#
# The origin is checked here rather than left to `band_variable`, which would
# answer a wrong origin with a message about banded variables when what the
# user got wrong is one argument.
duration_ast <- function(ast) {
  if (it_uses_t(ast)) {
    stop("The origin of a duration must be time-invariant, so it may not use `.t`.",
         call. = FALSE)
  }
  it_call("-", list(it_time(), ast))
}

# The origin is part of the group name because two duration sets measured from
# different origins would otherwise be indistinguishable in one breakdown, and
# a chart axis is where that would surface.
duration_group_name <- function(q) paste0("duration since ", band_group_name(q))

#' @rdname include
#' @export
include_duration <- function(since, from, to) {
  q <- substitute(since)
  build_one_band(duration_ast(it_capture(q, parent.frame())),
                 duration_group_name(q), from, to)
}

#' @rdname include
#' @export
by_duration <- function(since, from, to, width = NULL, thresholds = NULL) {
  q <- substitute(since)
  new_includes(build_band(duration_ast(it_capture(q, parent.frame())),
                          duration_group_name(q), from, to, width, thresholds))
}

#' @rdname include
#' @export
include_period <- function(from, to) build_one_band(it_time(), "period", from, to)

#' @rdname include
#' @export
by_period <- function(from, to, width = NULL, thresholds = NULL) {
  new_includes(build_band(it_time(), "period", from, to, width, thresholds))
}

# `include(expr)` and `indicator(expr)` build the SAME object and differ only in
# what they signal at the call site. Returning a plain include would make
# `male & retired` degrade to gate terms and lose the {0,1} guarantee that V = E
# rests on.
#' @rdname include
#' @export
include <- function(expr) {
  ast <- it_capture(substitute(expr), parent.frame())
  if (it_uses_t(ast)) {
    stop("An `include` expression must not depend on time `.t`. Use `include_period()` ",
         "or `include_band()` for a time interval.", call. = FALSE)
  }
  new_indicator(ast)
}

#' @rdname include
#' @export
is_include <- function(x) inherits(x, "include")

ensure_is_include <- function(x) {
  if (!is_include(x)) {
    arg_name <- deparse(substitute(x))
    stop("The argument `", arg_name, "` must be an `include`.", call. = FALSE)
  }
}

# ---- resolving -------------------------------------------------------------

# Resolve one interval term to its `datey` bounds, or NULL for no exposure. An
# absent bound stays NULL and simply does not narrow the interval.
include_term_bounds <- function(term, .i) {
  if (identical(term$kind, "absolute")) {
    return(list(start = term$from, end = term$to))
  }
  # The offset is an expression, so it is evaluated rather than looked up. A
  # missing field inside it still reports itself by name, from `it_eval`.
  offset <- it_eval(term$offset, .i = .i)
  if (!datey::is_datey(offset) || length(offset) != 1L) {
    stop(sprintf("The offset `%s` must be a single `datey`.", it_deparse(term$offset)),
         call. = FALSE)
  }
  if (is.na(offset)) return(NULL)   # undefined offset -> no exposure
  # A bound at the limit is no bound, and adding it to the offset would leave
  # the dates a datey can hold.
  list(start = if (band_edge_is_limit(term$from)) NULL else offset + term$from,
       end   = if (band_edge_is_limit(term$to))   NULL else offset + term$to)
}

#' @rdname include
#' @export
period_included <- function(x, .i) UseMethod("period_included")

#' @rdname include
#' @export
period_included.default <- function(x, .i) {
  arg_name <- deparse(substitute(x))
  stop("S3 function `period_included` is not implemented for `", arg_name, "`.", call. = FALSE)
}

#' @rdname include
#' @export
period_included.include <- function(x, .i) {
  nu  <- datey::datey(datey::valid_years_start)
  tau <- datey::datey(datey::valid_years_end)
  for (term in x$terms) {
    if (identical(term$kind, "gate")) {
      if (!isTRUE(indicator_as_logical(it_eval(term$ast, .i)))) {
        return(include_none_interval())
      }
    } else {
      bounds <- include_term_bounds(term, .i)
      if (is.null(bounds)) return(include_none_interval())
      if (!is.null(bounds$start) && bounds$start > nu)  nu  <- bounds$start
      if (!is.null(bounds$end)   && bounds$end   < tau) tau <- bounds$end
    }
  }
  if (!(nu < tau)) return(include_none_interval())
  datey::datey_interval(nu, tau)
}

# The two special resolved intervals: all-of-time is the widest representable
# interval; the empty interval contributes no exposure.
include_all_interval <- function() {
  datey::datey_interval(datey::datey(datey::valid_years_start),
                        datey::datey(datey::valid_years_end))
}
include_none_interval <- function() datey::NA_datey_interval_

# ---- intersection (`&`) ----------------------------------------------------

# Coerce an operand of `&` to a subset (include or indicator). Already-built
# objects pass through; a `~` formula becomes an indicator (and so must be
# time-invariant).
coerce_to_subset <- function(x) {
  if (is_include(x)) return(x)   # includes, and indicators (indicator is-a include)
  if (inherits(x, "formula")) {
    ast <- it_build_ast(x[[length(x)]], environment(x))
    if (it_uses_t(ast)) {
      stop("A formula combined with `&` must be time-invariant (an indicator).", call. = FALSE)
    }
    return(new_indicator(ast))
  }
  stop("`&` operands must be includes, indicators or time-invariant pronoun formulas.",
       call. = FALSE)
}

# The conjunction terms an operand contributes.
subset_terms <- function(x) {
  if (is_indicator(x)) return(list(gate_term(x$ast)))
  x$terms
}

# Intersect two subsets. Two pure indicators stay an indicator (logical AND, so
# the {0,1}/V=E nature is kept); anything involving an interval is an include.
#
# The labels are DELIBERATELY DROPPED: an intersection of an age band and a
# period band belongs to no single dimension, and a wrong label is worse on a
# chart than none.
subset_intersect <- function(a, b) {
  a <- coerce_to_subset(a)
  b <- coerce_to_subset(b)
  if (is_indicator(a) && is_indicator(b)) {
    return(new_indicator(it_call("&", list(a$ast, b$ast))))
  }
  new_include(c(subset_terms(a), subset_terms(b)))
}

# ---- printing --------------------------------------------------------------

format_include_bounds <- function(from, to) {
  if (band_edge_is_limit(from) && band_edge_is_limit(to)) return("unbounded")
  text <- function(edge) if (datey::is_datey(edge)) band_date_text(edge) else format(edge)
  if (band_edge_is_limit(from)) return(paste0("< ", text(to)))
  if (band_edge_is_limit(to)) return(paste0(band_at_least, text(from)))
  sprintf("[%s, %s)", text(from), text(to))
}

format_include_term <- function(term) {
  switch(term$kind,
    absolute = sprintf("period %s", format_include_bounds(term$from, term$to)),
    offset = {
      # `age` is the name for the one origin that has one; everything else is
      # rendered as what the user wrote.
      label <- if (identical(it_deparse(term$offset), ".i$birth")) {
        "age"
      } else {
        sprintf("since %s", it_deparse(term$offset))
      }
      sprintf("%s %s", label, format_include_bounds(term$from, term$to))
    },
    gate = sprintf("where %s", it_deparse(term$ast))
  )
}

#' @export
#' @noRd
print.include <- function(x, ...) {
  if (is.null(name(x))) {
    cat("<include>\n")
  } else {
    cat("<include: ", display_text(group_name(x)), " ", display_text(name(x)), ">\n", sep = "")
  }
  for (term in x$terms) cat("  ", display_text(format_include_term(term)), "\n", sep = "")
  invisible(x)
}
