# LogMu mortality experience analysis and model fitting
#
# This file is licensed to you under the Apache Licence 2.0.
#
# Copyright (c) Tim Gordon

# ============================================================================
# pv -- the total of a pv_metric over valuation data
# ============================================================================
#
# HOW AN ANNUITY REACHES THE ENGINE. The engine integrates w * exp(log mu) over
# an exposure and calls the answer E. An annuity is the integral over
# [start, end) of exp(-acc), where acc is the running integral of mu + delta,
# so handing the engine
#
#   log mu  :=  -accumulate(exp(log_mu) + delta)
#   w       :=  amount * pre-start factor
#   E2R     :=  [start, end), nobody dying
#
# makes E the present value. Nothing else in the engine had to change: the
# column reader, the time grid, the SIMD kernels, the threading and the
# reproducible sum are the ones an A/E uses. `accumulate` is the one new
# operation, and no user can write it.
#
# ONE PASS OVER THE DATA FOR EACH TERM, because the limits of the integral
# belong to the term: they depend on its mortality's last age and on its start
# age. A term whose pre-start mortality is not constant costs one more.
#
# A and V come back too and are ignored. A is zero, nobody having died.
#
# A `count` COLUMN NEEDS NOTHING HERE. The engine multiplies what each row adds
# to a total by its count, for a present value as for an A/E.

# The names of the columns added for the engine. A user's data cannot hold
# them: `val_data()` refuses the three E2R columns, and the fourth is checked.
pv_factor_column <- "E2R_pv_factor"

pv_engine_columns <- function(columns, start, end, factor = NULL) {
  columns$E2R_start <- start
  columns$E2R_end <- end
  columns$E2R_died <- rep(FALSE, length(start))
  if (!is.null(factor)) columns[[pv_factor_column]] <- factor
  columns
}

# The integral of the pre-start mortality for each individual, from the engine.
#
# WITHOUT THE `count` COLUMN, because this wants the integral for one individual
# of each row and the engine multiplies what a row adds by its count. The count
# is applied once, to the row's value, in the pass that totals the term.
pv_engine_pre_start <- function(term, window, columns, valuation, clicks, threads) {
  columns[["count"]] <- NULL
  count <- length(window$live)
  hazard_integral <- numeric(count)
  pre <- pv_pre_start_window(term, window, columns, valuation)
  rows <- which(pre$live)
  if (length(rows) > 0L) {
    run <- cpp_veil_run(
      list(list(
        mortality = pv_mortality_ast(term$annuity$pre_start_mortality),
        overdispersion = 1
      )),
      pv_engine_columns(pv_rows(columns, pre$live), pre$start[rows], pre$end[rows]),
      clicks,
      TRUE,
      threads
    )
    hazard_integral[rows] <- run$results[[1L]]$contributions$E
  }
  hazard_integral[pre$outlived] <- Inf
  hazard_integral
}

pv_engine_term <- function(term, columns, valuation, include, clicks, threads) {
  a <- term$annuity
  window <- pv_term_window(term, columns, valuation)
  if (!any(window$live)) return(0)

  hazard_integral <- if (pv_needs_pre_start_integral(term)) {
    pv_engine_pre_start(term, window, columns, valuation, clicks, threads)
  }
  factor <- pv_pre_start_factor(term, window, hazard_integral)

  hazard <- it_call("+", list(
    it_call("exp", list(pv_mortality_ast(a$mortality))),
    it_lit(a$net_discount)
  ))
  discounted_survival <- it_call("-", list(it_call("accumulate", list(hazard))))

  weight <- it_field(pv_factor_column)
  if (!is.null(term$coefficient)) weight <- it_call("*", list(term$coefficient, weight))

  rows <- which(window$live)
  run <- cpp_veil_run(
    list(list(
      mortality = discounted_survival,
      weight = weight,
      include = include,
      overdispersion = 1
    )),
    pv_engine_columns(
      pv_rows(columns, window$live),
      window$start[rows],
      window$end[rows],
      factor[rows]
    ),
    clicks,
    FALSE,
    threads
  )

  term$sign * run$results[[1L]]$E
}

# The total of a metric on a step already chosen.
pv_total <- function(val_data, metric, include, clicks, threads) {
  columns <- exp_data_columns(val_data)
  valuation <- as_at(val_data)
  total <- 0
  for (term in metric$terms) {
    total <- total + pv_engine_term(term, columns, valuation, include, clicks, threads)
  }
  total
}

# WHY AN INCLUDE MUST BE A FUNCTION OF THE INDIVIDUAL ALONE. An include with a
# period or an age band limits the time integrated, and an annuity cut off
# part-way is a different benefit, which is for `start_age` and `max_age` to
# say. So only the kind that picks individuals is taken.
pv_check_include <- function(include) {
  if (is.null(include)) return(invisible(NULL))
  if (is_includes(include)) {
    stop("`include` takes a single `include`.", call. = FALSE)
  }
  ensure_is_include(include)
  kinds <- vapply(subset_terms(include), function(term) term$kind, character(1L))
  if (!all(kinds == "gate")) {
    stop("In a present value `include` must choose individuals, as `include()` and ",
         "`include_category()` do. An age, duration or period band limits the time ",
         "integrated, which is for `start_age` and `max_age` to say.", call. = FALSE)
  }
  invisible(NULL)
}

pv_check_data <- function(val_data) {
  ensure_is_val_data(val_data)
  if (pv_factor_column %in% names(val_data)) {
    stop("`val_data` cannot have a column named `", pv_factor_column, "`.", call. = FALSE)
  }
}

# The step as the caller gave it, before the mortalities are consulted.
pv_resolve_step <- function(settings, time_scale, time_scale_override) {
  if (!is.null(settings)) ensure_is_settings(settings)
  step <- resolve_step(
    settings, time_scale, time_scale_override,
    fallback = list(clicks = time_scale_clicks(default_time_scale), exact = FALSE))
  list(time_scale_clicks = step$clicks, time_scale_exact = step$exact)
}

#' Total a present value over valuation data
#'
#' @description
#' `pv()` adds up a [pv_metric()] over the individuals in valuation data, each
#' valued at the data's [as_at()] date.
#'
#' ```r
#' pv(val_data, pv_metric(.i$pension * annuity(mortality, net_discount = 0.02)))
#' ```
#'
#' @details
#' **Present values in logmu are approximate and comparative.** See
#' [pv_metric()]. Use `pv()` to compare one mortality with another on the same
#' data, and do not rely on the level of either answer.
#'
#' **Two present values that are to be compared must use the same step.** The
#' step is chosen as [aev()] chooses it: the `time_scale` given, made finer
#' where a mortality in the metric declares a finer scale. Two calls with
#' different mortalities can therefore choose different steps, and the
#' difference in step would then be part of the difference in the answers.
#' Give both calls the same `time_scale_override` to rule that out.
#' [solve_equivalent()] does this itself.
#'
#' If the data has a `count` column, each row's value is multiplied by its
#' count, because a row with a count stands for that many identical rows.
#'
#' `include` must choose individuals, as [include()] and [include_category()]
#' do. An age, duration or period band is refused, because it would cut the
#' annuity off part-way.
#'
#' @param val_data Valuation data, as made by [val_data()].
#' @param pv_metric A `pv_metric`, as made by [pv_metric()].
#' @param include An optional `include` choosing the individuals to value.
#' @param settings An optional [settings()] object.
#' @param time_scale,time_scale_override The step of integration, as for
#'   [aev()].
#' @param threads The number of threads to use.
#' @returns A single `double`: the total present value.
#' @seealso [pv_metric()], [annuity()], [solve_equivalent()]
#' @examples
#' data <- val_data(
#'   list(
#'     birth = datey::datey(c(1950, 1955, 1960)),
#'     pension = c(12000, 8000, 15000)
#'   ),
#'   as_at = datey::datey(2025)
#' )
#' pension_value <- function(mortality) {
#'   pv_metric(.i$pension * annuity(mortality, net_discount = log1p(0.02)))
#' }
#'
#' pv(data, pension_value(mortality_gompertz()))
#'
#' # Lighter mortality costs more.
#' pv(data, pension_value(mortality_gompertz(log_mu_0 = -4)))
#' @export
pv <- function(val_data,
               pv_metric,
               include = NULL,
               settings = NULL,
               time_scale = NULL,
               time_scale_override = NULL,
               threads = cpp_veil_default_threads()) {
  pv_check_data(val_data)
  ensure_is_pv_metric(pv_metric)
  pv_check_include(include)

  resolved <- refine_step(
    pv_resolve_step(settings, time_scale, time_scale_override),
    pv_metric_mortalities(pv_metric))

  pv_total(val_data, pv_metric, include, resolved$time_scale_clicks, as.integer(threads))
}
