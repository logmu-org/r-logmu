# LogMu mortality experience analysis and model fitting
#
# This file is licensed to you under the Apache Licence 2.0.
#
# Copyright (c) Tim Gordon

#' An age-period table of mortality variation
#'
#' @description
#' `variation_table()` makes a [variation] from age-period data: additions to
#' \eqn{\log\mu}{log mu} by annual age and by period, where the period grid is
#' 1, 1/4, 1/12 or 1/60 of a year. It holds one or both of
#'
#' - a known **block**, `log_variation`, for a finite stretch of time, and
#' - a **recurring pattern**, `recurring_log_variation`, that repeats every
#'   year and is used wherever the block is not.
#'
#' Add the result to a mortality with `+`. See [variation] for what a variation
#' is and how it is used.
#'
#' # Timing
#'
#' A value is placed at the instant it describes, as everywhere in **logmu**.
#' The average for a month therefore belongs at the *middle* of that month,
#' exactly as a \eqn{q} rate belongs at the middle of its year. For monthly
#' averages starting in January 2020, `t_start` is `2020 + 1/24`.
#'
#' # One sequence of period nodes
#'
#' A variation table is one endless sequence of period nodes on a single grid.
#' The nodes are at `t_start` plus every whole multiple of `time_scale`, before
#' `t_start` as well as after it.
#'
#' - The recurring pattern supplies a value at every node. Its first column is
#'   the first node of the calendar year, its second column the next node, and
#'   so on. A node takes the column for its position within its year.
#' - The block replaces the values at the nodes it covers: its first column is
#'   the node at `t_start`, and each further column is the next node.
#'
#' Two requirements follow. **Both are yours to meet, and both are needed for
#' the block to join the pattern correctly.**
#'
#' 1. **The block and the pattern share one grid.** `time_scale` describes
#'    both. A monthly block cannot be combined with a quarterly pattern in one
#'    table.
#' 2. **The block's nodes sit at the same positions within the year as the
#'    pattern's.** `t_start` fixes those positions for both. A block of
#'    mid-month values goes with a pattern of mid-month values, and a block of
#'    mid-month values with a pattern of start-of-month values would be read
#'    half a month out.
#'
#' The pattern's first column is the first node of the calendar year wherever
#' the block starts. A monthly block starting in March 2020 has
#' `t_start = 2020 + 5/24`; the nodes are still the middles of the months, and
#' the pattern's first column is still the middle of January.
#'
#' There is no special rule where the block meets the pattern. Interpolation
#' runs from the last node of the block to the next node, which comes from the
#' pattern, as it does between any two nodes. A block that ends far from the
#' pattern gives a steep change over one grid interval, and that is your data.
#'
#' With no recurring pattern, every node outside the block is nil. The
#' variation then runs linearly to nil over one grid interval either side of
#' the block. With no block, `t_start` is used only to fix where the nodes sit
#' within a year, and its year does not matter.
#'
#' # Interpolation
#'
#' Ages are annual and periods are on the grid. Between them the table is
#' interpolated linearly in \eqn{\log\mu}{log mu}, along each life:
#'
#' 1. At each period node, the value for a life is the blend of the two annual
#'    ages either side of that life's age at that instant.
#' 2. Between two period nodes, the value is linear in time.
#'
#' So the variation is continuous along every life and changes slope only at
#' period nodes. An age outside the table is read at the nearest age in it.
#'
#' **logmu** assumes the data is smooth at the scale of its grid. See
#' [variation] for how to check.
#'
#' @param x_start The youngest age, as a `durationy` or a number of years. Ages
#'   are annual.
#' @param t_start The time of the first period node, as a `datey` or a year.
#'   For averages over a grid interval, this is the *middle* of the first
#'   interval.
#' @param time_scale The period grid: 1, 1/4, 1/12 or 1/60 of a year, as a
#'   `durationy` or a number of years. It is what [time_scale()] returns for
#'   the table.
#' @param log_variation The known block: a matrix of additions to
#'   \eqn{\log\mu}{log mu} with one row for each age and one column for each
#'   period node from `t_start`. All values must be finite.
#' @param recurring_log_variation The annually recurring pattern: a matrix with
#'   one row for each age and one column for each period node in a year, so 1,
#'   4, 12 or 60 columns. All values must be finite.
#' @param name An optional name for this variation, read back by [name()] and
#'   printed wherever the variation appears.
#' @returns A `variation`.
#' @examples
#' # A seasonal pattern for ages 70 and 71: mid-month values, highest in winter.
#' months <- (1:12 - 0.5) / 12
#' season <- 0.1 * cos(2 * pi * months)
#' winter <- variation_table(
#'   x_start = 70,
#'   t_start = 2020 + 1 / 24,
#'   time_scale = 1 / 12,
#'   recurring_log_variation = rbind(season, 1.2 * season),
#'   name = "winter"
#' )
#' winter
#' time_scale(winter)
#'
#' # The same pattern with a known block for March to May 2020 on top of it.
#' # The block starts at the middle of March.
#' block <- matrix(c(0.3, 0.6, 0.2, 0.35, 0.7, 0.25), nrow = 2, byrow = TRUE)
#' spring_2020 <- variation_table(
#'   x_start = 70,
#'   t_start = 2020 + 5 / 24,
#'   time_scale = 1 / 12,
#'   log_variation = block,
#'   recurring_log_variation = rbind(season, 1.2 * season)
#' )
#'
#' .i <- list(birth = datey::datey(1950))
#' .t <- datey::datey(2020 + months)
#' log_variation(spring_2020, .i, .t)
#' @export
variation_table <- function(x_start,
                            t_start,
                            time_scale,
                            log_variation = NULL,
                            recurring_log_variation = NULL,
                            name = NULL) {

  x_start <- get_single_valid_durationy(x_start)
  t_start <- get_single_valid_datey(t_start)

  if (missing(time_scale)) {
    stop("`time_scale` is required: the period grid, one of ",
         permitted_time_scales_text(), " of a year.", call. = FALSE)
  }
  step_clicks <- time_scale_clicks(time_scale)

  if (!is.null(name)) ensure_is_valid_name(name)

  if (is.null(log_variation) && is.null(recurring_log_variation)) {
    stop("At least one of `log_variation` and `recurring_log_variation` must be given.",
         call. = FALSE)
  }

  check_matrix <- function(x, what) {
    if (!is.null(x) && !is_finite_matrix_of_double(x)) {
      stop("`", what, "` must be a matrix of finite values.", call. = FALSE)
    }
  }
  check_matrix(log_variation, "log_variation")
  check_matrix(recurring_log_variation, "recurring_log_variation")

  nodes_per_year <- year_clicks() %/% step_clicks
  if (!is.null(recurring_log_variation) &&
      ncol(recurring_log_variation) != nodes_per_year) {
    stop(sprintf(
      paste0("`recurring_log_variation` must have one column for each period node in ",
             "a year: %d at a `time_scale` of %s, not %d."),
      nodes_per_year, step_text(step_clicks), ncol(recurring_log_variation)),
      call. = FALSE)
  }

  if (!is.null(log_variation) && !is.null(recurring_log_variation) &&
      nrow(log_variation) != nrow(recurring_log_variation)) {
    stop(sprintf(
      paste0("`log_variation` and `recurring_log_variation` must have the same ",
             "ages, one row each; they have %d and %d rows."),
      nrow(log_variation), nrow(recurring_log_variation)),
      call. = FALSE)
  }

  # The last node of the block must be a date the calendar can hold.
  if (!is.null(log_variation)) {
    block_end <- unclass(t_start) + as.double(ncol(log_variation)) * step_clicks
    if (block_end > unclass(datey::datey(datey::valid_years_end))) {
      stop("`log_variation` runs past the last valid date.", call. = FALSE)
    }
  }

  # The matrices are kept bare. Dimension names and any other attribute a user's
  # matrix carried mean nothing to the lookup.
  bare <- function(x) if (is.null(x)) NULL else matrix(as.double(x), nrow = nrow(x))

  x <- structure(
    list(
      log_variation = bare(log_variation),
      recurring_log_variation = bare(recurring_log_variation),
      x_start = x_start,
      t_start = t_start,
      time_scale = durationy_from_clicks(step_clicks)
    ),
    class = variation_table_class
  )
  name(x) <- name
  x
}

#' @rdname time_scale
#' @usage NULL
#' @export
time_scale.variation_table <- function(x) unclass(x)[["time_scale"]]

# The number of ages, from whichever matrix is there.
variation_table_age_count <- function(x) {
  u <- unclass(x)
  nrow(u[["log_variation"]] %||% u[["recurring_log_variation"]])
}

#' @export
#' @noRd
print.variation_table <- function(x, ...) {
  u <- unclass(x)
  parts <- c(
    sprintf("%d ages from %s", variation_table_age_count(x), format(u$x_start)),
    sprintf("grid %s", step_text(as.integer(unclass(u$time_scale)))),
    if (!is.null(u$log_variation)) {
      sprintf("block of %d nodes from %s", ncol(u$log_variation), format(u$t_start))
    },
    if (!is.null(u$recurring_log_variation)) "recurring pattern"
  )
  cat(sprintf("<variation_table%s> %s\n",
              if (is.null(name(x))) "" else paste0(": ", display_text(name(x))),
              paste(parts, collapse = ", ")))
  invisible(x)
}

#' @rdname variation
#' @export
log_variation.variation_table <- function(x, .i, .t) {
  .b <- get_birth_dateys_from_.i(.i)
  ensure_is_valid_datey(.t)
  u <- unclass(x)

  cpp_slow_lookup_log_variation(
    u$log_variation,
    u$recurring_log_variation,
    age_count = variation_table_age_count(x),
    x0_clicks = u$x_start,
    t0_clicks = u$t_start,
    step_clicks = u$time_scale,
    b_clicks = .b,
    t_clicks = .t)
}
