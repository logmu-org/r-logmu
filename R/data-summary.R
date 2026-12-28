# LogMu mortality experience analysis and model fitting
#
# This file is licensed to you under the Apache Licence 2.0.
#
# Copyright (c) Tim Gordon

# ============================================================================
# summary() of an exp_data or a val_data
# ============================================================================
#
# WRITTEN HERE, not left to `summary.data.frame()`, because that works out
# quantiles by arithmetic, which a `datey` and an encoded category rightly
# refuse. Every `exp_data` has a `datey` column, so it could never work.
#
# COLUMNS OF THE SAME KIND HAVE THE SAME LABELS. A number, a date and a duration
# share one set, and a categorical and a naxp share another, so that a reader
# learns two layouts and not five.

#' Summarise an `exp_data` or a `val_data`
#'
#' @description
#' Gives a short description of every column, which is a quick check on data you
#' have just loaded. A list of [findings][data_findings] follows, which are
#' features that often come from how the data was recorded, such as too many
#' births on 1 January.
#'
#' Every record counts once, whatever its `count`, and dates are those left after
#' trimming to the experience period.
#'
#' @details
#' What is given depends on the type of the column:
#'
#' - A number, date (`datey`) or duration (`durationy`) has `Min`, `Q1`,
#' `Median`, `Mean`, `Q3`, `Max` and `Missing`. `Q1` and `Q3` are the lower and
#' upper quartiles. All but the last ignore missing values.
#' - An encoded category, whether from a [category_domain()] or a naxp, has `Valid`,
#' `Invalid` (code 0), `Distinct` (the number of different valid values) and
#' `Commonest`.
#' - Text that has not been encoded is the same except that it has `Missing` in
#' place of `Invalid`.
#' - A logical has `True`, `False` and `Missing`.
#' - A column that **logmu** cannot read (see `on_unreadable` in [exp_data()]) has
#' none of these.
#'
#' `Commonest` has the five values with the most records, and the number of
#' records for each. Only values that occur more than once are included, so there
#' is no `Commonest` if every valid value is different, as in a column of
#' identifiers. '+ others' means that at least one value left out has as many
#' records as the last one shown.
#'
#' Dates are printed to one decimal place of a day and numbers to four significant
#' figures. The figures in the list are not rounded.
#'
#' @param object An `exp_data` or a `val_data`.
#' @param significance How unlikely a count must be to arise by chance before it
#' is reported as a finding. A single number between 0 and 1. See
#' [data_findings].
#' @param x A summary from `summary()`.
#' @param ... Not used.
#' @returns `summary()` returns a list with an element for each column, which is
#' itself a list of the figures above, so `summary(data)$birth$Min` is the
#' earliest birth. Its `findings` attribute is a data frame with the `number`,
#' `code` and `text` of each finding. `print()` returns its argument invisibly.
#' @seealso [autoplot()][plot_of_data] charts the findings.
#' @examples
#' data <- exp_data(
#'   list(
#'     birth     = datey::datey(c(1945, 1950, 1955, 1940)),
#'     E2R_start = datey::datey(rep(2015, 4)),
#'     E2R_end   = datey::datey(c(2020, 2020, 2018, 2020)),
#'     E2R_died  = c(FALSE, FALSE, TRUE, FALSE),
#'     sex       = encode(c("F", "M", "M", NA), category_domain(labels = c("F", "M"))),
#'     pension   = c(9000, 4100, 12500, 700)
#'   ),
#'   exp_start = datey::datey(2015),
#'   exp_end   = datey::datey(2020)
#' )
#'
#' summary(data)
#' summary(data)$pension$Median
#' attr(summary(data), "findings")
#' @name summary_of_data
NULL

#' @rdname summary_of_data
#' @export
summary.logmu_data <- function(object, significance = 0.001, ...) {
  significance <- check_significance(significance)
  results <- data_findings(data_counts(object), significance)
  structure(
    lapply(unclass(object)[names(object)], summarise_column),
    header = summary_header(object),
    findings = findings_table(results),
    unknown = findings_unknown(results),
    significance = significance,
    class = "summary.logmu_data"
  )
}

# Text, and in words, unlike the '8 x 10 (5 yr)' that heads the printed data.
summary_header <- function(data) {
  counted <- function(n, noun) {
    paste0(format(n, big.mark = ",", scientific = FALSE), " ", noun, if (n != 1L) "s")
  }
  size <- paste0(counted(nrow(data), "record"), ", ", counted(length(data), "column"))
  if (is_exp_data(data)) {
    start <- exp_start(data)
    end <- exp_end(data)
    return(c(
      paste0("Exp data: ", size, ", ", format(end - start)),
      paste0("  Start: ", short_datey_text(start)),
      paste0("  End: ", short_datey_text(end))
    ))
  }
  c(paste0("Val data: ", size), paste0("  As at: ", short_datey_text(as_at(data))))
}

#' @rdname summary_of_data
#' @export
print.summary.logmu_data <- function(x, ...) {
  cat(display_text(paste0(attr(x, "header", exact = TRUE), "\n")), sep = "")
  columns <- unclass(x)
  for (name in names(columns)) {
    column <- columns[[name]]
    cat("\n", display_text(name), " (", attr(column, "kind", exact = TRUE), ")\n", sep = "")
    for (label in names(column)) {
      figure <- column[[label]]
      text <- if (label == "Commonest") {
        describe_commonest(figure, attr(column, "others", exact = TRUE))
      } else {
        summary_figure_text(figure)
      }
      cat("  ", label, ": ", display_text(text), "\n", sep = "")
    }
  }
  print_findings(
    attr(x, "findings", exact = TRUE),
    attr(x, "unknown", exact = TRUE),
    attr(x, "significance", exact = TRUE)
  )
  invisible(x)
}

commonest_shown <- 5L

# The figures for one column, as a named list with its kind as an attribute.
summarise_column <- function(column) {
  if (is_category_codes(column)) {
    codes <- category_domain_codes(column)
    column_domain <- domain(column)
    return(summarise_category(codes[codes != 0L], length(codes), "category", "Invalid",
                              function(codes) category_text(column_domain, codes)))
  }
  if (is_naxp_encoded(column)) {
    codes <- naxp_codes(column)
    naxp <- naxp_of(column)
    return(summarise_category(codes[codes != 0], length(codes), "naxp", "Invalid",
                              function(codes) naxp_decode_codes(new_naxp_encoded_codes(codes, naxp))))
  }
  if (datey::is_datey(column)) {
    return(summarise_quantity(column, "date", function(clicks) datey::datey(clicks_to_years(clicks))))
  }
  if (datey::is_durationy(column)) {
    return(summarise_quantity(column, "duration", function(clicks) datey::durationy(clicks_to_years(clicks))))
  }
  if (is.factor(column) || is_pure_text(column)) {
    text <- as.character(column)
    return(summarise_category(text[!is.na(text)], length(text), "text", "Missing", identity))
  }
  if (is_pure_logical(column)) {
    return(structure(
      list(
        True = sum(column, na.rm = TRUE),
        False = sum(!column, na.rm = TRUE),
        Missing = sum(is.na(column))
      ),
      kind = "logical"
    ))
  }
  if (is_pure_numeric(column)) return(summarise_quantity(column, "number", identity))

  structure(list(), kind = "not readable by logmu")
}

clicks_to_years <- function(clicks) {
  clicks / as.double(unclass(datey::durationy(1)))
}

# A date or a duration is worked out in clicks and rounded to the nearest, then
# `restore` turns it back.
summarise_quantity <- function(column, kind, restore) {
  values <- as.double(unclass(column))
  is_missing <- is.na(values)
  values <- values[!is_missing]

  figures <- if (length(values) == 0L) {
    rep(NA_real_, 6L)
  } else {
    quartiles <- stats::quantile(values, c(0.25, 0.5, 0.75), names = FALSE)
    c(min(values), quartiles[1:2], mean(values), quartiles[3L], max(values))
  }
  if (kind != "number") figures <- round(figures)

  result <- lapply(figures, restore)
  names(result) <- c("Min", "Q1", "Median", "Mean", "Q3", "Max")
  structure(c(result, list(Missing = sum(is_missing))), kind = kind)
}

# `valid` is the codes, or the text, of the valid records only. Codes are
# counted as they are: `text_of` is given the few that are shown.
summarise_category <- function(valid, record_count, kind, invalid_label, text_of) {
  distinct <- unique(valid)
  result <- list(Valid = length(valid), Invalid = record_count - length(valid), Distinct = length(distinct))
  names(result)[[2L]] <- invalid_label

  # Ties go in order of code, or alphabetically in the C locale, so that the
  # result does not depend on the order of the records or on the platform.
  distinct <- sort(distinct, method = "radix")
  counts <- tabulate(match(valid, distinct), length(distinct))
  repeated <- which(counts > 1L)
  if (length(repeated) > 0L) {
    ranked <- repeated[order(-counts[repeated], method = "radix")]
    top <- ranked[seq_len(min(commonest_shown, length(ranked)))]
    commonest <- counts[top]
    names(commonest) <- text_of(distinct[top])
    # Whether the cut fell among ties, so that others were as common.
    next_count <- counts[ranked[length(top) + 1L]]
    attr(result, "others") <- !is.na(next_count) && next_count == commonest[[length(top)]]
    result$Commonest <- commonest
  }
  attr(result, "kind") <- kind
  result
}

summary_figure_text <- function(figure) {
  if (datey::is_datey(figure)) return(short_datey_text(figure))
  if (datey::is_durationy(figure)) return(format(figure))
  # `scientific = 10` because 100000 would otherwise be '1e+05'.
  format(figure, digits = 4L, scientific = 10L)
}

# A date to one decimal place of a day. Written here because datey's `format()`
# shows every decimal place or none. A fraction that rounds up to a whole day
# belongs to the next day, which is reached by adding the twentieth of a day that
# is the most there can be left. `end_day()` would not do: it steps over the short
# 29 February that datey has in an ordinary year.
short_datey_text <- function(date) {
  if (is.na(date)) return(format(date))
  fraction <- round(datey::to_ymdf(date)$day_fraction, 1L)
  day <- if (fraction < 1) date else date + datey::durationy(0.05 / 365.25)
  if (fraction >= 1) fraction <- 0
  paste0(format(day, include_day_fraction = FALSE), sub("^0", "", sprintf("%.1f", fraction)))
}

describe_commonest <- function(commonest, others) {
  text <- paste0(encodeString(names(commonest)), " (", commonest, ")", collapse = ", ")
  if (others) paste(text, "+ others") else text
}
