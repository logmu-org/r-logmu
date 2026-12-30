# LogMu mortality experience analysis and model fitting
#
# This file is licensed to you under the Apache Licence 2.0.
#
# Copyright (c) Tim Gordon

# ============================================================================
# Findings -- what looks atypical in an exp_data or a val_data
# ============================================================================
#
# ONE FUNCTION MAKES THE LIST, `data_findings()`, and both `summary()` and the
# charts read it. That is what lets a number on a chart be looked up in the text.
#
# A TEST HAS THREE RESULTS, NOT TWO. Passing a scheme of ten people says nothing
# about it, so a test that could not have found a fault of a stated size is
# 'inconclusive' and not a pass.
#
# INDIVIDUALS ARE COUNTED, not records: a record with a `count` stands for that
# many identical records, so every number here is a total of counts and the
# result is the same as for the records written out one by one. A `count` need
# not be whole, which is why the probabilities are written as gamma and beta
# integrals. Data with no `count` is counted in whole numbers as before.

#' Findings in an `exp_data` or a `val_data`
#'
#' @description
#' `summary()` and [autoplot()][plot_of_data] test data for features that often
#' come from how it was recorded and not from the people in it. A feature that
#' is found is called a *finding*. It is not necessarily a mistake: a scheme
#' that transferred in is a finding, and so is a large redundancy exercise.
#'
#' Each finding has a number and a code. The number is its place in the list, so
#' it depends on the data. It is the same in the summary and on the charts if
#' they are given the same `significance`. The code never changes and is
#' explained below.
#'
#' @section Codes:
#'
#' - `JOIN-SPIKE`: many more records than usual start in one month. Check whether
#' a group transferred in, and whether deaths before that date are missing.
#' - `EXIT-SPIKE`: many more records than usual end in one month other than by
#' death. Check whether a group transferred out, or whether records were closed
#' for administrative reasons.
#' - `DEATHS-LATE`: fewer deaths than expected at the end of the experience
#' period. Deaths may have occurred that had not been reported when the data was
#' extracted. Consider ending the period earlier.
#' - `BIRTH-1-JAN`: too many births on 1 January, which is often used when only
#' the year is known. It makes people too old by half a year on average.
#' - `BIRTH-MONTH-START`: too many births on the first of the other months, which
#' is often used when only the month is known.
#' - `BIRTH-DAY`: too many births on some other day of the year.
#' - `BIRTH-YEAR`: too many births in one year compared with the years around it,
#' or cut off from the other years by a long gap. A lone year such as 1900 is
#' often a placeholder.
#'
#' The first three apply only to an `exp_data`.
#'
#' @section How the tests work:
#' A test fails if the count is both large enough to matter and unlikely to have
#' arisen by chance in data of that size:
#'
#' - `JOIN-SPIKE` and `EXIT-SPIKE` compare each month with the median month. The
#' excess must be more than 1% of all the individuals. Records that start at
#' `exp_start` or end at `exp_end` are left out.
#' - `DEATHS-LATE` compares the last three months with the same months in earlier
#' years, allowing for the time under observation but not for age. The shortfall must be more
#' than 10%. If it fails then the three months before are tested too, and so on
#' back to a year.
#' - `BIRTH-1-JAN` and `BIRTH-DAY` compare with the average ordinary day, which is
#' any day other than 29 February and the first of a month. The count must be
#' more than one and a half times the average.
#' - `BIRTH-MONTH-START` takes the 11 days together. The count must be more than
#' 10% above what ordinary days would give.
#' - `BIRTH-YEAR` compares with the highest of the two years before and the two
#' years after. The count must be more than twice that. A year also fails,
#' however small its count, if ten or more years with no births separate it from
#' the main group of years, unless 10% or more of all the individuals are cut off in
#' that way. This part does not depend on `significance`.
#'
#' `significance` is how unlikely is unlikely enough. The default is 0.001, or 1
#' in 1,000. A larger value finds more faults and raises more false alarms. It
#' matters most for small datasets, because in a large one almost any difference
#' is beyond chance. Where a test looks at many days, months or years the
#' probability is shared among them.
#'
#' The probabilities assume that births and entries differ from the average only
#' by chance, so false alarms will be more frequent in practice. Deaths are
#' allowed an overdispersion of 2, but an exceptional event in earlier years,
#' such as a pandemic, can still lead to `DEATHS-LATE`.
#'
#' @section Too little data to tell:
#' A small dataset may pass a test only because nothing could have failed it. A
#' test that passes is reported as having too little data unless it would have
#' found:
#'
#' - 10% of all the individuals joining or leaving in one month
#' - half of the deaths in the last three months missing
#' - 2% of all the individuals having the same wrong day, or the same wrong year, of
#' birth
#' - twice as many births as expected on the first of the other months.
#'
#' @section Counting:
#' A record with a `count` stands for that many individuals, and it is
#' individuals that are counted. The findings are those of the same data with
#' every such record written out `count` times, so data that has been grouped
#' with dates of birth put on one day of the year will have findings about
#' those dates. Without a `count` column each record is one individual.
#'
#' @seealso [summary()][summary_of_data] for the list and
#' [autoplot()][plot_of_data] for the charts.
#' @aliases JOIN-SPIKE EXIT-SPIKE DEATHS-LATE BIRTH-1-JAN
#' @aliases BIRTH-MONTH-START BIRTH-DAY BIRTH-YEAR
#' @name data_findings
NULL

# Beyond this many months, days or years under one code, they share a finding.
separate_findings <- 5L

deaths_overdispersion <- 2

# The day of a leap year on which each month starts. 29 February is day 60.
month_first_days <- c(1L, 32L, 61L, 92L, 122L, 153L, 183L, 214L, 245L, 275L, 306L, 336L)
leap_day <- 60L
other_first_days <- month_first_days[-1L]
ordinary_days <- setdiff(1:366, c(leap_day, month_first_days))

check_significance <- function(significance) {
  if (!is_single_pure_finite_numeric(significance) || significance <= 0 || significance >= 1) {
    stop("`significance` must be a single number between 0 and 1.", call. = FALSE)
  }
  as.double(significance)
}

significance_text <- function(significance) {
  one_in <- 1 / significance
  if (abs(one_in - round(one_in)) < 1e-6 * one_in) {
    return(paste("Tested at 1 in", count_text(one_in)))
  }
  paste("Tested at", format(significance, digits = 3L))
}

# To one decimal place because a total of counts need not be whole. A whole
# number has no decimal point.
count_text <- function(x) format(round(x, 1L), big.mark = ",", scientific = FALSE, trim = TRUE)

# What is usual is often an average, and below ten its first decimal matters.
usual_text <- function(x) {
  if (x >= 10 || x == round(x)) count_text(round(x)) else format(round(x, 1L), trim = TRUE)
}

day_text <- function(day) {
  month <- findInterval(day, month_first_days)
  paste(day - month_first_days[month] + 1L, month.abb[month])
}

###### Counts ######

# The `count` of each record, or `NULL` if the data has none, in which case
# every record is one individual.
data_weight <- function(data) {
  if ("count" %in% names(data)) as.double(data$count)
}

# The number of individuals in each of `bins` bins, as `tabulate()` gives for
# records.
tally <- function(bin, bins, weight) {
  if (is.null(weight)) return(tabulate(bin, bins))
  keep <- !is.na(bin) & bin >= 1L & bin <= bins
  sums <- rowsum(weight[keep], bin[keep])
  result <- numeric(bins)
  result[as.integer(rownames(sums))] <- sums[, 1L]
  result
}

# The number of individuals for whom `which` is true.
total_where <- function(which, weight) {
  if (is.null(weight)) sum(which) else sum(weight[which])
}

# Everything the tests and the charts need from the data, in clicks and counts.
# `records` is the number of individuals.
data_counts <- function(data) {
  weight <- data_weight(data)
  birth <- datey::to_ymdf(data$birth)
  first_year <- if (length(birth$year) > 0L) min(birth$year) else 0L
  year <- birth$year - first_year + 1L
  result <- list(
    records = if (is.null(weight)) nrow(data) else sum(weight),
    weight = weight,
    birth_day = tally(month_first_days[birth$month] + birth$day - 1L, 366L, weight),
    birth_year = if (length(year) > 0L) tally(year, max(year), weight) else integer(),
    first_year = first_year
  )
  if (!is_exp_data(data)) return(result)

  clicks <- function(x) as.double(unclass(x))
  period_start <- clicks(exp_start(data))
  period_end <- clicks(exp_end(data))
  from <- clicks(data$E2R_start)
  to <- clicks(data$E2R_end)
  died <- data$E2R_died
  edges <- month_edges(exp_start(data), exp_end(data))
  month_count <- length(edges) - 1L
  # A start on an edge is in the month it begins, and an end on an edge is in
  # the month it finishes: the end of 31 March is in March.
  in_month <- function(x, keep, left_open) {
    tally(
      findInterval(x[keep], edges, left.open = left_open, rightmost.closed = TRUE),
      month_count, weight[keep]
    )
  }
  c(result, list(
    period_start = period_start, period_end = period_end,
    from = from, to = to, died = died, edges = edges,
    joined = in_month(from, from > period_start, FALSE),
    left = in_month(to, !died & to < period_end, TRUE),
    deaths = in_month(to, died, TRUE)
  ))
}

# Where each calendar month in the period starts, between the ends of the period.
month_edges <- function(period_start, period_end) {
  first <- datey::to_ymdf(period_start)
  last <- datey::to_ymdf(period_end)
  months <- seq(12L * first$year + first$month - 1L, 12L * last$year + last$month - 1L)
  starts <- datey::start_day(months %/% 12L, months %% 12L + 1L, 1L)
  ends <- as.double(unclass(c(period_start, period_end)))
  starts <- as.double(unclass(starts))
  c(ends[1L], starts[starts > ends[1L] & starts < ends[2L]], ends[2L])
}

month_middles <- function(edges) (edges[-length(edges)] + edges[-1L]) / 2

month_text <- function(counts, month) {
  middle <- month_middles(counts$edges)[month]
  date <- datey::to_ymdf(datey::datey(clicks_to_years(middle)))
  paste(month.abb[date$month], date$year)
}

###### Tests ######

# The probability of `count` or more. This is what `ppois(count - 1, usual,
# lower.tail = FALSE)` works out for a whole `count`, written as the gamma
# integral so that it holds for one that is not.
chance_poisson <- function(count, usual) {
  stats::pgamma(usual, count)
}

# The probability of `count` or more out of `size`, each with probability
# `chance`. This is what `pbinom(count - 1, size, chance, lower.tail = FALSE)`
# works out for whole numbers, written as the beta integral so that it holds for
# numbers that are not.
chance_binomial <- function(count, size, chance) {
  possible <- count <= size
  result <- numeric(length(count))
  result[possible] <- stats::pbeta(chance, count[possible], size - count[possible] + 1)
  result
}

# The probability of `count` or more births on `days` days given that `ordinary`
# fell on the ordinary days. Conditioning on the total allows for the average
# being an estimate, which matters in a small dataset.
chance_births <- function(count, days, ordinary) {
  chance_binomial(count, count + ordinary, days / (days + length(ordinary_days)))
}

# The probability of `recent` deaths or fewer out of `recent + earlier`, given
# the time under observation in each. Written as a beta integral because
# dividing by the overdispersion leaves counts that are not whole.
chance_deaths <- function(recent, earlier, recent_time, earlier_time) {
  recent <- recent / deaths_overdispersion
  earlier <- earlier / deaths_overdispersion
  stats::pbeta(earlier_time / (recent_time + earlier_time), earlier, recent + 1)
}

# The result of one test. `at` is a list with a vector of positions for each
# finding -- months, days or years -- and `text` has an element for each.
test_result <- function(code, panel, at = list(), text = character(), conclusive = TRUE,
                        unknown = "Too few records to tell") {
  status <- if (length(at) > 0L) "fail" else if (conclusive) "pass" else "unknown"
  list(code = code, panel = panel, status = status, at = at, text = text, unknown = unknown)
}

# `describe` gives the text for one position and `describe_all` for several.
separate_or_pool <- function(code, panel, at, describe, describe_all, conclusive) {
  if (length(at) > separate_findings) {
    return(test_result(code, panel, list(at), describe_all(at)))
  }
  test_result(code, panel, as.list(at), vapply(at, describe, ""), conclusive)
}

test_months <- function(counts, what, code, significance) {
  count <- counts[[what]]
  if (length(count) < 6L) {
    return(test_result(code, what, conclusive = FALSE, unknown = "Period too short to tell"))
  }
  # Half a record when the usual month has none, so that one is not a surprise.
  usual <- stats::median(count)
  basis <- max(usual, 0.5)
  limit <- significance / length(count)
  at <- which(chance_poisson(count, basis) < limit & count - usual > 0.01 * counts$records)
  separate_or_pool(
    code, what, at,
    function(month) {
      paste0(count_text(count[month]), " ", what, " in ", month_text(counts, month),
             "; usual is ", usual_text(usual), " a month")
    },
    function(months) {
      top <- months[which.max(count[months])]
      paste0(count_text(sum(count[months])), " ", what, " in ", length(months),
             " months, the most being ", count_text(count[top]), " in ", month_text(counts, top),
             "; usual is ", usual_text(usual), " a month")
    },
    conclusive = chance_poisson(floor(basis + 0.1 * counts$records), basis) < limit
  )
}

test_deaths_late <- function(counts, significance) {
  code <- "DEATHS-LATE"
  year <- as.double(unclass(datey::durationy(1)))
  quarter <- year / 4
  deaths_in <- function(from, to) {
    total_where(counts$died & counts$to > from & counts$to <= to, counts$weight)
  }
  time_in <- function(from, to) {
    time <- pmax(0, pmin(counts$to, to) - pmax(counts$from, from))
    if (is.null(counts$weight)) sum(time) else sum(counts$weight * time)
  }

  compare <- function(back) {
    to <- counts$period_end - (back - 1) * quarter
    from <- to - quarter
    years_back <- floor((from - counts$period_start) / year)
    if (years_back < 1) return(NULL)
    shift <- year * seq_len(years_back)
    list(
      recent = deaths_in(from, to),
      recent_time = time_in(from, to),
      earlier = sum(vapply(shift, function(s) deaths_in(from - s, to - s), 0)),
      earlier_time = sum(vapply(shift, function(s) time_in(from - s, to - s), 0))
    )
  }

  quarters <- 0L
  recent <- 0
  expected <- 0
  conclusive <- FALSE
  for (back in 1:4) {
    this <- compare(back)
    if (is.null(this) || this$earlier == 0 || this$recent_time == 0) break
    this_expected <- this$earlier * this$recent_time / this$earlier_time
    chance <- function(deaths) {
      chance_deaths(deaths, this$earlier, this$recent_time, this$earlier_time)
    }
    if (back == 1L) conclusive <- chance(this_expected / 2) < significance
    if (chance(this$recent) >= significance || this$recent >= 0.9 * this_expected) break
    quarters <- back
    recent <- recent + this$recent
    expected <- expected + this_expected
  }

  if (quarters == 0L) {
    too_short <- counts$period_end - counts$period_start < year + quarter
    return(test_result(
      code, "deaths", conclusive = conclusive,
      unknown = if (too_short) "Period too short to tell" else "Too few deaths to tell"
    ))
  }
  middles <- month_middles(counts$edges)
  at <- which(middles > counts$period_end - quarters * quarter)
  test_result(code, "deaths", list(at), paste0(
    count_text(recent), if (recent == 1) " death" else " deaths", " in the last ", 3L * quarters,
    " months; ", usual_text(expected), " expected from the same months in earlier years"
  ))
}

test_birth_days <- function(counts, significance) {
  count <- counts$birth_day
  ordinary <- sum(count[ordinary_days])
  usual <- ordinary / length(ordinary_days)
  wrong <- 0.02 * counts$records

  new_year <- chance_births(count[1L], 1, ordinary) < significance && count[1L] > 1.5 * usual
  firsts <- sum(count[other_first_days])
  usual_firsts <- usual * length(other_first_days)
  month_start <- chance_births(firsts, length(other_first_days), ordinary) < significance &&
    firsts > 1.1 * usual_firsts

  limit <- significance / length(ordinary_days)
  chance_day <- function(births) chance_binomial(births, ordinary, 1 / length(ordinary_days))
  days <- ordinary_days[chance_day(count[ordinary_days]) < limit & count[ordinary_days] > 1.5 * usual]

  list(
    test_result(
      "BIRTH-1-JAN", "birth_day", if (new_year) list(1L) else list(),
      paste0(count_text(count[1L]), " born on 1 January; usual is ", usual_text(usual), " a day"),
      conclusive = chance_births(floor(usual + wrong), 1, ordinary) < significance
    ),
    test_result(
      "BIRTH-MONTH-START", "birth_day", if (month_start) list(other_first_days) else list(),
      paste0(count_text(firsts), " born on the first of other months; usual is ", usual_text(usual_firsts)),
      conclusive = chance_births(floor(2 * usual_firsts), length(other_first_days), ordinary) < significance
    ),
    separate_or_pool(
      "BIRTH-DAY", "birth_day", days,
      function(day) {
        paste0(count_text(count[day]), " born on ", day_text(day), "; usual is ", usual_text(usual), " a day")
      },
      function(days) {
        top <- days[which.max(count[days])]
        paste0(count_text(sum(count[days])), " born on ", length(days), " days, the most being ",
               count_text(count[top]), " on ", day_text(top), "; usual is ", usual_text(usual), " a day")
      },
      conclusive = chance_day(floor(usual + wrong)) < limit
    )
  )
}

# The years cut off from the main group by a gap, and the ends of that group.
#
# NOT A TEST OF CHANCE, unlike the rest: a person or two born 20 years before
# anyone else can never be beyond chance, and is always worth a look. The limit
# on their share of the records is there because a tenth of a scheme, or one
# person in ten, is a group in its own right and not a few odd dates.
detached_years <- function(count) {
  years <- which(count > 0L)
  if (length(years) == 0L) return(list(at = integer(), main = integer()))
  group <- cumsum(c(1L, diff(years) > 10L))
  sizes <- vapply(split(count[years], group), sum, 0)
  main <- which.max(sizes)
  detached <- if (sum(sizes[-main]) < 0.1 * sum(sizes)) years[group != main] else integer()
  list(at = detached, main = range(years[group == main]))
}

test_birth_years <- function(counts, significance) {
  count <- counts$birth_year
  padded <- c(0, 0, count, 0, 0)
  at_year <- seq_along(count)
  nearby <- pmax(padded[at_year], padded[at_year + 1L], padded[at_year + 3L], padded[at_year + 4L])
  limit <- significance / max(1L, length(count))
  detached <- detached_years(count)
  crowded <- which(chance_poisson(count, pmax(nearby, 0.5)) < limit & count > 2 * nearby)
  at <- sort(union(detached$at, crowded))
  year_of <- function(i) counts$first_year + i - 1L
  separate_or_pool(
    "BIRTH-YEAR", "birth_year", at,
    function(i) {
      paste0(count_text(count[i]), " born in ", year_of(i), "; ", if (i %in% detached$at) {
        paste0("the main group is ", year_of(detached$main[1L]), " to ", year_of(detached$main[2L]))
      } else {
        paste("highest nearby year is", count_text(nearby[i]))
      })
    },
    function(years) {
      top <- years[which.max(count[years])]
      paste0(count_text(sum(count[years])), " born in ", length(years), " years out of line with those nearby, ",
             "the most being ", count_text(count[top]), " in ", year_of(top))
    },
    conclusive = chance_poisson(floor(0.02 * counts$records), 0.5) < limit
  )
}

# Every test that applies to the data, in the order in which they are numbered.
# Each result gains `number`, one for each of its findings.
data_findings <- function(counts, significance) {
  results <- c(
    if (!is.null(counts$edges)) {
      list(
        test_months(counts, "joined", "JOIN-SPIKE", significance),
        test_months(counts, "left", "EXIT-SPIKE", significance),
        test_deaths_late(counts, significance)
      )
    },
    test_birth_days(counts, significance),
    list(test_birth_years(counts, significance))
  )
  last <- 0L
  for (i in seq_along(results)) {
    found <- length(results[[i]]$at)
    results[[i]]$number <- last + seq_len(found)
    if (found == 0L) results[[i]]$text <- character()
    last <- last + found
  }
  results
}

# The findings as a data frame, which is what `summary()` keeps.
findings_table <- function(results) {
  each <- function(field) unlist(lapply(results, `[[`, field))
  data.frame(
    number = as.integer(each("number")),
    code = rep(vapply(results, `[[`, "", "code"), lengths(lapply(results, `[[`, "at"))),
    text = as.character(each("text"))
  )
}

# The tests that had too little data, as a vector of reasons named by code.
findings_unknown <- function(results) {
  unknown <- Filter(function(result) result$status == "unknown", results)
  stats::setNames(
    vapply(unknown, `[[`, "", "unknown"),
    vapply(unknown, `[[`, "", "code")
  )
}

print_findings <- function(findings, unknown, significance) {
  cat("\nFindings (", sub("^T", "t", significance_text(significance)), ")\n", sep = "")
  if (nrow(findings) == 0L) cat("  None\n")
  cat(sprintf("  %d %s: %s\n", findings$number, findings$code, findings$text), sep = "")
  for (reason in unique(unknown)) {
    cat("  ", reason, ": ", paste(names(unknown)[unknown == reason], collapse = ", "), "\n", sep = "")
  }
}
