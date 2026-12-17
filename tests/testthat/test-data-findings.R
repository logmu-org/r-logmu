# LogMu mortality experience analysis and model fitting
#
# This file is licensed to you under the Apache Licence 2.0.
#
# Copyright (c) Tim Gordon

# Tests the findings of summary() and the charts of an `exp_data` and a `val_data`.
#
# The data is made by hand, with the same number of births on every day and of
# starts, ends and deaths in every month, so that nothing is left to chance.

first_year <- 2015L
year_count <- 5L

# `per_day` births on each day of 1940 to 1943, which include one 29 February.
even_births <- function(per_day = 1L) {
  days <- seq(as.Date("1940-01-01"), as.Date("1943-12-31"), by = "day")
  rep(datey::mid_day(days), each = per_day)
}

month_dates <- function(per_month) {
  year <- rep(first_year + seq_len(year_count) - 1L, each = 12L)
  month <- rep(1:12, year_count)
  rep(datey::start_day(year, month, 15L), each = per_month)
}

even_data <- function(per_day = 5L, joined = 10L, left = 10L, died = 40L, change = identity) {
  birth <- even_births(per_day)
  n <- length(birth)
  # Spread births over the groups so that each group is even too.
  birth <- birth[order((seq_len(n) * 7919) %% n)]
  start <- rep(datey::datey(first_year), n)
  end <- rep(datey::datey(first_year + year_count), n)
  is_dead <- logical(n)
  used <- 0L
  take <- function(count) {
    chosen <- used + seq_len(count)
    used <<- used + count
    chosen
  }
  if (joined > 0L) start[take(joined * 60L)] <- month_dates(joined)
  if (left > 0L) end[take(left * 60L)] <- month_dates(left)
  if (died > 0L) {
    dead <- take(died * 60L)
    end[dead] <- month_dates(died)
    is_dead[dead] <- TRUE
  }
  exp_data(
    change(data.frame(birth = birth, E2R_start = start, E2R_end = end, E2R_died = is_dead)),
    exp_start = datey::datey(first_year), exp_end = datey::datey(first_year + year_count)
  )
}

found <- function(data, ...) attr(summary(data, ...), "findings")
unknown <- function(data, ...) attr(summary(data, ...), "unknown")
val_of <- function(birth) val_data(list(birth = birth), as_at = datey::datey(2020))

test_that("even data has no findings and enough data to tell", {
  data <- even_data()
  expect_identical(found(data), data.frame(number = integer(), code = character(), text = character()))
  expect_length(unknown(data), 0L)
  output <- capture.output(print(summary(data)))
  expect_identical(utils::tail(output, 2L), c("Findings (tested at 1 in 1,000)", "  None"))
})

test_that("a month with many starting is found, and is the month they started in", {
  late <- function(columns) {
    columns$E2R_start[3001:3500] <- datey::start_day(2017, 7, 1)
    columns
  }
  findings <- found(even_data(change = late))
  expect_identical(findings$code, "JOIN-SPIKE")
  expect_identical(findings$text, "510 joined in Jul 2017; usual is 10 a month")
})

test_that("a month with many ending is found, and the end of March is in March", {
  early <- function(columns) {
    alive <- which(columns$E2R_start == datey::datey(2015) & columns$E2R_end == datey::datey(2020))[1:500]
    columns$E2R_end[alive] <- datey::end_day(2018, 3, 31)
    columns
  }
  findings <- found(even_data(change = early))
  expect_identical(findings$code, "EXIT-SPIKE")
  expect_identical(findings$text, "510 left in Mar 2018; usual is 10 a month")
})

test_that("a shortfall of deaths at the end is found, and how far back it goes", {
  hide <- function(since) {
    function(columns) {
      late <- which(columns$E2R_died & columns$E2R_end > since)
      late <- late[seq_along(late) %% 4L != 0L]
      columns$E2R_died[late] <- FALSE
      columns$E2R_end[late] <- datey::datey(2020)
      columns
    }
  }
  six <- found(even_data(20L, died = 80L, left = 0L, change = hide(datey::datey(2019.5))))
  expect_identical(six$code, "DEATHS-LATE")
  expect_match(six$text, "^120 deaths in the last 6 months; 4[0-9]{2} expected from the same months in earlier years$")

  three <- found(even_data(20L, died = 80L, left = 0L, change = hide(datey::datey(2019.75))))
  expect_match(three$text, "^60 deaths in the last 3 months; ")
})

test_that("deaths are allowed an overdispersion of two", {
  # 40 deaths out of 200 where a third were expected. With no overdispersion
  # this is the binomial, and with it the same proportions in half the data.
  expect_equal(chance_deaths(80, 320, 1, 2), stats::pbinom(40, 200, 1 / 3))
  expect_equal(chance_deaths(0, 10, 1, 1), 0.5^5)
})

test_that("births on 1 January, on the first of a month and on another day are found", {
  move <- function(birth, rows, month, day) {
    birth[rows] <- datey::mid_day(datey::to_ymdf(birth[rows])$year, month, day)
    birth
  }
  birth <- even_births(5L)
  expect_identical(found(val_of(move(birth, 2001:2100, 1L, 1L)))$code, "BIRTH-1-JAN")
  expect_identical(
    found(val_of(move(birth, 2001:2100, 8L, 15L)))$code, "BIRTH-DAY"
  )
  expect_match(found(val_of(move(birth, 2001:2100, 8L, 15L)))$text, "^1[12][0-9] born on 15 Aug; usual is 20 a day$")

  firsts <- birth
  rows <- seq(1L, length(birth), by = 25L)
  rows <- rows[datey::to_ymdf(birth[rows])$month > 1L]
  parts <- datey::to_ymdf(birth[rows])
  firsts[rows] <- datey::mid_day(parts$year, parts$month, 1L)
  expect_identical(found(val_of(firsts))$code, "BIRTH-MONTH-START")
})

test_that("a lone year of birth is found but the first real year is not", {
  birth <- even_births(5L)
  birth[2001:2100] <- datey::mid_day(1900, rep(1:10, 10), rep(2:11, each = 10))
  findings <- found(val_of(birth))
  expect_identical(findings$code, "BIRTH-YEAR")
  expect_identical(findings$text, "100 born in 1900; the main group is 1940 to 1943")
})

test_that("a year cut off by ten empty years is found, however few are in it", {
  with_years <- function(...) c(even_births(1L), datey::mid_day(c(...), 6, 15))
  text <- function(...) found(val_of(with_years(...)))$text
  expect_identical(text(1929), "1 born in 1929; the main group is 1940 to 1943")
  expect_identical(text(1954), "1 born in 1954; the main group is 1940 to 1943")
  # Nine empty years are not enough.
  expect_length(text(1930, 1953), 0L)
  # Two such years together are both cut off from the rest.
  expect_length(text(1900, 1901), 2L)
})

test_that("a tenth of the records or more is a group and not a few odd dates", {
  birth <- function(old) datey::mid_day(c(rep(1900, old), rep(1940:1949, length.out = 20L - old)), 6, 1:20)
  expect_identical(found(val_of(birth(1L)))$code, "BIRTH-YEAR")
  expect_identical(nrow(found(val_of(birth(2L)))), 0L)
})

test_that("a crowded year among others is compared with those nearby", {
  birth <- c(even_births(1L), even_births(1L)[367:731], even_births(1L)[367:731])
  expect_identical(found(val_of(birth))$text, "1,095 born in 1941; highest nearby year is 366")
})

test_that("findings are numbered in one sequence, the same for the charts", {
  change <- function(columns) {
    columns$E2R_start[3001:3500] <- datey::start_day(2017, 7, 1)
    columns$birth[5001:5200] <- datey::mid_day(1940, 1, 1)
    columns
  }
  data <- even_data(change = change)
  findings <- found(data)
  expect_identical(findings$number, 1:2)
  expect_identical(findings$code, c("JOIN-SPIKE", "BIRTH-1-JAN"))

  lines <- unlist(lapply(autoplot(data, "birth")$panels, panel_lines), recursive = FALSE)
  expect_identical(lines[[1L]][c("mark", "lead", "text")],
                   list(mark = "fail", lead = "2 BIRTH-1-JAN", text = findings$text[2L]))
  expect_output(print(summary(data)), paste0("  2 BIRTH-1-JAN: ", findings$text[2L]), fixed = TRUE)
})

test_that("more than five months under one code share a finding", {
  yearly <- function(columns) {
    month <- rep(3:8, each = 300L)
    columns$E2R_start[3001:4800] <- datey::start_day(2016L, month, 1L)
    columns
  }
  findings <- found(even_data(change = yearly))
  expect_identical(findings$code, "JOIN-SPIKE")
  expect_identical(findings$text, "1,860 joined in 6 months, the most being 310 in Mar 2016; usual is 10 a month")
})

test_that("the size of the data decides whether the same proportion is a finding", {
  # Twice the births there should be on the first of the other months.
  doubled <- function(per_day) {
    birth <- even_births(per_day)
    parts <- datey::to_ymdf(birth)
    c(birth, birth[parts$day == 1L & parts$month > 1L])
  }
  expect_identical(found(val_of(doubled(5L)))$code, "BIRTH-MONTH-START")

  large <- doubled(1L)
  small <- large[seq(1L, length(large), by = 100L)]
  expect_identical(nrow(found(val_of(small))), 0L)
  expect_true("BIRTH-MONTH-START" %in% names(unknown(val_of(small))))
})

test_that("a few people give no findings and no passes", {
  birth <- datey::mid_day(c(1940, 1945, 1950), c(3, 6, 1), c(5, 20, 1))
  data <- exp_data(
    list(birth = birth, E2R_start = datey::datey(rep(2015, 3)), E2R_end = datey::datey(rep(2020, 3)),
         E2R_died = logical(3)),
    exp_start = datey::datey(2015), exp_end = datey::datey(2020)
  )
  expect_identical(nrow(found(data)), 0L)
  expect_named(unknown(data), c("JOIN-SPIKE", "EXIT-SPIKE", "DEATHS-LATE", "BIRTH-1-JAN",
                                "BIRTH-MONTH-START", "BIRTH-DAY", "BIRTH-YEAR"))
  expect_output(print(summary(data)), "  Too few deaths to tell: DEATHS-LATE", fixed = TRUE)
})

test_that("a short period is too short to tell", {
  data <- exp_data(
    list(birth = datey::datey(1940), E2R_start = datey::datey(2015), E2R_end = datey::datey(2015.25), E2R_died = FALSE),
    exp_start = datey::datey(2015), exp_end = datey::datey(2015.25)
  )
  expect_identical(unique(unknown(data)[c("JOIN-SPIKE", "EXIT-SPIKE", "DEATHS-LATE")]), "Period too short to tell")
  expect_identical(autoplot(data)$title, "Exposure through time")
})

test_that("every record counts once, whatever its count", {
  birth <- even_births(1L)
  plain <- val_data(list(birth = birth), as_at = datey::datey(2020))
  counted <- val_data(list(birth = birth, count = rep(100, length(birth))), as_at = datey::datey(2020))
  expect_identical(data_counts(plain), data_counts(counted))
})

test_that("data with no records is summarised", {
  empty <- val_data(list(birth = datey::datey(numeric())), as_at = datey::datey(2020))
  expect_identical(nrow(found(empty)), 0L)
  expect_error(autoplot(empty), "no records to chart")
})

test_that("significance is checked, used and shown", {
  data <- even_data()
  for (bad in list(0, 1, -1, NA_real_, c(0.1, 0.2), "a")) {
    expect_error(summary(data, significance = bad), "`significance` must be a single number between 0 and 1")
    expect_error(autoplot(data, significance = bad), "`significance` must be a single number between 0 and 1")
  }
  expect_identical(significance_text(0.01), "Tested at 1 in 100")
  expect_identical(significance_text(0.03), "Tested at 0.03")
  expect_identical(autoplot(data, significance = 0.01)$footer, "Tested at 1 in 100")

  birth <- c(even_births(1L), rep(datey::mid_day(1941, 1, 1), 5L))
  expect_identical(nrow(found(val_of(birth))), 0L)
  expect_identical(found(val_of(birth), significance = 0.1)$code, "BIRTH-1-JAN")
})

test_that("the chart defaults to what the data has, and other arguments are refused", {
  data <- even_data()
  valuation <- val_from_exp_data(data)
  expect_identical(autoplot(data)$title, "Exposure through time")
  expect_identical(autoplot(valuation)$title, "Dates of birth")
  expect_error(autoplot(valuation, "exposure"), "has no exposure to chart")
  expect_error(autoplot(data, "deaths"), "must be \"exposure\" or \"birth\"")
  expect_error(autoplot(data, colour = "red"), "takes only `chart` and `significance`")
})

test_that("a bar that would flatten the others is cut, and only a marked one", {
  result <- list(list(at = list(3L), number = 1L))
  scale <- ggplot2::scale_x_continuous(limits = c(0, 7))
  layers <- function(count, results) {
    panel <- bar_panel(1:6, count, results, scale, 0.75)
    list(
      marked = ggplot2::layer_data(panel, 2L),
      labels = unlist(lapply(unname(panel$layers), function(layer) layer$data$label))
    )
  }
  cut <- layers(c(10, 12, 900, 9, 10, 11), result)
  expect_lt(cut$marked$ymax, 30)
  expect_identical(cut$labels, "900")
  expect_null(layers(c(10, 12, 15, 9, 10, 11), result)$labels)
  expect_identical(nrow(layers(c(10, 12, 900, 9, 10, 11), list())$marked), 0L)
})

test_that("the charts draw on any size of page and leave the viewport as it was", {
  change <- function(columns) {
    columns$E2R_start[3001:3500] <- datey::start_day(2017, 7, 1)
    columns$birth[5001:5200] <- datey::mid_day(1940, 1, 1)
    columns
  }
  data <- even_data(change = change)
  grDevices::pdf(NULL, width = 4, height = 8)
  on.exit(grDevices::dev.off())
  for (chart in c("exposure", "birth")) {
    expect_invisible(print(autoplot(data, chart)))
    expect_identical(grid::current.vpPath(), NULL)
  }
  expect_identical(plot(data), data)

  line <- list(mark = "fail", lead = "1 CODE", text = "some words that need more than one row of this width")
  rows <- wrap_panel_line(line, 120)$rows
  expect_gt(length(rows), 1L)
  expect_identical(paste(rows, collapse = " "), line$text)
})
