# LogMu mortality experience analysis and model fitting
#
# This file is licensed to you under the Apache Licence 2.0.
#
# Copyright (c) Tim Gordon

# THE RULE: a record with a `count` behaves as that many records with a count of
# 1, and the formulas hold for a count that is not a whole number. Each test
# below compares grouped data with the same data written out row by row.

count_test_columns <- function() {
  set.seed(11)
  n <- 300L
  birth <- 2015 - sample(60:85, n, replace = TRUE) - runif(n)
  list(
    birth = datey::datey(birth),
    pension = round(rlnorm(n, 9, 0.7)),
    male = rep(c(TRUE, FALSE, FALSE), length.out = n),
    E2R_start = datey::datey(2015 + runif(n)),
    E2R_end = datey::datey(2016.5 + 3 * runif(n)),
    E2R_died = runif(n) < 0.3
  )
}

count_test_exp <- function(columns) {
  exp_data(columns, exp_start = datey::datey(2015), exp_end = datey::datey(2020))
}

# Each row repeated as many times as its count.
written_out <- function(columns, count) {
  rows <- rep(seq_along(count), count)
  lapply(columns, function(x) {
    result <- x[rows]
    attributes(result) <- attributes(x)
    result
  })
}

count_test_pair <- function() {
  columns <- count_test_columns()
  count <- rep(c(1, 3, 2, 4, 1), length.out = length(columns$birth))
  list(
    grouped = count_test_exp(c(columns, list(count = count))),
    expanded = count_test_exp(written_out(columns, count)),
    columns = columns,
    count = count
  )
}

truth <- mortality_gompertz(log_mu_0 = -3.6, slope_t = 0)

test_that("aev() treats a count as that many records", {
  pair <- count_test_pair()
  for (data in list(pair$grouped, pair$expanded)) expect_s3_class(data, "exp_data")

  lives <- function(data) unclass(aev(data, truth, weight = 1, overdispersion = 1))[c("A", "E", "V")]
  amounts <- function(data) {
    unclass(aev(data, truth, weight = .i$pension, overdispersion = 1.5))[c("A", "E", "V")]
  }
  expect_equal(lives(pair$grouped), lives(pair$expanded), tolerance = 1e-12)
  expect_equal(amounts(pair$grouped), amounts(pair$expanded), tolerance = 1e-12)

  # V takes the count once: it is not the count squared, as a weight would be.
  plain <- amounts(count_test_exp(pair$columns))
  tripled <- amounts(count_test_exp(c(pair$columns, list(count = rep(3, length(pair$count))))))
  expect_equal(tripled$V, 3 * plain$V, tolerance = 1e-12)
})

test_that("a count need not be a whole number", {
  pair <- count_test_pair()
  totals <- function(count) {
    data <- count_test_exp(c(pair$columns, list(count = count)))
    unlist(unclass(aev(data, truth, weight = .i$pension, overdispersion = 1))[c("A", "E", "V")])
  }
  expect_equal(totals(2.5 * pair$count), 2.5 * totals(pair$count), tolerance = 1e-12)

  # Two records of 1 and 1.5 are one record of 2.5.
  twice <- lapply(pair$columns, function(x) {
    result <- c(unclass(x), unclass(x))
    attributes(result) <- attributes(x)
    result
  })
  n <- length(pair$count)
  split <- count_test_exp(c(twice, list(count = rep(c(1, 1.5), each = n))))
  split_totals <- unlist(unclass(
    aev(split, truth, weight = .i$pension, overdispersion = 1))[c("A", "E", "V")])
  expect_equal(split_totals, totals(rep(2.5, n)), tolerance = 1e-12)
})

test_that("a fit treats a count as that many records", {
  pair <- count_test_pair()
  fitted <- function(data) {
    fit_model(
      data,
      model(ref_mortality = mortality_gompertz(), variables = variables(level = 1, male = .i$male)),
      weight = .i$pension,
      overdispersion = 1
    )
  }
  grouped <- fitted(pair$grouped)
  expanded <- fitted(pair$expanded)
  expect_equal(coef(grouped), coef(expanded), tolerance = 1e-8)
  expect_equal(vcov(grouped), vcov(expanded), tolerance = 1e-8)

  # Not what the same data gives without its counts.
  plain <- fitted(count_test_exp(pair$columns))
  expect_gt(max(abs(coef(plain) - coef(grouped))), 1e-3)
})

test_that("measure_overdispersion() treats a count as that many records", {
  pair <- count_test_pair()
  measured <- function(data) {
    suppressWarnings(measure_overdispersion(
      data, truth, weight = .i$pension, breakdown = by_age(60, 90, width = 5), parameter_count = 0
    ))
  }
  grouped <- measured(pair$grouped)
  expanded <- measured(pair$expanded)
  expect_equal(unclass(grouped), unclass(expanded), tolerance = 1e-10)
})

test_that("pv() and value() treat a count as that many records", {
  columns <- list(
    birth = datey::datey(c(1950, 1955.25, 1960, 1985.7)),
    pension = c(12000, 8000, 15000, 5000),
    nra = c(65, 65, 62.5, 67)
  )
  count <- c(2, 1, 3, 4)
  as_at <- datey::datey(2025)
  grouped <- val_data(c(columns, list(count = count)), as_at = as_at)
  expanded <- val_data(written_out(columns, count), as_at = as_at)

  # A pre-start mortality that is not constant takes a pass of its own, which
  # must give the integral for one individual of the row.
  metrics <- list(
    pv_metric(.i$pension * annuity(truth, net_discount = 0.02)),
    pv_metric(.i$pension * annuity(
      truth, net_discount = 0.01, start_age = .i$nra, pre_start_mortality = truth))
  )
  for (metric in metrics) {
    expect_equal(pv(grouped, metric), pv(expanded, metric), tolerance = 1e-12)
    expect_equal(sum(value(metric, grouped, as_at)), pv(grouped, metric), tolerance = 1e-9)
    expect_equal(
      value(metric, grouped, as_at),
      count * value(metric, val_data(columns, as_at = as_at), as_at),
      tolerance = 1e-12
    )
  }
  expect_error(
    value(metrics[[1L]], c(columns, list(count = c(1, -1, 1, 1))), as_at),
    "non-negative and finite: see row 2"
  )
})

test_that("a bad count is refused however it is assigned", {
  val <- val_data(
    list(birth = datey::datey(c(1950, 1951, 1952)), count = c(1, 2, 3)),
    as_at = datey::datey(2020)
  )
  exp <- count_test_exp(c(count_test_columns(), list(count = rep(2, 300))))
  message <- "A `count` column must be non-negative and finite: see row 2."

  for (bad in list(NaN, NA_real_, Inf, -Inf, -1)) {
    for (data in list(val, exp)) {
      replacement <- data$count
      replacement[2L] <- bad
      expect_error(data$count <- replacement, message, fixed = TRUE)
      expect_error(data[["count"]] <- replacement, message, fixed = TRUE)
      expect_error(data["count"] <- replacement, message, fixed = TRUE)
      expect_error(data[2L, "count"] <- bad, message, fixed = TRUE)
    }
  }
  expect_error(val[["count"]] <- c("1", "2", "3"), "must be a numeric")

  # A good assignment still works, keeps the class and drops a count of nil.
  val[["count"]] <- c(4, 5, 6)
  expect_s3_class(val, "val_data")
  expect_identical(val$count, c(4, 5, 6))
  val[2L, "count"] <- 0
  expect_identical(val$count, c(4, 6))
  expect_identical(as_at(val), datey::datey(2020))
  exp[["pension"]] <- exp$pension + 1
  expect_s3_class(exp, "exp_data")
  expect_identical(exp_start(exp), datey::datey(2015))
})

###### summary() and autoplot() of data ######

# Columns of every kind, with 40 births moved to 1 January and 60 starts moved
# into one month so that there are findings.
summary_test_pair <- function() {
  columns <- count_test_columns()
  n <- length(columns$birth)
  columns$birth[1:40] <- datey::start_day(1930L + 1:40 %% 20L, 1L, 1L)
  columns$E2R_start[41:100] <- datey::datey(2016.2)
  columns$pension[c(7, 150)] <- NaN
  columns$sex <- encode(rep(c("F", "M", NA, "M"), length.out = n), category_domain(labels = c("F", "M")))
  columns$scheme <- rep(c("north", "south", "east", NA, "south", "south", "west"), length.out = n)
  columns$service <- datey::durationy(seq(1, 40, length.out = n))
  count <- rep(c(1, 3, 2, 4, 1, 7), length.out = n)
  list(
    grouped = count_test_exp(c(columns, list(count = count))),
    expanded = count_test_exp(written_out(columns, count)),
    count = count
  )
}

test_that("summary() of data with a count is that of the rows written out", {
  pair <- summary_test_pair()
  grouped <- summary(pair$grouped)
  expanded <- summary(pair$expanded)
  expect_true(nrow(attr(grouped, "findings")) > 0L)
  expect_identical(attr(grouped, "findings"), attr(expanded, "findings"))
  expect_identical(attr(grouped, "unknown"), attr(expanded, "unknown"))

  for (name in names(expanded)) {
    expect_equal(unclass(grouped[[name]]), unclass(expanded[[name]]), tolerance = 1e-12, info = name)
  }
  # The quartiles are exactly those of `quantile()` on the rows written out.
  for (label in c("Min", "Q1", "Median", "Q3", "Max")) {
    expect_identical(grouped$pension[[label]], expanded$pension[[label]])
    expect_identical(grouped$birth[[label]], expanded$birth[[label]])
  }
  # Rows 7 and 150 have no pension, and counts of 1 and 7.
  expect_identical(grouped$pension$Missing, 8)
  expect_identical(names(grouped$scheme$Commonest)[1L], "south")
})

test_that("the count column itself is described record by record", {
  pair <- summary_test_pair()
  figures <- summary(pair$grouped)$count
  expect_identical(figures$Mean, mean(pair$count))
  expect_identical(figures$Max, 7)
  expect_identical(figures$Missing, 0L)
})

test_that("the header has individuals as well as records only if there is a count", {
  pair <- summary_test_pair()
  expect_identical(
    attr(summary(pair$grouped), "header")[1L],
    "Exp data: 300 records (900 individuals), 10 columns, 5 yr"
  )
  expect_identical(attr(summary(pair$expanded), "header")[1L], "Exp data: 900 records, 9 columns, 5 yr")
  half <- val_data(list(birth = datey::datey(c(1950, 1951)), count = c(0.5, 0.5)), as_at = datey::datey(2020))
  expect_identical(attr(summary(half), "header")[1L], "Val data: 2 records (1 individual), 2 columns")
})

test_that("the counts behind the findings and the charts are those of the rows written out", {
  pair <- summary_test_pair()
  grouped <- data_counts(pair$grouped)
  expanded <- data_counts(pair$expanded)
  for (what in c("records", "birth_day", "birth_year", "joined", "left", "deaths")) {
    expect_equal(grouped[[what]], expanded[[what]], info = what)
  }
  expect_identical(grouped$records, 900)
})

test_that("autoplot() of data with a count is that of the rows written out", {
  pair <- summary_test_pair()
  for (chart in c("exposure", "birth")) {
    grouped <- autoplot(pair$grouped, chart)$panels
    expanded <- autoplot(pair$expanded, chart)$panels
    for (i in seq_along(expanded)) {
      built <- function(panel) lapply(ggplot2::ggplot_build(panel$plot)$data, as.data.frame)
      expect_equal(built(grouped[[i]]), built(expanded[[i]]), info = paste(chart, i))
      expect_identical(grouped[[i]]$results, expanded[[i]]$results)
    }
  }
  expect_identical(autoplot(pair$grouped)$panels[[1L]]$name, "Individuals under observation")
  expect_identical(autoplot(pair$expanded)$panels[[1L]]$name, "Records under observation")
})

test_that("one record of many people born on 1 January is a finding", {
  birth <- rep(datey::mid_day(seq(as.Date("1940-01-01"), as.Date("1943-12-31"), by = "day")), each = 4L)
  first <- datey::start_day(1941L, 1L, 1L)
  as_val <- function(count) {
    val_data(
      list(birth = c(birth, first), count = c(rep(1, length(birth)), count)),
      as_at = datey::datey(2020)
    )
  }
  codes <- function(data) attr(summary(data), "findings")$code
  expect_false("BIRTH-1-JAN" %in% codes(as_val(1)))
  expect_true("BIRTH-1-JAN" %in% codes(as_val(500)))
})

test_that("summary() and autoplot() of data work for counts that are not whole", {
  pair <- summary_test_pair()
  columns <- unclass(pair$expanded)
  attributes(columns) <- list(names = names(pair$expanded))
  scaled <- count_test_exp(c(columns, list(count = rep(2.5, length(columns$birth)))))

  expect_no_warning(by_half <- summary(scaled))
  plain <- summary(pair$expanded)
  expect_equal(by_half$E2R_died$True, 2.5 * plain$E2R_died$True)
  expect_equal(by_half$sex$Valid, 2.5 * plain$sex$Valid)
  expect_equal(by_half$pension$Mean, plain$pension$Mean)
  expect_equal(data_counts(scaled)$birth_day, 2.5 * data_counts(pair$expanded)$birth_day)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_no_warning(print(autoplot(scaled)))
  expect_match(attr(by_half, "header")[1L], "900 records (2,250 individuals)", fixed = TRUE)

  # Rows of 1 and 1.5 are one row of 2.5.
  values <- c(3, 8, 8, 1, 20)
  expect_identical(
    weighted_quartiles(c(values, values), c(rep(1, 5L), rep(1.5, 5L))),
    weighted_quartiles(values, rep(2.5, 5L))
  )
})

test_that("the chances are those of ppois() and pbinom() for whole numbers", {
  count <- 0:40
  expect_identical(chance_poisson(count, 7.3), stats::ppois(count - 1, 7.3, lower.tail = FALSE))
  expect_identical(chance_binomial(count, 30, 0.2), stats::pbinom(count - 1, 30, 0.2, lower.tail = FALSE))
  # Between whole numbers the chance lies between theirs.
  expect_true(chance_poisson(4.5, 7.3) < chance_poisson(4, 7.3))
  expect_true(chance_poisson(4.5, 7.3) > chance_poisson(5, 7.3))
})

test_that("a shortfall of deaths at the end is that of the rows written out", {
  # Nobody dies in the last three months. The counts differ between those who
  # die, those who stay and a group that leaves early, so that both the deaths
  # and the time under observation depend on them.
  set.seed(5)
  month <- rep(1:57, each = 6L)
  dying <- length(month)
  staying <- 2000L
  leaving <- 100L
  n <- dying + staying + leaving
  columns <- list(
    birth = datey::datey(1930 + 20 * runif(n)),
    E2R_start = rep(datey::datey(2015), n),
    E2R_end = c(
      datey::datey(2015 + (month - 0.5) / 12), rep(datey::datey(2020), staying), rep(datey::datey(2018), leaving)
    ),
    E2R_died = rep(c(TRUE, FALSE), c(dying, staying + leaving))
  )
  count <- rep(c(3, 1, 10), c(dying, staying, leaving))
  findings <- function(data) attr(summary(data), "findings")
  grouped <- findings(count_test_exp(c(columns, list(count = count))))
  expect_true("DEATHS-LATE" %in% grouped$code)
  expect_identical(grouped, findings(count_test_exp(written_out(columns, count))))
})
