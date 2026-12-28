# LogMu mortality experience analysis and model fitting
#
# This file is licensed to you under the Apache Licence 2.0.
#
# Copyright (c) Tim Gordon

# Simulated experience against S4PMA projected with CMI_2025.
#
# The CMI workbooks are read from where they are. They are licensed to CMI
# subscribers, so no rate from them is written into this script or printed
# by it.

library(logmu)

repos <- file.path(Sys.getenv("USERPROFILE"), "source", "repos")
s4_path <- file.path(
  repos,
  "TimGord/Personal/Research/Organisations/CMI",
  "CMI WP185 S4 Series mortality rates v01 2024-02-26.xlsx"
)
projection_path <- file.path(repos, "logmu-org/mortality-data/CMI tables", "S4PMA + CMI_2025_M.xlsx")

timed <- function(what, expr) {
  elapsed <- system.time(value <- expr)[["elapsed"]]
  cat(sprintf("[%6.2fs] %s\n", elapsed, what))
  value
}

# ---- read the CMI workbooks ---------------------------------------------------

# One column of the S4 workbook's `q` or `mu` sheet, as a vector named by age.
read_s4 <- function(sheet, table) {
  cells <- suppressMessages(readxl::read_excel(s4_path, sheet = sheet, skip = 4))
  rates <- cells[[table]]
  keep <- !is.na(rates)
  stats::setNames(as.double(rates[keep]), cells[["Age"]][keep])
}

# The projected q of the CMI output, as an age by year matrix. The year of a
# column is the year that starts on its 1 January.
read_projected_q <- function() {
  cells <- suppressMessages(suppressWarnings(readxl::read_excel(
    projection_path,
    sheet = "q_base_proj_calcdate",
    col_names = FALSE,
    skip = 9,
    .name_repair = "minimal"
  )))
  cells <- as.matrix(cells)
  storage.mode(cells) <- "double"
  years <- as.integer(format(as.Date(cells[1L, -1L], origin = "1899-12-30"), "%Y"))
  ages <- as.integer(cells[-1L, 1L])
  q <- cells[-1L, -1L]
  dimnames(q) <- list(ages, years)
  stopifnot(all(diff(ages) == 1L), all(diff(years) == 1L), all(q > 0 & q <= 1))
  q
}

# ---- the library ---------------------------------------------------------------

# A q for the year from 1 January belongs at the middle of that year, and at
# the age half a year on. The q = 1 age at the end of S4PMA is left out: the
# terminal age stands for it.
S4PMA <- function() {
  q <- read_s4("q", "S4PMA")
  q <- q[q < 1]
  base_table(
    x_start = as.integer(names(q)[[1L]]) + 0.5,
    as_at = 2017.5,
    q = unname(q),
    name = "S4PMA"
  )
}

# The projection is the log of the projected q itself. Only its differences
# between years are used, so the base table it was run with drops out.
CMI_2025_M <- function(long_term_rate = 0.015) {
  if (long_term_rate != 0.015) {
    stop("Only the run at a long-term rate of 1.5% is on this machine.", call. = FALSE)
  }
  q <- read_projected_q()
  projection_table_q(
    x_start = as.integer(rownames(q)[[1L]]) + 0.5,
    t_start = as.integer(colnames(q)[[1L]]) + 0.5,
    log_factor = unname(log(q)),
    name = "CMI_2025_M 1.5%"
  )
}

register_lib("base_table", "CMI", S4PMA, "S4PMA, male pensioners by amounts, as at mid-2017")
register_lib("projection_table", "CMI", CMI_2025_M, "CMI_2025 for males, core parameters")
print(list_lib("CMI"))

base <- timed("read S4PMA", lib("CMI::S4PMA"))
projection <- timed("read CMI_2025_M", lib("CMI::CMI_2025_M", long_term_rate = 0.015))
cmi <- timed("base + projection", base + projection)
print(cmi)

# ---- checks against CMI's own numbers ------------------------------------------

cat("\nChecks against CMI's numbers (largest relative difference)\n")

# CMI's mu is at exact age x on 1 July 2017. The check starts at 21 because
# the table has a kink at age 20, where a straight line in log mu between the
# ages either side is 6% out.
cmi_mu <- read_s4("mu", "S4PMA")
ages <- as.integer(names(cmi_mu))
check_ages <- ages >= 21 & ages <= 110
logmu_mu <- exp(log_mu(
  mortality_table(base),
  list(birth = datey::datey(2017.5 - ages[check_ages])),
  datey::datey(2017.5)
))
cat(sprintf(
  "  mu from logmu's q conversion against CMI's mu sheet, ages 21 to 110: %.2e\n",
  max(abs(logmu_mu / cmi_mu[check_ages] - 1))
))

# The projection, as the change in mu since 2017: logmu's mu at each node over
# its mu at the same age in 2017, against the same ratio of -log(1 - q) in the
# CMI output. The ratio takes out the convexity adjustment in the base table,
# which is not part of the projection. What is left is second order: logmu
# scales the q of the adjusted mu and the CMI scales the published q.
cmi_q <- read_projected_q()
node_mu <- function(ages, year) {
  exp(log_mu(cmi, list(birth = datey::datey(year - ages)), datey::datey(year + 0.5)))
}
cmi_m <- function(ages, year) {
  -log1p(-cmi_q[as.character(ages), as.character(year)])
}
for (year in c(2025L, 2040L, 2060L)) {
  for (band in list(c(20L, 59L), c(60L, 100L), c(101L, 118L))) {
    check <- band[[1L]]:band[[2L]]
    ours <- node_mu(check, year) / node_mu(check, 2017L)
    theirs <- cmi_m(check, year) / cmi_m(check, 2017L)
    cat(sprintf(
      "  change in mu from 2017 to %d, ages %d to %d: %.2e\n",
      year, band[[1L]], band[[2L]], max(abs(ours / theirs - 1))
    ))
  }
}

# ---- simulate ------------------------------------------------------------------

# The truth departs from the table in three known ways: 90% of it at age 75,
# a tilt of -1% a year of age, and a winter peak of 10% either way.
months <- (1:12 - 0.5) / 12
winter <- variation_table(
  x_start = 60,
  t_start = 2019 + 1 / 24,
  time_scale = 1 / 12,
  recurring_log_variation = rbind(0.1 * cos(2 * pi * months)),
  name = "winter"
)
true_level <- log(0.9)
true_tilt <- -0.01
departure <- mortality(cmi + true_level + true_tilt * (.x - 75))
truth <- departure + winter

set.seed(20261212)
life_count <- 1000000L
lives <- data.frame(
  birth = datey::datey(2019 - runif(life_count, 60, 90)),
  pension = round(rlnorm(life_count, log(8000), 0.9))
)

data <- timed(
  sprintf("simulate %s lives over 2019 to 2025", format(life_count, big.mark = ",")),
  simulate_exp_data(truth, lives = lives, exp_start = 2019, exp_end = 2025)
)
print(data)

# ---- analyse -------------------------------------------------------------------

cat("\nA/E against the published table\n")
print(timed("aev, lives", aev(data, mortality = cmi, weight = 1, overdispersion = 1)))
print(timed("aev, amounts", aev(data, mortality = cmi, weight = .i$pension, overdispersion = 1)))
print(timed(
  "aev by age band",
  aev(data, mortality = cmi, weight = 1, breakdown = by_age(60, 95, width = 5), overdispersion = 1)
))

cat("\nA/E against the truth\n")
print(timed("aev, truth", aev(data, mortality = truth, weight = 1, overdispersion = 1)))

cat("\nOverdispersion against the truth (1 by construction)\n")
print(timed(
  "measure_overdispersion",
  measure_overdispersion(data, truth, weight = 1, breakdown = by_age(60, 95, width = 1), parameter_count = 0)
))

cat("\nFit: level and tilt on the table (truth: level ", format(true_level, digits = 4),
    ", tilt ", true_tilt, ")\n", sep = "")
with_winter <- cmi + winter
fitted <- timed(
  "fit",
  fit_model(data, model(with_winter, variables(level = 1, tilt = .x - 75)), weight = 1, overdispersion = 1)
)
print(fitted)

cat("\nModel comparison\n")
comparison <- timed(
  "compare_models, four models",
  compare_models(
    data,
    models = list(
      level = model(cmi, variables(level = 1)),
      level_tilt = model(cmi, variables(level = 1, tilt = .x - 75)),
      level_winter = model(with_winter, variables(level = 1)),
      level_tilt_winter = model(with_winter, variables(level = 1, tilt = .x - 75))
    ), weight = 1,
    overdispersion = 1
  )
)
print(comparison)
