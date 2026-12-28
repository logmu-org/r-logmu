# LogMu mortality experience analysis and model fitting
#
# This file is licensed to you under the Apache Licence 2.0.
#
# Copyright (c) Tim Gordon

# A/E charts from the simulated experience of `cmi_simulation.R`.
#
# Run with the number of lives and the width of the age bands, e.g.
#
#     Rscript scripts/cmi_charts.R 100000 5
#
# The charts are written to `cmi_charts` in the temporary directory, whose
# path is printed at the end.

arguments <- commandArgs(trailingOnly = TRUE)
chart_life_count <- if (length(arguments) >= 1L) as.integer(arguments[[1L]]) else 1000000L
band_years <- if (length(arguments) >= 2L) as.integer(arguments[[2L]]) else 2L

simulation_path <- file.path(
  Sys.getenv("USERPROFILE"),
  "source/repos/logmu-org/r-logmu/scripts/cmi_simulation.R"
)

# The simulation script, with the number of lives replaced.
lines <- readLines(simulation_path)
is_life_count <- startsWith(lines, "life_count <- ")
stopifnot(sum(is_life_count) == 1L)
lines[is_life_count] <- sprintf("life_count <- %dL", chart_life_count)
sink(tempfile())
eval(parse(text = lines), envir = globalenv())
sink()

# One level above the session's own temporary folder, which R deletes on exit.
out <- file.path(dirname(tempdir()), "cmi_charts")
dir.create(out, showWarnings = FALSE)

chart <- function(file, aev, ...) {
  png(file.path(out, file), width = 9, height = 5.5, units = "in", res = 110)
  on.exit(dev.off())
  plot(aev, ...)
}

by_age <- by_age(60, 60 + band_years * ((95 - 60) %/% band_years), width = band_years)
described <- sprintf(
  "%s simulated lives, 2019 to 2025, %s deaths",
  format(chart_life_count, big.mark = ","),
  format(sum(data$E2R_died), big.mark = ",")
)
table_name <- "S4PMA + CMI_2025_M 1.5%"
fitted_mortality <- fitted$mortality

chart(
  "1_table_lives.png",
  aev(data, mortality = cmi, weight = 1, breakdown = by_age, overdispersion = 1),
  title = paste0("A/E by age against ", table_name, ", lives"),
  subtitle = described
)
chart(
  "2_table_amounts.png",
  aev(data, mortality = cmi, weight = .i$pension, breakdown = by_age, overdispersion = 1),
  title = paste0("A/E by age against ", table_name, ", amounts"),
  subtitle = described
)
chart(
  "3_fitted_lives.png",
  aev(data, mortality = fitted_mortality, weight = 1, breakdown = by_age, overdispersion = 1),
  title = "A/E by age against the fitted model (level, tilt, winter)",
  subtitle = described
)
chart(
  "4_truth_lives.png",
  aev(data, mortality = truth, weight = 1, breakdown = by_age, overdispersion = 1),
  title = "A/E by age against the mortality the data was simulated from",
  subtitle = described
)

cat("Charts written to ", normalizePath(out, winslash = "/"), "\n", sep = "")
