# LogMu mortality experience analysis and model fitting
#
# This file is licensed to you under the Apache Licence 2.0.
#
# Copyright (c) Tim Gordon

# ============================================================================
# Charts of an exp_data or a val_data
# ============================================================================
#
# THE RESULT IS NOT A ggplot. Each panel is, but a panel also has a heading with
# a line for each finding, in two colours and wrapped to the width of the page,
# which ggplot2 has no place for. So `autoplot()` returns the panels and their
# headings, and `grid.draw()` lays them out on whatever device is open.
#
# NOTHING IS DRAWN OR MEASURED BY `autoplot()`. Measuring text opens a device if
# there is none, which would leave a stray 'Rplots.pdf' behind.

#' Chart an `exp_data` or a `val_data`
#'
#' @description
#' Charts the data with its [findings][data_findings] marked, so that you can see
#' features that often come from how the data was recorded.
#'
#' There are two charts:
#'
#' - `"exposure"` has the number of individuals under observation through time,
#' and the number that joined, left and died in each month. It needs an
#' `exp_data`.
#' - `"birth"` has the number of births by day of the year and by year.
#'
#' A record with a `count` stands for that many individuals, so the charts are
#' those of the same data with every such record written out `count` times.
#'
#' @details
#' Bars are grey unless they are part of a finding, when they are red and carry
#' its number. A red bar that is too tall for the chart is drawn with a break in
#' it and its count beside it.
#'
#' Under the title of a panel is
#'
#' - a red cross for each finding, with its number, code and a description
#' - a grey dash for any test that had too little data to tell
#' - a green tick if there is neither.
#'
#' Records that start at `exp_start` or end at `exp_end` are not counted as
#' joining or leaving. The first panel is called 'Records under observation'
#' unless the data has a `count` column, when it is 'Individuals under
#' observation'.
#'
#' @param object,x An `exp_data` or a `val_data`, or for `print()` and
#' `grid.draw()` the result of `autoplot()`.
#' @param chart Either `"exposure"` or `"birth"`. The default is `"exposure"` for
#' an `exp_data` and `"birth"` for a `val_data`.
#' @param significance How unlikely a count must be to arise by chance before it
#' is reported as a finding. A single number between 0 and 1. See
#' [data_findings]. Use the same value in `summary()` for the numbers to match.
#' @param recording Passed to [grid::grid.draw()].
#' @param ... For `plot()`, arguments to pass to `autoplot()`. Not used
#' otherwise.
#' @returns `autoplot()` returns a chart, which is drawn when it is printed. It
#' is not a `ggplot` so it cannot be extended with `+`, but it can be saved with
#' [ggplot2::ggsave()] by giving it as `plot`. `plot()`, `print()` and
#' `grid.draw()` draw the chart and return their argument invisibly.
#' @seealso [summary()][summary_of_data] for the findings as text.
#' @examples
#' lives <- data.frame(birth = datey::datey(seq(1930, 1950, length.out = 2000)))
#' data <- simulate_exp_data(
#'   mortality_default(),
#'   lives = lives,
#'   exp_start = datey::datey(2015),
#'   exp_end = datey::datey(2020),
#'   seed = 1
#' )
#'
#' # Suppose that only the year of birth was known for some of them.
#' births <- data$birth
#' births[1:50] <- datey::start_day(datey::to_ymdf(births[1:50])$year, 1, 1)
#' data$birth <- births
#'
#' autoplot(data)
#' autoplot(data, "birth")
#' @name plot_of_data
NULL

finding_palette <- list(
  fail    = "#D7191C",
  pass    = "#1A7F37",
  unknown = "#7A838C",
  bar     = "#A9B0B7",
  line    = "#7A838C"
)

# Sizes in points.
finding_layout <- list(
  margin = 8, title_text = 14, title_height = 34, name_text = 10.5, name_height = 22,
  line_text = 9.5, line_height = 13, line_gap = 4, mark_width = 16, footer_text = 8.5,
  footer_height = 18, gap = 8
)

#' @rdname plot_of_data
#' @export
autoplot.logmu_data <- function(object, chart = NULL, significance = 0.001, ...) {
  if (...length() > 0L) {
    stop("A chart of data takes only `chart` and `significance`.", call. = FALSE)
  }
  significance <- check_significance(significance)
  chart <- check_data_chart(chart, is_exp_data(object))
  if (nrow(object) == 0L) stop("There are no records to chart.", call. = FALSE)

  counts <- data_counts(object)
  results <- data_findings(counts, significance)
  panels <- if (chart == "exposure") exposure_panels(counts, results) else birth_panels(counts, results)
  structure(
    list(
      title = if (chart == "exposure") "Exposure through time" else "Dates of birth",
      panels = panels,
      footer = significance_text(significance)
    ),
    class = "logmu_data_chart"
  )
}

#' @rdname plot_of_data
#' @export
plot.logmu_data <- function(x, ...) {
  print(autoplot(x, ...))
  invisible(x)
}

#' @rdname plot_of_data
#' @export
print.logmu_data_chart <- function(x, ...) {
  grid::grid.newpage()
  grid::grid.draw(x)
  invisible(x)
}

check_data_chart <- function(chart, is_exp) {
  if (is.null(chart)) return(if (is_exp) "exposure" else "birth")
  if (!is_single_valid_text(chart) || !chart %in% c("exposure", "birth")) {
    stop("`chart` must be \"exposure\" or \"birth\".", call. = FALSE)
  }
  if (chart == "exposure" && !is_exp) {
    stop("A `val_data` has no exposure to chart. Use `chart = \"birth\"`.", call. = FALSE)
  }
  chart
}

###### Panels ######

results_for <- function(results, panel) Filter(function(result) result$panel == panel, results)

exposure_panels <- function(counts, results) {
  years <- clicks_to_years(counts$edges)
  middles <- month_middles(years)
  x_scale <- time_scale_x(years)
  bars <- function(what, name) {
    found <- results_for(results, what)
    list(
      name = name, results = found, pass = panel_pass[[what]],
      plot = bar_panel(middles, counts[[what]], found, x_scale, width = 0.75 * diff(years))
    )
  }
  list(
    list(
      name = if (is.null(counts$weight)) "Records under observation" else "Individuals under observation",
      results = list(), pass = NULL, plot = observed_panel(counts, results, x_scale)
    ),
    bars("joined", "Joined in the month"),
    bars("left", "Left in the month"),
    bars("deaths", "Died in the month")
  )
}

birth_panels <- function(counts, results) {
  days <- results_for(results, "birth_day")
  years <- results_for(results, "birth_year")
  year <- counts$first_year + seq_along(counts$birth_year) - 1L
  list(
    list(
      name = "Births by day of the year", results = days, pass = panel_pass$birth_day,
      plot = bar_panel(1:366, counts$birth_day, days, ggplot2::scale_x_continuous(
        breaks = month_first_days, labels = month.abb,
        # Room on the left so that 1 January is not taken for the axis.
        limits = c(-9, 371), expand = ggplot2::expansion(0)
      ), width = 1)
    ),
    list(
      name = "Births by year", results = years, pass = panel_pass$birth_year,
      plot = bar_panel(year, counts$birth_year, years, ggplot2::scale_x_continuous(
        breaks = whole_breaks(range(year)), limits = range(year) + c(-1, 1), expand = ggplot2::expansion(0)
      ), width = 0.8)
    )
  )
}

panel_pass <- list(
  joined = "No unusual months",
  left = "No unusual months",
  deaths = "No shortfall at the end of the period",
  birth_day = "No unusual days",
  birth_year = "No unusual years"
)

whole_breaks <- function(range) {
  breaks <- pretty(range, 7L)
  breaks[breaks == round(breaks) & breaks >= range[1L] & breaks <= range[2L]]
}

# Years, or months where the period is too short to have two years marked.
time_scale_x <- function(years) {
  range <- range(years)
  breaks <- whole_breaks(range)
  labels <- as.character(breaks)
  if (length(breaks) < 2L) {
    starts <- years[-length(years)]
    breaks <- starts[seq(1L, length(starts), by = ceiling(length(starts) / 6))]
    date <- datey::to_ymdf(datey::datey(breaks))
    labels <- paste(month.abb[date$month], date$year)
  }
  ggplot2::scale_x_continuous(
    breaks = breaks, labels = labels, limits = range + c(-0.01, 0.01) * diff(range),
    expand = ggplot2::expansion(0)
  )
}

# One badge for each unbroken run of bars, or just the tallest if they are many.
badge_positions <- function(at, y) {
  run <- cumsum(c(TRUE, diff(at) != 1L))
  if (run[length(run)] > 12L) return(list(x = list(at[which.max(y[at])])))
  list(x = unname(split(at, run)))
}

finding_badges <- function(x, y, number) {
  data <- data.frame(x = x, y = y, number = number)
  list(
    ggplot2::geom_point(
      ggplot2::aes(.data$x, .data$y), data,
      shape = 21, size = 5.2, stroke = 0.6, fill = finding_palette$fail, colour = "white"
    ),
    ggplot2::geom_text(
      ggplot2::aes(.data$x, .data$y, label = .data$number), data,
      size = 3, fontface = "bold", colour = "white"
    )
  )
}

# `top` is the height of the tallest bar, above which nothing is marked.
count_scale_y <- function(top, headroom) {
  breaks <- pretty(c(0, top), 3L)
  breaks <- breaks[breaks == round(breaks) & breaks <= max(1.06, headroom - 0.14) * top]
  ggplot2::scale_y_continuous(
    breaks = breaks, labels = count_text_each(breaks), limits = c(0, headroom * top), expand = ggplot2::expansion(0)
  )
}

bar_panel <- function(x, count, results, x_scale, width) {
  number <- integer(length(count))
  for (result in results) {
    for (i in seq_along(result$at)) number[result$at[[i]]] <- result$number[i]
  }
  marked <- number > 0L
  x_span <- diff(x_scale$limits)
  width <- rep_len(width, length(count))
  # Wide enough to see, however many bars there are.
  wide <- pmax(1.2 * width, 0.009 * x_span)

  # A marked bar is cut short if it would flatten the others.
  others <- count[!marked & count > 0L]
  limit <- if (length(others) > 0L) max(2.6 * stats::median(others), 1.2 * max(others)) else Inf
  cut <- which(marked & count > 1.5 * limit)
  height <- count
  height[cut] <- limit
  top <- max(height, 1)

  bars <- data.frame(x = x, y = height, width = width)
  marked_bars <- data.frame(x = x, y = height, width = wide)[marked, ]
  panel <- ggplot2::ggplot() +
    ggplot2::geom_rect(
      ggplot2::aes(xmin = .data$x - .data$width / 2, xmax = .data$x + .data$width / 2, ymin = 0, ymax = .data$y),
      bars[!marked, ], fill = finding_palette$bar
    ) +
    ggplot2::geom_rect(
      ggplot2::aes(xmin = .data$x - .data$width / 2, xmax = .data$x + .data$width / 2, ymin = 0, ymax = .data$y),
      marked_bars, fill = finding_palette$fail
    )

  if (length(cut) > 0L) {
    # A white slash across the bar, a little wider than it so that none shows.
    reach <- 0.5 * wide[cut] + 0.001 * x_span
    slash <- data.frame(
      bar = rep(cut, each = 4L),
      x = rep(x[cut], each = 4L) + rep(reach, each = 4L) * c(-1, 1, 1, -1),
      y = top * (0.8 + c(-0.035, 0.035, 0.1, 0.03))
    )
    on_left <- x[cut] > x_scale$limits[1L] + 0.9 * x_span
    gap <- 0.5 * wide[cut] + 0.005 * x_span
    label <- data.frame(
      x = x[cut] + ifelse(on_left, -gap, gap), y = top,
      label = count_text_each(count[cut]), hjust = ifelse(on_left, 1, 0)
    )
    panel <- panel +
      ggplot2::geom_polygon(
        ggplot2::aes(.data$x, .data$y, group = .data$bar), slash, fill = aev_palette$plot_background
      ) +
      ggplot2::geom_text(
        ggplot2::aes(.data$x, .data$y, label = .data$label, hjust = .data$hjust), label,
        vjust = 1, size = 3.6, fontface = "bold", colour = aev_palette$title_text
      )
  }

  for (result in results) {
    for (i in seq_along(result$at)) {
      for (run in badge_positions(result$at[[i]], height)$x) {
        panel <- panel + finding_badges(mean(x[run]), max(height[run]) + 0.13 * top, result$number[i])
      }
    }
  }
  panel + x_scale +
    count_scale_y(top, if (any(marked)) 1.24 else 1.06) +
    theme_data_panel()
}

observed_panel <- function(counts, results, x_scale) {
  at <- sort(unique(c(
    seq(counts$period_start, counts$period_end, length.out = 1000L), counts$edges
  )))
  # The number of individuals whose `when` is at or before each `t`.
  reached <- function(t, when) {
    if (is.null(counts$weight)) return(findInterval(t, sort(when)))
    order <- order(when)
    c(0, cumsum(counts$weight[order]))[findInterval(t, when[order]) + 1L]
  }
  observed <- function(t) reached(t, counts$from) - reached(t, counts$to)
  # Nobody is under observation at the very end, so the line stops just short.
  at <- at[at < counts$period_end]
  line <- data.frame(x = clicks_to_years(at), y = observed(at))
  top <- max(line$y, 1)

  panel <- ggplot2::ggplot(line, ggplot2::aes(.data$x, .data$y)) +
    ggplot2::geom_step(colour = finding_palette$line, linewidth = 0.7)
  spikes <- c(results_for(results, "joined"), results_for(results, "left"))
  marked <- FALSE
  for (result in spikes) {
    for (i in seq_along(result$at)) {
      for (run in badge_positions(result$at[[i]], counts[[result$panel]])$x) {
        # From the last point before the months to the one that ends them.
        first <- max(1L, findInterval(counts$edges[run[1L]], at, left.open = TRUE))
        last <- findInterval(counts$edges[run[length(run)] + 1L], at)
        part <- main_change(line[first:last, ])
        panel <- panel +
          ggplot2::geom_step(data = part, colour = finding_palette$fail, linewidth = 1.6) +
          finding_badges(mean(range(part$x)), max(part$y) + 0.13 * top, result$number[i])
        marked <- TRUE
      }
    }
  }
  panel + x_scale + count_scale_y(top, if (marked) 1.24 else 1.06) + theme_data_panel()
}

# The stretch of the line that has the middle 80% of the change from one end to
# the other, so that a step in a single day is marked as a step and not a month.
main_change <- function(line) {
  change <- (line$y - line$y[1L]) / (line$y[nrow(line)] - line$y[1L])
  if (!all(is.finite(change))) return(line)
  reached <- which(change >= 0.9)[1L]
  left <- max(which(change[seq_len(reached)] <= 0.1))
  line[left:reached, ]
}

count_text_each <- function(x) vapply(x, count_text, "")

theme_data_panel <- function() {
  ggplot2::theme_minimal(base_size = 10) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major.x = ggplot2::element_blank(),
      panel.grid.major.y = ggplot2::element_line(colour = aev_palette$grid_line, linewidth = 0.25),
      axis.line.x = ggplot2::element_line(colour = aev_palette$axis_line, linewidth = 0.3),
      axis.text = ggplot2::element_text(colour = aev_palette$axis_scale_text),
      axis.title = ggplot2::element_blank(),
      plot.margin = ggplot2::margin(2, 14, 2, finding_layout$margin)
    )
}

###### Drawing ######

# The lines under the name of a panel: what mark, what is in bold and the rest.
panel_lines <- function(panel) {
  lines <- list()
  for (result in panel$results) {
    for (i in seq_along(result$at)) {
      lines[[length(lines) + 1L]] <- list(
        mark = "fail", lead = paste(result$number[i], result$code), text = result$text[i]
      )
    }
  }
  unknown <- findings_unknown(panel$results)
  for (reason in unique(unknown)) {
    lines[[length(lines) + 1L]] <- list(
      mark = "unknown", lead = paste(names(unknown)[unknown == reason], collapse = ", "), text = reason
    )
  }
  if (length(lines) == 0L && !is.null(panel$pass)) lines <- list(list(mark = "pass", lead = "", text = panel$pass))
  lines
}

in_points <- function(x) grid::unit(x, "pt")

drawn_width <- function(text, ...) {
  grid::convertWidth(
    grid::grobWidth(grid::textGrob(text, gp = grid::gpar(fontsize = finding_layout$line_text, ...))),
    "pt", valueOnly = TRUE
  )
}

# Breaks the text to fit `width` points, the first line being shorter by the lead.
wrap_panel_line <- function(line, width) {
  line$lead_width <- if (nzchar(line$lead)) drawn_width(line$lead, fontface = "bold") + 8 else 0
  words <- aev_words(line$text)
  available <- width - line$lead_width
  fits <- 0L
  while (fits < length(words) && drawn_width(paste(words[seq_len(fits + 1L)], collapse = " ")) <= available) {
    fits <- fits + 1L
  }
  rest <- words[-seq_len(fits)]
  if (fits == 0L) rest <- words
  line$rows <- c(
    paste(words[seq_len(fits)], collapse = " "),
    if (length(rest) > 0L) aev_pack(rest, width, drawn_width)
  )
  line
}

# Drawn as lines and not as characters, which many fonts do not have.
draw_mark <- function(mark, y) {
  stroke <- function(x, up) {
    grid::grid.lines(
      in_points(finding_layout$margin + x), y + in_points(up),
      gp = grid::gpar(col = finding_palette[[mark]], lwd = 2.6, lineend = "round", linejoin = "round")
    )
  }
  switch(mark,
    pass = stroke(c(0, 3, 9), c(0, -3.5, 4)),
    fail = {
      stroke(c(0, 8), c(-4, 4))
      stroke(c(0, 8), c(4, -4))
    },
    unknown = stroke(c(0, 8), c(0, 0))
  )
}

draw_heading <- function(name, lines) {
  size <- finding_layout
  put <- function(text, x, y, colour = aev_palette$title_text, ...) {
    grid::grid.text(text, in_points(x), y, just = c("left", "centre"), gp = grid::gpar(col = colour, ...))
  }
  below <- function(distance) grid::unit(1, "npc") - in_points(distance)
  put(name, size$margin, below(size$name_height / 2), fontsize = size$name_text, fontface = "bold")
  down <- size$name_height + size$line_height / 2
  left <- size$margin + size$mark_width
  for (line in lines) {
    draw_mark(line$mark, below(down))
    if (nzchar(line$lead)) {
      put(line$lead, left, below(down), finding_palette[[line$mark]], fontsize = size$line_text, fontface = "bold")
    }
    for (i in seq_along(line$rows)) {
      put(line$rows[i], left + if (i == 1L) line$lead_width else 0, below(down), fontsize = size$line_text)
      down <- down + size$line_height
    }
    down <- down + size$line_gap
  }
}

#' @rdname plot_of_data
#' @exportS3Method grid::grid.draw
grid.draw.logmu_data_chart <- function(x, recording = TRUE) {
  size <- finding_layout
  width <- grid::convertWidth(grid::unit(1, "npc"), "pt", valueOnly = TRUE) - 2 * size$margin - size$mark_width
  lines <- lapply(x$panels, function(panel) lapply(panel_lines(panel), wrap_panel_line, width))
  heading_heights <- vapply(lines, function(of_panel) {
    size$name_height + sum(vapply(of_panel, function(line) length(line$rows) * size$line_height + size$line_gap, 0))
  }, 0)

  # One left edge for all the panels, however wide their labels.
  grobs <- lapply(x$panels, function(panel) ggplot2::ggplotGrob(panel$plot))
  widths <- do.call(grid::unit.pmax, lapply(grobs, `[[`, "widths"))

  count <- length(grobs)
  heights <- do.call(grid::unit.c, c(
    list(in_points(size$title_height)),
    unlist(lapply(heading_heights, function(height) {
      list(in_points(height), grid::unit(1, "null"), in_points(size$gap))
    }), recursive = FALSE),
    list(in_points(size$footer_height))
  ))
  in_row <- function(row, draw) {
    grid::pushViewport(grid::viewport(layout.pos.row = row))
    draw()
    grid::popViewport()
  }

  grid::pushViewport(grid::viewport(layout = grid::grid.layout(3L * count + 2L, 1L, heights = heights)))
  grid::grid.rect(gp = grid::gpar(fill = aev_palette$plot_background, col = NA))
  in_row(1L, function() {
    grid::grid.text(x$title, in_points(size$margin), 0.5, just = "left",
                    gp = grid::gpar(fontsize = size$title_text, col = aev_palette$title_text))
  })
  for (i in seq_len(count)) {
    grobs[[i]]$widths <- widths
    in_row(3L * i - 1L, function() draw_heading(x$panels[[i]]$name, lines[[i]]))
    in_row(3L * i, function() grid::grid.draw(grobs[[i]], recording = recording))
  }
  in_row(3L * count + 2L, function() {
    grid::grid.text(x$footer, in_points(size$margin), 0.5, just = "left",
                    gp = grid::gpar(fontsize = size$footer_text, col = aev_palette$axis_scale_text))
  })
  grid::popViewport()
  invisible(x)
}
