# LogMu mortality experience analysis and model fitting
#
# This file is licensed to you under the Apache Licence 2.0.
#
# Copyright (c) Tim Gordon

# cluster_categories -- the best clustering of the values of a category
#
# THE METHOD IS THE ONE IN `theory/static/clustering.md` OF logmu-docs, and the
# search below is a port of the C# in its Appendix A, function for function:
#
#   clustering_tau_squared()     TauSquared
#   clustering_deviation()       SmoothedDeviation
#   clustering_partition()       Partition
#   clustering_order_penalty()   OrderPenalty
#   clustering_search()          CreateClusters
#
# EVERYTHING HERE WORKS ON A, E AND V ALONE, where V includes the
# overdispersion. That is what makes it right for any weight: the weight
# reaches the method only through `V/E`, which is the weight of a typical
# death, and nothing below assumes that it is lives or an amount.
#
# PLAIN R, DELIBERATELY. The engine does the one pass over the data, an A/E
# broken down by category. What follows is quadratic in the number of
# categories, which is tens or a few hundred.

clustering_class <- "clustering"

# The search is repeated with its penalty multiplied by this each time, for
# unordered categories only. See `clustering_search()`.
clustering_search_penalty_step <- 1.5
clustering_max_searches <- 64L

# ---- the search --------------------------------------------------------------

# `x log(x / y)`, which is zero for no deaths: a cluster with no deaths is
# permitted and adds nothing to the log-likelihood.
clustering_log_likelihood <- function(A, E) {
  out <- numeric(length(A))
  some <- A > 0
  out[some] <- A[some] * log(A[some] / E[some])
  out
}

# The variance of relative mortality between groups, by moments.
#
# NaN WHEN IT CANNOT BE ESTIMATED, which is fewer than two groups, no deaths, or
# arithmetic that did not stay finite. Zero when the estimate floored, meaning
# the data shows no more spread than chance gives. Positive and finite
# otherwise.
clustering_tau_squared <- function(A, E, V) {
  count <- length(A)
  total_A <- sum(A)
  total_E <- sum(E)
  total_V <- sum(V)
  if (count < 2L || !(total_A > 0)) return(NaN)

  total_A_over_E <- total_A / total_E
  share <- E / total_E
  sum_share_squared <- sum(share * share)

  precision <- total_A_over_E * E * (E / V)
  excess <- A - total_A_over_E * E
  dispersion <- sum(excess * (excess / (total_A_over_E * V)))

  # Every term is non-negative, so the denominator cannot cancel.
  denominator <- sum(precision * ((1 - share) * (1 - share) +
                                    pmax(0, sum_share_squared - share * share)))

  total_variance <- total_V / total_E / (total_A_over_E * total_E)
  numerator <- dispersion - (count - 2 + total_variance * sum(precision))

  if (!is.finite(numerator) || !is.finite(denominator) || !(denominator > 0)) return(NaN)
  if (numerator <= 0) return(0)

  tau_squared <- numerator / denominator
  if (is.infinite(tau_squared)) NaN else tau_squared
}

# The smoothed relative mortality of each group less 1, i.e. `omega (x - 1)`,
# which is what unordered groups are sorted by. Working with the difference
# from 1 keeps the ordering exact when tau is small.
clustering_deviation <- function(A, E, V, tau_squared) {
  total_A_over_E <- sum(A) / sum(E)
  sigma_squared <- V / E / (total_A_over_E * E)
  omega <- tau_squared / (tau_squared + sigma_squared)
  omega * (A / (total_A_over_E * E) - 1)
}

# Optimal partitioning. `starts[i]` is where the last cluster of the best
# clustering of groups 1 to i starts.
#
# WHERE CLUSTERINGS TIE, THE ONE WHOSE LATER CLUSTERS ARE LONGER WINS, which is
# the earliest start among the equal scores.
clustering_partition <- function(A, E, V, penalty_multiplier) {
  count <- length(A)
  optimums <- numeric(count)
  starts <- integer(count)

  for (i in seq_len(count)) {
    # The candidate last clusters, from the shortest: groups j to i, for j
    # running down from i to 1.
    back <- i:1L
    cluster_A <- cumsum(A[back])
    cluster_E <- cumsum(E[back])
    cluster_V <- cumsum(V[back])

    before <- c(0, optimums)[back]
    score <- before + clustering_log_likelihood(cluster_A, cluster_E) -
      penalty_multiplier * (cluster_V / cluster_E)

    # A NaN score is never chosen.
    usable <- !is.na(score)
    if (any(usable)) {
      best <- max(score[usable])
      optimums[[i]] <- best
      starts[[i]] <- back[[max(which(usable & score == best))]]
    } else {
      optimums[[i]] <- -Inf
      starts[[i]] <- i
    }
  }

  starts
}

# The first group of each cluster, in order, read back from `starts`.
clustering_first_groups <- function(starts) {
  firsts <- integer(0L)
  end <- length(starts)
  while (end > 0L) {
    start <- starts[[end]]
    firsts <- c(start, firsts)
    end <- start - 1L
  }
  firsts
}

# Which cluster each group is in, from the first group of each cluster.
clustering_membership <- function(firsts, count) {
  membership <- integer(count)
  membership[firsts] <- 1L
  cumsum(membership)
}

clustering_sums <- function(A, E, V, membership) {
  clusters <- seq_len(max(membership))
  total <- function(values) {
    vapply(clusters, function(cluster) sum(values[membership == cluster]), numeric(1L))
  }
  list(A = total(A), E = total(E), V = total(V))
}

# The rate of each cluster for the purposes of the ordering penalty, where a
# cluster is treated as having at least one death of typical weight, `V/E`, so
# that a cluster with no deaths has a finite step to its neighbour.
clustering_floored_rates <- function(sums) pmax(sums$A, sums$V / sums$E) / sums$E

# The extra penalty for an order taken from the same data, for groups in the
# order used and the cluster of each.
#
# A GROUP CHANGES CLUSTER WHEN ITS OWN A/E CROSSES THE POINT AT WHICH THE TWO
# CLUSTER RATES FIT IT EQUALLY WELL, which is the logarithmic mean of the two
# rates and does not depend on the group. The penalty is the covariance of the
# group's deaths with the log rate it is given: the step in log rate, times the
# variance of its deaths, times the density of its A/E at the crossing point.
# Only the groups of the two clusters either side of a boundary are charged
# for it.
#
# EACH GROUP IS PLACED RELATIVE TO ITS OWN CLUSTER. Its true mortality is
# taken to be the cluster's rate, smoothed towards its own A/E by the spread of
# true mortality within the cluster, which is the same moment estimate as tau
# squared applied to the cluster alone. Where a cluster shows no more spread
# than chance, its groups sit at the cluster's rate and the density is that of
# sampling error alone, so well separated clusters earn almost nothing.
clustering_order_penalty <- function(A, E, V, membership) {
  cluster_count <- max(membership)
  if (cluster_count < 2L) return(0)

  rates <- clustering_floored_rates(clustering_sums(A, E, V, membership))
  within_tau_squared <- vapply(seq_len(cluster_count), function(cluster) {
    members <- membership == cluster
    tau_squared <- clustering_tau_squared(A[members], E[members], V[members])
    if (isTRUE(tau_squared > 0)) tau_squared else 0
  }, numeric(1L))

  # Everything is relative to the group's own cluster rate: `x` is A/E over
  # that rate, and `crossing` is the crossing point over that rate.
  one_side <- function(cluster, crossing) {
    members <- membership == cluster
    rate <- rates[[cluster]]
    sigma_squared <- V[members] / E[members] / (rate * E[members])
    omega <- within_tau_squared[[cluster]] / (within_tau_squared[[cluster]] + sigma_squared)
    centre <- 1 + omega * (A[members] / (rate * E[members]) - 1)
    predictive_sd <- sqrt(sigma_squared * (1 + omega))
    sum(V[members] / E[members] / predictive_sd *
          stats::dnorm((crossing / rate - centre) / predictive_sd))
  }

  penalty <- 0
  for (cluster in seq_len(cluster_count - 1L)) {
    lower <- rates[[cluster]]
    upper <- rates[[cluster + 1L]]
    # Clusters are in order of smoothed mortality, which can differ from the
    # order of their rates. There is then no step to charge for.
    if (!(upper > lower)) next
    step <- log(upper / lower)
    crossing <- (upper - lower) / step
    penalty <- penalty + step * (one_side(cluster, crossing) + one_side(cluster + 1L, crossing))
  }
  penalty
}

# The best clustering of groups that all have exposure.
#
# `ordered = TRUE` clusters runs of adjacent groups in the order given.
#
# `ordered = FALSE` first sorts the groups by smoothed mortality, lightest
# first. The penalty is then one typical weight for each cluster plus the
# ordering penalty, which stands in place of the three for each boundary that
# ordered groups are charged: both are the price of a group landing on the
# wrong side, and charging both would count it twice. The ordering penalty
# depends on the whole clustering and so cannot be part of the search. Instead
# the search is repeated with a penalty for each cluster of 1, 1.5, 1.5 squared
# and so on times the typical weight, until it returns a single cluster, and
# the result with the best fully penalised log-likelihood is kept. If the data
# gives no ordering then the answer is the single cluster.
#
# Returns `order`, the groups in the order used; `membership`, the cluster of
# each of those; `tau_squared`; and `order_penalty`.
clustering_search <- function(A, E, V, ordered, penalty_multiplier) {
  count <- length(A)

  if (ordered) {
    firsts <- clustering_first_groups(clustering_partition(A, E, V, 4 * penalty_multiplier))
    return(list(order = seq_len(count),
                membership = clustering_membership(firsts, count),
                tau_squared = NA_real_,
                deviation = NULL,
                order_penalty = 0))
  }

  tau_squared <- clustering_tau_squared(A, E, V)
  single <- list(order = seq_len(count),
                 membership = rep(1L, count),
                 tau_squared = tau_squared,
                 deviation = NULL,
                 order_penalty = 0)
  if (!isTRUE(tau_squared > 0)) return(single)

  deviation <- clustering_deviation(A, E, V, tau_squared)
  order <- order(deviation)
  A <- A[order]
  E <- E[order]
  V <- V[order]

  score_of <- function(firsts) {
    membership <- clustering_membership(firsts, count)
    sums <- clustering_sums(A, E, V, membership)
    order_penalty <- clustering_order_penalty(A, E, V, membership)
    list(score = sum(clustering_log_likelihood(sums$A, sums$E)) -
           penalty_multiplier * (sum(sums$V / sums$E) + order_penalty),
         order_penalty = order_penalty)
  }

  best_firsts <- 1L
  best <- score_of(best_firsts)

  search_multiplier <- penalty_multiplier
  for (search in seq_len(clustering_max_searches)) {
    firsts <- clustering_first_groups(clustering_partition(A, E, V, search_multiplier))
    if (length(firsts) == 1L) break

    # A NaN score fails this test and so is never chosen.
    candidate <- score_of(firsts)
    if (isTRUE(candidate$score > best$score)) {
      best <- candidate
      best_firsts <- firsts
    }
    search_multiplier <- search_multiplier * clustering_search_penalty_step
  }

  list(order = order,
       membership = clustering_membership(best_firsts, count),
       tau_squared = tau_squared,
       deviation = deviation[order],
       order_penalty = best$order_penalty)
}

# ---- categories with no exposure ---------------------------------------------

# Where each run of categories with no exposure goes.
#
# `exposed` says which positions have exposure, in the order used, and
# `typical_weight` is `V/E` there. A RUN MOVES AS ONE BLOCK and joins the
# neighbour with the higher typical weight. A tie goes to the neighbour below.
# A run at either end has one neighbour and joins it.
#
# Returns, for every position, the position of the exposed category it goes
# with, which is itself where it has exposure.
clustering_join_empty <- function(exposed, typical_weight) {
  count <- length(exposed)
  joins <- seq_len(count)
  at <- 1L
  while (at <= count) {
    if (exposed[[at]]) {
      at <- at + 1L
      next
    }
    last <- at
    while (last < count && !exposed[[last + 1L]]) last <- last + 1L

    below <- if (at > 1L) at - 1L else NA_integer_
    above <- if (last < count) last + 1L else NA_integer_
    joins[at:last] <- if (is.na(below)) {
      above
    } else if (is.na(above)) {
      below
    } else if (typical_weight[[above]] > typical_weight[[below]]) {
      above
    } else {
      below
    }
    at <- last + 1L
  }
  joins
}

# The whole method on the A, E and V of every category, in the source order.
#
# CATEGORIES WITH NO EXPOSURE TAKE NO PART IN THE SEARCH, since they carry no
# information. For ordered categories they stay where they are. For unordered
# ones they sit at the overall level of mortality, a smoothed deviation of
# zero, between the categories lighter than that and the rest. Either way each
# run then joins a neighbour by the rule in `clustering_join_empty()`. They are
# not counted in the estimate of tau squared.
#
# Returns `order`, the categories in the order used; `membership`, the cluster
# of each of those; `tau_squared`; and `order_penalty`.
cluster_aev <- function(A, E, V, ordered, penalty_multiplier) {
  exposed <- E > 0
  at <- which(exposed)
  found <- clustering_search(A[at], E[at], V[at], ordered, penalty_multiplier)

  empty <- which(!exposed)
  if (length(empty) == 0L) {
    return(list(order = at[found$order], membership = found$membership,
                tau_squared = found$tau_squared, order_penalty = found$order_penalty))
  }

  if (ordered) {
    order <- seq_along(A)
    membership_of_exposed <- integer(length(A))
    membership_of_exposed[at] <- found$membership
  } else {
    sorted <- at[found$order]
    # With no ordering from the data everything is one cluster, and the place of
    # the block does not matter.
    lighter <- if (is.null(found$deviation)) length(sorted) else sum(found$deviation < 0)
    order <- c(utils::head(sorted, lighter), empty, utils::tail(sorted, length(sorted) - lighter))
    membership_of_exposed <- integer(length(A))
    membership_of_exposed[sorted] <- found$membership
  }

  typical_weight <- ifelse(exposed, V / E, 0)[order]
  joins <- clustering_join_empty(exposed[order], typical_weight)

  list(order = order,
       membership = membership_of_exposed[order][joins],
       tau_squared = found$tau_squared,
       order_penalty = found$order_penalty)
}

# ---- the user's function -----------------------------------------------------

#' Cluster the values of a category
#'
#' @description
#' `cluster_categories()` finds the grouping of a category's values that best
#' describes the experience, allowing for the grouping having been chosen from
#' that experience. A typical use is to reduce sixty postcode-based
#' socio-economic types to the handful that the data can tell apart.
#'
#' Each cluster is given its own flat scaling of `mortality`. The clustering
#' chosen is the one with the highest penalised log-likelihood, where the
#' penalty is far heavier than that of a fit, because the clusters were
#' searched for.
#'
#' The result holds a [category_map()] from the original values to the
#' clusters, for use in a model, and the penalty that the search has earned,
#' for [add_penalty()] to carry to a fit on the same data.
#'
#' @section Ordered and unordered:
#' `ordered` must be given, because the same category may have a meaningful
#' order in one analysis and none in another.
#'
#' `ordered = TRUE` keeps the order declared by the [category_domain()] and
#' clusters runs of adjacent values only. It is an error if the domain declares
#' no order.
#'
#' `ordered = FALSE` ignores any declared order. The values are sorted by their
#' own mortality, smoothed towards the overall level so that a value with
#' little data is not placed by chance alone, and runs of that order are
#' clustered. Taking the order from the same data earns a further penalty,
#' which is included.
#'
#' @section Weight and overdispersion:
#' Both are required, as for [aev()], and for the same reason. The method uses
#' the weighted A, E and V of each value and nothing else, so any weight may be
#' used. Penalties are in units of `V / E`, the weight of a typical death times
#' the overdispersion. With `ordered = TRUE` each cluster costs
#' `4 * penalty_multiplier * V / E`: one for its level and three for the search
#' for its boundary. With `ordered = FALSE` each cluster costs
#' `penalty_multiplier * V / E` and the ordering penalty, also multiplied by
#' `penalty_multiplier`, takes the place of the three.
#'
#' @section Values with no data:
#' A value of the domain with no exposure is still given a cluster, since it
#' may occur in other data. It joins the neighbouring value with the higher
#' `V / E`, and the one below where they are equal. With `ordered = FALSE` it
#' is first placed at the overall level of mortality.
#'
#' A record whose category is invalid is left out, and the map sends an
#' invalid category to an invalid cluster.
#'
#' @section What is reported:
#' `L`, `p` and `L_P` are the log-likelihood, penalty and penalised
#' log-likelihood **relative to a single cluster**, in the units of a fit, i.e.
#' divided by the overdispersion and by `Z`. All three are zero for a single
#' cluster, so a positive `L_P` says that the clustering beat no clustering.
#' They are not comparable with the `L`, `p` and `L_P` of a fit.
#'
#' `additional_penalty` is the part of the penalty that a later fit does not
#' count for itself. It is not zero for a single cluster, because the search
#' took place whatever it found.
#'
#' @param categorical The category to cluster: a pronoun expression such as
#'   `.i$type`, or a [category()]. It must not depend on time `.t`, and its
#'   values must belong to a [category_domain()].
#' @param ordered `TRUE` to cluster adjacent values in the domain's order, or
#'   `FALSE` to take the order from the data. Required.
#' @param exp_data Experience data, as created by [exp_data()].
#' @param mortality The mortality that is scaled within each cluster, as for
#'   [aev()].
#' @param weight,overdispersion,include,settings,time_scale,time_scale_override,threads
#'   As for [aev()].
#' @param penalty_multiplier A positive number multiplying the whole penalty.
#'   Larger values give fewer clusters.
#' @param x An object.
#' @param ... Unused.
#' @returns
#' `cluster_categories()` returns a `clustering`, a list with these elements.
#'
#' * `map` -- a [category_map()] from the category's domain to the clusters.
#' * `clusters` -- an `aev` with one record for each cluster.
#' * `categories` -- an `aev` with one record for each value, in the order
#'   used, with [group_names()] giving the cluster of each.
#' * `ordered`, `penalty_multiplier`, `overdispersion` -- as given.
#' * `tau_squared` -- the estimated variance of relative mortality between
#'   values. `NA` when `ordered = TRUE`, `NaN` if it could not be estimated and
#'   zero if the data shows no more spread than chance.
#' * `Z`, `L`, `p`, `L_P`, `additional_penalty` -- see *What is reported*.
#' * `labels` -- text describing the call, for printing.
#'
#' `is_clustering()` returns a scalar `logical`.
#'
#' `print()` returns `x`, invisibly.
#' @examples
#' set.seed(1)
#' regions <- category_domain(labels = c("north", "east", "south", "west"))
#' reference <- mortality_gompertz(slope_t = 0)
#' data <- simulate_exp_data(
#'   reference,
#'   lives = list(
#'     birth = datey::datey(1940 + 20 * stats::runif(2000)),
#'     region = encode(sample(c("north", "east", "south", "west"), 2000, TRUE), regions)
#'   ),
#'   exp_start = datey::datey(2015),
#'   exp_end = datey::datey(2020)
#' )
#'
#' found <- cluster_categories(
#'   .i$region, ordered = FALSE, data,
#'   mortality = reference, weight = 1, overdispersion = 1
#' )
#' found
#'
#' # One model term for each cluster, with the search's penalty carried along.
#' to_cluster <- found$map
#' clustered <- model(reference, variables(by_category(to_cluster(.i$region))))
#' add_penalty(clustered, found)
#' @export
cluster_categories <- function(categorical,
                               ordered,
                               exp_data,
                               mortality,
                               weight,
                               overdispersion,
                               include = NULL,
                               penalty_multiplier = 1,
                               settings = NULL,
                               time_scale = NULL,
                               time_scale_override = NULL,
                               threads = cpp_veil_default_threads()) {

  if (missing(categorical)) stop("`categorical` is required.", call. = FALSE)
  if (missing(ordered)) {
    stop("`ordered` is required and has no default. Give `ordered = TRUE` to keep the ",
         "order of the categories, or `ordered = FALSE` to take it from the data.",
         call. = FALSE)
  }
  if (!is_single_valid_logical(ordered)) {
    stop("`ordered` must be `TRUE` or `FALSE`.", call. = FALSE)
  }
  if (missing(exp_data)) stop("`exp_data` is required.", call. = FALSE)
  ensure_is_exp_data(exp_data)
  if (missing(mortality)) stop("`mortality` is required.", call. = FALSE)
  ensure_weight_and_overdispersion(missing(weight), missing(overdispersion))
  if (!is_single_pure_finite_numeric(penalty_multiplier) || penalty_multiplier <= 0) {
    stop("`penalty_multiplier` must be a single positive number.", call. = FALSE)
  }

  resolved <- resolve_settings(settings, overdispersion, time_scale, time_scale_override)

  # CAPTURED FROM THE CALLER'S FRAME, as `aev()` does it.
  caller <- parent.frame()
  categorical_expr <- substitute(categorical)
  categorical_ast <- it_capture(categorical_expr, caller)
  if (it_uses_t(categorical_ast)) {
    stop("`categorical` must not depend on time `.t`.", call. = FALSE)
  }
  mortality_expr <- substitute(mortality)
  mortality_ast <- it_capture(mortality_expr, caller)
  weight_ast <- required_weight_ast(substitute(weight), caller)

  source <- clustering_source_domain(categorical_ast, exp_data)
  if (ordered && !is_ordered_domain(source)) {
    stop("`ordered = TRUE` needs the categories to have an order, and this domain ",
         "declares none. Give the domain its `sorted_codes`, or use `ordered = FALSE`.",
         call. = FALSE)
  }

  # ONE PASS OVER THE DATA: an A/E broken down by category, in code order. A
  # record with an invalid category is in no element and so is left out.
  codes <- seq_len(source$size)
  text <- category_text(source, codes)
  breakdown <- new_includes(lapply(text, function(value) {
    new_indicator(category_ast(categorical_ast, value), "category", value)
  }))

  resolved <- refine_step(resolved, mortality_ast, weight_ast)
  plan <- aev_plan(mortality_ast, weight_ast, NULL, NULL, include, breakdown,
                   resolved$overdispersion)
  run <- cpp_veil_run(plan$specs, exp_data_columns(exp_data), resolved$time_scale_clicks,
                      FALSE, as.integer(threads))
  by_category <- unclass(plan$finalise(run$results))

  new_clustering(
    source = source,
    A = by_category$A, E = by_category$E, V = by_category$V,
    ordered = ordered,
    penalty_multiplier = as.double(penalty_multiplier),
    overdispersion = resolved$overdispersion,
    labels = c(
      list(categorical = it_deparse(categorical_ast)),
      fit_call_labels(mortality_expr, clustering_mortality_name(mortality_ast),
                      substitute(include), include, weight_ast)))
}

# The name of the mortality where it is a single named object, as a fit labels
# its test mortality.
clustering_mortality_name <- function(mortality_ast) {
  if (!identical(mortality_ast$kind, "obj")) return(NULL)
  tryCatch(name(mortality_ast$value), error = function(e) NULL)
}

# The domain the category's values belong to.
#
# Known before the data is read for a map with category values. For a plain
# field it is the domain of the column. Nothing else can be clustered, because
# the result is a map and a map needs a domain to map from.
clustering_source_domain <- function(ast, exp_data) {
  known <- it_category_domain(ast)
  if (!is.null(known)) return(known)

  if (!identical(ast$kind, "field")) {
    stop("`categorical` must be a field such as `.i$type`, or a map with category ",
         "values applied to one; got `", it_deparse(ast), "`.", call. = FALSE)
  }
  columns <- exp_data_columns(exp_data)
  if (!ast$name %in% names(columns)) {
    stop(sprintf("`exp_data` has no column `%s`.", ast$name), call. = FALSE)
  }
  column <- columns[[ast$name]]
  if (!is_category_codes(column)) {
    stop(sprintf(paste0("The column `%s` is not encoded in a `category_domain`, so its values ",
                        "cannot be mapped to clusters. Declare the domain with ",
                        "`category_domain()` and encode the column with `encode()`."),
                 ast$name),
         call. = FALSE)
  }
  domain(column)
}

# The `clustering` from the A, E and V of every category, in code order.
new_clustering <- function(source, A, E, V, ordered, penalty_multiplier, overdispersion,
                           labels) {
  if (!all(is.finite(A)) || !all(is.finite(E)) || !all(is.finite(V))) {
    stop("The A, E and V of the categories are not all finite, so they cannot be ",
         "clustered. Check the mortality and the weight.", call. = FALSE)
  }
  stranded <- A > 0 & !(E > 0)
  if (any(stranded)) {
    stop("Deaths with no exposure in ",
         category_quote(category_text(source, which(stranded))),
         ". The mortality or the weight is zero there, so the category cannot be placed.",
         call. = FALSE)
  }
  if (!any(E > 0)) {
    stop("No category has any exposure, so there is nothing to cluster.", call. = FALSE)
  }

  # In the domain's order for `ordered = TRUE`, which is what adjacency means.
  codes <- if (ordered) source$sorted_codes else seq_len(source$size)
  found <- cluster_aev(A[codes], E[codes], V[codes], ordered, penalty_multiplier)
  codes <- codes[found$order]
  membership <- found$membership
  cluster_count <- max(membership)

  sums <- clustering_sums(A[codes], E[codes], V[codes], membership)
  total_A <- sum(sums$A)
  total_E <- sum(sums$E)
  total_V <- sum(sums$V)

  # EVERYTHING REPORTED IS NORMALISED, i.e. divided by the overdispersion and by
  # Z, which together are `V/E` of the whole. That puts it in the units of a
  # fit, whatever the weight, so the penalty can be carried as a plain number.
  normalise <- total_E / total_V
  log_likelihood <- sum(clustering_log_likelihood(sums$A, sums$E))
  typical_weights <- sum(sums$V / sums$E)

  cluster_labels <- paste0("cluster_", seq_len(cluster_count))
  cluster_domain <- category_domain(
    labels = cluster_labels,
    sorted_codes = if (ordered) seq_len(cluster_count) else NULL)

  map_values <- integer(source$size)
  map_values[codes] <- membership
  map <- category_map(
    keys = category_codes(seq_len(source$size), source),
    values = category_codes(map_values, cluster_domain))

  # Four typical weights for each cluster where the order was given, and one
  # plus the ordering penalty where it was taken from the data.
  per_cluster <- if (ordered) 4 else 1
  L <- normalise * (log_likelihood - clustering_log_likelihood(total_A, total_E))
  p <- normalise * penalty_multiplier *
    (per_cluster * (typical_weights - total_V / total_E) + found$order_penalty)

  structure(
    list(
      map = map,
      clusters = set_aev_labels(
        create_aev_unchecked(A = sums$A, E = sums$E, V = sums$V),
        cluster_labels),
      categories = set_aev_labels(
        create_aev_unchecked(A = A[codes], E = E[codes], V = V[codes]),
        category_text(source, codes), cluster_labels[membership]),
      ordered = ordered,
      penalty_multiplier = penalty_multiplier,
      overdispersion = overdispersion,
      tau_squared = found$tau_squared,
      labels = labels,
      Z = total_V / (overdispersion * total_E),
      L = L,
      p = p,
      L_P = L - p,

      # THE WHOLE PENALTY LESS WHAT A LATER FIT COUNTS FOR ITSELF, which is one
      # typical weight for each cluster. Floored at zero, which a small
      # `penalty_multiplier` can otherwise breach.
      additional_penalty = max(0, normalise * (
        (per_cluster * penalty_multiplier - 1) * typical_weights +
          penalty_multiplier * found$order_penalty))
    ),
    class = clustering_class
  )
}

#' @rdname cluster_categories
#' @export
is_clustering <- function(x) inherits(x, clustering_class)

#' @rdname cluster_categories
#' @export
print.clustering <- function(x, ...) {
  category_count <- length(x$categories)
  cluster_count <- length(x$clusters)
  number <- function(v) format(v, digits = 5L)

  cat(sprintf("<clustering: %d categor%s in %d cluster%s, %s>\n",
              category_count, if (category_count == 1L) "y" else "ies",
              cluster_count, if (cluster_count == 1L) "" else "s",
              if (x$ordered) "ordered" else "unordered"))
  cat(sprintf("  categorical         %s\n", x$labels$categorical))
  cat(sprintf("  include             %s\n", x$labels$include))
  cat(sprintf("  weight              %s\n", x$labels$weight))
  cat(sprintf("  mortality           %s\n", x$labels$test_mortality))
  cat(sprintf("  overdispersion      %s\n", number(x$overdispersion)))
  cat(sprintf("  penalty multiplier  %s\n", number(x$penalty_multiplier)))
  if (!x$ordered) cat(sprintf("  tau squared         %s\n", number(x$tau_squared)))
  cat(sprintf("  Z                   %s\n", number(x$Z)))

  clusters <- unclass(x$clusters)
  members <- split(names(x$categories), factor(group_names(x$categories),
                                               levels = names(x$clusters)))
  cat("\n")
  print(data.frame(
    A = clusters$A,
    E = clusters$E,
    `A/E` = clusters$A / clusters$E,
    categories = vapply(members, paste, character(1L), collapse = ", "),
    row.names = names(x$clusters),
    check.names = FALSE,
    stringsAsFactors = FALSE
  ), digits = 5L, right = FALSE)

  cat(sprintf("\nRelative to a single cluster: L %s   p %s   L_P %s\n",
              number(x$L), number(x$p), number(x$L_P)))
  cat(sprintf("Additional penalty %s\n", number(x$additional_penalty)))
  invisible(x)
}
