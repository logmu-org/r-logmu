# LogMu mortality experience analysis and model fitting
#
# This file is licensed to you under the Apache Licence 2.0.
#
# Copyright (c) Tim Gordon

# `cluster_categories()` and `add_penalty()`. THE ORACLES:
#
#   * for ordered groups the search is checked against EVERY clustering into
#     runs, which is 2^(n - 1) of them and so feasible for small n;
#   * the vectorised R is checked against a scalar transcription of the C# in
#     Appendix A of `theory/static/clustering.md`, loop for loop;
#   * the reported quantities are recomputed from the reported clusters;
#   * end to end, simulated data with two known levels of mortality.
#
# THE WEIGHTS ARE GENERAL THROUGHOUT. `groups()` below draws a different
# typical weight `V/E` for every group, and nothing assumes lives or amounts.

groups <- function(count, seed, spread = 0.5) {
  set.seed(seed)
  E <- stats::runif(count, 20, 200)
  level <- exp(stats::rnorm(count, 0, spread))
  typical_weight <- stats::runif(count, 0.3, 30)
  A <- typical_weight * stats::rpois(count, E * level / typical_weight)
  list(A = A, E = E, V = E * typical_weight)
}

log_likelihood <- function(A, E) if (A > 0) A * log(A / E) else 0

# Every clustering of `count` groups into runs, as the first group of each.
all_runs <- function(count) {
  lapply(seq_len(2^(count - 1L)) - 1L, function(bits) {
    c(1L, which(bitwAnd(bits, 2^(seq_len(count - 1L) - 1L)) != 0L) + 1L)
  })
}

run_score <- function(g, firsts, multiplier) {
  membership <- clustering_membership(firsts, length(g$A))
  sum(vapply(seq_len(max(membership)), function(cluster) {
    in_it <- membership == cluster
    log_likelihood(sum(g$A[in_it]), sum(g$E[in_it])) - multiplier * sum(g$V[in_it]) / sum(g$E[in_it])
  }, numeric(1L)))
}

# ---- the scalar transcription of the C# ----------------------------------------

csharp_partition <- function(g, multiplier) {
  count <- length(g$A)
  optimums <- numeric(count)
  starts <- integer(count)
  for (i in seq_len(count)) {
    A <- 0; E <- 0; V <- 0
    best_score <- -Inf
    best_start <- i
    for (j in i:1) {
      A <- A + g$A[[j]]; E <- E + g$E[[j]]; V <- V + g$V[[j]]
      score <- (if (j == 1L) 0 else optimums[[j - 1L]]) + log_likelihood(A, E) - multiplier * (V / E)
      if (!is.na(score) && score >= best_score) {
        best_score <- score
        best_start <- j
      }
    }
    optimums[[i]] <- best_score
    starts[[i]] <- best_start
  }
  starts
}

csharp_smoothed <- function(A, E, V, total_A_over_E, tau_squared) {
  sigma_squared <- V / E / (total_A_over_E * E)
  omega <- tau_squared / (tau_squared + sigma_squared)
  list(deviation = omega * (A / (total_A_over_E * E) - 1), sigma_squared = sigma_squared,
       omega = omega)
}

csharp_crossing_density <- function(g, members, rate, crossing) {
  tau_squared <- clustering_tau_squared(g$A[members], g$E[members], g$V[members])
  if (!isTRUE(tau_squared > 0)) tau_squared <- 0
  total <- 0
  for (k in members) {
    s <- csharp_smoothed(g$A[[k]], g$E[[k]], g$V[[k]], rate, tau_squared)
    predictive_sd <- sqrt(s$sigma_squared * (1 + s$omega))
    z <- (crossing / rate - 1 - s$deviation) / predictive_sd
    total <- total + g$V[[k]] / g$E[[k]] / predictive_sd * exp(-0.5 * z * z)
  }
  0.3989422804014327 * total
}

# Returns the score and, separately, the ordering penalty within it.
csharp_unordered_score <- function(g, starts, kappa) {
  count <- length(g$A)
  total_log_likelihood <- 0
  typical_weights <- 0
  order_penalty <- 0
  upper <- NULL
  end <- count
  while (end > 0L) {
    start <- starts[[end]]
    A <- sum(g$A[start:end]); E <- sum(g$E[start:end]); V <- sum(g$V[start:end])
    total_log_likelihood <- total_log_likelihood + log_likelihood(A, E)
    typical_weights <- typical_weights + V / E
    rate <- max(A, V / E) / E
    if (!is.null(upper) && upper$rate > rate) {
      step <- log(upper$rate / rate)
      crossing <- (upper$rate - rate) / step
      order_penalty <- order_penalty + step * (
        csharp_crossing_density(g, start:end, rate, crossing) +
          csharp_crossing_density(g, upper$start:upper$end, upper$rate, crossing))
    }
    upper <- list(start = start, end = end, rate = rate)
    end <- start - 1L
  }
  list(score = total_log_likelihood - kappa * (typical_weights + order_penalty),
       order_penalty = order_penalty)
}

# CreateClusters for unordered groups: the order, the first group of each
# cluster in that order, and the ordering penalty of the clustering chosen.
csharp_create_unordered <- function(g, kappa) {
  count <- length(g$A)
  tau_squared <- clustering_tau_squared(g$A, g$E, g$V)
  if (!isTRUE(tau_squared > 0)) return(list(order = seq_len(count), firsts = 1L, order_penalty = 0))

  total_A_over_E <- sum(g$A) / sum(g$E)
  deviation <- vapply(seq_len(count), function(k) {
    csharp_smoothed(g$A[[k]], g$E[[k]], g$V[[k]], total_A_over_E, tau_squared)$deviation
  }, numeric(1L))
  order <- order(deviation)
  g <- lapply(g, function(values) values[order])

  best_starts <- rep(1L, count)
  best <- csharp_unordered_score(g, best_starts, kappa)
  multiplier <- kappa
  for (search in 1:64) {
    starts <- csharp_partition(g, multiplier)
    if (length(clustering_first_groups(starts)) == 1L) break
    candidate <- csharp_unordered_score(g, starts, kappa)
    if (isTRUE(candidate$score > best$score)) {
      best <- candidate
      best_starts <- starts
    }
    multiplier <- multiplier * 1.5
  }
  list(order = order, firsts = clustering_first_groups(best_starts),
       order_penalty = best$order_penalty)
}

# ---- the search ----------------------------------------------------------------

test_that("the ordered search finds the best of every clustering into runs", {
  for (seed in 1:40) {
    count <- 2L + seed %% 8L
    g <- groups(count, seed)
    if (seed %% 5L == 0L) g$A[[1L + seed %% count]] <- 0   # a group with no deaths
    for (kappa in c(0.2, 1, 3)) {
      found <- clustering_search(g$A, g$E, g$V, ordered = TRUE, penalty_multiplier = kappa)
      firsts <- which(diff(c(0L, found$membership)) != 0L)

      scores <- vapply(all_runs(count), run_score, numeric(1L), g = g, multiplier = 4 * kappa)
      expect_equal(run_score(g, firsts, 4 * kappa), max(scores), tolerance = 1e-12)

      expect_identical(found$order, seq_len(count))
      expect_identical(found$tau_squared, NA_real_)
      expect_identical(found$order_penalty, 0)
    }
  }
})

test_that("the partition matches the scalar transcription, ties included", {
  for (seed in 1:30) {
    g <- groups(3L + seed %% 12L, 100 + seed)
    expect_identical(clustering_partition(g$A, g$E, g$V, 4), csharp_partition(g, 4))
  }

  # IDENTICAL GROUPS TIE EVERYWHERE at a zero penalty, and the tie goes to the
  # clustering whose later clusters are longer, which is the single cluster.
  # A = E makes every log-likelihood term exactly zero, so the ties are exact.
  same <- list(A = rep(8, 6), E = rep(8, 6), V = rep(8, 6))
  expect_identical(clustering_partition(same$A, same$E, same$V, 0), csharp_partition(same, 0))
  expect_identical(clustering_first_groups(clustering_partition(same$A, same$E, same$V, 0)), 1L)
})

test_that("the unordered search matches the scalar transcription", {
  split <- 0L
  for (seed in 1:40) {
    g <- groups(4L + seed %% 14L, 200 + seed, spread = 0.2 + 0.05 * (seed %% 10L))
    for (kappa in c(0.5, 1)) {
      found <- clustering_search(g$A, g$E, g$V, ordered = FALSE, penalty_multiplier = kappa)
      expected <- csharp_create_unordered(g, kappa)

      expect_identical(found$order, expected$order)
      expect_identical(which(diff(c(0L, found$membership)) != 0L), expected$firsts)
      expect_equal(found$order_penalty, expected$order_penalty, tolerance = 1e-12)
      if (length(expected$firsts) > 1L) split <- split + 1L
    }
  }
  # The comparison is of something: most of these cases do split.
  expect_gt(split, 20L)
})

test_that("the ordering penalty is positive where there is a split, and zero where there is none", {
  g <- groups(12L, 7, spread = 0.8)
  found <- clustering_search(g$A, g$E, g$V, ordered = FALSE, penalty_multiplier = 1)
  expect_gt(max(found$membership), 1L)
  expect_gt(found$order_penalty, 0)

  # Sorted lightest first.
  expect_false(is.unsorted(found$deviation))
  expect_identical(found$membership, sort(found$membership))
})

test_that("well separated clusters earn almost no ordering penalty, and close ones a large one", {
  # TWO LEVELS, EACH GROUP EXACTLY AT ITS LEVEL, with a different typical weight
  # in every group. The crossing point is many standard deviations from every
  # group when the levels are far apart, and close to all of them when they
  # are not.
  set.seed(4)
  E <- stats::runif(12L, 300, 900)
  typical_weight <- stats::runif(12L, 0.5, 4)
  V <- E * typical_weight
  membership <- rep(1:2, each = 6L)
  penalty_at <- function(gap) {
    clustering_order_penalty(E * exp(c(-gap, gap) / 2)[membership], E, V, membership)
  }
  penalties <- vapply(c(0.05, 0.2, 0.5, 1, 2), penalty_at, numeric(1L))
  # In units of the typical weight of the whole.
  normalised <- penalties * sum(E) / sum(V)

  expect_gt(normalised[[2L]], 1)
  expect_lt(normalised[[4L]], 0.5)
  expect_lt(normalised[[5L]], 1e-3)
  expect_true(all(diff(penalties[2:5]) < 0))
  expect_true(all(penalties > 0))

  # A single cluster has no boundary, and clusters whose rates are the wrong
  # way round have no step to charge for.
  expect_identical(clustering_order_penalty(E, E, V, rep(1L, 12L)), 0)
  expect_identical(clustering_order_penalty(E * c(2, 1)[membership], E, V, membership), 0)
})

test_that("the ordering penalty of a homogeneous cluster is that of sampling error alone", {
  # ONE GROUP EITHER SIDE, so nothing is known of the spread within a cluster
  # and each group sits at its cluster's rate. The penalty is then a line of
  # arithmetic: step times V/E times the density of A/E at the crossing point.
  A <- c(40, 90); E <- c(100, 100); V <- c(300, 500)
  rate <- A / E
  step <- log(rate[[2L]] / rate[[1L]])
  crossing <- (rate[[2L]] - rate[[1L]]) / step
  sd_of_A <- sqrt(V * rate)
  expected <- step * sum(V * rate * stats::dnorm(crossing * E, mean = A, sd = sd_of_A))
  expect_equal(clustering_order_penalty(A, E, V, 1:2), expected, tolerance = 1e-12)
})

test_that("a cluster with no deaths has a finite ordering penalty", {
  penalty <- clustering_order_penalty(c(0, 0, 30, 40), c(20, 30, 40, 50), c(40, 60, 80, 100),
                                      c(1L, 1L, 2L, 2L))
  expect_true(is.finite(penalty))
  expect_gt(penalty, 0)
})

test_that("tau squared is NaN only when it is invalid, and zero when it floors", {
  g <- groups(12L, 7, spread = 0.8)
  expect_gt(clustering_tau_squared(g$A, g$E, g$V), 0)

  # Fewer than two groups, and no deaths at all.
  expect_identical(clustering_tau_squared(g$A[1L], g$E[1L], g$V[1L]), NaN)
  expect_identical(clustering_tau_squared(rep(0, 12L), g$E, g$V), NaN)

  # NO MORE SPREAD THAN CHANCE: every group exactly at the overall level.
  expect_identical(clustering_tau_squared(0.1 * g$E, g$E, g$V), 0)

  # And then the data gives no ordering, so the answer is the single cluster.
  flat <- clustering_search(0.1 * g$E, g$E, g$V, ordered = FALSE, penalty_multiplier = 1)
  expect_identical(flat$membership, rep(1L, 12L))
  expect_identical(flat$order, seq_len(12L))
  expect_identical(flat$order_penalty, 0)
})

test_that("rescaling the weight changes nothing", {
  # A WEIGHT IN POUNDS OR IN PENCE IS THE SAME WEIGHT. Multiplying it by c
  # multiplies A and E by c and V by c squared, and the clustering and every
  # normalised quantity must be unmoved.
  domain <- category_domain(9L)
  for (ordered in c(TRUE, FALSE)) {
    source <- if (ordered) category_domain(9L, sorted_codes = 1:9) else domain
    g <- groups(9L, 11, spread = 0.7)
    labels <- list(categorical = ".i$type", test_mortality = "m", include = "all records",
                   weight = "w")
    one <- new_clustering(source, g$A, g$E, g$V, ordered, 1, 1.5, labels)
    scaled <- new_clustering(source, 100 * g$A, 100 * g$E, 1e4 * g$V, ordered, 1, 1.5, labels)

    expect_identical(group_names(scaled$categories), group_names(one$categories))
    expect_identical(names(scaled$categories), names(one$categories))
    for (what in c("L", "p", "L_P", "additional_penalty", "tau_squared")) {
      expect_equal(scaled[[what]], one[[what]], tolerance = 1e-10)
    }
    expect_equal(scaled$Z, 100 * one$Z, tolerance = 1e-12)
  }
})

# ---- categories with no exposure -------------------------------------------------

test_that("a run with no exposure joins the neighbour with the higher typical weight", {
  exposed <- c(TRUE, FALSE, FALSE, TRUE)
  expect_identical(clustering_join_empty(exposed, c(2, 0, 0, 5)), c(1L, 4L, 4L, 4L))
  expect_identical(clustering_join_empty(exposed, c(5, 0, 0, 2)), c(1L, 1L, 1L, 4L))

  # A TIE GOES TO THE NEIGHBOUR BELOW.
  expect_identical(clustering_join_empty(exposed, c(3, 0, 0, 3)), c(1L, 1L, 1L, 4L))

  # A run at either end has one neighbour.
  expect_identical(clustering_join_empty(c(FALSE, FALSE, TRUE, TRUE, FALSE), c(0, 0, 1, 9, 0)),
                   c(3L, 3L, 3L, 4L, 4L))
  expect_identical(clustering_join_empty(c(TRUE, TRUE), c(1, 2)), 1:2)
})

test_that("ordered categories with no exposure stay in place and split nothing", {
  g <- groups(6L, 21, spread = 0.9)
  # Positions 1, 4 and 5 of nine have no exposure.
  at <- c(2L, 3L, 6L, 7L, 8L, 9L)
  A <- numeric(9L); E <- numeric(9L); V <- numeric(9L)
  A[at] <- g$A; E[at] <- g$E; V[at] <- g$V

  with_empty <- cluster_aev(A, E, V, ordered = TRUE, penalty_multiplier = 1)
  without <- clustering_search(g$A, g$E, g$V, ordered = TRUE, penalty_multiplier = 1)

  expect_identical(with_empty$order, 1:9)
  # The categories with exposure are clustered exactly as if the others were absent.
  expect_identical(with_empty$membership[at], without$membership)
  # The leading one joins the first category with exposure.
  expect_identical(with_empty$membership[[1L]], with_empty$membership[[2L]])
  # The run of two moves as one block, to the neighbour with the higher V/E.
  heavier <- if (V[[6L]] / E[[6L]] > V[[3L]] / E[[3L]]) 6L else 3L
  expect_identical(with_empty$membership[4:5], rep(with_empty$membership[[heavier]], 2L))
  # Clusters are still runs.
  expect_false(is.unsorted(with_empty$membership))
})

test_that("unordered categories with no exposure sit at the overall level", {
  g <- groups(8L, 5, spread = 0.9)
  at <- c(1L, 2L, 4L, 5L, 6L, 8L, 9L, 10L)
  A <- numeric(10L); E <- numeric(10L); V <- numeric(10L)
  A[at] <- g$A; E[at] <- g$E; V[at] <- g$V

  with_empty <- cluster_aev(A, E, V, ordered = FALSE, penalty_multiplier = 1)
  without <- clustering_search(g$A, g$E, g$V, ordered = FALSE, penalty_multiplier = 1)

  # NOT COUNTED IN THE ESTIMATE, and the others are placed as if they were absent.
  expect_identical(with_empty$tau_squared, without$tau_squared)
  expect_identical(setdiff(with_empty$order, c(3L, 7L)), at[without$order])
  expect_identical(with_empty$membership[!with_empty$order %in% c(3L, 7L)], without$membership)

  # One block, between the categories lighter than the overall level and the rest.
  block <- which(with_empty$order %in% c(3L, 7L))
  expect_identical(diff(block), 1L)
  expect_identical(block[[1L]] - 1L, sum(without$deviation < 0))
  expect_false(is.unsorted(with_empty$membership))
  expect_identical(length(unique(with_empty$membership[block])), 1L)
})

test_that("deaths with no exposure, and no exposure at all, are errors", {
  labels <- list(categorical = "x", test_mortality = "m", include = "all records", weight = "w")
  domain <- category_domain(labels = c("a", "b", "c"))
  expect_error(new_clustering(domain, c(1, 2, 3), c(10, 0, 10), c(10, 0, 10), FALSE, 1, 1, labels),
               "Deaths with no exposure in \"b\"")
  expect_error(new_clustering(domain, c(0, 0, 0), c(0, 0, 0), c(0, 0, 0), FALSE, 1, 1, labels),
               "No category has any exposure")
  expect_error(new_clustering(domain, c(1, NaN, 3), c(10, 5, 10), c(10, 5, 10), FALSE, 1, 1, labels),
               "not all finite")
})

# ---- end to end ------------------------------------------------------------------

types <- category_domain(labels = c("a", "b", "c", "d", "e", "f", "g"), name = "types")
ranked <- category_domain(labels = c("a", "b", "c", "d", "e", "f", "g"), sorted_codes = 1:7)
light <- mortality_gompertz(log_mu_0 = -4.3, slope_t = 0)
heavy <- mortality_gompertz(log_mu_0 = -3.6, slope_t = 0)
reference <- mortality_gompertz(log_mu_0 = -4.0, slope_t = 0)

clustering_data <- function(domain, lives = 6000L, seed = 42) {
  set.seed(seed)
  # `g` is a category of the domain that nobody has, and one record in forty has
  # no valid category at all.
  type <- sample(c("a", "b", "c", "d", "e", "f"), lives, replace = TRUE)
  type[seq(1L, lives, by = 40L)] <- NA
  population <- data.frame(
    birth = datey::datey(2015 - stats::runif(lives, 62, 88)),
    type = encode(type, domain),
    heavy = !is.na(type) & type %in% c("b", "d", "f"),
    pension = round(stats::rlnorm(lives, log(9000), 0.8))
  )
  simulate_exp_data(mortality(if (.i$heavy) heavy else light), lives = population,
                    exp_start = 2015, exp_end = 2020)
}

unordered_data <- clustering_data(types)

test_that("unordered clustering recovers two known levels, for lives and for amounts", {
  amounts <- variable(.i$pension)
  for (case in c("lives", "amounts")) {
    found <- if (case == "lives") {
      cluster_categories(.i$type, ordered = FALSE, unordered_data, mortality = reference,
                         weight = 1, overdispersion = 1)
    } else {
      cluster_categories(.i$type, ordered = FALSE, unordered_data, mortality = reference,
                         weight = amounts, overdispersion = 1)
    }

    expect_true(is_clustering(found))
    expect_identical(names(found$clusters), c("cluster_1", "cluster_2"))

    cluster_of <- stats::setNames(group_names(found$categories), names(found$categories))
    expect_identical(unname(cluster_of[c("a", "c", "e")]), rep("cluster_1", 3L))
    expect_identical(unname(cluster_of[c("b", "d", "f")]), rep("cluster_2", 3L))
    # Lightest cluster first.
    ratio <- unclass(found$clusters)$A / unclass(found$clusters)$E
    expect_lt(ratio[[1L]], ratio[[2L]])

    expect_gt(found$tau_squared, 0)
    expect_gt(found$L_P, 0)
    expect_equal(found$L - found$p, found$L_P)
    expect_gt(found$additional_penalty, 0)
    expect_false(is_ordered_domain(domain(found$map(encode("a", types)))))
  }
})

test_that("the clusters add up to the experience, and invalid records are left out", {
  found <- cluster_categories(.i$type, ordered = FALSE, unordered_data, mortality = reference,
                              weight = .i$pension, overdispersion = 2)
  valid <- aev(unordered_data, mortality = reference, weight = .i$pension, overdispersion = 2,
               include = include(!is.na(.i$type)))
  everything <- aev(unordered_data, mortality = reference, weight = .i$pension, overdispersion = 2)

  total <- function(x) vapply(unclass(x), sum, numeric(1L))
  expect_equal(total(found$clusters), total(valid), tolerance = 1e-12)
  expect_equal(total(found$categories), total(valid), tolerance = 1e-12)
  expect_lt(total(valid)[["E"]], total(everything)[["E"]])

  expect_identical(found$overdispersion, 2)
  expect_equal(found$Z, total(valid)[["V"]] / (2 * total(valid)[["E"]]), tolerance = 1e-12)
})

test_that("the reported quantities are those of the reported clusters", {
  for (kappa in c(1, 2.5)) {
    found <- cluster_categories(.i$type, ordered = TRUE, clustering_data(ranked),
                                mortality = reference, weight = .i$pension, overdispersion = 1.3,
                                penalty_multiplier = kappa)
    clusters <- unclass(found$clusters)
    A <- sum(clusters$A); E <- sum(clusters$E); V <- sum(clusters$V)

    L <- (E / V) * (sum(clusters$A * log(clusters$A / clusters$E)) - A * log(A / E))
    p <- (E / V) * 4 * kappa * (sum(clusters$V / clusters$E) - V / E)
    expect_equal(found$L, L, tolerance = 1e-12)
    expect_equal(found$p, p, tolerance = 1e-12)
    expect_equal(found$L_P, L - p, tolerance = 1e-12)
    expect_equal(found$additional_penalty,
                 (E / V) * (4 * kappa - 1) * sum(clusters$V / clusters$E), tolerance = 1e-12)

    expect_identical(found$tau_squared, NA_real_)
    expect_identical(found$penalty_multiplier, kappa)
    # The source order is kept, and so the cluster domain is ordered too.
    expect_identical(names(found$categories), c("a", "b", "c", "d", "e", "f", "g"))
    expect_true(is_ordered_domain(domain(found$map(encode("a", ranked)))))
  }
})

test_that("unordered clustering reports one per cluster plus the ordering penalty", {
  for (kappa in c(1, 2)) {
    found <- cluster_categories(.i$type, ordered = FALSE, unordered_data, mortality = reference,
                                weight = .i$pension, overdispersion = 1.3,
                                penalty_multiplier = kappa)
    clusters <- unclass(found$clusters)
    A <- sum(clusters$A); E <- sum(clusters$E); V <- sum(clusters$V)

    # The ordering penalty, recomputed from the reported categories. The
    # category with no exposure takes no part.
    categories <- unclass(found$categories)
    exposed <- categories$E > 0
    membership <- match(group_names(found$categories), names(found$clusters))[exposed]
    order_penalty <- clustering_order_penalty(categories$A[exposed], categories$E[exposed],
                                              categories$V[exposed], membership)

    expect_gt(length(found$clusters), 1L)
    expect_equal(found$p, (E / V) * kappa * (sum(clusters$V / clusters$E) - V / E + order_penalty),
                 tolerance = 1e-12)
    expect_equal(found$additional_penalty,
                 (E / V) * ((kappa - 1) * sum(clusters$V / clusters$E) + kappa * order_penalty),
                 tolerance = 1e-12)
    expect_equal(found$L_P, found$L - found$p, tolerance = 1e-12)
  }
})

test_that("a single cluster reports zeros and still carries a penalty", {
  # A PENALTY SO HEAVY THAT NOTHING SPLITS. The search still took place.
  found <- cluster_categories(.i$type, ordered = FALSE, unordered_data, mortality = reference,
                              weight = 1, overdispersion = 1, penalty_multiplier = 1e6)
  expect_identical(length(found$clusters), 1L)
  expect_identical(c(found$L, found$p, found$L_P), c(0, 0, 0))
  # Unordered, so one typical weight for each cluster, times the multiplier,
  # less the one a later fit counts for itself.
  expect_equal(found$additional_penalty, 1e6 - 1)

  # BELOW A QUARTER THE FORMULA WOULD GO NEGATIVE, and it is floored.
  light_touch <- cluster_categories(.i$type, ordered = TRUE, clustering_data(ranked),
                                    mortality = reference, weight = 1, overdispersion = 1,
                                    penalty_multiplier = 0.01)
  expect_identical(light_touch$additional_penalty, 0)
})

test_that("the map covers the whole domain and sends an invalid category to an invalid cluster", {
  found <- cluster_categories(.i$type, ordered = FALSE, unordered_data, mortality = reference,
                              weight = 1, overdispersion = 1)
  to_cluster <- found$map
  expect_true(is_category_map(to_cluster))

  # `g` has no data and is still given a cluster.
  mapped <- to_cluster(encode(c("a", "b", "g", NA), types))
  expect_identical(decode(mapped)[1:2], c("cluster_1", "cluster_2"))
  expect_false(is.na(decode(mapped)[[3L]]))
  expect_true(is.na(decode(mapped)[[4L]]))
  expect_identical(length(found$categories), 7L)
  expect_identical(unclass(found$categories)$E[names(found$categories) == "g"], 0)

  # A category made by the map needs no `.source`.
  terms <- variables(by_category(to_cluster(.i$type)))
  expect_identical(names(terms), c("cluster_1", "cluster_2"))
  expect_true(is_disjoint(terms))
})

test_that("an include is honoured, and a category object is accepted", {
  type <- category(.i$type)
  whole <- cluster_categories(type, ordered = FALSE, unordered_data, mortality = reference,
                              weight = 1, overdispersion = 1)
  direct <- cluster_categories(.i$type, ordered = FALSE, unordered_data, mortality = reference,
                               weight = 1, overdispersion = 1)
  expect_identical(whole$clusters, direct$clusters)

  older <- cluster_categories(.i$type, ordered = FALSE, unordered_data, mortality = reference,
                              weight = 1, overdispersion = 1, include = include_age(75, 120))
  expect_lt(sum(unclass(older$clusters)$E), sum(unclass(whole$clusters)$E))
  expect_identical(older$labels$include, "include_age(75, 120)")
})

test_that("the arguments are checked", {
  run <- function(...) {
    cluster_categories(.i$type, ..., exp_data = unordered_data, mortality = reference)
  }
  expect_error(run(weight = 1, overdispersion = 1), "`ordered` is required and has no default")
  expect_error(run(ordered = NA, weight = 1, overdispersion = 1), "`ordered` must be `TRUE` or `FALSE`")
  expect_error(run(ordered = TRUE, weight = 1, overdispersion = 1),
               "`ordered = TRUE` needs the categories to have an order")
  expect_error(run(ordered = FALSE, overdispersion = 1), "`weight` is required")
  expect_error(run(ordered = FALSE, weight = 1), "`overdispersion` is required")
  expect_error(run(ordered = FALSE, weight = 1, overdispersion = 1, penalty_multiplier = 0),
               "`penalty_multiplier` must be a single positive number")

  expect_error(cluster_categories(.i$heavy, FALSE, unordered_data, reference, 1, 1),
               "is not encoded in a `category_domain`")
  expect_error(cluster_categories(.i$nothing, FALSE, unordered_data, reference, 1, 1),
               "has no column `nothing`")
  expect_error(cluster_categories(.i$pension > 5, FALSE, unordered_data, reference, 1, 1),
               "must be a field such as")
})

test_that("a clustering prints its clusters and its penalty", {
  found <- cluster_categories(.i$type, ordered = FALSE, unordered_data, mortality = reference,
                              weight = .i$pension, overdispersion = 1.5)
  printed <- capture.output(print(found))
  expect_match(printed[[1L]], "<clustering: 7 categories in 2 clusters, unordered>", fixed = TRUE)
  expect_true(any(grepl("weight +\\.i\\$pension", printed)))
  expect_true(any(grepl("tau squared", printed)))
  expect_true(any(grepl("^cluster_1 ", printed)))
  expect_true(any(grepl("Relative to a single cluster: L ", printed)))
  expect_true(any(grepl("^Additional penalty ", printed)))
})

# ---- add_penalty -------------------------------------------------------------------

test_that("add_penalty() sums clusterings and numbers and keeps the model a model", {
  found <- cluster_categories(.i$type, ordered = FALSE, unordered_data, mortality = reference,
                              weight = 1, overdispersion = 1)
  plain <- model(reference, variables(level = 1), name = "level")

  expect_identical(additional_penalty(plain), 0)
  expect_false(is_penalised_model(plain))

  penalised <- add_penalty(plain, found, 1.5)
  expect_true(is_penalised_model(penalised))
  expect_true(is_model(penalised))
  expect_identical(name(penalised), "level")
  expect_equal(additional_penalty(penalised), found$additional_penalty + 1.5)

  # Applying it twice adds twice, and the plain model is untouched.
  expect_equal(additional_penalty(add_penalty(penalised, 2)), found$additional_penalty + 3.5)
  expect_identical(additional_penalty(plain), 0)

  expect_output(print(penalised), "additional penalty: ")
  expect_error(add_penalty(plain), "Give one or more penalties")
  expect_error(add_penalty(plain, -1), "Penalty 1 must be a `clustering` or a single non-negative number")
  expect_error(add_penalty(plain, 1, "two"), "Penalty 2 must be")
  expect_error(add_penalty(found, 1), "must be a `model`")
})

test_that("a fit adds the carried penalty to p and changes nothing else", {
  found <- cluster_categories(.i$type, ordered = FALSE, unordered_data, mortality = reference,
                              weight = .i$pension, overdispersion = 1.2)
  to_cluster <- found$map
  clustered <- model(reference, variables(by_category(to_cluster(.i$type))))

  plain <- fit_model(unordered_data, clustered, weight = .i$pension, overdispersion = 1.2)
  carried <- fit_model(unordered_data, add_penalty(clustered, found), weight = .i$pension,
                       overdispersion = 1.2)

  expect_identical(coef(carried), coef(plain))
  expect_identical(carried$L, plain$L)
  expect_equal(carried$p, plain$p + found$additional_penalty, tolerance = 1e-12)
  expect_equal(carried$L - carried$L_P, carried$p, tolerance = 1e-12)
  expect_identical(carried$additional_penalty, found$additional_penalty)
  expect_identical(plain$additional_penalty, 0)

  expect_output(print(carried), "p includes an additional penalty of ")
  expect_false(any(grepl("additional penalty", capture.output(print(plain)))))

  # THE FIT'S OWN SHARE AND THE CARRIED SHARE MAKE THE WHOLE PENALTY. The fit
  # counts about one typical weight for each cluster, and the clustering
  # carries the rest.
  expect_equal(plain$p, sum(unclass(found$clusters)$V / unclass(found$clusters)$E) /
                 (found$overdispersion * found$Z), tolerance = 0.02)
})

test_that("a comparison and a batch count the carried penalty too", {
  found <- cluster_categories(.i$type, ordered = FALSE, unordered_data, mortality = reference,
                              weight = 1, overdispersion = 1)
  to_cluster <- found$map
  clustered <- model(reference, variables(by_category(to_cluster(.i$type))))

  comparison <- compare_models(
    unordered_data,
    list(plain = clustered, carried = add_penalty(clustered, found)),
    weight = 1, overdispersion = 1)
  table <- comparison$table
  expect_equal(table["carried", "p"] - table["plain", "p"], found$additional_penalty,
               tolerance = 1e-12)
  expect_identical(table["carried", "L"], table["plain", "L"])
  expect_identical(rownames(table)[[1L]], "plain")
  expect_identical(comparison$fits$carried$p, table["carried", "p"])

  b <- batch(.exp_data = unordered_data, .weight = 1, .overdispersion = 1,
             carried = fit_model(model = add_penalty(clustered, found)))
  expect_identical(b$carried$p, table["carried", "p"])
})
