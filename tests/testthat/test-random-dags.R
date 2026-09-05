# Randomised cross-checks of the dependency-free engine.
#
# 1. dagitty::isAdjustmentSet over ~100 random small DAGs (skipped when
#    dagitty is not installed; dagitty is in Suggests only).
# 2. Always-run oracles that need no extra package (see helper-oracles.R):
#    (a) d-separation by path enumeration vs dag_dsep();
#    (b) exact population OLS bias in random linear SEMs vs adjustment_valid()
#        -- zero bias iff valid adjustment set, for generic coefficients.

test_that("adjustment_valid agrees with dagitty::isAdjustmentSet on random DAGs", {
  skip_if_not_installed("dagitty")
  set.seed(20260905)
  n_dags <- 100
  n_checked <- 0L; mismatches <- character(0)
  for (i in seq_len(n_dags)) {
    rd <- rand_dag(n = sample(5:7, 1), p_edge = stats::runif(1, 0.25, 0.55),
                   x_before_y = stats::runif(1) < 0.8)
    g  <- dag_parse(rd$text)
    dg <- dagitty::dagitty(rd$text)
    pool <- setdiff(dag_nodes(g, observed_only = TRUE), c(rd$exposure, rd$outcome))
    for (S in all_subsets(pool)) {
      ours   <- adjustment_valid(g, S, rd$exposure, rd$outcome)
      theirs <- dagitty::isAdjustmentSet(dg, S, exposure = rd$exposure,
                                         outcome = rd$outcome)
      n_checked <- n_checked + 1L
      if (!identical(ours, theirs))
        mismatches <- c(mismatches,
                        sprintf("DAG %d S={%s}: dagmv=%s dagitty=%s\n%s",
                                i, paste(S, collapse = ","), ours, theirs, rd$text))
    }
  }
  expect_gt(n_checked, 1000)
  expect_identical(mismatches, character(0))
})

test_that("dag_dsep agrees with path-enumeration d-separation on random DAGs", {
  set.seed(20260905)
  n_checked <- 0L; mismatches <- character(0)
  for (i in seq_len(100)) {
    rd <- rand_dag(n = sample(5:7, 1), p_edge = stats::runif(1, 0.25, 0.55))
    g <- dag_parse(rd$text)
    pairs <- utils::combn(g$nodes, 2)
    for (k in sample(ncol(pairs), min(4, ncol(pairs)))) {
      x <- pairs[1, k]; y <- pairs[2, k]
      rest <- setdiff(g$nodes, c(x, y))
      for (S in list(character(0), sample(rest, sample(length(rest), 1)))) {
        n_checked <- n_checked + 1L
        if (!identical(dag_dsep(g, x, y, S), oracle_dsep(g, x, y, S)))
          mismatches <- c(mismatches, sprintf("DAG %d: %s _||_ %s | {%s}\n%s", i, x, y,
                                              paste(S, collapse = ","), rd$text))
      }
    }
  }
  expect_gt(n_checked, 500)
  expect_identical(mismatches, character(0))
})

test_that("adjustment_valid matches zero population OLS bias in random linear SEMs", {
  set.seed(20260905)
  n_checked <- 0L; n_valid <- 0L; mismatches <- character(0)
  for (i in seq_len(120)) {
    rd <- rand_dag(n = sample(5:7, 1), p_edge = stats::runif(1, 0.25, 0.55),
                   x_before_y = stats::runif(1) < 0.8)
    g <- dag_parse(rd$text)
    par <- sem_params(g)
    pool <- setdiff(dag_nodes(g, observed_only = TRUE), c(rd$exposure, rd$outcome))
    for (S in all_subsets(pool)) {
      ours <- adjustment_valid(g, S, rd$exposure, rd$outcome)
      bias <- sem_bias(g, S, rd$exposure, rd$outcome, par)
      unbiased <- abs(bias) < 1e-8
      n_checked <- n_checked + 1L; n_valid <- n_valid + ours
      if (ours != unbiased)
        mismatches <- c(mismatches,
                        sprintf("DAG %d S={%s}: dagmv=%s bias=%.3g\n%s", i,
                                paste(S, collapse = ","), ours, bias, rd$text))
    }
  }
  expect_gt(n_checked, 1000)
  expect_gt(n_valid, 50)                       # both verdicts are exercised
  expect_gt(n_checked - n_valid, 50)
  expect_identical(mismatches, character(0))
})

test_that("random DAGs round-trip through the parser (attributes on one line, edges)", {
  set.seed(7)
  for (i in 1:30) {
    rd <- rand_dag(n = sample(4:7, 1))
    g <- dag_parse(rd$text)
    expect_setequal(g$nodes, rd$nodes)
    expect_setequal(g$latent, rd$latent)
    expect_identical(g$exposure, rd$exposure)
    expect_identical(g$outcome, rd$outcome)
    expect_equal(nrow(g$edges), nrow(rd$edges))
    if (nrow(rd$edges))
      expect_setequal(paste(g$edges[, 1], g$edges[, 2]), paste(rd$edges[, 1], rd$edges[, 2]))
    # one-line, whitespace-separated form gives the same graph
    one_line <- gsub("\n", " ", rd$text)
    g2 <- dag_parse(one_line)
    expect_identical(g2[c("nodes", "latent", "exposure", "outcome")],
                     g[c("nodes", "latent", "exposure", "outcome")])
    expect_equal(g2$edges, g$edges)
  }
})
