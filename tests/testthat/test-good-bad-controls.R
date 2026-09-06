# The eighteen models of Cinelli, Forney & Pearl (2024), "A crash course in
# good and bad controls", Sociological Methods & Research 53(3). In each
# model the question is whether to control for Z when estimating the total
# effect of X on Y. Their verdicts map onto the roles reported by
# mv_classify() with the pool {Z}: a good control is required, a bad
# control is forbidden, a neutral control is optional. Model 10 (bias
# amplification) has an unobserved confounder of X and Y, so no subset of
# {Z} identifies the effect.

cfp_models <- list(
  m1  = c("dag { Z -> X ; Z -> Y ; X -> Y }",                                        "required"),
  m2  = c("dag { U [latent] ; U -> Z ; Z -> X ; U -> Y ; X -> Y }",                  "required"),
  m3  = c("dag { U [latent] ; U -> X ; U -> Z ; Z -> Y ; X -> Y }",                  "required"),
  m4  = c("dag { Z -> X ; Z -> M ; X -> M ; M -> Y }",                               "required"),
  m5  = c("dag { U [latent] ; Z -> X ; U -> Z ; U -> M ; X -> M ; M -> Y }",         "required"),
  m6  = c("dag { U [latent] ; U -> X ; U -> Z ; Z -> M ; X -> M ; M -> Y }",         "required"),
  m7  = c("dag { U1 [latent] ; U2 [latent] ; U1 -> Z ; U1 -> X ; U2 -> Z ; U2 -> Y ; X -> Y }",
                                                                                     "forbidden"),
  m8  = c("dag { Z -> Y ; X -> Y }",                                                 "optional"),
  m9  = c("dag { Z -> X ; X -> Y }",                                                 "optional"),
  m10 = c("dag { U [latent] ; Z -> X ; U -> X ; U -> Y ; X -> Y }",                  "not identified"),
  m11 = c("dag { X -> Z ; Z -> Y }",                                                 "forbidden"),
  m12 = c("dag { X -> M ; M -> Y ; M -> Z }",                                        "forbidden"),
  m13 = c("dag { X -> M ; M -> Y ; Z -> M }",                                        "optional"),
  m14 = c("dag { X -> Y ; X -> Z }",                                                 "optional"),
  m15 = c("dag { U [latent] ; X -> Y ; X -> Z ; Z -> W ; U -> W ; U -> Y }",         "optional"),
  m16 = c("dag { U [latent] ; X -> Y ; X -> Z ; U -> Z ; U -> Y }",                  "forbidden"),
  m17 = c("dag { X -> Y ; X -> Z ; Y -> Z }",                                        "forbidden"),
  m18 = c("dag { X -> Y ; Y -> Z }",                                                 "forbidden"))

test_that("Cinelli, Forney & Pearl (2024) models 1-18: role of Z matches the paper", {
  for (nm in names(cfp_models)) {
    g <- dag_parse(cfp_models[[nm]][1])
    cl <- mv_classify(g, "Z", "X", "Y")
    expect_identical(cl$role, cfp_models[[nm]][2], label = nm)
  }
  # good controls: {} is not valid, {Z} is
  for (nm in paste0("m", 1:6)) {
    g <- dag_parse(cfp_models[[nm]][1])
    expect_false(adjustment_valid(g, character(0), "X", "Y"), label = nm)
    expect_true(adjustment_valid(g, "Z", "X", "Y"), label = nm)
  }
  # bad controls: {} is valid, {Z} is not
  for (nm in c("m7", "m11", "m12", "m16", "m17", "m18")) {
    g <- dag_parse(cfp_models[[nm]][1])
    expect_true(adjustment_valid(g, character(0), "X", "Y"), label = nm)
    expect_false(adjustment_valid(g, "Z", "X", "Y"), label = nm)
  }
  # neutral controls: both valid
  for (nm in c("m8", "m9", "m13", "m14", "m15")) {
    g <- dag_parse(cfp_models[[nm]][1])
    expect_true(adjustment_valid(g, character(0), "X", "Y"), label = nm)
    expect_true(adjustment_valid(g, "Z", "X", "Y"), label = nm)
  }
})

test_that("butterfly bias: Z is both an M-collider and a confounder", {
  # with U1, U2 latent nothing in {Z} identifies the effect
  g <- dag_parse("dag { U1 [latent] ; U2 [latent] ; U1 -> Z ; U2 -> Z ;
                       U1 -> X ; U2 -> Y ; Z -> X ; Z -> Y ; X -> Y }")
  expect_false(adjustment_valid(g, character(0), "X", "Y"))
  expect_false(adjustment_valid(g, "Z", "X", "Y"))
  expect_false(attr(mv_classify(g, "Z", "X", "Y"), "identified"))
  # observing one parent of the collider restores identification: {Z, U1}
  g2 <- dag_parse("dag { U2 [latent] ; U1 -> Z ; U2 -> Z ;
                        U1 -> X ; U2 -> Y ; Z -> X ; Z -> Y ; X -> Y }")
  sp <- mv_specs(g2, c("Z", "U1"), "X", "Y")
  expect_identical(sp$spec[sp$valid], "Z;U1")
  expect_identical(mv_classify(g2, c("Z", "U1"), "X", "Y")$role, c("required", "required"))
})

test_that("forbidden set is de(cn(X, Y)) plus X, not de(X)", {
  # descendant of X off every causal path, two steps away: not forbidden
  g <- dag_parse("dag { X -> Y ; X -> Z ; Z -> W }")
  expect_setequal(forbidden_set(g, "X", "Y"), c("X", "Y"))
  expect_true(adjustment_valid(g, "W", "X", "Y"))
  # a child of the outcome that is also a child of X: forbidden
  g2 <- dag_parse("dag { X -> Y ; Y -> C ; X -> C }")
  expect_true("C" %in% forbidden_set(g2, "X", "Y"))
  expect_false(adjustment_valid(g2, "C", "X", "Y"))
  # B descends from the mediator M and from an off-path child A of X:
  # B is forbidden (through M), A is not
  g3 <- dag_parse("dag { X -> M ; M -> Y ; X -> A ; A -> B ; M -> B }")
  expect_setequal(forbidden_set(g3, "X", "Y"), c("X", "M", "Y", "B"))
  expect_true(adjustment_valid(g3, "A", "X", "Y"))
  expect_false(adjustment_valid(g3, "B", "X", "Y"))
  # no causal path from X to Y: cn is empty, forb = {X}, and the direct
  # edge Y -> X leaves no admissible set
  g4 <- dag_parse("dag { Y -> X ; Z -> X ; Z -> Y }")
  expect_identical(forbidden_set(g4, "X", "Y"), "X")
  expect_false(adjustment_valid(g4, "Z", "X", "Y"))
})

test_that("mv_decompose arithmetic on a hand-computed input", {
  fits <- data.frame(estimate = c(1, 3, 10, 20, 0), se = c(1, 1, 2, 2, 5),
                     p = c(0.01, 0.2, 0.01, 0.04, 0.9),
                     A = c(TRUE, TRUE, FALSE, FALSE, FALSE),
                     B = c(FALSE, FALSE, TRUE, TRUE, FALSE))
  dec <- mv_decompose(fits, dag_cols = c("A", "B"))
  # world means 2 and 15; population variances 1 and 25
  expect_equal(dec$grand_mean, 8.5)
  expect_equal(dec$var_within, 13)
  expect_equal(dec$var_between, 42.25)
  expect_equal(dec$var_total, 55.25)
  expect_equal(dec$share_between, 42.25 / 55.25)
  expect_equal(dec$per_dag$sd_model, c(sqrt(2), sqrt(50)))
  expect_equal(dec$per_dag$mean_se, c(1, 2))
  expect_equal(dec$per_dag$sig_rate, c(0.5, 1))
  expect_equal(dec$per_dag$robust_ratio, c(2 / sqrt(1 + 2), 15 / sqrt(4 + 50)))
  expect_equal(dec$naive$mean, 6.8)
  # weights 3:1
  dec2 <- mv_decompose(fits, dag_cols = c("A", "B"), weights = c(A = 3, B = 1))
  expect_equal(dec2$grand_mean, 0.75 * 2 + 0.25 * 15)
  expect_equal(dec2$var_within, 0.75 * 1 + 0.25 * 25)
  expect_equal(dec2$var_between, 0.75 * (2 - 5.25)^2 + 0.25 * (15 - 5.25)^2)
  expect_error(mv_decompose(fits, dag_cols = c("A", "B"), weights = c(A = 1, B = 1, C = 1)),
               "not among the DAGs")
  expect_error(mv_decompose(fits), "dag_cols")
  expect_error(mv_decompose(fits, dag_cols = "Q"), "not found")
})

test_that("dag_parse rejects unquoted names with other characters and accepts quoted ones", {
  expect_error(dag_parse("dag { X - > Y }"), "Invalid node name")
  expect_error(dag_parse("dag { X -> Y # comment }"), "Invalid node name")
  g <- dag_parse('dag { "age (years)" -> Y ; X -> Y ; "age (years)" -> X }')
  expect_true("age (years)" %in% g$nodes)
  expect_true(adjustment_valid(g, "age (years)", "X", "Y"))
  expect_error(dag_parse(c("dag { X -> Y }", "dag { Y -> X }")), "single character string")
  expect_identical(dag_parse("")$nodes, character(0))
})

test_that("mv_run input checks and estimation sample", {
  set.seed(2)
  n <- 200
  Z <- stats::rnorm(n); X <- 0.5 * Z + stats::rnorm(n); Y <- X + Z + stats::rnorm(n)
  d <- data.frame(Y, X, Z)
  g <- "dag { Z -> X ; Z -> Y ; X -> Y }"
  expect_error(mv_run(d, "Y", "X", "Q", list(G = g)), "not found in `data`")
  expect_error(mv_run(d, "Y", "X", "Z", list(G = "dag { Z -> X ; Z -> Y ; X -> Y ; W -> Y }"),
                      fixed = "W"), "not found in `data`")
  d$F <- factor(sample(c("a", "b"), n, TRUE))
  expect_error(mv_run(d, "Y", "F", "Z", list(G = "dag { Z -> F ; Z -> Y ; F -> Y }")),
               "numeric or logical")
  # a single dagmv_dag object is accepted
  mv1 <- mv_run(d, "Y", "X", "Z", dag_parse(g))
  expect_identical(colnames(mv1$validity), "G1")
  expect_equal(mv1$n, n)
  # missing values: one estimation sample for all specifications
  d2 <- d; d2$Z[1:10] <- NA
  expect_message(mv2 <- mv_run(d2, "Y", "X", "Z", list(G = g)), "dropping 10 of 200 rows")
  expect_equal(mv2$n, n - 10)
  expect_equal(mv2$fits$estimate[1], unname(stats::coef(stats::lm(Y ~ X, d2[-(1:10), ]))["X"]))
  # a factor covariate is fine
  expect_s3_class(mv_run(d, "Y", "X", c("Z", "F"),
                         list(G = "dag { Z -> X ; Z -> Y ; F -> Y ; X -> Y }")), "dagmv_mv")
  # candidate not in a DAG fails before any model is fitted
  expect_error(mv_run(d, "Y", "X", c("Z", "F"), list(G = g)), "not in the DAG")
})
