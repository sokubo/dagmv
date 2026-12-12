# mv_run() / mv_decompose(): a world with no admissible adjustment set is
# reported as "not identified by adjustment", kept in the output, and
# excluded from the decomposition with an explicit note -- never silently
# dropped.

sim_data <- function(n = 400, seed = 1) {
  set.seed(seed)
  Z <- stats::rnorm(n); X <- 0.8 * Z + stats::rnorm(n)
  M <- 0.5 * X + stats::rnorm(n)
  Y <- 1 * X + 0.7 * Z + 0.6 * M + stats::rnorm(n)
  C <- X + Y + stats::rnorm(n)
  data.frame(Y, X, Z, M, C)
}

dags3 <- list(
  G_bd  = "dag { Z -> X ; Z -> Y ; X -> M -> Y ; X -> C ; Y -> C }",
  G_alt = "dag { X -> Z ; Z -> Y ; X -> M -> Y ; X -> C ; Y -> C }",
  G_lat = "dag { U [latent]  U -> X ; U -> Y ; Z -> Y ; X -> M -> Y ; X -> C ; Y -> C }"
)
per_dag_cols <- c("dag", "n_specs", "mean", "sd_model", "mean_se",
                  "sign_stab", "sig_rate", "robust_ratio")

test_that("mv_run keeps and flags a world with no admissible set", {
  d <- sim_data()
  expect_message(mv <- mv_run(d, "Y", "X", c("Z", "M", "C"), dags3),
                 "not identified by adjustment.*G_lat")
  expect_s3_class(mv, "dagmv_mv")
  expect_equal(nrow(mv$fits), 8)
  expect_identical(colnames(mv$validity), c("G_bd", "G_alt", "G_lat"))
  expect_identical(mv$identified, c(G_bd = TRUE, G_alt = TRUE, G_lat = FALSE))
  expect_false(any(mv$validity[, "G_lat"]))
  expect_identical(mv$roles$G_lat$role, rep("not identified", 3))
  expect_false(attr(mv$roles$G_lat, "identified"))
  expect_identical(mv$roles$G_bd$role, c("required", "forbidden", "forbidden"))
  expect_identical(mv$roles$G_alt$role, c("forbidden", "forbidden", "forbidden"))
  expect_output(print(mv), "G_lat.*not identified by adjustment")
  # no message when every world is identified
  expect_silent(mv2 <- mv_run(d, "Y", "X", c("Z", "M", "C"), dags3[1:2]))
  expect_true(all(mv2$identified))
})

test_that("mv_decompose keeps the non-identified world with n_specs = 0 and reports it", {
  d <- sim_data()
  mv <- suppressMessages(mv_run(d, "Y", "X", c("Z", "M", "C"), dags3))
  dec <- mv_decompose(mv)
  expect_s3_class(dec, "dagmv_decomp")
  expect_identical(names(dec$per_dag), per_dag_cols)
  expect_identical(dec$per_dag$dag, c("G_bd", "G_alt", "G_lat"))
  r <- dec$per_dag[dec$per_dag$dag == "G_lat", ]
  expect_identical(r$n_specs, 0L)
  expect_true(is.na(r$mean)); expect_true(is.na(r$sd_model))
  expect_true(is.na(r$robust_ratio))
  expect_identical(dec$unidentified, "G_lat")
  expect_identical(dec$identified, c(G_bd = TRUE, G_alt = TRUE, G_lat = FALSE))
  expect_true(dec$equal_weights)
  expect_equal(unname(dec$weights), rep(1 / 3, 3))
  expect_equal(dec$weights_used, c(G_bd = 0.5, G_alt = 0.5, G_lat = 0))
  expect_true(is.finite(dec$share_between))
  # printed report
  expect_output(print(dec), "Not identified by adjustment.*G_lat")
  expect_output(print(dec), "renormalised over the 2 identified worlds")
  expect_output(print(dec), "world weights: equal \\(1/3 each")
  expect_output(print(dec), "weights used \\(identified worlds\\): G_bd = 0.500, G_alt = 0.500")
  expect_output(print(dec), "single admissible specification; within-world variance is mechanically 0")
  expect_output(print(dec), "note: G_bd, G_alt have")
})

test_that("B/W/rho are computed over identified worlds only (law of total variance by hand)", {
  d <- sim_data()
  mv <- suppressMessages(mv_run(d, "Y", "X", c("Z", "M", "C"), dags3))
  dec <- mv_decompose(mv)
  # by hand, over the two identified worlds with equal weights
  e <- mv$fits$estimate; v <- mv$validity
  mu <- c(mean(e[v[, "G_bd"]]), mean(e[v[, "G_alt"]]))
  vw <- vapply(c("G_bd", "G_alt"), function(g) {
    x <- e[v[, g]]; if (length(x) > 1) stats::var(x) * (length(x) - 1) / length(x) else 0
  }, 0)
  grand <- mean(mu)
  between <- mean((mu - grand)^2); within <- mean(vw)
  expect_equal(dec$grand_mean, grand)
  expect_equal(dec$var_between, between)
  expect_equal(dec$var_within, within)
  expect_equal(dec$var_total, dec$var_within + dec$var_between)
  expect_equal(dec$share_between, between / (between + within))
  # the non-identified world does not move the decomposition
  dec2 <- mv_decompose(suppressMessages(mv_run(d, "Y", "X", c("Z", "M", "C"), dags3[1:2])))
  expect_equal(dec2$share_between, dec$share_between)
  expect_equal(dec2$var_total, dec$var_total)
  expect_length(dec2$unidentified, 0)
  expect_output(print(dec2), "world weights: equal \\(1/2 each")
  expect_false(any(grepl("Not identified", utils::capture.output(print(dec2)))))
})

test_that("supplied weights are renormalised over identified worlds and reported", {
  d <- sim_data()
  mv <- suppressMessages(mv_run(d, "Y", "X", c("Z", "M", "C"), dags3))
  dec <- mv_decompose(mv, weights = c(G_bd = 0.5, G_alt = 0.25, G_lat = 0.25))
  expect_false(dec$equal_weights)
  expect_equal(dec$weights, c(G_bd = 0.5, G_alt = 0.25, G_lat = 0.25))
  expect_equal(dec$weights_used, c(G_bd = 2 / 3, G_alt = 1 / 3, G_lat = 0))
  expect_output(print(dec), "world weights \\(as supplied, normalised\\)")
  expect_output(print(dec), "G_bd = 0.667, G_alt = 0.333")
  # weights given in a different order, or unnamed, are matched to DAGs
  dec_b <- mv_decompose(mv, weights = c(G_lat = 1, G_alt = 1, G_bd = 2))
  expect_equal(dec_b$weights_used, dec$weights_used)
  dec_c <- mv_decompose(mv, weights = c(2, 1, 1))
  expect_equal(dec_c$weights_used, dec$weights_used)
  expect_error(mv_decompose(mv, weights = c(G_bd = 1)), "missing an entry")
  expect_error(mv_decompose(mv, weights = c(G_bd = 1, G_alt = -1, G_lat = 1)), "non-negative")
  expect_error(mv_decompose(mv, weights = c(G_bd = 0, G_alt = 0, G_lat = 1)), "All weight")
})

test_that("data.frame path (dag_cols) matches the object path and keeps the world", {
  d <- sim_data()
  mv <- suppressMessages(mv_run(d, "Y", "X", c("Z", "M", "C"), dags3))
  stacked <- cbind(mv$fits, mv$validity)
  dec_df <- mv_decompose(stacked, dag_cols = colnames(mv$validity))
  dec_ob <- mv_decompose(mv)
  expect_equal(dec_df$per_dag, dec_ob$per_dag)
  expect_equal(dec_df$share_between, dec_ob$share_between)
  expect_identical(dec_df$unidentified, "G_lat")
  # no p column: sig_rate is NA but the rest is unchanged
  dec_np <- mv_decompose(stacked[, setdiff(names(stacked), "p")],
                         dag_cols = colnames(mv$validity))
  expect_true(all(is.na(dec_np$per_dag$sig_rate)))
  expect_equal(dec_np$per_dag$mean, dec_ob$per_dag$mean)
  expect_error(mv_decompose(stacked), "dag_cols")
})

test_that("all worlds unidentified: warning and NA decomposition, worlds still listed", {
  d <- sim_data()
  mv <- suppressMessages(mv_run(d, "Y", "X", c("Z", "M", "C"), dags3[3]))
  expect_warning(dec <- mv_decompose(mv), "No candidate DAG has an admissible specification")
  expect_identical(dec$unidentified, "G_lat")
  expect_true(is.na(dec$share_between)); expect_true(is.na(dec$var_total))
  expect_identical(dec$per_dag$n_specs, 0L)
  expect_output(print(dec), "undefined")
})

test_that("single-spec note is absent when every world has several admissible specs", {
  d <- sim_data()
  g <- "dag { Z -> X ; Z -> Y ; X -> Y ; P -> Y }"      # Z required, P optional
  d$P <- stats::rnorm(nrow(d))
  mv <- mv_run(d, "Y", "X", c("Z", "P"), list(G = g))
  expect_equal(sum(mv$validity[, "G"]), 2)
  dec <- mv_decompose(mv)
  expect_length(dec$single_spec, 0)
  expect_false(any(grepl("mechanically 0", utils::capture.output(print(dec)))))
  expect_true(dec$var_within > 0)
  expect_equal(dec$var_between, 0)
})

test_that("fixed covariates that are DAG nodes count towards admissibility", {
  d <- sim_data(); d$W <- stats::rnorm(nrow(d))
  # Z is a baseline confounder held fixed; the only contested control is M
  g <- dag_parse("dag { Z -> X ; Z -> Y ; X -> M -> Y }")
  sp <- mv_specs(g, "M", "X", "Y", fixed = "Z")
  expect_identical(sp$valid, c(TRUE, FALSE))
  expect_identical(mv_specs(g, "M", "X", "Y")$valid, c(FALSE, FALSE))   # unchanged default
  expect_identical(mv_classify(g, "M", "X", "Y", fixed = "Z")$role, "forbidden")
  expect_false(attr(mv_classify(g, "M", "X", "Y"), "identified"))
  # non-node fixed terms are fitted but ignored for admissibility
  mv <- mv_run(d, "Y", "X", "M", list(G = g), fixed = c("Z", "W"))
  expect_identical(unname(mv$validity[, "G"]), c(TRUE, FALSE))
  expect_true(mv$identified[["G"]])
  expect_identical(mv$fixed, c("Z", "W"))
  expect_equal(mv$fits$estimate[1],
               unname(stats::coef(stats::lm(Y ~ X + Z + W, d))["X"]))
  # without the fixed confounder the same world is (correctly) not identified
  expect_message(mv0 <- mv_run(d, "Y", "X", "M", list(G = g)), "not identified")
  expect_false(mv0$identified[["G"]])
})

test_that("mv_plot draws a non-identified world as an empty labelled panel", {
  skip_if_not_installed("ggplot2")
  d <- sim_data()
  mv <- suppressMessages(mv_run(d, "Y", "X", c("Z", "M", "C"), dags3))
  expect_s3_class(p <- mv_plot(mv, true_effect = 1), "ggplot")
  expect_identical(levels(p$data$dag), c("G_bd", "G_alt", "G_lat"))
  expect_true(any(vapply(p$layers, function(l) inherits(l$geom, "GeomText"), TRUE)))
  # prebuilt stacked data.frame path unchanged
  st <- data.frame(estimate = stats::rnorm(40), dag = rep(c("A", "naive"), each = 20))
  expect_s3_class(mv_plot(st), "ggplot")
})

test_that("mv_run fits each unique specification once and maps validity per DAG", {
  d <- sim_data()
  mv <- suppressMessages(mv_run(d, "Y", "X", c("Z", "M", "C"), dags3))
  expect_identical(mv$fits$spec, c("", "Z", "M", "Z;M", "C", "Z;C", "M;C", "Z;M;C"))
  expect_equal(mv$fits$estimate[mv$fits$spec == "Z"],
               unname(stats::coef(stats::lm(Y ~ X + Z, d))["X"]))
  expect_identical(which(mv$validity[, "G_bd"]), 2L)      # only {Z}
  expect_identical(which(mv$validity[, "G_alt"]), 1L)     # only {}
})

test_that("fixed terms outside the graph are named in a message, not ignored silently", {
  g <- dag_parse("dag { Z -> X ; Z -> Y ; X -> Y }")
  expect_message(mv_specs(g, "Z", "X", "Y", fixed = "W2"), "not checked by the adjustment criterion")
  expect_silent(mv_specs(g, "Z", "X", "Y", fixed = character(0)))
  set.seed(1); d <- data.frame(Z = rnorm(50)); d$X <- d$Z + rnorm(50); d$Y <- d$X + d$Z + rnorm(50); d$W2 <- rnorm(50)
  expect_message(mv_run(d, "Y", "X", "Z", list(g = g), fixed = "W2"), "not nodes of any candidate graph: W2")
})

test_that("a logical exposure is coded 0/1, so its coefficient is reported", {
  # R names the coefficient of a logical term "XTRUE"; before 0.1.4 the
  # estimate of a logical exposure was therefore recorded as NA.
  set.seed(2)
  n <- 300
  Z <- stats::rnorm(n); X <- (0.8 * Z + stats::rnorm(n)) > 0
  Y <- 1 * X + 0.7 * Z + stats::rnorm(n)
  d <- data.frame(Y, X, Z)
  g <- "dag { Z -> X ; Z -> Y ; X -> Y }"
  mv_lgl <- mv_run(d, "Y", "X", "Z", list(G = g))
  expect_false(anyNA(mv_lgl$fits$estimate))
  d$X <- as.numeric(d$X)
  mv_num <- mv_run(d, "Y", "X", "Z", list(G = g))
  expect_equal(mv_lgl$fits, mv_num$fits)
  expect_equal(mv_lgl$fits$estimate[2],
               unname(stats::coef(stats::lm(Y ~ X + Z, d))["X"]))
})

test_that("specifications without an estimate are excluded and counted", {
  # before 0.1.4 one NA estimate turned the world's metrics, and with them
  # the whole decomposition, into NA, and the print method then blamed the
  # graphs ("no candidate DAG has an admissible specification")
  fits <- data.frame(estimate = c(1, NA, 3, 10, 20), se = c(1, 1, 1, 2, 2),
                     A = c(TRUE, TRUE, TRUE, FALSE, FALSE),
                     B = c(FALSE, FALSE, FALSE, TRUE, TRUE))
  expect_warning(dec <- mv_decompose(fits, dag_cols = c("A", "B")),
                 "1 specification\\(s\\) without an estimate")
  expect_identical(dec$per_dag$n_specs, c(2L, 2L))
  expect_identical(dec$n_missing, c(A = 1L, B = 0L))
  expect_identical(dec$n_missing_total, 1L)
  expect_equal(dec$per_dag$mean, c(2, 15))
  expect_equal(dec$var_within, (1 + 25) / 2)
  expect_equal(dec$var_between, 42.25)
  expect_equal(dec$naive$n_specs, 4L)
  expect_equal(dec$naive$mean, 8.5)
  expect_output(print(dec), "1 specification without an estimate")
  # no missing estimate: no warning, nothing counted
  fits$estimate[2] <- 2
  expect_silent(dec0 <- mv_decompose(fits, dag_cols = c("A", "B")))
  expect_identical(dec0$n_missing_total, 0L)
})

test_that("an identified world whose admissible fits all failed is not called unidentified", {
  fits <- data.frame(estimate = c(NA, 10, 20), se = c(NA, 2, 2),
                     A = c(TRUE, FALSE, FALSE), B = c(FALSE, TRUE, TRUE),
                     C = c(FALSE, FALSE, FALSE))
  dec <- suppressWarnings(mv_decompose(fits, dag_cols = c("A", "B", "C")))
  expect_identical(dec$unidentified, "C")
  expect_identical(dec$no_estimate, "A")
  expect_identical(dec$identified, c(A = TRUE, B = TRUE, C = FALSE))
  expect_equal(dec$weights_used, c(A = 0, B = 1, C = 0))
  expect_equal(dec$var_between, 0)
  expect_output(print(dec), "Identified, but no admissible specification has an estimate.*A")
  expect_output(print(dec), "renormalised over the 1 estimable world\\.")
  # every admissible fit failed: the decomposition is undefined, for that reason
  fits_na <- data.frame(estimate = c(NA, 10), se = c(NA, 2),
                        A = c(TRUE, FALSE), C = c(FALSE, FALSE))
  w <- character(0)
  dec_na <- withCallingHandlers(mv_decompose(fits_na, dag_cols = c("A", "C")),
                                warning = function(cnd) {
                                  w <<- c(w, conditionMessage(cnd))
                                  invokeRestart("muffleWarning")
                                })
  expect_true(any(grepl("No admissible specification has an estimate", w)))
  expect_true(any(grepl("without an estimate \\(failed or aliased fit\\)", w)))
  expect_output(print(dec_na), "undefined: no admissible specification has an estimate")
})

test_that("a candidate pool above the limit is refused before enumeration", {
  ctrl <- paste0("C", 1:21)
  g <- dag_parse(paste0("dag { X -> Y ; ", paste0(ctrl, " -> Y", collapse = " ; "), " }"))
  expect_error(mv_specs(g, ctrl, "X", "Y"), "21 candidate controls, that is 2,097,152 specifications; the limit is 20")
  d <- as.data.frame(matrix(stats::rnorm(50 * 23), 50, dimnames = list(NULL, c("X", "Y", ctrl))))
  expect_error(mv_run(d, "Y", "X", ctrl, list(G = g)), "the limit is 20")
  old <- options(dagmv.max_controls = 2)
  on.exit(options(old))
  expect_error(mv_specs(g, ctrl[1:3], "X", "Y"), "the limit is 2\\.")
  expect_identical(nrow(mv_specs(g, ctrl[1:2], "X", "Y")), 4L)
  options(dagmv.max_controls = 100)                  # capped at 30
  ctrl31 <- paste0("C", 1:31)
  g31 <- dag_parse(paste0("dag { X -> Y ; ", paste0(ctrl31, " -> Y", collapse = " ; "), " }"))
  expect_error(mv_specs(g31, ctrl31, "X", "Y"), "the limit is 30\\.")
})
