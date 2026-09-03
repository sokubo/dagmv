# decompose.R — within/between-DAG decomposition of the multiverse
# distribution, plus Young & Holsteen (2017)-style robustness metrics
# computed both naively (all specifications) and per DAG.

#' Decompose the multiverse distribution of estimates.
#'
#' Weighting: each DAG receives weight w_g (default equal); within a DAG,
#' each valid specification receives equal weight. By the law of total
#' variance, total = within + between, where
#'   within  = sum_g w_g Var_s(est | g)   (sampling + specification noise)
#'   between = Var_g(mean_s(est | g))     (structural uncertainty).
#' The headline quantity is share_between = between / total: the share of
#' multiverse variance attributable to disagreement about causal structure
#' rather than to specification noise within any given structure.
#'
#' @param mv a dagmv_mv object, or a data.frame of stacked fits with
#'   columns estimate, se and one logical validity column per DAG
#'   (colnames given in `dag_cols`).
#' @param weights optional named numeric vector of DAG weights.
#' @param dag_cols when \code{mv} is a data.frame, the names of its
#'   logical validity columns (one per DAG).
#' @return object of class "dagmv_decomp".
#' @export
mv_decompose <- function(mv, weights = NULL, dag_cols = NULL) {
  if (inherits(mv, "dagmv_mv")) {
    fits <- mv$fits; validity <- mv$validity
  } else {
    stopifnot(!is.null(dag_cols))
    fits <- mv; validity <- as.matrix(mv[, dag_cols, drop = FALSE])
  }
  G <- colnames(validity)
  if (is.null(weights)) weights <- setNames(rep(1 / length(G), length(G)), G)
  weights <- weights / sum(weights)

  per_dag <- do.call(rbind, lapply(G, function(g) {
    e <- fits$estimate[validity[, g]]
    se <- fits$se[validity[, g]]
    p <- fits$p[validity[, g]]
    if (!length(e))
      return(data.frame(dag = g, n_specs = 0L, mean = NA, sd_model = NA,
                        mean_se = NA, sign_stab = NA, sig_rate = NA,
                        robust_ratio = NA))
    mu <- mean(e)
    sdm <- if (length(e) > 1) stats::sd(e) else 0
    data.frame(
      dag = g, n_specs = length(e), mean = mu, sd_model = sdm,
      mean_se = mean(se),
      sign_stab = mean(sign(e) == sign(mu)),
      sig_rate = mean(p < 0.05),
      robust_ratio = mu / sqrt(mean(se^2) + sdm^2)
    )
  }))

  ok <- per_dag$n_specs > 0
  w <- weights[per_dag$dag[ok]]; w <- w / sum(w)
  mu_g <- per_dag$mean[ok]
  v_within_g <- vapply(per_dag$dag[ok], function(g) {
    e <- fits$estimate[validity[, g]]
    if (length(e) > 1) stats::var(e) * (length(e) - 1) / length(e) else 0
  }, 0)
  grand <- sum(w * mu_g)
  within <- sum(w * v_within_g)
  between <- sum(w * (mu_g - grand)^2)
  total <- within + between

  # naive (Young-Holsteen style, all specifications pooled)
  e_all <- fits$estimate; se_all <- fits$se; p_all <- fits$p
  mu_n <- mean(e_all); sd_n <- stats::sd(e_all)
  naive <- data.frame(
    n_specs = length(e_all), mean = mu_n, sd_model = sd_n,
    sign_stab = mean(sign(e_all) == sign(mu_n)),
    sig_rate = mean(p_all < 0.05),
    robust_ratio = mu_n / sqrt(mean(se_all^2) + sd_n^2)
  )

  structure(list(per_dag = per_dag, naive = naive, weights = weights,
                 grand_mean = grand, var_within = within,
                 var_between = between, var_total = total,
                 share_between = if (total > 0) between / total else NA),
            class = "dagmv_decomp")
}

#' @export
print.dagmv_decomp <- function(x, digits = 3, ...) {
  cat("== dagmv: within/between-DAG decomposition ==\n\n")
  cat("Naive multiverse (all specifications pooled):\n")
  print(round(x$naive, digits))
  cat("\nPer candidate DAG (valid specifications only):\n")
  pd <- x$per_dag; pd[, -1] <- round(pd[, -1], digits)
  print(pd, row.names = FALSE)
  cat("\nDecomposition of multiverse variance (DAG-weighted):\n")
  cat(sprintf("  total   = %.5f\n", x$var_total))
  cat(sprintf("  within  = %.5f  (sampling + specification noise)\n",
              x$var_within))
  cat(sprintf("  between = %.5f  (structural uncertainty)\n", x$var_between))
  cat(sprintf("  >> share of variance due to structural uncertainty: %.1f%%\n",
              100 * x$share_between))
  invisible(x)
}
