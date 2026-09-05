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
#' Worlds without an admissible set. A candidate DAG under which no
#' specification is admissible (the effect is not identified by adjustment
#' within the candidate pool) is \emph{kept} in \code{per_dag} with
#' \code{n_specs = 0} and \code{NA} metrics, is listed in
#' \code{unidentified}, and is excluded from the within/between
#' decomposition, whose weights are renormalised over the identified worlds
#' (\code{weights_used}). The print method reports this explicitly.
#'
#' @param mv a dagmv_mv object, or a data.frame of stacked fits with
#'   columns estimate, se and one logical validity column per DAG
#'   (colnames given in `dag_cols`).
#' @param weights optional named numeric vector of DAG weights (default:
#'   equal weights, 1/G each).
#' @param dag_cols when \code{mv} is a data.frame, the names of its
#'   logical validity columns (one per DAG).
#' @return object of class "dagmv_decomp": a list with elements
#'   \code{per_dag} (data.frame: dag, n_specs, mean, sd_model, mean_se,
#'   sign_stab, sig_rate, robust_ratio), \code{naive}, \code{weights}
#'   (as supplied, normalised over all worlds), \code{weights_used}
#'   (renormalised over identified worlds), \code{equal_weights},
#'   \code{identified} (named logical), \code{unidentified} (character),
#'   \code{single_spec} (worlds with exactly one admissible specification,
#'   whose within-world variance is mechanically 0), \code{grand_mean},
#'   \code{var_within}, \code{var_between}, \code{var_total},
#'   \code{share_between}.
#' @export
mv_decompose <- function(mv, weights = NULL, dag_cols = NULL) {
  if (inherits(mv, "dagmv_mv")) {
    fits <- mv$fits; validity <- mv$validity
  } else {
    stopifnot(!is.null(dag_cols))
    fits <- mv; validity <- as.matrix(mv[, dag_cols, drop = FALSE])
    storage.mode(validity) <- "logical"
  }
  for (v in c("estimate", "se"))
    if (is.null(fits[[v]])) stop("`mv` must provide a column '", v, "'.")
  if (is.null(fits[["p"]])) fits$p <- NA_real_   # sig_rate then reports NA
  G <- colnames(validity)
  if (is.null(G) || !length(G)) stop("No DAG validity columns found.")
  equal_weights <- is.null(weights)
  if (equal_weights) weights <- setNames(rep(1 / length(G), length(G)), G)
  if (is.null(names(weights))) {
    if (length(weights) != length(G))
      stop("`weights` must be named by DAG or have one entry per DAG.")
    names(weights) <- G
  }
  if (length(setdiff(G, names(weights))))
    stop("`weights` is missing an entry for: ",
         paste(setdiff(G, names(weights)), collapse = ", "))
  weights <- weights[G]
  if (any(!is.finite(weights)) || any(weights < 0) || sum(weights) <= 0)
    stop("`weights` must be non-negative and sum to a positive number.")
  weights <- weights / sum(weights)

  per_dag <- do.call(rbind, lapply(G, function(g) {
    e <- fits$estimate[validity[, g]]
    se <- fits$se[validity[, g]]
    p <- fits$p[validity[, g]]
    if (!length(e))
      return(data.frame(dag = g, n_specs = 0L, mean = NA_real_,
                        sd_model = NA_real_, mean_se = NA_real_,
                        sign_stab = NA_real_, sig_rate = NA_real_,
                        robust_ratio = NA_real_, stringsAsFactors = FALSE))
    mu <- mean(e)
    sdm <- if (length(e) > 1) stats::sd(e) else 0
    data.frame(
      dag = g, n_specs = length(e), mean = mu, sd_model = sdm,
      mean_se = mean(se),
      sign_stab = mean(sign(e) == sign(mu)),
      sig_rate = mean(p < 0.05),
      robust_ratio = mu / sqrt(mean(se^2) + sdm^2),
      stringsAsFactors = FALSE
    )
  }))

  identified <- setNames(per_dag$n_specs > 0, per_dag$dag)
  unidentified <- per_dag$dag[!identified]
  single_spec <- per_dag$dag[per_dag$n_specs == 1]
  ok <- identified

  if (!any(ok)) {
    warning("No candidate DAG has an admissible specification within the ",
            "candidate pool; the decomposition is undefined.")
    weights_used <- setNames(rep(NA_real_, length(G)), G)
    grand <- within <- between <- total <- NA_real_
  } else {
    w <- weights[per_dag$dag[ok]]
    if (sum(w) <= 0)
      stop("All weight is on worlds with no admissible specification.")
    w <- w / sum(w)
    weights_used <- setNames(rep(0, length(G)), G); weights_used[names(w)] <- w
    mu_g <- per_dag$mean[ok]
    v_within_g <- vapply(per_dag$dag[ok], function(g) {
      e <- fits$estimate[validity[, g]]
      if (length(e) > 1) stats::var(e) * (length(e) - 1) / length(e) else 0
    }, 0)
    grand <- sum(w * mu_g)
    within <- sum(w * v_within_g)
    between <- sum(w * (mu_g - grand)^2)
    total <- within + between
  }

  # naive (Young-Holsteen style, all specifications pooled)
  e_all <- fits$estimate; se_all <- fits$se; p_all <- fits$p
  mu_n <- mean(e_all); sd_n <- if (length(e_all) > 1) stats::sd(e_all) else 0
  naive <- data.frame(
    n_specs = length(e_all), mean = mu_n, sd_model = sd_n,
    sign_stab = mean(sign(e_all) == sign(mu_n)),
    sig_rate = mean(p_all < 0.05),
    robust_ratio = mu_n / sqrt(mean(se_all^2) + sd_n^2)
  )

  structure(list(per_dag = per_dag, naive = naive, weights = weights,
                 weights_used = weights_used, equal_weights = equal_weights,
                 identified = identified, unidentified = unidentified,
                 single_spec = single_spec,
                 grand_mean = grand, var_within = within,
                 var_between = between, var_total = total,
                 share_between = if (isTRUE(total > 0)) between / total else NA_real_),
            class = "dagmv_decomp")
}

#' @export
print.dagmv_decomp <- function(x, digits = 3, ...) {
  cat("== dagmv: within/between-DAG decomposition ==\n\n")
  cat("Naive multiverse (all specifications pooled):\n")
  print(round(x$naive, digits))
  cat("\nPer candidate DAG (admissible specifications only):\n")
  pd <- x$per_dag; pd[, -1] <- round(pd[, -1], digits)
  print(pd, row.names = FALSE)
  n_id <- sum(x$identified)
  if (length(x$unidentified)) {
    cat(sprintf(paste0("\nNot identified by adjustment (no admissible subset of ",
                       "the candidate pool): %s\n  These worlds are kept above ",
                       "with n_specs = 0 and excluded from the decomposition; ",
                       "world weights are renormalised over the %d identified ",
                       "world%s.\n"),
                paste(x$unidentified, collapse = "; "), n_id,
                if (n_id == 1) "" else "s"))
  }
  cat("\nDecomposition of multiverse variance (DAG-weighted):\n")
  if (isTRUE(x$equal_weights)) {
    cat(sprintf("  world weights: equal (1/%d each; pass `weights` to override)\n",
                length(x$weights)))
  } else {
    cat("  world weights (as supplied, normalised):",
        paste(sprintf("%s = %.3f", names(x$weights), x$weights), collapse = ", "),
        "\n")
  }
  if (length(x$unidentified) && n_id > 0)
    cat("  weights used (identified worlds):",
        paste(sprintf("%s = %.3f", names(x$weights_used)[x$identified],
                      x$weights_used[x$identified]), collapse = ", "), "\n")
  if (is.na(x$var_total)) {
    cat("  (undefined: no candidate DAG has an admissible specification)\n")
    return(invisible(x))
  }
  cat(sprintf("  total   = %.5f\n", x$var_total))
  cat(sprintf("  within  = %.5f  (sampling + specification noise)\n",
              x$var_within))
  cat(sprintf("  between = %.5f  (structural uncertainty)\n", x$var_between))
  if (is.na(x$share_between)) {
    cat("  >> share of variance due to structural uncertainty: undefined (total variance is 0)\n")
  } else {
    cat(sprintf("  >> share of variance due to structural uncertainty: %.1f%%\n",
                100 * x$share_between))
  }
  if (length(x$single_spec))
    cat(sprintf(paste0("  note: %s ha%s a single admissible specification; ",
                       "within-world variance is mechanically 0 there.\n"),
                paste(x$single_spec, collapse = ", "),
                if (length(x$single_spec) == 1) "s" else "ve"))
  invisible(x)
}
