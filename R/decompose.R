# decompose.R: within/between-DAG decomposition of the multiverse
# distribution, plus Young & Holsteen (2017)-style robustness metrics
# computed both naively (all specifications) and per DAG.

#' Decompose the multiverse distribution of estimates
#'
#' Each candidate DAG \eqn{g} receives a weight \eqn{w_g} (equal by
#' default); within a DAG, each admissible specification receives equal
#' weight. By the law of total variance,
#' \deqn{\mathrm{total} = \mathrm{within} + \mathrm{between},}
#' where \eqn{\mathrm{within} = \sum_g w_g \mathrm{Var}_s(\hat\beta \mid g)}
#' (sampling and specification noise inside a world) and
#' \eqn{\mathrm{between} = \sum_g w_g (\bar\beta_g - \bar\beta)^2}
#' (structural uncertainty). \eqn{\mathrm{Var}_s} is the variance over the
#' admissible specifications with divisor \eqn{n_g}, so that the identity
#' holds exactly; \code{sd_model} in \code{per_dag} is the sample standard
#' deviation (divisor \eqn{n_g - 1}) as in Young and Holsteen (2017). The
#' headline quantity is \code{share_between = between / total}: the share
#' of multiverse variance attributable to disagreement about causal
#' structure rather than to specification noise within any one structure.
#'
#' Per-DAG metrics follow Young and Holsteen (2017): \code{mean},
#' \code{sd_model} (modelling distribution), \code{mean_se} (mean sampling
#' standard error), \code{sign_stab} (share of estimates with the sign of
#' the mean), \code{sig_rate} (share with \eqn{p < 0.05}) and
#' \code{robust_ratio} (mean divided by the total standard error
#' \eqn{\sqrt{\overline{se^2} + sd_{model}^2}}). \code{naive} reports the
#' same metrics over all specifications pooled, ignoring the graphs.
#'
#' A candidate DAG under which no specification is admissible (the effect
#' is not identified by adjustment within the candidate pool) is kept in
#' \code{per_dag} with \code{n_specs = 0} and \code{NA} metrics, is listed
#' in \code{unidentified}, and is excluded from the decomposition, whose
#' weights are renormalised over the identified worlds
#' (\code{weights_used}). The print method reports this.
#'
#' A specification without an estimate (a failed or aliased fit, which
#' \code{\link{mv_run}} records as \code{NA}) carries no information about
#' the effect. It is excluded from every metric, per world and pooled, and
#' from the decomposition, with a warning; \code{n_missing} counts these
#' specifications per world. An identified world whose admissible
#' specifications all lack an estimate is listed in \code{no_estimate}
#' rather than in \code{unidentified}, and is excluded from the
#' decomposition in the same way.
#'
#' @param mv a \code{dagmv_mv} object from \code{\link{mv_run}}, or a
#'   data.frame of stacked fits with columns \code{estimate}, \code{se},
#'   optionally \code{p}, and one logical validity column per DAG (named in
#'   \code{dag_cols}).
#' @param weights optional numeric vector of DAG weights, named by DAG or
#'   given in the order of the DAGs; normalised to sum to one. Default:
#'   equal weights.
#' @param dag_cols when \code{mv} is a data.frame, the names of its
#'   logical validity columns (one per DAG).
#' @return An object of class \code{"dagmv_decomp"}: a list with elements
#'   \code{per_dag} (data.frame: \code{dag, n_specs, mean, sd_model,
#'   mean_se, sign_stab, sig_rate, robust_ratio}; \code{n_specs} counts the
#'   admissible specifications with an estimate), \code{naive},
#'   \code{weights} (as supplied, normalised over all worlds),
#'   \code{weights_used} (renormalised over identified worlds),
#'   \code{equal_weights}, \code{identified} (named logical),
#'   \code{unidentified} (character), \code{no_estimate} (character:
#'   identified worlds without any estimate), \code{n_missing} (named
#'   integer: admissible specifications without an estimate, per world),
#'   \code{n_missing_total} (specifications without an estimate),
#'   \code{single_spec} (worlds with exactly one admissible specification,
#'   whose within-world variance is mechanically 0), \code{grand_mean},
#'   \code{var_within}, \code{var_between}, \code{var_total} and
#'   \code{share_between}.
#' @references
#' Young, C. and Holsteen, K. (2017). Model uncertainty and robustness: a
#' computational framework for multimodel analysis. \emph{Sociological
#' Methods & Research}, 46(1), 3-40.
#' @examples
#' # a hand-checkable input: two worlds, two admissible specifications each
#' fits <- data.frame(estimate = c(1, 3, 10, 20, 0), se = c(1, 1, 2, 2, 5),
#'                    A = c(TRUE, TRUE, FALSE, FALSE, FALSE),
#'                    B = c(FALSE, FALSE, TRUE, TRUE, FALSE))
#' dec <- mv_decompose(fits, dag_cols = c("A", "B"))
#' dec$var_within    # (1 + 25) / 2 = 13
#' dec$var_between   # ((2 - 8.5)^2 + (15 - 8.5)^2) / 2 = 42.25
#' dec
#' mv_decompose(fits, dag_cols = c("A", "B"), weights = c(A = 3, B = 1))
#' @export
mv_decompose <- function(mv, weights = NULL, dag_cols = NULL) {
  if (inherits(mv, "dagmv_mv")) {
    fits <- mv$fits; validity <- mv$validity
  } else {
    if (!is.data.frame(mv))
      stop("`mv` must be a dagmv_mv object or a data.frame of stacked fits.")
    if (is.null(dag_cols))
      stop("With a data.frame input, name the logical validity columns in `dag_cols`.")
    if (length(setdiff(dag_cols, names(mv))))
      stop("`dag_cols` not found in `mv`: ",
           paste(setdiff(dag_cols, names(mv)), collapse = ", "), ".")
    fits <- mv; validity <- as.matrix(mv[, dag_cols, drop = FALSE])
    storage.mode(validity) <- "logical"
  }
  for (v in c("estimate", "se"))
    if (is.null(fits[[v]])) stop("`mv` must provide a column '", v, "'.")
  if (is.null(fits[["p"]])) fits$p <- NA_real_   # sig_rate then reports NA
  # A specification without an estimate (failed or aliased fit) is left out
  # of every metric and of the decomposition, and counted.
  miss <- is.na(fits$estimate) | is.na(fits$se)
  if (any(miss))
    warning(sum(miss), " specification(s) without an estimate (failed or aliased fit) ",
            "excluded from the metrics and the decomposition.")
  G <- colnames(validity)
  if (is.null(G) || !length(G)) stop("No DAG validity columns found.")
  equal_weights <- is.null(weights)
  if (equal_weights) weights <- setNames(rep(1 / length(G), length(G)), G)
  if (!is.numeric(weights)) stop("`weights` must be numeric.")
  if (is.null(names(weights))) {
    if (length(weights) != length(G))
      stop("`weights` must be named by DAG or have one entry per DAG.")
    names(weights) <- G
  }
  if (length(setdiff(G, names(weights))))
    stop("`weights` is missing an entry for: ",
         paste(setdiff(G, names(weights)), collapse = ", "))
  if (length(setdiff(names(weights), G)))
    stop("`weights` names not among the DAGs: ",
         paste(setdiff(names(weights), G), collapse = ", "))
  weights <- weights[G]
  if (any(!is.finite(weights)) || any(weights < 0) || sum(weights) <= 0)
    stop("`weights` must be non-negative and sum to a positive number.")
  weights <- weights / sum(weights)

  use <- validity & !miss
  per_dag <- do.call(rbind, lapply(G, function(g) {
    e <- fits$estimate[use[, g]]
    se <- fits$se[use[, g]]
    p <- fits$p[use[, g]]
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

  n_missing <- setNames(as.integer(colSums(validity & miss)), G)
  identified <- setNames(per_dag$n_specs + n_missing > 0, per_dag$dag)
  unidentified <- per_dag$dag[!identified]
  no_estimate <- per_dag$dag[identified & per_dag$n_specs == 0]
  single_spec <- per_dag$dag[per_dag$n_specs == 1]
  ok <- setNames(per_dag$n_specs > 0, per_dag$dag)

  if (!any(ok)) {
    if (any(identified))
      warning("No admissible specification has an estimate; the decomposition ",
              "is undefined.")
    else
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
      e <- fits$estimate[use[, g]]
      if (length(e) > 1) var(e) * (length(e) - 1) / length(e) else 0
    }, 0)
    grand <- sum(w * mu_g)
    within <- sum(w * v_within_g)
    between <- sum(w * (mu_g - grand)^2)
    total <- within + between
  }

  # naive (Young-Holsteen style, all specifications pooled)
  e_all <- fits$estimate[!miss]; se_all <- fits$se[!miss]; p_all <- fits$p[!miss]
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
                 no_estimate = no_estimate, n_missing = n_missing,
                 n_missing_total = sum(miss), single_spec = single_spec,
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
  n_used <- sum(x$per_dag$n_specs > 0)
  no_est <- if (is.null(x$no_estimate)) character(0) else x$no_estimate
  if (length(x$unidentified)) {
    cat(sprintf(paste0("\nNot identified by adjustment (no admissible subset of ",
                       "the candidate pool): %s\n  These worlds are kept above ",
                       "with n_specs = 0 and excluded from the decomposition; ",
                       "world weights are renormalised over the %d %s ",
                       "world%s.\n"),
                paste(x$unidentified, collapse = "; "), n_used,
                if (length(no_est)) "estimable" else "identified",
                if (n_used == 1) "" else "s"))
  }
  if (length(no_est))
    cat(sprintf(paste0("\nIdentified, but no admissible specification has an ",
                       "estimate (failed or aliased fits): %s\n  These worlds ",
                       "are kept above with n_specs = 0 and excluded from the ",
                       "decomposition.\n"), paste(no_est, collapse = "; ")))
  if (isTRUE(x$n_missing_total > 0))
    cat(sprintf(paste0("\n%d specification%s without an estimate (failed or aliased ",
                       "fit) %s excluded from every metric above.\n"),
                x$n_missing_total, if (x$n_missing_total == 1) "" else "s",
                if (x$n_missing_total == 1) "is" else "are"))
  cat("\nDecomposition of multiverse variance (DAG-weighted):\n")
  if (isTRUE(x$equal_weights)) {
    cat(sprintf("  world weights: equal (1/%d each; pass `weights` to override)\n",
                length(x$weights)))
  } else {
    cat("  world weights (as supplied, normalised):",
        paste(sprintf("%s = %.3f", names(x$weights), x$weights), collapse = ", "),
        "\n")
  }
  used <- x$per_dag$n_specs > 0
  if ((length(x$unidentified) || length(no_est)) && n_used > 0)
    cat(sprintf("  weights used (%s worlds):", if (length(no_est)) "estimable" else "identified"),
        paste(sprintf("%s = %.3f", names(x$weights_used)[used],
                      x$weights_used[used]), collapse = ", "), "\n")
  if (is.na(x$var_total)) {
    if (n_id > 0)
      cat("  (undefined: no admissible specification has an estimate)\n")
    else
      cat("  (undefined: no candidate DAG has an admissible specification)\n")
    return(invisible(x))
  }
  cat(sprintf("  total   = %.5f\n", x$var_total))
  cat(sprintf("  within  = %.5f  (specification dispersion within worlds)\n",
              x$var_within))
  cat(sprintf("  between = %.5f  (dispersion between worlds)\n", x$var_between))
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
