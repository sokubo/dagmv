# multiverse.R — specification enumeration, role classification,
# multiverse estimation across candidate DAGs.

#' Enumerate all subsets of candidate controls and their validity under a DAG.
#'
#' @param g a dagmv_dag.
#' @param controls character vector of candidate ("questionable") controls.
#' @param exposure,outcome node names (default: tagged in the DAG).
#' @return data.frame: spec_id, spec (";"-collapsed control set), k, valid.
#' @export
mv_specs <- function(g, controls, exposure = g$exposure, outcome = g$outcome) {
  J <- length(controls)
  ids <- 0:(2^J - 1)
  subs <- lapply(ids, function(i) controls[bitwAnd(i, 2^(seq_len(J) - 1)) > 0])
  data.frame(
    spec_id = ids + 1L,
    spec    = vapply(subs, function(s) paste(s, collapse = ";"), ""),
    k       = vapply(subs, length, 0L),
    valid   = vapply(subs, function(s)
                adjustment_valid(g, s, exposure, outcome), TRUE),
    stringsAsFactors = FALSE
  )
}

#' Classify each candidate control as required / forbidden / optional.
#'
#' A control is \emph{required} if it appears in every valid subset,
#' \emph{forbidden} if it appears in none, and \emph{optional} otherwise.
#'
#' @param g a dagmv_dag object (one candidate graph).
#' @param controls character vector of candidate control names.
#' @param exposure,outcome node names (default: as declared in the DAG).
#' @return data.frame with columns \code{control} and \code{role}.
#' @export
mv_classify <- function(g, controls, exposure = g$exposure, outcome = g$outcome) {
  sp <- mv_specs(g, controls, exposure, outcome)
  vs <- sp$spec[sp$valid]
  if (!length(vs))
    stop("No valid adjustment set exists within the candidate pool for this DAG.")
  in_set <- function(ctrl, spec) ctrl %in% strsplit(spec, ";")[[1]]
  role <- vapply(controls, function(ctrl) {
    hits <- vapply(vs, function(s) in_set(ctrl, s), TRUE)
    if (all(hits)) "required" else if (!any(hits)) "forbidden" else "optional"
  }, "")
  data.frame(control = controls, role = role, row.names = NULL,
             stringsAsFactors = FALSE)
}

#' Run the multiverse across candidate DAGs.
#'
#' Fits each unique specification once, then maps validity per DAG.
#' Currently supports engine "lm" (cross-sectional OLS) and "feols"
#' (panel fixed effects via the fixest package, if installed; pass the
#' fixed-effects part in `fe`, e.g. fe = "id + year").
#'
#' @param data data.frame.
#' @param outcome,exposure column names.
#' @param controls character vector of candidate controls (columns of data).
#' @param dags named list of DAG strings or dagmv_dag objects. Every DAG
#'   must tag or share the same exposure/outcome names.
#' @param fixed character vector of always-included covariates (optional).
#' @param engine "lm", "negbin" (MASS::glm.nb, for count outcomes), or
#'   "feols" (fixest, for panel fixed effects).
#' @param fe fixed-effects specification for feols (e.g. "pid + wave").
#' @return object of class "dagmv_mv".
#' @export
mv_run <- function(data, outcome, exposure, controls, dags,
                   fixed = character(0), engine = c("lm", "negbin", "feols"),
                   fe = NULL) {
  engine <- match.arg(engine)
  dags <- lapply(dags, function(d) if (inherits(d, "dagmv_dag")) d else dag_parse(d))
  if (is.null(names(dags)) || any(!nzchar(names(dags))))
    names(dags) <- paste0("G", seq_along(dags))

  # unique subsets (shared across DAGs)
  J <- length(controls)
  ids <- 0:(2^J - 1)
  subs <- lapply(ids, function(i) controls[bitwAnd(i, 2^(seq_len(J) - 1)) > 0])
  spec_lab <- vapply(subs, function(s) paste(s, collapse = ";"), "")

  fit_one <- function(s) {
    rhs <- c(exposure, s, fixed)
    if (engine == "lm") {
      f <- as.formula(paste(outcome, "~", paste(rhs, collapse = " + ")))
      m <- lm(f, data = data)
      co <- summary(m)$coefficients
      co[exposure, c(1, 2, 4)]
    } else if (engine == "negbin") {
      if (!requireNamespace("MASS", quietly = TRUE))
        stop("engine='negbin' requires the MASS package.")
      f <- as.formula(paste(outcome, "~", paste(rhs, collapse = " + ")))
      m <- tryCatch(suppressWarnings(MASS::glm.nb(f, data = data)),
                    error = function(e) NULL)
      if (is.null(m)) return(c(NA_real_, NA_real_, NA_real_))
      co <- summary(m)$coefficients
      co[exposure, c(1, 2, 4)]
    } else {
      if (!requireNamespace("fixest", quietly = TRUE))
        stop("engine='feols' requires the fixest package.")
      f <- as.formula(paste(outcome, "~", paste(rhs, collapse = " + "),
                            "|", fe))
      m <- fixest::feols(f, data = data)
      ct <- fixest::coeftable(m)
      ct[exposure, c(1, 2, 4)]
    }
  }
  est <- t(vapply(subs, fit_one, numeric(3)))
  fits <- data.frame(spec_id = ids + 1L, spec = spec_lab,
                     k = vapply(subs, length, 0L),
                     estimate = est[, 1], se = est[, 2], p = est[, 3],
                     stringsAsFactors = FALSE)

  validity <- vapply(dags, function(g)
    vapply(subs, function(s) adjustment_valid(g, s, exposure, outcome), TRUE),
    logical(length(subs)))
  colnames(validity) <- names(dags)

  roles <- lapply(dags, function(g)
    tryCatch(mv_classify(g, controls, exposure, outcome),
             error = function(e) NULL))

  structure(list(fits = fits, validity = validity, dags = dags,
                 roles = roles, controls = controls,
                 exposure = exposure, outcome = outcome, engine = engine),
            class = "dagmv_mv")
}
