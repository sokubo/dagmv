# multiverse.R — specification enumeration, role classification,
# multiverse estimation across candidate DAGs.

#' Enumerate all subsets of candidate controls and their validity under a DAG.
#'
#' @param g a dagmv_dag.
#' @param controls character vector of candidate ("questionable") controls.
#' @param exposure,outcome node names (default: tagged in the DAG).
#' @param fixed character vector of always-included covariates. Those that
#'   are nodes of \code{g} enter every adjustment set whose validity is
#'   evaluated; names that are not nodes of \code{g} (nuisance terms
#'   outside the graph) are ignored for admissibility.
#' @return data.frame: spec_id, spec (";"-collapsed control set), k, valid.
#' @export
mv_specs <- function(g, controls, exposure = g$exposure, outcome = g$outcome,
                     fixed = character(0)) {
  J <- length(controls)
  ids <- 0:(2^J - 1)
  subs <- lapply(ids, function(i) controls[bitwAnd(i, 2^(seq_len(J) - 1)) > 0])
  fx <- intersect(fixed, g$nodes)
  data.frame(
    spec_id = ids + 1L,
    spec    = vapply(subs, function(s) paste(s, collapse = ";"), ""),
    k       = vapply(subs, length, 0L),
    valid   = vapply(subs, function(s)
                adjustment_valid(g, union(fx, s), exposure, outcome), TRUE),
    stringsAsFactors = FALSE
  )
}

#' Classify each candidate control as required / forbidden / optional.
#'
#' A control is \emph{required} if it appears in every valid subset,
#' \emph{forbidden} if it appears in none, and \emph{optional} otherwise.
#' The roles are derived from the family of admissible subsets of the
#' candidate pool (evaluated with the generalized adjustment criterion for
#' every subset); they are a summary of that family, not a substitute for
#' it -- two graphs can share the same role labels and still license
#' different sets.
#'
#' If no subset of the candidate pool is an admissible adjustment set, the
#' effect is \emph{not identified by adjustment} within that pool under this
#' graph. In that case (with the default \code{on_unidentified = "flag"})
#' every role is reported as \code{"not identified"} and the attribute
#' \code{identified} of the result is \code{FALSE}; the world is not
#' silently dropped. Use \code{on_unidentified = "error"} to stop instead.
#'
#' @param g a dagmv_dag object (one candidate graph).
#' @param controls character vector of candidate control names.
#' @param exposure,outcome node names (default: as declared in the DAG).
#' @param on_unidentified \code{"flag"} (default) or \code{"error"}.
#' @param fixed always-included covariates; see \code{\link{mv_specs}}.
#' @return data.frame with columns \code{control} and \code{role}, with
#'   attributes \code{identified} (logical) and \code{n_valid} (number of
#'   admissible subsets of the candidate pool).
#' @export
mv_classify <- function(g, controls, exposure = g$exposure, outcome = g$outcome,
                        on_unidentified = c("flag", "error"),
                        fixed = character(0)) {
  on_unidentified <- match.arg(on_unidentified)
  sp <- mv_specs(g, controls, exposure, outcome, fixed = fixed)
  vs <- sp$spec[sp$valid]
  if (!length(vs)) {
    msg <- "No valid adjustment set exists within the candidate pool for this DAG."
    if (on_unidentified == "error") stop(msg)
    out <- data.frame(control = controls, role = rep("not identified", length(controls)),
                      row.names = NULL, stringsAsFactors = FALSE)
    attr(out, "identified") <- FALSE
    attr(out, "n_valid") <- 0L
    return(out)
  }
  in_set <- function(ctrl, spec) ctrl %in% strsplit(spec, ";")[[1]]
  role <- vapply(controls, function(ctrl) {
    hits <- vapply(vs, function(s) in_set(ctrl, s), TRUE)
    if (all(hits)) "required" else if (!any(hits)) "forbidden" else "optional"
  }, "")
  out <- data.frame(control = controls, role = unname(role), row.names = NULL,
                    stringsAsFactors = FALSE)
  attr(out, "identified") <- TRUE
  attr(out, "n_valid") <- length(vs)
  out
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
#'   Fixed covariates that are nodes of a candidate DAG are part of the
#'   adjustment set when admissibility is evaluated under that DAG (e.g.
#'   baseline confounders); fixed terms that are not graph nodes (wave
#'   dummies, polynomial terms) only enter the regression.
#' @param engine "lm", "negbin" (MASS::glm.nb, for count outcomes), or
#'   "feols" (fixest, for panel fixed effects).
#' @param fe fixed-effects specification for feols (e.g. "pid + wave").
#' @return object of class "dagmv_mv": list(fits, validity, dags, roles,
#'   identified, controls, fixed, exposure, outcome, engine). A DAG with no
#'   admissible specification has an all-\code{FALSE} column in
#'   \code{validity}, \code{identified = FALSE}, and roles
#'   \code{"not identified"}; it is reported, not dropped.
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

  # Admissibility per DAG: fixed covariates that are graph nodes belong to
  # the adjustment set (mv_specs handles the intersection).
  validity <- vapply(dags, function(g)
    mv_specs(g, controls, exposure, outcome, fixed = fixed)$valid,
    logical(length(subs)))
  validity <- matrix(validity, nrow = length(subs),
                     dimnames = list(NULL, names(dags)))

  # A world with no admissible subset of the candidate pool is kept (all
  # FALSE in `validity`) and flagged, never dropped.
  identified <- colSums(validity) > 0
  roles <- lapply(dags, function(g)
    mv_classify(g, controls, exposure, outcome, fixed = fixed))
  if (any(!identified))
    message("dagmv: ", sum(!identified), " candidate DAG(s) not identified by ",
            "adjustment within the candidate pool: ",
            paste(names(dags)[!identified], collapse = ", "))

  structure(list(fits = fits, validity = validity, dags = dags,
                 roles = roles, identified = identified, controls = controls,
                 fixed = fixed, exposure = exposure, outcome = outcome,
                 engine = engine),
            class = "dagmv_mv")
}

#' @export
print.dagmv_mv <- function(x, ...) {
  cat("dagmv multiverse:", nrow(x$fits), "specifications (",
      length(x$controls), "candidate controls ),", ncol(x$validity),
      "candidate DAGs, engine =", x$engine, "\n")
  cat("  exposure:", x$exposure, " outcome:", x$outcome, "\n")
  n_ok <- colSums(x$validity)
  cat("  admissible specifications per DAG:\n")
  for (g in colnames(x$validity))
    cat(sprintf("    %-20s %3d%s\n", g, n_ok[[g]],
                if (n_ok[[g]] == 0) "   << not identified by adjustment" else ""))
  invisible(x)
}
