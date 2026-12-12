# multiverse.R: specification enumeration, role classification, and
# multiverse estimation across candidate DAGs.

# Shared input checks for the candidate pool.
.check_pool <- function(g, controls, exposure, outcome, fixed) {
  controls <- as.character(controls)
  if (anyDuplicated(controls))
    stop("`controls` contains duplicated names: ",
         paste(unique(controls[duplicated(controls)]), collapse = ", "), ".")
  if (any(controls %in% c(exposure, outcome)))
    stop("`controls` must not contain the exposure or the outcome.")
  if (any(fixed %in% c(exposure, outcome)))
    stop("`fixed` must not contain the exposure or the outcome.")
  if (length(intersect(fixed, controls)))
    stop("`fixed` and `controls` overlap: ",
         paste(intersect(fixed, controls), collapse = ", "), ".")
  .check_nodes(g, controls, "Candidate control(s)")
  .check_pool_size(controls)
  invisible(controls)
}

# The multiverse enumerates all 2^J subsets of the J candidate controls and
# fits each one, so the pool size is capped before anything is enumerated:
# 20 by default (option dagmv.max_controls), never more than 30 (the subset
# index is a 32-bit integer).
.check_pool_size <- function(controls) {
  J <- length(controls)
  max_J <- min(as.integer(getOption("dagmv.max_controls", 20L)), 30L)
  if (J > max_J)
    stop("`controls` has ", J, " candidate controls, that is ",
         format(2^J, big.mark = ",", scientific = FALSE),
         " specifications; the limit is ", max_J, ". Keep the contested controls in ",
         "`controls` and move the agreed ones to `fixed`, or raise the limit with ",
         "options(dagmv.max_controls = ...) (at most 30).")
  invisible(TRUE)
}

# Fixed terms that are not nodes of the graph are conditioned on in every
# regression but cannot be checked by the adjustment criterion; say so once
# per graph (a message, not a warning: the usual case is a nuisance term
# such as a wave dummy or a polynomial of a graph node).
.note_fixed_outside <- function(fixed, g) {
  out <- setdiff(fixed, g$nodes)
  if (length(out))
    message("dagmv: fixed term(s) not in the graph and not checked by the adjustment criterion: ",
            paste(out, collapse = ", "))
  invisible(out)
}

# All 2^J subsets of `controls`, in a fixed order: the empty set first, then
# by binary counting on the control index.
.subsets <- function(controls) {
  J <- length(controls)
  lapply(0:(2^J - 1), function(i) controls[bitwAnd(i, 2^(seq_len(J) - 1)) > 0])
}

#' Enumerate the subsets of the candidate controls and their validity
#'
#' Every subset of \code{controls} (\eqn{2^J} in total, the empty set
#' first) is tested with the generalized adjustment criterion under
#' \code{g}. Every candidate control must be a node of \code{g}; a
#' control that the graph does not mention cannot be classified. The pool
#' may hold at most 20 candidate controls (\eqn{2^{20}} subsets); the
#' option \code{dagmv.max_controls} raises the limit, up to 30.
#'
#' @param g a \code{dagmv_dag} object.
#' @param controls character vector of candidate controls.
#' @param exposure,outcome node names (default: as tagged in the DAG).
#' @param fixed character vector of always-included covariates. Those that
#'   are nodes of \code{g} enter every adjustment set whose validity is
#'   evaluated; names that are not nodes of \code{g} (nuisance terms
#'   outside the graph) are ignored for admissibility, and a message
#'   names them, because the adjustment criterion cannot vouch for a
#'   conditioning variable the graph does not contain.
#' @return A data.frame with one row per subset: \code{spec_id},
#'   \code{spec} (the control set, collapsed with \code{";"}), \code{k}
#'   (its size) and \code{valid} (logical).
#' @examples
#' g <- dag_parse("dag { Z -> X ; Z -> Y ; X -> M -> Y }")
#' mv_specs(g, c("Z", "M"), "X", "Y")
#' @export
mv_specs <- function(g, controls, exposure = g$exposure, outcome = g$outcome,
                     fixed = character(0)) {
  .check_xy(g, exposure, outcome)
  controls <- .check_pool(g, controls, exposure, outcome, fixed)
  subs <- .subsets(controls)
  fx <- intersect(fixed, g$nodes)
  .note_fixed_outside(fixed, g)
  test <- .adjustment_tester(g, exposure, outcome)
  data.frame(
    spec_id = seq_along(subs),
    spec    = vapply(subs, function(s) paste(s, collapse = ";"), ""),
    k       = vapply(subs, length, 0L),
    valid   = vapply(subs, function(s) test(union(fx, s)), TRUE),
    stringsAsFactors = FALSE
  )
}

#' Classify each candidate control as required, forbidden or optional
#'
#' A control is \emph{required} if it appears in every valid subset of the
#' candidate pool, \emph{forbidden} if it appears in none, and
#' \emph{optional} otherwise. The roles summarise the family of admissible
#' subsets (each subset is evaluated with the generalized adjustment
#' criterion); they do not replace it: two graphs can share the same role
#' labels and still license different sets.
#'
#' If no subset of the candidate pool is an admissible adjustment set, the
#' effect is \emph{not identified by adjustment} within that pool under this
#' graph. With the default \code{on_unidentified = "flag"} every role is
#' then reported as \code{"not identified"} and the attribute
#' \code{identified} of the result is \code{FALSE}; the world is not
#' silently dropped. Use \code{on_unidentified = "error"} to stop instead.
#'
#' @param g a \code{dagmv_dag} object (one candidate graph).
#' @param controls character vector of candidate control names; each must
#'   be a node of \code{g}.
#' @param exposure,outcome node names (default: as tagged in the DAG).
#' @param on_unidentified \code{"flag"} (default) or \code{"error"}.
#' @param fixed always-included covariates; see \code{\link{mv_specs}}.
#' @return A data.frame with columns \code{control} and \code{role}, and
#'   attributes \code{identified} (logical) and \code{n_valid} (number of
#'   admissible subsets of the candidate pool).
#' @examples
#' g <- dag_parse("dag { Z -> X ; Z -> Y ; X -> M -> Y ; P -> Y }")
#' mv_classify(g, c("Z", "M", "P"), "X", "Y")
#'
#' # latent confounding: nothing in the pool identifies the effect
#' g2 <- dag_parse("dag { U [latent] ; U -> X ; U -> Y ; X -> Y ; P -> Y }")
#' cl <- mv_classify(g2, "P", "X", "Y")
#' cl
#' attr(cl, "identified")
#' @export
mv_classify <- function(g, controls, exposure = g$exposure, outcome = g$outcome,
                        on_unidentified = c("flag", "error"),
                        fixed = character(0)) {
  on_unidentified <- match.arg(on_unidentified)
  sp <- mv_specs(g, controls, exposure, outcome, fixed = fixed)
  controls <- as.character(controls)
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

#' Run the multiverse across candidate DAGs
#'
#' Fits each of the \eqn{2^J} control subsets once and then maps, for each
#' candidate DAG, which subsets are admissible adjustment sets. Adding a
#' graph therefore costs no additional estimation. As in
#' \code{\link{mv_specs}}, the pool may hold at most 20 candidate controls
#' unless the option \code{dagmv.max_controls} is raised (up to 30).
#'
#' Engines: \code{"lm"} fits ordinary least squares (for a binary outcome
#' this is the linear probability model); \code{"negbin"} fits a negative
#' binomial regression with \code{MASS::glm.nb} (a specification whose fit
#' fails is recorded as \code{NA}); \code{"feols"} fits a fixed-effects
#' regression with \code{fixest::feols}, with the fixed-effects part given
#' in \code{fe}. In every engine the reported coefficient is that of
#' \code{exposure}, which must therefore be a numeric or logical column; a
#' logical exposure is coded 0/1 before fitting.
#'
#' Rows with a missing value in any variable used by any specification
#' (outcome, exposure, controls, fixed terms, fixed effects) are dropped
#' before fitting, so that all specifications share one estimation sample;
#' a message reports how many rows were dropped.
#'
#' @param data data.frame.
#' @param outcome,exposure column names.
#' @param controls character vector of candidate controls (columns of
#'   \code{data} and nodes of every candidate DAG).
#' @param dags named list of DAG strings or \code{dagmv_dag} objects. All
#'   DAGs must use the \code{exposure} and \code{outcome} names.
#' @param fixed character vector of always-included covariates (optional).
#'   Fixed covariates that are nodes of a candidate DAG are part of the
#'   adjustment set when admissibility is evaluated under that DAG (for
#'   example baseline confounders); fixed terms that are not graph nodes
#'   (wave dummies, polynomial terms) only enter the regression.
#' @param engine \code{"lm"}, \code{"negbin"} or \code{"feols"}; see
#'   Details.
#' @param fe fixed-effects specification for \code{"feols"} (for example
#'   \code{"id + wave"}).
#' @return An object of class \code{"dagmv_mv"}: a list with elements
#'   \code{fits} (data.frame: \code{spec_id, spec, k, estimate, se, p}),
#'   \code{validity} (logical matrix, specifications by DAGs), \code{dags},
#'   \code{roles} (one \code{\link{mv_classify}} result per DAG),
#'   \code{identified} (named logical), \code{controls}, \code{fixed},
#'   \code{exposure}, \code{outcome}, \code{engine} and \code{n} (rows
#'   used). A DAG with no admissible specification has an all-\code{FALSE}
#'   column in \code{validity}, \code{identified = FALSE} and roles
#'   \code{"not identified"}; it is reported, not dropped.
#' @examples
#' set.seed(1)
#' n <- 500
#' Z <- rnorm(n); X <- 0.8 * Z + rnorm(n); M <- 0.5 * X + rnorm(n)
#' Y <- X + 0.7 * Z + 0.6 * M + rnorm(n)
#' d <- data.frame(Y, X, Z, M)
#' dags <- list(confounder = "dag { Z -> X ; Z -> Y ; X -> M -> Y }",
#'              collider   = "dag { X -> Z ; Y -> Z ; X -> M -> Y }")
#' mv <- mv_run(d, "Y", "X", c("Z", "M"), dags)
#' mv
#' mv$fits
#' mv$validity
#' @export
mv_run <- function(data, outcome, exposure, controls, dags,
                   fixed = character(0), engine = c("lm", "negbin", "feols"),
                   fe = NULL) {
  engine <- match.arg(engine)
  if (!is.data.frame(data)) stop("`data` must be a data.frame.")
  if (inherits(dags, "dagmv_dag")) dags <- list(dags)
  dags <- lapply(dags, function(d) if (inherits(d, "dagmv_dag")) d else dag_parse(d))
  if (is.null(names(dags)) || any(!nzchar(names(dags))))
    names(dags) <- paste0("G", seq_along(dags))
  controls <- as.character(controls)
  .check_pool_size(controls)
  if (engine == "feols" && is.null(fe))
    stop("engine = 'feols' requires the fixed-effects part in `fe`.")

  # Estimation sample: complete cases on every variable any specification
  # uses, so that all specifications are fitted to the same rows.
  rhs_all <- c(exposure, controls, fixed)
  f_all <- as.formula(paste(outcome, "~", paste(rhs_all, collapse = " + "),
                            if (engine == "feols") paste("+", fe)))
  vars <- all.vars(f_all)
  missing_cols <- setdiff(vars, names(data))
  if (length(missing_cols))
    stop("Column(s) not found in `data`: ", paste(missing_cols, collapse = ", "), ".")
  if (!(is.numeric(data[[exposure]]) || is.logical(data[[exposure]])))
    stop("`", exposure, "` must be a numeric or logical column (one coefficient); ",
         "recode a factor exposure as 0/1.")
  # A logical term gets a coefficient named "<exposure>TRUE"; coded 0/1, the
  # exposure keeps its own name in every engine's coefficient table.
  if (is.logical(data[[exposure]])) data[[exposure]] <- as.numeric(data[[exposure]])
  cc <- complete.cases(data[, vars, drop = FALSE])
  if (!all(cc)) {
    message("dagmv: dropping ", sum(!cc), " of ", nrow(data),
            " rows with missing values; all specifications use the same ",
            sum(cc), " rows.")
    data <- data[cc, , drop = FALSE]
  }

  subs <- .subsets(controls)
  spec_lab <- vapply(subs, function(s) paste(s, collapse = ";"), "")

  # Admissibility per DAG, evaluated before any model is fitted so that an
  # ill-specified pool fails early. Fixed covariates that are graph nodes
  # belong to the adjustment set (mv_specs handles the intersection).
  validity <- vapply(dags, function(g)
    suppressMessages(mv_specs(g, controls, exposure, outcome, fixed = fixed))$valid,
    logical(length(subs)))
  # One message for the whole candidate set about fixed terms outside the graphs
  outside <- lapply(dags, function(g) setdiff(fixed, g$nodes))
  if (any(lengths(outside) > 0)) {
    all_out <- Reduce(intersect, outside)
    message("dagmv: fixed term(s) conditioned on in every regression but not checked by the ",
            "adjustment criterion because they are not nodes of ",
            if (length(all_out) == length(unique(unlist(outside)))) "any candidate graph: " else "every candidate graph: ",
            paste(unique(unlist(outside)), collapse = ", "))
  }
  validity <- matrix(validity, nrow = length(subs),
                     dimnames = list(NULL, names(dags)))

  pick <- function(co) {
    if (!exposure %in% rownames(co)) return(c(NA_real_, NA_real_, NA_real_))
    unname(co[exposure, c(1, 2, 4)])
  }
  fit_one <- function(s) {
    rhs <- c(exposure, s, fixed)
    if (engine == "lm") {
      f <- as.formula(paste(outcome, "~", paste(rhs, collapse = " + ")))
      pick(summary(lm(f, data = data))$coefficients)
    } else if (engine == "negbin") {
      if (!requireNamespace("MASS", quietly = TRUE))
        stop("engine = 'negbin' requires the MASS package.")
      f <- as.formula(paste(outcome, "~", paste(rhs, collapse = " + ")))
      m <- tryCatch(suppressWarnings(MASS::glm.nb(f, data = data)),
                    error = function(e) NULL)
      if (is.null(m)) return(c(NA_real_, NA_real_, NA_real_))
      pick(summary(m)$coefficients)
    } else {
      if (!requireNamespace("fixest", quietly = TRUE))
        stop("engine = 'feols' requires the fixest package.")
      f <- as.formula(paste(outcome, "~", paste(rhs, collapse = " + "),
                            "|", fe))
      pick(fixest::coeftable(fixest::feols(f, data = data)))
    }
  }
  est <- t(vapply(subs, fit_one, numeric(3)))
  fits <- data.frame(spec_id = seq_along(subs), spec = spec_lab,
                     k = vapply(subs, length, 0L),
                     estimate = est[, 1], se = est[, 2], p = est[, 3],
                     stringsAsFactors = FALSE)
  if (anyNA(fits$estimate))
    warning("No coefficient for `", exposure, "` in ", sum(is.na(fits$estimate)),
            " specification(s) (aliased or failed fit); recorded as NA.")

  # A world with no admissible subset of the candidate pool is kept (all
  # FALSE in `validity`) and flagged, never dropped.
  identified <- colSums(validity) > 0
  roles <- lapply(dags, function(g)
    suppressMessages(mv_classify(g, controls, exposure, outcome, fixed = fixed)))
  if (any(!identified))
    message("dagmv: ", sum(!identified), " candidate DAG(s) not identified by ",
            "adjustment within the candidate pool: ",
            paste(names(dags)[!identified], collapse = ", "))

  structure(list(fits = fits, validity = validity, dags = dags,
                 roles = roles, identified = identified, controls = controls,
                 fixed = fixed, exposure = exposure, outcome = outcome,
                 engine = engine, n = nrow(data)),
            class = "dagmv_mv")
}

#' @export
print.dagmv_mv <- function(x, ...) {
  cat(sprintf(paste("dagmv multiverse: %d specifications (%d candidate controls),",
                    "%d candidate DAGs, engine = %s, n = %d\n"),
              nrow(x$fits), length(x$controls), ncol(x$validity), x$engine, x$n))
  cat("  exposure:", x$exposure, " outcome:", x$outcome, "\n")
  n_ok <- colSums(x$validity)
  cat("  admissible specifications per DAG:\n")
  for (g in colnames(x$validity))
    cat(sprintf("    %-20s %3d%s\n", g, n_ok[[g]],
                if (n_ok[[g]] == 0) "   << not identified by adjustment" else ""))
  invisible(x)
}
