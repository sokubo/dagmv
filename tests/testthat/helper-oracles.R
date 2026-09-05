# Test helpers: random DAG generation and two independent oracles used to
# cross-check the dependency-free engine in R/dag.R.
#
#  * oracle_dsep(): d-separation by explicit enumeration of all simple
#    paths (Pearl's path-blocking definition), independent of the
#    moralization implementation in dag_dsep().
#  * sem_bias(): exact population OLS coefficient of Y on (X, S) in a
#    linear Gaussian SEM generated from the DAG, minus the total effect.
#    For a generic parameterization it is zero iff S is a valid adjustment
#    set (Perkovic et al. 2018; Henckel, Perkovic & Maathuis 2022), which
#    gives a dagitty-free oracle for adjustment_valid().

# Random DAG on n nodes; edges follow a random topological order.
# Returns list(nodes, ord, edges (2-col matrix), exposure, outcome, latent,
# text (dagitty-style string)).
rand_dag <- function(n = 6, p_edge = 0.4, n_latent = NULL, x_before_y = TRUE) {
  nodes <- paste0("V", seq_len(n))
  ord <- sample(nodes)
  edges <- matrix(character(0), ncol = 2)
  for (i in seq_len(n - 1)) for (j in (i + 1):n)
    if (stats::runif(1) < p_edge) edges <- rbind(edges, c(ord[i], ord[j]))
  ij <- sort(sample(n, 2))
  if (!x_before_y) ij <- rev(ij)
  exposure <- ord[ij[1]]; outcome <- ord[ij[2]]
  others <- setdiff(nodes, c(exposure, outcome))
  if (is.null(n_latent)) n_latent <- sample(0:min(2, length(others)), 1)
  latent <- if (n_latent > 0) sample(others, n_latent) else character(0)
  decl <- c(paste(exposure, "[exposure]"), paste(outcome, "[outcome]"),
            if (length(latent)) paste(latent, "[latent]"),
            setdiff(others, latent))
  stmts <- c(decl, if (nrow(edges)) paste(edges[, 1], "->", edges[, 2]))
  list(nodes = nodes, ord = ord, edges = edges, exposure = exposure,
       outcome = outcome, latent = latent,
       text = paste0("dag {\n", paste(stmts, collapse = "\n"), "\n}"))
}

# All subsets of a character vector (list; first element is character(0)).
all_subsets <- function(v) {
  J <- length(v)
  lapply(0:(2^J - 1), function(i) v[bitwAnd(i, 2^(seq_len(J) - 1)) > 0])
}

# --- oracle 1: path-enumeration d-separation --------------------------------
oracle_dsep <- function(g, x, y, S) {
  E <- g$edges
  nb <- function(v) unique(c(E[E[, 1] == v, 2], E[E[, 2] == v, 1]))
  is_parent <- function(a, b) any(E[, 1] == a & E[, 2] == b)
  desc_incl <- function(v) dag_descendants(g, v, inclusive = TRUE)
  # enumerate simple paths from x to y (DFS)
  paths <- list()
  dfs <- function(path) {
    v <- path[length(path)]
    if (v == y) { paths[[length(paths) + 1]] <<- path; return(invisible()) }
    for (w in setdiff(nb(v), path)) dfs(c(path, w))
  }
  dfs(x)
  blocked <- function(path) {
    if (length(path) <= 2) return(FALSE)   # direct edge is never blocked
    for (k in 2:(length(path) - 1)) {
      a <- path[k - 1]; v <- path[k]; b <- path[k + 1]
      collider <- is_parent(a, v) && is_parent(b, v)
      if (!collider && v %in% S) return(TRUE)
      if (collider && !any(desc_incl(v) %in% S)) return(TRUE)
    }
    FALSE
  }
  all(vapply(paths, blocked, TRUE))
}

# --- oracle 2: linear-SEM population regression -----------------------------
# Random coefficients bounded away from zero, random error variances.
sem_params <- function(g) {
  n <- length(g$nodes)
  B <- matrix(0, n, n, dimnames = list(g$nodes, g$nodes))   # B[to, from]
  if (nrow(g$edges))
    for (k in seq_len(nrow(g$edges)))
      B[g$edges[k, 2], g$edges[k, 1]] <-
        sample(c(-1, 1), 1) * stats::runif(1, 0.4, 1.2)
  omega <- stats::runif(n, 0.5, 1.5)
  list(B = B, omega = omega)
}

# Population covariance and the OLS bias of beta_{Y X . S} for the total effect.
sem_bias <- function(g, S, exposure, outcome, par) {
  n <- length(g$nodes)
  Iinv <- solve(diag(n) - par$B)
  dimnames(Iinv) <- list(g$nodes, g$nodes)
  Sigma <- Iinv %*% diag(par$omega, n) %*% t(Iinv)
  dimnames(Sigma) <- list(g$nodes, g$nodes)
  tau <- Iinv[outcome, exposure]                # total effect (sum over paths)
  rhs <- c(exposure, S)
  beta <- solve(Sigma[rhs, rhs, drop = FALSE], Sigma[rhs, outcome])
  unname(beta[1] - tau)
}
