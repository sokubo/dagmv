# dag.R — dependency-free DAG parsing, graph operations, d-separation,
# and the generalized adjustment criterion (Shpitser, VanderWeele & Robins
# 2010; Perkovic et al. 2018) for a point exposure and a single outcome.

#' Parse a dagitty-style DAG string.
#'
#' Accepts a minimal dagitty-compatible syntax:
#'   dag { U1 [latent]  Z1 -> X ; X -> Y ; Z1 -> Y ; U1 -> X }
#' Node attributes recognized: [latent] (equivalently [unobserved]),
#' [exposure], [outcome]. Edges: "->" and "<-", chains allowed
#' ("A -> B -> C"). Separators: newline or ";".
#'
#' @param text character scalar, the DAG description.
#' @return object of class "dagmv_dag": list(nodes, latent, edges, exposure, outcome).
#' @export
dag_parse <- function(text) {
  body <- sub("^\\s*dag\\s*\\{", "", trimws(text))
  body <- sub("\\}\\s*$", "", body)
  stmts <- unlist(strsplit(body, "[;\n]"))
  stmts <- trimws(stmts)
  stmts <- stmts[nzchar(stmts)]

  nodes <- character(0); latent <- character(0)
  exposure <- NA_character_; outcome <- NA_character_
  edges <- matrix(character(0), ncol = 2,
                  dimnames = list(NULL, c("from", "to")))

  for (s in stmts) {
    if (grepl("<-|->", s)) {
      # normalize "<-" by reversing, then split chain on "->"
      toks <- trimws(unlist(strsplit(s, "->|<-")))
      arrows <- regmatches(s, gregexpr("->|<-", s))[[1]]
      toks <- gsub("\\[.*?\\]", "", toks); toks <- trimws(toks)
      for (i in seq_along(arrows)) {
        a <- toks[i]; b <- toks[i + 1]
        if (arrows[i] == "->") edges <- rbind(edges, c(a, b))
        else                    edges <- rbind(edges, c(b, a))
      }
      nodes <- union(nodes, toks)
    } else {
      nm <- trimws(gsub("\\[.*?\\]", "", s))
      if (!nzchar(nm)) next
      nodes <- union(nodes, nm)
      attr_txt <- regmatches(s, gregexpr("\\[.*?\\]", s))[[1]]
      attr_txt <- tolower(paste(attr_txt, collapse = " "))
      if (grepl("latent|unobserved", attr_txt)) latent <- union(latent, nm)
      if (grepl("exposure", attr_txt)) exposure <- nm
      if (grepl("outcome", attr_txt))  outcome  <- nm
    }
  }
  edges <- unique(edges)
  if (nrow(edges) > 0 && any(edges[, 1] == edges[, 2]))
    stop("Self-loops are not allowed in a DAG.")
  g <- structure(list(nodes = nodes, latent = latent, edges = edges,
                      exposure = exposure, outcome = outcome),
                 class = "dagmv_dag")
  if (.has_cycle(g)) stop("The graph contains a directed cycle; not a DAG.")
  g
}

#' @export
print.dagmv_dag <- function(x, ...) {
  cat("dagmv DAG:", length(x$nodes), "nodes,", nrow(x$edges), "edges\n")
  if (length(x$latent)) cat("  latent:", paste(x$latent, collapse = ", "), "\n")
  if (nrow(x$edges))
    cat(paste0("  ", x$edges[, 1], " -> ", x$edges[, 2], collapse = "\n"), "\n")
  invisible(x)
}

#' List the nodes of a parsed DAG.
#'
#' @param g a dagmv_dag object from \code{dag_parse}.
#' @param observed_only if TRUE, drop nodes declared \code{[latent]}.
#' @return character vector of node names.
#' @export
dag_nodes <- function(g, observed_only = FALSE) {
  if (observed_only) setdiff(g$nodes, g$latent) else g$nodes
}

.parents  <- function(g, v) unique(g$edges[g$edges[, 2] %in% v, 1])
.children <- function(g, v) unique(g$edges[g$edges[, 1] %in% v, 2])

.reach <- function(g, start, step_fun) {
  out <- unique(start); frontier <- out
  while (length(frontier)) {
    nxt <- setdiff(step_fun(g, frontier), out)
    out <- c(out, nxt); frontier <- nxt
  }
  out
}

#' Ancestors of a node set (inclusive of the set itself).
#'
#' @param g a dagmv_dag object.
#' @param v character vector of node names.
#' @param inclusive include \code{v} itself.
#' @return character vector of node names.
#' @export
dag_ancestors <- function(g, v, inclusive = TRUE) {
  a <- .reach(g, v, .parents)
  if (inclusive) a else setdiff(a, v)
}

#' Descendants of a node set (inclusive by default).
#'
#' @param g a dagmv_dag object.
#' @param v character vector of node names.
#' @param inclusive include \code{v} itself.
#' @return character vector of node names.
#' @export
dag_descendants <- function(g, v, inclusive = TRUE) {
  d <- .reach(g, v, .children)
  if (inclusive) d else setdiff(d, v)
}

.has_cycle <- function(g) {
  for (v in g$nodes)
    if (v %in% dag_descendants(g, .children(g, v), inclusive = TRUE) &&
        length(.children(g, v)))
      if (v %in% .reach(g, .children(g, v), .children)) return(TRUE)
  FALSE
}

#' Test d-separation of x and y given S (moralization method).
#'
#' @param g a dagmv_dag object.
#' @param x,y node names.
#' @param S conditioning set (character vector, possibly empty).
#' @return logical: TRUE if x and y are d-separated given S.
#' @export
dag_dsep <- function(g, x, y, S = character(0)) {
  A <- dag_ancestors(g, unique(c(x, y, S)), inclusive = TRUE)
  E <- g$edges[g$edges[, 1] %in% A & g$edges[, 2] %in% A, , drop = FALSE]
  und <- rbind(E, E[, 2:1, drop = FALSE])
  for (v in A) {
    ps <- unique(E[E[, 2] == v, 1])
    if (length(ps) > 1) {
      cmb <- t(combn(ps, 2))
      und <- rbind(und, cmb, cmb[, 2:1, drop = FALSE])
    }
  }
  keep <- setdiff(A, S)
  und <- und[und[, 1] %in% keep & und[, 2] %in% keep, , drop = FALSE]
  # BFS from x
  seen <- x; frontier <- x
  while (length(frontier)) {
    nxt <- setdiff(unique(und[und[, 1] %in% frontier, 2]), seen)
    if (y %in% nxt) return(FALSE)
    seen <- c(seen, nxt); frontier <- nxt
  }
  TRUE
}

# Causal nodes: nodes != x on a proper causal path from x to y.
.causal_nodes <- function(g, x, y) {
  setdiff(intersect(dag_descendants(g, x, TRUE), dag_ancestors(g, y, TRUE)), x)
}

# Proper back-door graph: remove first edges of proper causal paths out of x.
.pbd_graph <- function(g, x, y) {
  cn <- .causal_nodes(g, x, y)
  drop <- g$edges[, 1] == x & g$edges[, 2] %in% cn
  g2 <- g; g2$edges <- g$edges[!drop, , drop = FALSE]
  g2
}

#' Forbidden set for covariate adjustment (Perkovic et al. 2018).
#'
#' Descendants of nodes on proper causal paths from exposure to outcome,
#' plus the exposure itself.
#'
#' @param g a dagmv_dag object.
#' @param exposure,outcome node names (default: as declared in the DAG).
#' @return character vector of node names.
#' @export
forbidden_set <- function(g, exposure = g$exposure, outcome = g$outcome) {
  cn <- .causal_nodes(g, exposure, outcome)
  union(dag_descendants(g, cn, inclusive = TRUE), exposure)
}

#' Is S a valid adjustment set? (generalized adjustment criterion)
#'
#' @param g a dagmv_dag object.
#' @param S candidate adjustment set (character vector, possibly empty).
#' @param exposure,outcome node names (default: as declared in the DAG).
#' @return logical.
#' @export
adjustment_valid <- function(g, S, exposure = g$exposure, outcome = g$outcome) {
  S <- setdiff(S, character(0))
  if (length(setdiff(S, dag_nodes(g, observed_only = TRUE)))) return(FALSE)
  if (length(intersect(S, forbidden_set(g, exposure, outcome)))) return(FALSE)
  dag_dsep(.pbd_graph(g, exposure, outcome), exposure, outcome, S)
}
