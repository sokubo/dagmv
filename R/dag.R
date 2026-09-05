# dag.R — dependency-free DAG parsing, graph operations, d-separation,
# and the generalized adjustment criterion (Shpitser, VanderWeele & Robins
# 2010; Perkovic et al. 2018) for a point exposure and a single outcome.

#' Parse a dagitty-style DAG string.
#'
#' Accepts a minimal dagitty-compatible syntax:
#'   dag { U1 [latent]  Z1 -> X ; X -> Y ; Z1 -> Y ; U1 -> X }
#' Node attributes recognized: [latent] (equivalently [unobserved]),
#' [exposure], [outcome]; other attributes (e.g. pos="...") are ignored.
#' Attributes may be attached to a stand-alone node declaration or to a
#' node inside an edge statement ("A [exposure] -> Y [outcome]").
#' Edges: "->" and "<-", chains allowed ("A -> B -> C"). Statements are
#' separated by newline or ";"; as in dagitty, a node declaration may also
#' be followed by an edge statement on the same line, separated only by
#' whitespace ("U1 [latent]  Z1 -> X"). Bidirected ("<->") and undirected
#' ("--") edges are not supported and raise an error.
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

  # Record one node declaration: name plus (possibly empty) attribute text.
  add_node <- function(nm, attr_txt) {
    nodes <<- union(nodes, nm)
    if (!nzchar(attr_txt)) return(invisible())
    a <- tolower(attr_txt)
    if (grepl("latent|unobserved", a)) latent <<- union(latent, nm)
    if (grepl("exposure", a)) exposure <<- nm
    if (grepl("outcome", a))  outcome  <<- nm
    invisible()
  }

  for (s in stmts) {
    if (grepl("<->|--", s))
      stop("Unsupported edge type in statement '", s,
           "': only '->' and '<-' are allowed (no bidirected or undirected edges).")
    arrows <- regmatches(s, gregexpr("->|<-", s))[[1]]
    segs <- strsplit(s, "->|<-")[[1]]
    if (length(segs) < length(arrows) + 1) segs <- c(segs, "")  # trailing arrow
    decls <- lapply(segs, .parse_node_decls)
    n_seg <- length(segs)
    for (i in seq_len(n_seg)) {
      d <- decls[[i]]
      if (!nrow(d)) {
        if (n_seg == 1) next                     # empty statement
        stop("Malformed edge statement: '", s, "'.")
      }
      for (j in seq_len(nrow(d))) add_node(d$name[j], d$attr[j])
    }
    for (i in seq_along(arrows)) {
      # source of arrow i = last declaration of segment i;
      # target = first declaration of segment i + 1. Any declarations in
      # between are stand-alone nodes (already recorded above).
      a <- decls[[i]]$name[nrow(decls[[i]])]
      b <- decls[[i + 1]]$name[1]
      if (arrows[i] == "->") edges <- rbind(edges, c(a, b))
      else                    edges <- rbind(edges, c(b, a))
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

# Split the text between two arrows (or a whole arrow-free statement) into
# node declarations. Each declaration is a name optionally followed by one
# or more "[...]" attribute blocks; names may be quoted. Returns a
# data.frame(name, attr) in order of appearance.
.parse_node_decls <- function(seg) {
  toks <- regmatches(seg, gregexpr('\\[[^]]*\\]|"[^"]*"|[^][\\s"]+', seg,
                                   perl = TRUE))[[1]]
  names_ <- character(0); attrs <- character(0)
  for (tk in toks) {
    if (startsWith(tk, "[")) {
      if (!length(names_))
        stop("Attribute block '", tk, "' is not attached to a node in '",
             trimws(seg), "'.")
      attrs[length(attrs)] <- paste(attrs[length(attrs)], tk)
    } else {
      nm <- if (startsWith(tk, '"')) substr(tk, 2, nchar(tk) - 1) else tk
      names_ <- c(names_, nm); attrs <- c(attrs, "")
    }
  }
  data.frame(name = names_, attr = trimws(attrs), stringsAsFactors = FALSE)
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
  .check_xy(g, exposure, outcome)
  cn <- .causal_nodes(g, exposure, outcome)
  union(dag_descendants(g, cn, inclusive = TRUE), exposure)
}

# Exposure and outcome must be single, distinct, known nodes: either tagged
# in the DAG ([exposure]/[outcome]) or passed explicitly.
.check_xy <- function(g, exposure, outcome) {
  bad <- function(v, what) {
    if (length(v) != 1 || is.na(v) || !nzchar(v))
      stop(what, " must be a single node name: tag it in the DAG ([", what,
           "]) or pass it explicitly.")
    if (!v %in% g$nodes)
      stop(what, " '", v, "' is not a node of the DAG.")
  }
  bad(exposure, "exposure"); bad(outcome, "outcome")
  if (identical(exposure, outcome)) stop("exposure and outcome must differ.")
  invisible(TRUE)
}

#' Is S a valid adjustment set? (generalized adjustment criterion)
#'
#' @param g a dagmv_dag object.
#' @param S candidate adjustment set (character vector, possibly empty).
#' @param exposure,outcome node names (default: as declared in the DAG).
#' @return logical.
#' @export
adjustment_valid <- function(g, S, exposure = g$exposure, outcome = g$outcome) {
  .check_xy(g, exposure, outcome)
  S <- setdiff(S, character(0))
  if (any(S %in% c(exposure, outcome))) return(FALSE)
  if (length(setdiff(S, dag_nodes(g, observed_only = TRUE)))) return(FALSE)
  if (length(intersect(S, forbidden_set(g, exposure, outcome)))) return(FALSE)
  dag_dsep(.pbd_graph(g, exposure, outcome), exposure, outcome, S)
}
