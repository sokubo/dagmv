# dag.R: DAG parsing, graph operations, d-separation, and the generalized
# adjustment criterion (Shpitser, VanderWeele & Robins 2010; Perkovic et
# al. 2018) for a point exposure and a single outcome. Base R only.

#' Parse a dagitty-style DAG string
#'
#' Accepts a subset of the dagitty syntax:
#' \preformatted{dag { U1 [latent]  Z1 -> X ; X -> Y ; Z1 -> Y ; U1 -> X }}
#' Node attributes recognised: \code{[latent]} (equivalently
#' \code{[unobserved]}), \code{[exposure]}, \code{[outcome]}; other
#' attributes (for example \code{pos="..."}) are ignored. Attributes may be
#' attached to a stand-alone node declaration or to a node inside an edge
#' statement (\code{A [exposure] -> Y [outcome]}). Edges are \code{->} and
#' \code{<-}; chains are allowed (\code{A -> B -> C}). Statements are
#' separated by a newline or \code{;}. As in dagitty, a node declaration may
#' also be followed by an edge statement on the same line, separated only by
#' whitespace (\code{U1 [latent]  Z1 -> X}). Unquoted node names may contain
#' letters, digits, \code{.} and \code{_}; any other name must be quoted.
#' Bidirected (\code{<->}) and undirected (\code{--}) edges are not
#' supported and raise an error, as do self-loops and directed cycles. At
#' most one node may be tagged \code{[exposure]} and at most one
#' \code{[outcome]}.
#'
#' @param text character scalar, the DAG description.
#' @return An object of class \code{"dagmv_dag"}: a list with elements
#'   \code{nodes}, \code{latent}, \code{edges} (two-column character
#'   matrix, \code{from} and \code{to}), \code{exposure} and \code{outcome}
#'   (\code{NA} when not tagged).
#' @examples
#' g <- dag_parse("dag { U [latent] ; U -> Z ; Z -> X ; U -> Y ; X -> Y }")
#' g
#' dag_nodes(g, observed_only = TRUE)
#' dag_parse("dag { X [exposure] -> Y [outcome] ; Z -> X ; Z -> Y }")$exposure
#' @export
dag_parse <- function(text) {
  if (!is.character(text) || length(text) != 1L || is.na(text))
    stop("`text` must be a single character string.")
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
    if (grepl("exposure", a)) {
      if (!is.na(exposure) && exposure != nm)
        stop("More than one node is tagged [exposure]: ", exposure, ", ", nm, ".")
      exposure <<- nm
    }
    if (grepl("outcome", a)) {
      if (!is.na(outcome) && outcome != nm)
        stop("More than one node is tagged [outcome]: ", outcome, ", ", nm, ".")
      outcome <<- nm
    }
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
      if (startsWith(tk, '"')) {
        nm <- substr(tk, 2, nchar(tk) - 1)
      } else {
        if (!grepl("^[A-Za-z0-9_.]+$", tk))
          stop("Invalid node name '", tk, "' in '", trimws(seg),
               "': unquoted names may contain only letters, digits, '.' and '_'.")
        nm <- tk
      }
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

#' List the nodes of a parsed DAG
#'
#' @param g a \code{dagmv_dag} object from \code{\link{dag_parse}}.
#' @param observed_only if \code{TRUE}, drop nodes declared \code{[latent]}.
#' @return Character vector of node names.
#' @examples
#' g <- dag_parse("dag { U [latent] ; U -> X ; U -> Y ; X -> Y }")
#' dag_nodes(g)
#' dag_nodes(g, observed_only = TRUE)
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

.check_nodes <- function(g, v, what) {
  bad <- setdiff(v, g$nodes)
  if (length(bad))
    stop(what, " not in the DAG: ", paste(bad, collapse = ", "), ".")
  invisible(TRUE)
}

#' Ancestors of a node set
#'
#' @param g a \code{dagmv_dag} object.
#' @param v character vector of node names.
#' @param inclusive include \code{v} itself (default \code{TRUE}).
#' @return Character vector of node names.
#' @examples
#' g <- dag_parse("dag { A -> B -> C ; D -> C }")
#' dag_ancestors(g, "C")
#' dag_descendants(g, "A", inclusive = FALSE)
#' @export
dag_ancestors <- function(g, v, inclusive = TRUE) {
  a <- .reach(g, v, .parents)
  if (inclusive) a else setdiff(a, v)
}

#' Descendants of a node set
#'
#' @inheritParams dag_ancestors
#' @return Character vector of node names.
#' @examples
#' g <- dag_parse("dag { A -> B -> C ; D -> C }")
#' dag_descendants(g, "A")
#' @export
dag_descendants <- function(g, v, inclusive = TRUE) {
  d <- .reach(g, v, .children)
  if (inclusive) d else setdiff(d, v)
}

.has_cycle <- function(g) {
  for (v in g$nodes)
    if (v %in% dag_descendants(g, .children(g, v), inclusive = TRUE))
      return(TRUE)
  FALSE
}

#' Test d-separation of two nodes given a set
#'
#' Moralization method: restrict the graph to the ancestors of
#' \code{x}, \code{y} and \code{S}, marry co-parents, drop directions,
#' remove \code{S}, and test connectivity.
#'
#' @param g a \code{dagmv_dag} object.
#' @param x,y two different node names.
#' @param S conditioning set (character vector, possibly empty); it may not
#'   contain \code{x} or \code{y}, since d-separation is defined for
#'   disjoint sets.
#' @return Logical: \code{TRUE} if \code{x} and \code{y} are d-separated
#'   given \code{S}.
#' @examples
#' g <- dag_parse("dag { X -> C ; Y -> C }")
#' dag_dsep(g, "X", "Y")        # TRUE: collider blocks the path
#' dag_dsep(g, "X", "Y", "C")   # FALSE: conditioning on the collider opens it
#' @export
dag_dsep <- function(g, x, y, S = character(0)) {
  if (length(x) != 1L || length(y) != 1L)
    stop("`x` and `y` must be single node names.")
  if (identical(x, y)) stop("`x` and `y` must be different nodes.")
  S <- unique(as.character(S))
  .check_nodes(g, c(x, y, S), "Node(s)")
  if (any(c(x, y) %in% S))
    stop("`S` must not contain `x` or `y`: d-separation is defined for disjoint sets.")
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
  # breadth-first search from x
  seen <- x; frontier <- x
  while (length(frontier)) {
    nxt <- setdiff(unique(und[und[, 1] %in% frontier, 2]), seen)
    if (y %in% nxt) return(FALSE)
    seen <- c(seen, nxt); frontier <- nxt
  }
  TRUE
}

# Causal nodes: nodes other than x on a proper causal path from x to y.
.causal_nodes <- function(g, x, y) {
  setdiff(intersect(dag_descendants(g, x, TRUE), dag_ancestors(g, y, TRUE)), x)
}

# Proper back-door graph: remove the first edge of every proper causal
# path out of x.
.pbd_graph <- function(g, x, y) {
  cn <- .causal_nodes(g, x, y)
  drop <- g$edges[, 1] == x & g$edges[, 2] %in% cn
  g2 <- g; g2$edges <- g$edges[!drop, , drop = FALSE]
  g2
}

#' Forbidden set for covariate adjustment
#'
#' The descendants of the nodes on proper causal paths from the exposure to
#' the outcome, plus the exposure itself (Perkovic et al. 2018). No valid
#' adjustment set may contain a forbidden node. A descendant of the
#' exposure that lies on no causal path is not forbidden.
#'
#' @param g a \code{dagmv_dag} object.
#' @param exposure,outcome node names (default: as tagged in the DAG).
#' @return Character vector of node names.
#' @references
#' Perkovic, E., Textor, J., Kalisch, M. and Maathuis, M. H. (2018).
#' Complete graphical characterization and construction of adjustment sets
#' in Markov equivalence classes of ancestral graphs. \emph{Journal of
#' Machine Learning Research}, 18(220), 1-62.
#' @examples
#' g <- dag_parse("dag { X -> M -> Y ; M -> D ; X -> Z }")
#' forbidden_set(g, "X", "Y")   # M, D, Y, X; not Z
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

# Precompute the graph-level quantities of the generalized adjustment
# criterion once, and return a function testing candidate sets against
# them. Used by mv_specs(), where thousands of sets are tested per graph.
.adjustment_tester <- function(g, exposure, outcome) {
  .check_xy(g, exposure, outcome)
  forb <- forbidden_set(g, exposure, outcome)
  obs  <- dag_nodes(g, observed_only = TRUE)
  gp   <- .pbd_graph(g, exposure, outcome)
  function(S) {
    S <- unique(as.character(S))
    if (any(S %in% c(exposure, outcome))) return(FALSE)
    if (length(setdiff(S, obs))) return(FALSE)
    if (length(intersect(S, forb))) return(FALSE)
    dag_dsep(gp, exposure, outcome, S)
  }
}

#' Is a set a valid adjustment set?
#'
#' Evaluates the generalized adjustment criterion (Shpitser, VanderWeele
#' and Robins 2010; Perkovic et al. 2018) for the total effect of
#' \code{exposure} on \code{outcome}: \code{S} is valid if it contains no
#' forbidden node (see \code{\link{forbidden_set}}) and d-separates the
#' exposure from the outcome in the proper back-door graph. A set that
#' contains a latent node, the exposure, the outcome, or a name that is not
#' a node of the DAG is never valid.
#'
#' @param g a \code{dagmv_dag} object.
#' @param S candidate adjustment set (character vector, possibly empty).
#' @param exposure,outcome node names (default: as tagged in the DAG).
#' @return Logical.
#' @references
#' Shpitser, I., VanderWeele, T. and Robins, J. M. (2010). On the validity
#' of covariate adjustment for estimating causal effects. In
#' \emph{Proceedings of the 26th Conference on Uncertainty in Artificial
#' Intelligence}, 527-536.
#'
#' Perkovic, E., Textor, J., Kalisch, M. and Maathuis, M. H. (2018).
#' Complete graphical characterization and construction of adjustment sets
#' in Markov equivalence classes of ancestral graphs. \emph{Journal of
#' Machine Learning Research}, 18(220), 1-62.
#' @examples
#' g <- dag_parse("dag { Z -> X ; Z -> Y ; X -> M -> Y }")
#' adjustment_valid(g, "Z", "X", "Y")            # TRUE
#' adjustment_valid(g, character(0), "X", "Y")   # FALSE: back-door path open
#' adjustment_valid(g, c("Z", "M"), "X", "Y")    # FALSE: M is a mediator
#' @export
adjustment_valid <- function(g, S, exposure = g$exposure, outcome = g$outcome) {
  .adjustment_tester(g, exposure, outcome)(S)
}
