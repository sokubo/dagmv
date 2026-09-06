# plot.R: density plot of the multiverse by candidate DAG (ggplot2 is
# needed only here and is therefore in Suggests).

utils::globalVariables("estimate")

#' Faceted density plot of the multiverse distribution by candidate DAG
#'
#' Draws, for each candidate DAG, the distribution of estimates over its
#' admissible specifications (filled), with the naive all-specifications
#' distribution as a reference outline in every panel. Individual
#' estimates are marked on the axis. A world with fewer than
#' \code{min_density} admissible specifications is drawn as vertical lines
#' at its estimates rather than as a density. Requires ggplot2 (>= 3.4.0).
#'
#' @param stacked either a \code{dagmv_mv} object from \code{\link{mv_run}},
#'   or a prebuilt data.frame with columns \code{estimate} and \code{dag}
#'   in which the label \code{"naive"} marks the reference distribution;
#'   the latter allows several runs (for example Monte Carlo draws) to be
#'   stacked. A DAG with no admissible specification (not identified by
#'   adjustment) is drawn as an empty, labelled panel rather than omitted.
#' @param true_effect optional vertical reference line.
#' @param min_density smallest number of admissible specifications for
#'   which a density is drawn (default 5).
#' @param fill,ref_col,ink colours of the per-DAG densities, the naive
#'   outline and the reference line.
#' @return A ggplot object.
#' @examples
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   set.seed(1)
#'   n <- 500
#'   Z <- rnorm(n); X <- 0.8 * Z + rnorm(n); M <- 0.5 * X + rnorm(n)
#'   Y <- X + 0.7 * Z + 0.6 * M + rnorm(n)
#'   d <- data.frame(Y, X, Z, M)
#'   dags <- list(confounder = "dag { Z -> X ; Z -> Y ; X -> M -> Y ; P -> Y }",
#'                collider   = "dag { X -> Z ; Y -> Z ; X -> M -> Y ; P -> Y }")
#'   d$P <- rnorm(n)
#'   mv <- mv_run(d, "Y", "X", c("Z", "M", "P"), dags)
#'   mv_plot(mv, true_effect = 1.3)
#' }
#' @export
mv_plot <- function(stacked, true_effect = NULL, min_density = 5,
                    fill = "#2a78d6", ref_col = "#898781",
                    ink = "#0b0b0b") {
  if (!requireNamespace("ggplot2", quietly = TRUE) ||
      utils::packageVersion("ggplot2") < "3.4.0")
    stop("mv_plot requires ggplot2 (>= 3.4.0).")
  dag_levels <- NULL
  if (inherits(stacked, "dagmv_mv")) {
    mv <- stacked
    dag_levels <- colnames(mv$validity)
    per <- do.call(rbind, lapply(dag_levels, function(g) {
      e <- mv$fits$estimate[mv$validity[, g]]
      data.frame(estimate = e, dag = rep(g, length(e)))
    }))
    stacked <- rbind(per,
                     data.frame(estimate = mv$fits$estimate, dag = "naive"))
  }
  if (is.null(dag_levels)) dag_levels <- setdiff(unique(stacked$dag), "naive")
  stacked$dag <- factor(stacked$dag, levels = c(dag_levels, "naive"))
  main <- stacked[stacked$dag != "naive", , drop = FALSE]
  main$dag <- factor(main$dag, levels = dag_levels)
  n_per <- table(main$dag)
  empty <- names(n_per)[n_per == 0]
  # a world with few admissible estimates has no useful density: draw
  # a vertical line at each estimate instead
  single <- main[main$dag %in% names(n_per)[n_per > 0 & n_per < min_density], ,
                 drop = FALSE]
  dens <- main[main$dag %in% names(n_per)[n_per >= min_density], , drop = FALSE]
  gg <- ggplot2::ggplot(main, ggplot2::aes(x = estimate)) +
    ggplot2::geom_density(data = transform(stacked[stacked$dag == "naive", ,
                                                   drop = FALSE], dag = NULL),
                          color = ref_col, linewidth = 0.5, linetype = "31") +
    ggplot2::geom_density(data = dens, fill = fill, color = fill, alpha = 0.35,
                          linewidth = 0.7) +
    ggplot2::geom_rug(data = main, color = fill, alpha = 0.6) +
    ggplot2::facet_wrap(~dag, ncol = 2, drop = FALSE) +
    ggplot2::theme_minimal(base_size = 11)
  if (nrow(single))
    gg <- gg + ggplot2::geom_vline(data = single,
                                   ggplot2::aes(xintercept = estimate),
                                   color = fill, linewidth = 0.7, alpha = 0.7)
  if (length(empty)) {
    lab <- data.frame(dag = factor(empty, levels = dag_levels),
                      estimate = mean(stacked$estimate, na.rm = TRUE))
    gg <- gg + ggplot2::geom_text(data = lab, ggplot2::aes(x = estimate, y = 0),
                                  label = "not identified by adjustment",
                                  color = ref_col, size = 3.2, vjust = -0.5)
  }
  if (!is.null(true_effect))
    gg <- gg + ggplot2::geom_vline(xintercept = true_effect, color = ink,
                                   linetype = "dashed", linewidth = 0.4)
  gg
}
