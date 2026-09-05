# plot.R — minimal plotting helper (requires ggplot2 if used).
if (getRversion() >= "2.15.1") utils::globalVariables("estimate")

#' Faceted density plot of the multiverse distribution by candidate DAG.
#'
#' Draws each candidate DAG's valid-specification distribution with the
#' naive all-specifications distribution as a reference outline.
#'
#' @param stacked either a \code{dagmv_mv} object from \code{mv_run}, or a
#'   prebuilt data.frame with columns \code{estimate} and \code{dag}
#'   (the label \code{"naive"} marks the reference distribution) — the
#'   latter allows stacking several runs, e.g. Monte Carlo draws. A DAG
#'   with no admissible specification (not identified by adjustment) is
#'   drawn as an empty, labelled panel rather than omitted.
#' @param true_effect optional vertical reference line.
#' @param fill,ref_col,ink colors.
#' @return a ggplot object.
#' @export
mv_plot <- function(stacked, true_effect = NULL,
                    fill = "#2a78d6", ref_col = "#898781",
                    ink = "#0b0b0b") {
  if (!requireNamespace("ggplot2", quietly = TRUE))
    stop("mv_plot requires ggplot2.")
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
  empty <- setdiff(dag_levels, unique(as.character(main$dag)))
  gg <- ggplot2::ggplot(main, ggplot2::aes(x = estimate)) +
    ggplot2::geom_density(data = transform(stacked[stacked$dag == "naive", ,
                                                   drop = FALSE], dag = NULL),
                          color = ref_col, linewidth = 0.5, linetype = "31") +
    ggplot2::geom_density(fill = fill, color = fill, alpha = 0.35,
                          linewidth = 0.7) +
    ggplot2::facet_wrap(~dag, ncol = 2, drop = FALSE) +
    ggplot2::theme_minimal(base_size = 11)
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
