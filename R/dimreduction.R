# =============================================================================
# Dimensionality reduction helpers
# =============================================================================

#' Determine the optimal number of dimensions for downstream analysis
#'
#' Uses two complementary heuristics to choose how many dimensions from a
#' linear reduction (PCA, LSI, etc.) to pass to UMAP, neighbor graphs, and
#' clustering.
#'
#' **Heuristic 1 - cumulative variance plateau**: finds the first dimension
#' where cumulative variance explained exceeds `threshold_cum_pct` *and* the
#' per-dimension contribution has already dropped below `threshold_pct`. This
#' marks the point of diminishing returns.
#'
#' **Heuristic 2 - elbow**: finds the last dimension where the drop in
#' per-dimension variance between successive dimensions is still larger than
#' `threshold_diff_pct`. Beyond this point the curve has flattened.
#'
#' By default the function returns the **minimum** of the two, which is the more
#' conservative choice; `select` returns either one instead.
#'
#' The two criteria and their default thresholds (5, 90 and 0.1) follow a
#' widely used single-cell training lesson (Mistry et al., see References).
#' This implementation differs from that lesson in that variance (squared
#' standard deviations) is used rather than standard deviations, the elbow is
#' not tied to a fixed number of dimensions, one of the two criteria can be
#' selected (`select`), and the plot marks the dimension chosen by each rule.
#'
#' Both heuristics are **advisory**. The function returns the plot together with
#' the numbers (it is displayed when the call is not assigned), so you can judge
#' the choice yourself, and the integer is returned for use in scripts where no
#' one is looking. Note that Heuristic 1 is defined relative to the dimensions
#' that were computed (see below), so its answer grows with `npcs`; Heuristic 2
#' compares neighboring dimensions and is much less sensitive to `npcs`. The
#' default thresholds (5, 90 and 0.1) are conventions, not tested optima.
#'
#' Variance per dimension is `stdev^2 / sum(stdev^2)`, taken over the
#' dimensions that were computed (the total variance of all possible
#' components is not stored), so the percentages are the share of variance
#' captured by the computed dimensions. Computing more dimensions with
#' `RunPCA(npcs = )` therefore changes the percentages slightly. (Versions
#' before 1.3.0 divided standard deviations rather than variances, which
#' overstated later components and could recommend too many dimensions;
#' results can differ from earlier versions.)
#'
#' @references Mistry M, Jul\enc{e}{e} A, Gammerdinger W, Sohail N (2025).
#'   Elbow Plot Metrics. Harvard Chan Bioinformatics Core, Introduction to
#'   single-cell RNA-seq training materials (CC BY 4.0).
#'   <https://hbctraining.github.io/Intro-to-scRNAseq/lessons/Aside_elbow_plot_metric.html>
#'
#' @param seurat_object A Seurat object with the target reduction already
#'   computed (e.g. via `RunPCA()` or `RunLSI()`).
#' @param threshold_pct Numeric. A selected dimension must contribute less than
#'   this percentage of total variance. Default `5`.
#' @param reduction Character. Name of the reduction slot to inspect. Default
#'   `"pca"`.
#' @param threshold_cum_pct Numeric. Cumulative variance (%) that must be
#'   reached before Heuristic 1 can trigger. Default `90`.
#' @param threshold_diff_pct Numeric. Minimum drop in per-dimension variance
#'   between consecutive dimensions for Heuristic 2. Default `0.1`.
#' @param elbow_plot Logical. Return an annotated elbow plot? Default `TRUE`.
#' @param select Which dimension count to return as `n_dims`: `"minimum"`
#'   (default, the smaller of the two heuristics), `"elbow"` (Heuristic 2) or
#'   `"cumulative"` (Heuristic 1). Both heuristics are always reported and
#'   plotted. If the chosen heuristic could not find a dimension, the other one
#'   is used and a message says so.
#'
#' @return A named list:
#' \describe{
#'   \item{n_dims}{Recommended number of dimensions (integer).}
#'   \item{cum_thresh}{Dimension selected by Heuristic 1.}
#'   \item{elbow_thresh}{Dimension selected by Heuristic 2.}
#'   \item{plot}{A ggplot2 elbow plot, or `NULL` when `elbow_plot = FALSE`. Each
#'     dimension is plotted at its cumulative and per-dimension variance. The
#'     dimension chosen by each heuristic has its own vertical line and ring,
#'     named with its number in the legend (dot-dash line and circle: cumulative
#'     plateau; solid line and square: elbow); the subtitle gives the selected
#'     number and the grey dashed line marks `threshold_cum_pct`.}
#' }
#'
#' @export
#'
#' @examplesIf requireNamespace("Seurat", quietly = TRUE)
#' pbmc <- SeuratObject::pbmc_small
#' Determine_nDims(pbmc)
Determine_nDims <- function(seurat_object,
                             threshold_pct      = 5,
                             reduction          = "pca",
                             threshold_cum_pct  = 90,
                             threshold_diff_pct = 0.1,
                             elbow_plot         = TRUE,
                             select             = c("minimum", "elbow", "cumulative")) {

  select <- match.arg(select)

  stdev <- seurat_object[[reduction]]@stdev
  if (is.null(stdev) || length(stdev) == 0L || all(is.na(stdev)))
    stop("Reduction '", reduction, "' has no standard deviations stored ",
         "(@stdev), so the variance per dimension cannot be computed.",
         call. = FALSE)

  # Variance explained is proportional to the SQUARE of each component's
  # standard deviation. (Earlier versions used stdev / sum(stdev), which
  # overstates the share of later components and can recommend far too many
  # dimensions.) The denominator is the variance of the components that were
  # computed - the total variance of all components is not stored - so the
  # percentages are "% of the variance captured by the computed dimensions".
  pct_var <- stdev^2 / sum(stdev^2) * 100
  cum_var <- cumsum(pct_var)

  # Heuristic 1 - cumulative plateau:
  # first dim where cumulative variance > threshold_cum_pct
  # AND per-dim contribution has already fallen below threshold_pct
  h1 <- which(cum_var > threshold_cum_pct & pct_var < threshold_pct)[1L]

  # Heuristic 2 - elbow:
  # last dim where the step-down in variance between consecutive dims
  # is still larger than threshold_diff_pct (i.e. the curve is still dropping)
  # (a DROP: pct_var[i] - pct_var[i + 1]; an increase between neighboring
  # dimensions, possible in a non-monotone spectrum such as a Harmony
  # embedding, does not count as the curve still falling)
  h2 <- sort(which(-diff(pct_var) > threshold_diff_pct),
             decreasing = TRUE)[1L] + 1L
  h1_found <- !is.na(h1)
  h2_found <- !is.na(h2)

  # A heuristic can fail to trigger (e.g. too few computed dimensions to reach
  # the cumulative threshold): use the one that did, or all computed dims.
  if (is.na(h1) && is.na(h2)) {
    warning("Neither heuristic could pick a dimension count; returning all ",
            length(pct_var), " computed dimensions.", call. = FALSE)
    h1 <- h2 <- length(pct_var)
  } else if (is.na(h1)) {
    message("Heuristic 1 did not trigger (cumulative variance never exceeded ",
            threshold_cum_pct, "% within the computed dimensions); using Heuristic 2.")
    h1 <- h2
  } else if (is.na(h2)) {
    h2 <- h1
  }
  n_dims <- switch(select, minimum = min(h1, h2), elbow = h2, cumulative = h1)
  sel_label <- switch(select, minimum = "conservative minimum", elbow = "elbow rule",
                      cumulative = "cumulative rule")

  message(sprintf("Heuristic 1 (cumulative plateau) : dim %d", h1))
  message(sprintf("Heuristic 2 (elbow)              : dim %d", h2))
  message(sprintf("Selected (%s)%s: dim %d", sel_label,
                  strrep(" ", max(1L, 22L - nchar(sel_label))), n_dims))

  plot_obj <- NULL
  if (elbow_plot) {
    plot_df <- data.frame(
      pct_var = pct_var,
      cum_var = cum_var,
      dim     = seq_along(pct_var)
    )

    # One ring marker per heuristic, named in the legend WITH its dimension, so
    # both numbers are always readable. (Text printed on the vertical lines
    # overlapped whenever the selected dimension and the cumulative threshold
    # coincided, which is the usual case when Heuristic 1 is the binding one.)
    lab1 <- if (h1_found) sprintf("Cumulative plateau: dim %d", h1) else "Cumulative plateau: not reached"
    lab2 <- if (h2_found) sprintf("Elbow: dim %d", h2) else "Elbow: not found"
    marks <- data.frame(
      heuristic = factor(c(lab1, lab2), levels = c(lab1, lab2)),
      dim       = c(if (h1_found) h1 else NA_integer_, if (h2_found) h2 else NA_integer_)
    )
    marks <- marks[!is.na(marks$dim), , drop = FALSE]
    marks$cum_var <- cum_var[marks$dim]
    marks$pct_var <- pct_var[marks$dim]

    plot_obj <- ggplot2::ggplot(
      plot_df,
      ggplot2::aes(cum_var, pct_var, label = dim, color = dim <= n_dims)
    ) +
      ggplot2::geom_text(size = 4, fontface = "bold") +
      ggplot2::geom_vline(xintercept = threshold_cum_pct,
                          linetype = "dashed", color = "grey60", alpha = 0.8) +
      ggplot2::scale_color_manual(
        values = c("TRUE" = "dodgerblue", "FALSE" = "darkorange"),
        guide  = "none"
      ) +
      ggplot2::labs(
        x = "Cumulative variance (%)",
        y = "Variance per dimension (%)",
        subtitle = sprintf("Selected: %d dimensions (%s)", n_dims,
                           switch(select, minimum = "the smaller of the two",
                                  elbow = "elbow rule", cumulative = "cumulative rule")),
        caption  = sprintf("Grey dashed line: %s%% cumulative variance threshold.",
                           format(threshold_cum_pct))
      ) +
      ggplot2::theme_bw(base_size = 14) +
      ggplot2::theme(axis.text = ggplot2::element_text(color = "black"),
                     legend.position = "bottom")
    if (nrow(marks)) {
      present <- levels(marks$heuristic)[levels(marks$heuristic) %in% as.character(marks$heuristic)]
      shp <- stats::setNames(c(1, 0)[match(present, levels(marks$heuristic))], present)
      lty <- stats::setNames(c("dotdash", "solid")[match(present, levels(marks$heuristic))], present)
      # One vertical line AND one ring per heuristic, both named in one legend
      # with the dimension that heuristic chose.
      plot_obj <- plot_obj +
        ggplot2::geom_vline(
          data = marks,
          ggplot2::aes(xintercept = cum_var, linetype = heuristic),
          inherit.aes = FALSE, color = "black", alpha = 0.8) +
        ggplot2::geom_point(
          data = marks,
          ggplot2::aes(cum_var, pct_var, shape = heuristic),
          inherit.aes = FALSE, size = 5, stroke = 0.7, color = "black") +
        ggplot2::scale_shape_manual(name = NULL, values = shp, drop = TRUE) +
        ggplot2::scale_linetype_manual(name = NULL, values = lty, drop = TRUE)
    }
  }

  list(n_dims       = n_dims,
       cum_thresh   = h1,
       elbow_thresh = h2,
       plot         = plot_obj)
}
