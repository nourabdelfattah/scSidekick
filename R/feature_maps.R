# =============================================================================
# scSidekick single-cell feature map generator
#
# PlotFeaturePlots - batch FeaturePlot across genes, split by a metadata
#   variable, with shared per-gene color limits, a common legend, and
#   optional PDF output. Supports two layout modes:
#     "auto"     - auto-computes rows x cols from number of split levels
#     "metadata" - arranges panels in a row x column grid defined by two
#                  metadata variables
#
#   Optional add_boxplot = TRUE appends a per-row violin/box plot showing
#   expression across split.by groups with Wilcoxon significance brackets.
# =============================================================================

# ---------------------------------------------------------------------------
# Internal helper - build one expression violin/boxplot panel
# ---------------------------------------------------------------------------
.make_expr_boxplot <- function(df,
                                gene,
                                group_name,
                                plot_type,
                                alpha,
                                ref_group,
                                comparisons,
                                group_colors,
                                label_format,
                                hide_ns,
                                y_lim,
                                subtitle = NULL,
                                y_lab    = NULL) {

  lvls   <- levels(df$group)
  n_lvls <- length(lvls)

  # ---- Colors - same resolution as PlotFeature ----
  fill_vals <- if (!is.null(group_colors) &&
                    all(lvls %in% names(group_colors))) {
    group_colors[lvls]
  } else {
    SelectColors(factor(lvls, levels = lvls), palette = "all")
  }

  # ---- Base plot ----
  p <- ggplot2::ggplot(df,
    ggplot2::aes(x = group, y = expr, fill = group)) +
    ggplot2::scale_fill_manual(values = fill_vals, guide = "none") +
    ggplot2::scale_y_continuous(
      limits = y_lim,
      expand = ggplot2::expansion(mult = c(0, 0))
    ) +
    ggplot2::labs(
      x     = group_name,
      y     = y_lab %||% paste0(gene, "\n(log-normalized)"),
      title = subtitle
    ) +
    theme_NourMin() +
    ggplot2::theme(
      axis.text.x  = ggplot2::element_text(angle = 45, hjust = 1),
      axis.title.y = ggplot2::element_text(angle = 90, vjust = 0.5, size = 11),
      plot.title   = ggplot2::element_text(size = 11, face = "bold", hjust = 0.5),
      strip.text   = ggplot2::element_text(face = "bold"),
      plot.margin  = ggplot2::margin(t = 5, r = 5, b = 5, l = 10, unit = "mm")
    )

  if (plot_type %in% c("violin", "both")) {
    p <- p + ggplot2::geom_violin(trim = TRUE, scale = "width",
                                   alpha = alpha, color = NA)
  }
  if (plot_type %in% c("box", "both")) {
    bw <- if (plot_type == "both") 0.12 else 0.45
    if (plot_type == "both") {
      p <- p + ggplot2::geom_boxplot(
        width = bw, outlier.shape = NA,
        fill  = "white", alpha = alpha, linewidth = 0.35, color = "gray30"
      )
    } else {
      p <- p + ggplot2::geom_boxplot(
        width = bw, outlier.shape = NA,
        alpha = alpha, linewidth = 0.35, color = "gray30"
      )
    }
  }

  # ---- % expressed annotation at base of each group ----
  # Skipped for signed features (any value < 0): "% above 0" is not "% expressed".
  pct_df <- dplyr::summarize(
    dplyr::group_by(df, group),
    pct = round(mean(expr > 0) * 100, 1),
    .groups = "drop"
  )
  y_pct <- y_lim[1] + diff(y_lim) * 0.01
  for (lvl in if (any(df$expr < 0, na.rm = TRUE)) character(0) else lvls) {
    pct_val <- pct_df$pct[pct_df$group == lvl]
    if (length(pct_val)) {
      p <- p + ggplot2::annotate(
        "text", x = lvl, y = y_pct,
        label = paste0(pct_val, "%"),
        size = 2.2, color = "gray50", hjust = 0.5, vjust = 0
      )
    }
  }

  # ---- Determine comparison pairs ----
  all_pairs <- if (!is.null(comparisons)) {
    comparisons
  } else if (!is.null(ref_group) && ref_group %in% lvls) {
    lapply(setdiff(lvls, ref_group), function(g) c(ref_group, g))
  } else {
    utils::combn(lvls, 2, simplify = FALSE)
  }

  # ---- Compute Wilcoxon p-values ----
  stat_rows <- lapply(all_pairs, function(pair) {
    if (!all(pair %in% lvls)) return(NULL)
    g1 <- df$expr[df$group == pair[1]]
    g2 <- df$expr[df$group == pair[2]]
    if (length(g1) < 3 || length(g2) < 3) return(NULL)
    wt <- tryCatch(stats::wilcox.test(g1, g2), error = function(e) NULL)
    if (is.null(wt)) return(NULL)
    data.frame(group1 = pair[1], group2 = pair[2],
               p = wt$p.value, stringsAsFactors = FALSE)
  })
  stat_tbl <- do.call(rbind, Filter(Negate(is.null), stat_rows))

  if (!is.null(stat_tbl) && nrow(stat_tbl) > 0) {

    # BH-adjusted p-values
    stat_tbl$p.adj <- stats::p.adjust(stat_tbl$p, method = "BH")

    # Format labels
    if (label_format == "p.format") {
      stat_tbl$ann <- ifelse(
        stat_tbl$p.adj < 0.001,
        sprintf("p=%.1e", stat_tbl$p.adj),
        sprintf("p=%.3f", stat_tbl$p.adj)
      )
    } else {
      stat_tbl$ann <- dplyr::case_when(
        stat_tbl$p.adj < 0.0001 ~ "****",
        stat_tbl$p.adj < 0.001  ~ "***",
        stat_tbl$p.adj < 0.01   ~ "**",
        stat_tbl$p.adj < 0.05   ~ "*",
        TRUE                     ~ "ns"
      )
    }

    stat_tbl$is_ns <- stat_tbl$ann == "ns"

    # x positions -> sort by span (short first, avoids crossings)
    x_pos <- stats::setNames(seq_along(lvls), lvls)
    stat_tbl$span <- abs(x_pos[stat_tbl$group2] - x_pos[stat_tbl$group1])
    stat_tbl <- stat_tbl[order(stat_tbl$is_ns, stat_tbl$span), ]

    # y positions - evenly spaced in the bracket zone (top 18% of axis)
    n_p   <- nrow(stat_tbl)
    bz_lo <- y_lim[1] + diff(y_lim) * 0.80
    bz_hi <- y_lim[1] + diff(y_lim) * 0.97
    stat_tbl$y_pos <- seq(bz_lo, bz_hi, length.out = max(n_p, 1))

    tsz  <- if (label_format == "p.format") 2.2 else 3.0
    sig_tbl <- stat_tbl[!stat_tbl$is_ns, ]
    ns_tbl  <- stat_tbl[ stat_tbl$is_ns, ]

    # Significant brackets - black
    if (nrow(sig_tbl) > 0) {
      p <- p + ggsignif::geom_signif(
        comparisons = lapply(seq_len(nrow(sig_tbl)),
          function(j) c(sig_tbl$group1[j], sig_tbl$group2[j])),
        annotations = sig_tbl$ann,
        y_position  = sig_tbl$y_pos,
        tip_length  = 0.01,
        vjust       = 0.4,
        size        = 0.4,
        textsize    = tsz,
        color       = "black",
        test        = NULL
      )
    }

    # ns brackets - gray (shown unless hide_ns = TRUE)
    if (!hide_ns && nrow(ns_tbl) > 0) {
      p <- p + ggsignif::geom_signif(
        comparisons = lapply(seq_len(nrow(ns_tbl)),
          function(j) c(ns_tbl$group1[j], ns_tbl$group2[j])),
        annotations = ns_tbl$ann,
        y_position  = ns_tbl$y_pos,
        tip_length  = 0.01,
        vjust       = 0.4,
        size        = 0.4,
        textsize    = tsz,
        color       = "gray60",
        test        = NULL
      )
    }
  }

  p
}


# ---------------------------------------------------------------------------
# Internal helpers - color-scale cutoffs for feature plots
#
# The classic feature-plot scale is [0, max]. That is right for log-normalized
# expression but wrong for signed scores (pathway scores, z-scores, corrected
# expression), where values below 0 are real: with a hard 0 floor they fell
# off the scale and were painted the NA color. These helpers give the color
# scale Seurat-style lower / upper cutoffs, and draw cells outside them in
# separate low / high out-of-range colors instead of silently as NA.
# ---------------------------------------------------------------------------

# Resolve one cutoff spec (number | NA | "q##", scalar / per-feature / named)
# against the feature's values. Returns list(value, from_data).
.nk_pick_cutoff <- function(spec, gene, i, n_feat, x, side = c("min", "max")) {
  side <- match.arg(side)
  if (is.null(spec) || length(spec) == 0L) spec <- NA
  v <- if (!is.null(names(spec)) && gene %in% names(spec)) spec[[gene]]
       else if (length(spec) == n_feat) spec[[i]]
       else if (length(spec) == 1L)     spec[[1L]]
       else stop("'", side, ".cutoff' must be length 1, one value per feature, ",
                 "or named by feature.", call. = FALSE)
  if (is.character(v) && identical(tolower(v), "auto")) {
    # "auto": the classic 0 floor for non-negative values, the full range for
    # signed ones (pathway scores, z-scores), where values below 0 are real.
    if (side == "max") v <- NA
    else if (isTRUE(min(x, na.rm = TRUE) < 0)) {
      return(list(value = floor(min(x, na.rm = TRUE) * 100) / 100, from_data = TRUE,
                  auto_signed = TRUE))
    } else return(list(value = 0, from_data = FALSE))
  }
  if (is.character(v)) {
    if (grepl("^q[0-9.]+$", v))
      return(list(value = unname(stats::quantile(
        x, as.numeric(sub("^q", "", v)) / 100, na.rm = TRUE)), from_data = FALSE))
    num <- suppressWarnings(as.numeric(v))
    if (is.na(num))
      stop("'", side, ".cutoff' value '", v, "' not understood: use a number, ",
           "NA (data ", side, "), or a quantile such as 'q5' / 'q95'.", call. = FALSE)
    v <- num
  }
  if (is.na(v)) {
    val <- if (side == "min") floor(min(x, na.rm = TRUE) * 100) / 100
           else max(ceiling(max(x, na.rm = TRUE) * 100) / 100, 0.01)
    return(list(value = val, from_data = TRUE))
  }
  list(value = as.numeric(v), from_data = FALSE)
}

# Build the panel color scale (separate low / high out-of-range colors) and a
# clipped in-range scale for the shared colorbar legend. A NULL out-of-range
# color clamps that side to the gradient's end color (Seurat's behavior).
.nk_feature_color_scales <- function(colors, lo, hi, d_min, d_max,
                                     low_col, high_col, tol,
                                     aesthetic = c("color", "fill"),
                                     na_val = "red") {
  aesthetic <- match.arg(aesthetic)
  scale_fn  <- if (aesthetic == "fill") ggplot2::scale_fill_gradientn
               else ggplot2::scale_color_gradientn
  has_low  <- !is.null(low_col)  && d_min < lo - tol
  has_high <- !is.null(high_col) && d_max > hi + tol

  legend_scale <- scale_fn(
    colors = colors, limits = c(lo, hi), oob = scales::squish, na.value = na_val)

  L <- if (has_low)  d_min else lo
  U <- if (has_high) d_max else hi
  if (!has_low && !has_high) {
    panel_scale <- legend_scale
  } else {
    r  <- function(v) (v - L) / (U - L)
    cols_all <- colors
    vals_all <- seq(r(lo), r(hi), length.out = length(colors))
    if (has_low) {
      e <- min(1e-6, r(lo) / 2)
      cols_all <- c(low_col, low_col, cols_all)
      vals_all <- c(0, r(lo) - e, vals_all)
    }
    if (has_high) {
      e <- min(1e-6, (1 - r(hi)) / 2)
      cols_all <- c(cols_all, high_col, high_col)
      vals_all <- c(vals_all, r(hi) + e, 1)
    }
    panel_scale <- scale_fn(
      colors = cols_all, values = vals_all, limits = c(L, U),
      oob = scales::squish, na.value = na_val)
  }
  list(panel = panel_scale, legend = legend_scale,
       has_low = has_low, has_high = has_high)
}

# One loud, actionable message covering every feature that had cells outside
# the color scale (emitted once per call, not once per gene).

# Validate the `...` a plotting function forwards to a Seurat function: named,
# and free of the arguments the function sets itself (`owned`: name -> where the
# equivalent option lives). Returns the list (possibly empty).
.nk_check_extra_args <- function(extra, owned, caller) {
  if (!length(extra)) return(extra)
  clash <- intersect(names(extra), names(owned))
  if (length(clash))
    stop(caller, " sets '", paste(clash, collapse = "', '"), "' itself. See: ",
         paste0(clash, " -> ", unname(owned[clash]), collapse = "; "), ".",
         call. = FALSE)
  if (is.null(names(extra)) || any(!nzchar(names(extra))))
    stop("Extra arguments in '...' must be named (they go to Seurat).", call. = FALSE)
  extra
}

# One call that turns a feature's values plus the user's cutoff arguments into
# the color scales and out-of-range bookkeeping. Shared by the spatial feature
# functions (fill aesthetic); PlotFeaturePlots keeps its own inline copy.
.nk_resolve_cutoff_scale <- function(x, gene, i, n_feat, colors,
                                     min.cutoff, max.cutoff, min_is_default,
                                     low_col, high_col,
                                     aesthetic = "fill", na_val = "transparent") {
  d_min <- min(x, na.rm = TRUE); d_max <- max(x, na.rm = TRUE)
  lo_pick <- .nk_pick_cutoff(min.cutoff, gene, i, n_feat, x, "min")
  hi_pick <- .nk_pick_cutoff(max.cutoff, gene, i, n_feat, x, "max")
  lo <- lo_pick$value; hi <- hi_pick$value
  if (isTRUE(lo_pick$auto_signed))
    message("scSidekick: '", gene, "' has negative values, so its color scale starts at the ",
            "data minimum (", format(lo), "). Set min.cutoff = 0 (or another number) to clip it.")
  auto_adjusted <- FALSE
  if (min_is_default && d_max <= lo && d_min < lo) {
    lo <- floor(d_min * 100) / 100; auto_adjusted <- TRUE
  }
  if (hi <= lo) {
    if (hi_pick$from_data) hi <- lo + 0.01
    else stop("max.cutoff (", format(hi), ") must be greater than min.cutoff (",
              format(lo), ") for feature '", gene, "'.", call. = FALSE)
  }
  tol   <- 1e-6 * max(hi - lo, 1e-12)
  scl   <- .nk_feature_color_scales(colors, lo, hi, d_min, d_max, low_col,
                                    high_col, tol, aesthetic = aesthetic,
                                    na_val = na_val)
  n_low  <- sum(x < lo - tol, na.rm = TRUE)
  n_high <- sum(x > hi + tol, na.rm = TRUE)
  note <- if ((n_low > 0 && min_is_default) || auto_adjusted)
    list(gene = gene, n = sum(!is.na(x)), n_low = n_low, n_high = n_high,
         lo = lo, hi = hi, d_min = d_min, d_max = d_max,
         auto_adjusted = auto_adjusted)
  list(scl = scl, lo = lo, hi = hi, d_min = d_min, d_max = d_max,
       n_low = n_low, n_high = n_high, note = note)
}

# Legend/figure-text sentence describing a non-default color scale.
.nk_cutoff_sentence <- function(r, low_col, high_col, unit = "cells") {
  if (is.null(r) || (r$n_low == 0 && r$n_high == 0)) return("")
  parts <- c(
    if (r$n_low > 0) paste0(format(r$n_low, big.mark = ","), " ", unit, " below it ",
                            if (is.null(low_col)) "take the lowest color"
                            else paste0("are shown in ", low_col)),
    if (r$n_high > 0) paste0(format(r$n_high, big.mark = ","), " ", unit, " above it ",
                             if (is.null(high_col)) "take the highest color"
                             else paste0("are shown in ", high_col)))
  paste0(" The color scale spans ", format(r$lo, digits = 3), " to ",
         format(r$hi, digits = 3), "; ", paste(parts, collapse = "; "), ".")
}

.nk_oor_message <- function(notes, low_col, high_col,
                            caller = "PlotFeaturePlots", unit = "cells") {
  if (!length(notes)) return(invisible(NULL))
  fmt_n <- function(n) format(n, big.mark = ",", trim = TRUE)
  rule  <- strrep("=", 78)
  lines <- vapply(notes, function(z) {
    rng <- paste0("  [data range ", format(z$d_min, digits = 3), " to ",
                  format(z$d_max, digits = 3), "]")
    if (isTRUE(z$auto_adjusted))
      return(paste0("  ", z$gene, ": the default lower cutoff of 0 was auto-lowered to ",
                    format(z$lo, digits = 3), " because no ", sub("s$", "", unit),
                    " was above 0", rng))
    parts <- c(
      if (z$n_low > 0)
        sprintf("%s of %s %s (%.1f%%) BELOW the lower cutoff (%s)",
                fmt_n(z$n_low), fmt_n(z$n), unit, 100 * z$n_low / z$n,
                format(z$lo, digits = 3)),
      if (z$n_high > 0)
        sprintf("%s of %s %s (%.1f%%) ABOVE the upper cutoff (%s)",
                fmt_n(z$n_high), fmt_n(z$n), unit, 100 * z$n_high / z$n,
                format(z$hi, digits = 3)))
    paste0("  ", z$gene, ": ", paste(parts, collapse = "; "), rng)
  }, character(1))
  any_low  <- any(vapply(notes, function(z) z$n_low  > 0, logical(1)))
  any_high <- any(vapply(notes, function(z) z$n_high > 0, logical(1)))
  where <- c(
    if (any_low)  if (is.null(low_col))
      sprintf("Values below the lower cutoff are CLAMPED to the gradient's lowest color.")
    else sprintf("Values below the lower cutoff are drawn in '%s', not on the gradient.", low_col),
    if (any_high) if (is.null(high_col))
      "Values above the upper cutoff are CLAMPED to the gradient's highest color."
    else sprintf("Values above the upper cutoff are drawn in '%s', not on the gradient.", high_col))
  message(paste(c(
    "", rule,
    paste0("scSidekick ", caller, ": values fall OUTSIDE the color scale"),
    strrep("-", 78), lines,
    if (length(where)) c("", where),
    "",
    "To change this, adjust or remove the cutoffs:",
    "  * Use the data range (e.g. signed scores where negative is real):",
    "      min.cutoff = NA   and/or   max.cutoff = NA",
    "  * Set explicit limits:            min.cutoff = -2, max.cutoff = 5",
    "  * Clip extremes with quantiles:   min.cutoff = \"q1\", max.cutoff = \"q99\"",
    "  * Clamp instead of recoloring:    low.oob.color = NULL, high.oob.color = NULL",
    "Shifting the values first (x - min(x)) is no longer necessary.",
    rule, ""), collapse = "\n"))
  invisible(NULL)
}


# ---------------------------------------------------------------------------
# Internal helper - add cluster/cell-type labels to a UMAP ggplot panel.
#
# centroid_df: data.frame with columns x, y, label, color
# repel:       logical - use ggrepel (TRUE) or geom_text (FALSE)
#
# Uses I(color) inside aes() to pass literal hex colors without interfering
# with the existing continuous color scale on the base FeaturePlot.
# ---------------------------------------------------------------------------
.add_umap_labels <- function(p, centroid_df, label.size, repel) {
  if (is.null(centroid_df) || nrow(centroid_df) == 0) return(p)

  if (isTRUE(repel) && requireNamespace("ggrepel", quietly = TRUE)) {
    p + ggrepel::geom_text_repel(
      data         = centroid_df,
      ggplot2::aes(x = x, y = y, label = label, color = I(color)),
      size         = label.size,
      fontface     = "bold",
      box.padding  = 0.3,
      max.overlaps = Inf,
      bg.color     = "white",
      bg.r         = 0.1,
      segment.size = 0.25,
      min.segment.length = 0,
      show.legend  = FALSE
    )
  } else {
    p + ggplot2::geom_text(
      data        = centroid_df,
      ggplot2::aes(x = x, y = y, label = label, color = I(color)),
      size        = label.size,
      fontface    = "bold",
      show.legend = FALSE
    )
  }
}


# Safe print wrapper - catches ggrepel render-time errors and returns a
# helpful message instead of crashing. Returns TRUE if print succeeded.
.safe_print_repel <- function(plot_obj) {
  tryCatch({
    print(plot_obj)
    invisible(TRUE)
  }, error = function(e) {
    message("Repel caused an error due to size constraints, ",
            "increase output size or remove repel.")
    invisible(FALSE)
  })
}


#' Batch single-cell feature plots with shared color limits
#'
#' Loops over `features`, generates a [Seurat::FeaturePlot()] split by
#' `split.by`, applies a shared per-gene color gradient, strips legends from
#' individual panels, and attaches a single shared legend.
#'
#' The gradient runs from a lower cutoff (`min.cutoff`, default `0`, the classic
#' expression scale) to an upper cutoff (`max.cutoff`, default the per-gene
#' maximum). Cells outside the cutoffs are never silently dropped: they are
#' drawn in separate lower / upper out-of-range colors (`low.oob.color`,
#' `high.oob.color`), listed in the legend, and reported in a message. For
#' signed features such as pathway scores or z-scores, where values below 0 are
#' real, use `min.cutoff = NA` to span the data range.
#'
#' When `add_boxplot = TRUE` a violin/box plot column is appended to the right
#' of the UMAP grid.  In `"metadata"` layout each row gets its own boxplot
#' (cells from that `row.by` level only); in `"auto"` layout a single boxplot
#' covers all cells.  Pairwise Wilcoxon tests are computed with BH correction
#' and displayed as brackets: significant comparisons in black, `ns` in gray.
#'
#' When `output_dir` is provided the figure is saved as a PDF and nothing is
#' returned. When `output_dir = NULL` the assembled plot is returned invisibly.
#'
#' @param seurat_object A Seurat object.
#' @param assay Character or `NULL`. Assay for expression values. `NULL` (default)
#'   uses the object's default assay, then numeric metadata columns, then any
#'   other assay - a feature found only in another assay (e.g. RNA when the
#'   default is ADT) is used and the switch is reported in a message. A named
#'   assay is tried first but the same fallback applies.
#' @param reduction Character. Dimensional reduction for the UMAP. Default
#'   `"umap"`.
#' @param features Character vector of gene names to plot.
#' @param layout_method Character. `"auto"` (default) or `"metadata"`. In
#'   `"metadata"` mode `row.by` must be specified.
#' @param split.by Character. Metadata column to split UMAP panels by.
#' @param row.by Character or `NULL`. In `"metadata"` layout, the metadata
#'   column whose levels define the rows of the grid.
#' @param colors Character vector. Color gradient from low to high expression.
#' @param legend.side Character. Where to place the legend panel: \code{"right"}
#'   (default), \code{"left"}, \code{"bottom"}, or \code{"top"}.
#' @param legend.direction Character. Internal layout of legend entries:
#'   \code{"vertical"} (default, entries stacked) or \code{"horizontal"}
#'   (entries in rows). Also controls colorbar orientation.
#' @param join_plots Logical. When `features` has more than one gene, combine
#'   all per-gene figures into a single page/PDF instead of one each. Default
#'   `FALSE`.
#' @param join_nrow,join_ncol Integer or `NULL`. Grid layout for `join_plots`.
#'   `NULL` auto-arranges into a near-square grid.
#' @param output_dir Character or `NULL`. Directory to write PDFs. If `NULL`,
#'   the plot is returned instead of saved.
#' @param object_name Character. Label appended to PDF filenames. Default `""`.
#' @param subset_name Character. Second label appended to PDF filenames.
#'   Default `""`.
#' @param order Logical. Plot higher-expression cells on top. Default `TRUE`.
#' @param label Logical. Overlay cell-type / cluster labels on UMAP panels.
#'   Default `FALSE`.
#' @param label.by Character. Metadata column to use for labels.  If `NULL`
#'   (default) and `label = TRUE`, labels are drawn using `Seurat::Idents()`.
#'   Accepts **any** metadata column - avoids Seurat's ident-order problem and
#'   the error that occurs when a column is literally named `"idents"`.
#' @param label_colors Named character vector mapping each label value to a
#'   hex color (e.g. `c("Excitatory" = "#E41A1C", "Inhibitory" = "#377EB8")`).
#'   Labels not present in the vector default to `"black"`.  `NULL` = all black.
#' @param repel Logical. Use `ggrepel::geom_text_repel` to avoid overlapping
#'   labels (default `FALSE`).  If repel fails due to output-size constraints a
#'   message is printed and the panel is skipped rather than crashing.
#' @param label.size Numeric. Label font size. Default `2`.
#' @param pt.size Numeric. Point size. Default `0.001`.
#' @param add_boxplot Logical. Append an expression violin/box plot column.
#'   Default `FALSE`. Requires `split.by` to be set.
#' @param alpha Numeric. Fill transparency for violin and box geoms. Default
#'   `0.7`.
#' @param plot_type Character. Type of expression plot: `"violin"` (default),
#'   `"box"`, or `"both"` (violin with a thin white box overlay).
#' @param ref_group Character or `NULL`. If set, each group is compared only
#'   to this reference level. `NULL` (default) performs all pairwise tests.
#' @param comparisons List of character vectors or `NULL`. Custom pairs to
#'   test, e.g. `list(c("NCI","AD"), c("MCI","AD"))`. Overrides `ref_group`.
#' @param group_colors Named character vector or `NULL`. Fill colors for each
#'   `split.by` level. `NULL` auto-assigns from `Nour18`.
#' @param label_format Character. `"p.signif"` (default, shows `*`/`**`/`ns`)
#'   or `"p.format"` (shows `p = 0.023`).
#' @param hide_ns Logical. If `TRUE`, omit `ns` brackets entirely. Default
#'   `FALSE` (shows `ns` in gray).
#' @param file_name Character or `NULL`. Base name (no extension) for the
#'   saved PDF. `NULL` (default) auto-deduces from `object_name`,
#'   `subset_name`, the gene, `split.by`, and `row.by`.
#' @param width,height Numeric or `NULL`. Override the auto-calculated PDF
#'   dimensions in inches. `NULL` (default) auto-sizes to fit the panel grid.
#' @param timestamp Logical. When `TRUE`, append a `_YYYYMMDD-HHMMSS` stamp
#'   to the saved file name so repeated runs are versioned instead of
#'   overwriting the previous PDF. Default `FALSE`.
#' @param y.label Character or `NULL`. Y-axis title of the box/violin column
#'   (`add_boxplot = TRUE`). `NULL` (default) is the feature name plus a short
#'   description of the values (for example `"(log-normalized)"` for RNA genes,
#'   nothing for numeric metadata such as pathway scores). Supply your own text;
#'   `{feature}` is replaced by the feature name.
#' @param min.cutoff,max.cutoff Lower and upper limits of the color scale,
#'   following [Seurat::FeaturePlot()]: a number, `NA` (use the per-gene data
#'   minimum / maximum), or a quantile string such as `"q5"` / `"q95"`. Length
#'   1 (used for every feature), one per feature, or named by feature. Lower and
#'   upper limits are separate arguments. Defaults: `min.cutoff = "auto"` and
#'   `max.cutoff = NA`. `"auto"` keeps the classic 0 floor for non-negative
#'   features (log-normalized expression) and shows the full range, down to the
#'   data minimum, for signed features (pathway scores, z-scores), so negative
#'   values are never clipped unless you set a limit yourself.
#' @param low.oob.color,high.oob.color Colors for cells below the lower / above
#'   the upper cutoff. Defaults `"grey60"` and `"gold"`; deliberately different
#'   so the direction of the excursion is readable. `NULL` clamps that side to
#'   the gradient's end color instead (Seurat's own behavior).
#' @param ... Further arguments passed to [Seurat::FeaturePlot()] (e.g.
#'   `raster`, `shape.by`, `alpha`). Arguments this function manages itself
#'   (`features`, `reduction`, `split.by`, `order`, `label`, `pt.size`, `cols`,
#'   `min.cutoff`, `max.cutoff`, `slot`, `layer`, `blend`, `combine`) are
#'   rejected with a pointer to the equivalent option.
#'
#' @param autosave Logical or `NULL`. Whether to fall back to the output folder
#'   registered with [PrepObject()] when `output_dir` is not given. `NULL`
#'   (default) follows the object's `AutoSavePlots` setting; `TRUE` saves to
#'   the registered folder even if `AutoSavePlots` is off; `FALSE` never uses it.
#'   Has no effect when `output_dir` is supplied (an explicit folder is always
#'   used) and does not turn `output_dir = NULL` into a save.
#' @return Invisibly returns the last assembled plot when `output_dir = NULL`;
#'   otherwise writes PDFs and returns `NULL` invisibly. When
#'   `join_plots = TRUE`, invisibly returns the combined tiled figure.
#' @export
#'
#' @examplesIf requireNamespace("Seurat", quietly = TRUE)
#' pbmc <- SeuratObject::pbmc_small
#' PlotFeaturePlots(pbmc, features = c("CD3E", "MS4A1"), reduction = "tsne",
#'                  pt.size = 1)
PlotFeaturePlots <- function(seurat_object,
                                 assay         = NULL,
                                 reduction     = "umap",
                                 features,
                                 layout_method = "auto",
                                 split.by      = NULL,
                                 row.by       = NULL,
                                 colors        = c("#053061", "#2166AC",
                                                   "#D1E5F0", "#FDDBC7",
                                                   "#F4A582", "#D6604D",
                                                   "#B2182B", "#67001F"),
                                 legend.side      = "right",
                                 legend.direction = "vertical",
                                 join_plots    = FALSE,
                                 join_nrow     = NULL,
                                 join_ncol     = NULL,
                                 output_dir       = NULL,
                                 object_name      = "",
                                 subset_name   = "",
                                 order         = TRUE,
                                 label         = FALSE,
                                 label.by      = NULL,
                                 label_colors  = NULL,
                                 repel         = FALSE,
                                 label.size    = 2,
                                 pt.size       = 0.001,
                                 # boxplot params
                                 add_boxplot   = FALSE,
                                 plot_type     = "violin",
                                 alpha         = 0.7,
                                 ref_group     = NULL,
                                 comparisons   = NULL,
                                 group_colors  = NULL,
                                 label_format  = "p.signif",
                                 hide_ns       = FALSE,
                                 file_name     = NULL,
                                 width         = NULL,
                                 height        = NULL,
                                 timestamp     = FALSE,
                                 y.label       = NULL,
                                 min.cutoff    = "auto",
                                 max.cutoff    = NA,
                                 low.oob.color  = "grey60",
                                 high.oob.color = "gold",
                                 autosave = NULL,
                                 ...) {

  # Whether the caller left the lower cutoff at its default decides how loudly
  # out-of-range cells are reported (a chosen cutoff is deliberate; the default
  # 0 floor silently excluding negative scores is the case worth shouting about).
  min_is_default <- missing(min.cutoff) || isTRUE(attr(min.cutoff, "nk_default"))

  # Extra arguments go to Seurat::FeaturePlot(); refuse the ones this function
  # owns and say where the equivalent option lives.
  fp_extra <- list(...)
  if (length(fp_extra)) {
    owned <- c(features = "features", reduction = "reduction",
               split.by = "split.by", order = "order", label = "label",
               pt.size = "pt.size", cols = "colors", min.cutoff = "min.cutoff",
               max.cutoff = "max.cutoff", slot = "assay (the color scale is built from the 'data' layer)",
               layer = "assay (the color scale is built from the 'data' layer)",
               blend = "PlotFeaturePlots does not support blended plots",
               combine = "PlotFeaturePlots always combines panels")
    clash <- intersect(names(fp_extra), names(owned))
    if (length(clash))
      stop("PlotFeaturePlots sets '", paste(clash, collapse = "', '"),
           "' itself. See: ",
           paste0(clash, " -> ", unname(owned[clash]), collapse = "; "), ".",
           call. = FALSE)
    if (is.null(names(fp_extra)) || any(!nzchar(names(fp_extra))))
      stop("Extra arguments in '...' must be named (they go to Seurat::FeaturePlot).",
           call. = FALSE)
  }

  if (!layout_method %in% c("auto", "metadata"))
    stop("layout_method must be 'auto' or 'metadata'.")
  if (layout_method == "metadata" && is.null(row.by))
    stop("'row.by' must be specified when layout_method = 'metadata'.")
  if (add_boxplot && is.null(split.by))
    warning("add_boxplot = TRUE has no effect when split.by = NULL.")
  if (!plot_type %in% c("violin", "box", "both"))
    stop("plot_type must be 'violin', 'box', or 'both'.")

  # Walk up to PrepObject-stored defaults only when the caller omitted it entirely.
  # An explicit output_dir = NULL means "show, don't save."
  if (missing(output_dir))
    output_dir <- if (.nk_autosave(seurat_object, autosave))
      .nk_setting(seurat_object, "output_dir") else NULL
  if (!is.null(output_dir)) dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  object_name <- if (nchar(object_name) > 0) object_name else
    .nk_setting(seurat_object, "object_name") %||% ""
  .nk_warn_donor(seurat_object)

  # -- Multiple split.by: recurse once per variable ---------------------------
  if (!is.null(split.by) && length(split.by) > 1L) {
    results <- lapply(stats::setNames(split.by, split.by), function(sb) {
      PlotFeaturePlots(
        seurat_object = seurat_object,
        assay         = assay,
        reduction     = reduction,
        features      = features,
        layout_method = layout_method,
        split.by      = sb,
        row.by       = row.by,
        colors        = colors,
        output_dir    = output_dir,
        object_name   = object_name,
        subset_name   = subset_name,
        order         = order,
        label         = label,
        label.by      = label.by,
        label_colors  = label_colors,
        repel         = repel,
        label.size    = label.size,
        pt.size       = pt.size,
        add_boxplot   = add_boxplot,
        plot_type     = plot_type,
        ref_group     = ref_group,
        comparisons   = comparisons,
        group_colors  = group_colors,
        label_format  = label_format,
        hide_ns       = hide_ns,
        file_name     = file_name,
        width         = width,
        height        = height,
        timestamp     = timestamp,
        y.label       = y.label,
        # missing() does not survive the lapply() closure, so a default lower
        # cutoff is flagged with an attribute that the inner call reads back.
        min.cutoff    = if (min_is_default) structure(min.cutoff, nk_default = TRUE)
                        else min.cutoff,
        max.cutoff    = max.cutoff,
        low.oob.color  = low.oob.color,
        high.oob.color = high.oob.color,
        ...
      )
    })
    return(invisible(results))
  }

  # Resolve categorical colors from PrepObject
  # group_colors: fills for split.by levels in violin/box panels
  if (is.null(group_colors) && !is.null(split.by))
    group_colors <- .nk_colors(seurat_object, split.by)
  # label_colors: UMAP label text colors; resolve when label.by is set
  if (is.null(label_colors) && isTRUE(label) && !is.null(label.by))
    label_colors <- .nk_colors(seurat_object, label.by)

  if (!is.null(assay)) Seurat::DefaultAssay(seurat_object) <- assay

  # ---- Pre-compute group levels (used for layout AND boxplots) ----
  if (!is.null(split.by)) {
    col_levels <- if (is.factor(seurat_object@meta.data[[split.by]]))
      levels(seurat_object@meta.data[[split.by]])
    else sort(unique(as.character(seurat_object@meta.data[[split.by]])))
  } else {
    col_levels <- NULL
  }

  # ---- Metadata layout: build temporary combined split variable ----
  if (layout_method == "metadata") {
    row_levels <- if (is.factor(seurat_object@meta.data[[row.by]]))
      levels(seurat_object@meta.data[[row.by]])
    else sort(unique(as.character(seurat_object@meta.data[[row.by]])))

    # Use @meta.data directly - compatible with Seurat v3 and v5; avoids the
    # seurat_object[[col, drop=TRUE]] syntax which behaves differently in v5.
    temp_split       <- "Temp_Grid_Split"
    seurat_object@meta.data[[temp_split]] <- paste(
      as.character(seurat_object@meta.data[[row.by]]),
      as.character(seurat_object@meta.data[[split.by]]),
      sep = "_"
    )
    active_split <- temp_split
    on.exit({
      if (temp_split %in% colnames(seurat_object@meta.data))
        seurat_object@meta.data[[temp_split]] <- NULL
    }, add = TRUE)
  } else {
    row_levels   <- NULL
    active_split <- split.by
  }

  # ---- Estimate number of pairs (for y-axis headroom) ----
  .n_pairs <- function(lvls) {
    if (!is.null(comparisons)) length(comparisons)
    else if (!is.null(ref_group)) max(length(lvls) - 1L, 1L)
    else max(choose(length(lvls), 2L), 1L)
  }

  # ---- Compute label centroids (once, before gene loop) ----
  # Centroids are computed from the full embedding regardless of split.by so
  # labels appear at biologically correct positions in every panel.
  centroid_df <- NULL
  if (isTRUE(label)) {
    # Determine which metadata column drives labels
    lby <- if (!is.null(label.by) && label.by %in% colnames(seurat_object@meta.data)) {
      label.by
    } else {
      # Fall back to Seurat Idents - stored as a temporary column to avoid
      # the 'idents' column-name conflict
      seurat_object@meta.data$.nk_ident_lbl <- as.character(Seurat::Idents(seurat_object))
      ".nk_ident_lbl"
    }

    red_key <- tolower(reduction)
    if (red_key %in% names(seurat_object@reductions)) {
      coords <- as.data.frame(
        SeuratObject::Embeddings(seurat_object, reduction = red_key)[, 1:2]
      )
      colnames(coords) <- c("x", "y")
      coords$lbl <- as.character(seurat_object@meta.data[[lby]])
      coords <- coords[!is.na(coords$lbl), ]

      centroid_df <- do.call(rbind, lapply(
        split(coords, coords$lbl),
        function(g) data.frame(
          label = g$lbl[1],
          x     = stats::median(g$x),
          y     = stats::median(g$y),
          stringsAsFactors = FALSE
        )
      ))

      # Assign colors: named vector -> match by label name; unmatched -> black
      centroid_df$color <- "black"
      if (!is.null(label_colors) && length(label_colors) > 0) {
        mc <- label_colors[centroid_df$label]
        ok <- !is.na(mc)
        centroid_df$color[ok] <- mc[ok]
      }
    }
  }

  last_plot   <- NULL
  do_join     <- isTRUE(join_plots) && length(features) > 1L
  join_collect <- if (do_join) list() else NULL
  oor_notes   <- list()   # features with cells outside the color scale
  src_map     <- list()   # feature -> "assay:<name>" | "metadata" (for legend text)

  for (i in seq_along(features)) {
    gene      <- features[i]
    box_panel <- NULL   # reset each iteration so stale value never bleeds through

    # Extract full expression vector (needed for both color scale and boxplot).
    # Resolves genes in the assay OR numeric meta.data columns (e.g. cNMF usages).
    gene_expr <- .nk_feature_values(seurat_object, gene, assay = assay,
                                     layer = "data")
    gene_src  <- attr(gene_expr, "source")   # "assay:<name>" | "metadata"
    src_map[[gene]] <- gene_src
    # FeaturePlot reads a feature from the DEFAULT assay, so a gene that lives in
    # another assay is plotted from a per-gene copy whose default is that assay.
    obj_g <- seurat_object
    if (!is.na(gene_src) && startsWith(gene_src, "assay:"))
      Seurat::DefaultAssay(obj_g) <- sub("^assay:", "", gene_src)
    max_exp   <- max(gene_expr, na.rm = TRUE)
    d_min     <- min(gene_expr, na.rm = TRUE)

    # ---- Color-scale cutoffs (Seurat-style lower / upper limits) ----
    lo_pick <- .nk_pick_cutoff(min.cutoff, gene, i, length(features), gene_expr, "min")
    hi_pick <- .nk_pick_cutoff(max.cutoff, gene, i, length(features), gene_expr, "max")
    lo <- lo_pick$value
    hi <- hi_pick$value
    if (isTRUE(lo_pick$auto_signed))
      message("scSidekick: '", gene, "' has negative values, so its color scale starts at the ",
              "data minimum (", format(lo), "). Set min.cutoff = 0 (or another number) to clip it.")
    # A default 0 floor with no cell above it (e.g. an all-negative score) would
    # paint everything out-of-range: lower the floor to the data minimum instead.
    auto_adjusted <- FALSE
    if (min_is_default && max_exp <= lo && d_min < lo) {
      lo <- floor(d_min * 100) / 100
      auto_adjusted <- TRUE
    }
    if (hi <= lo) {
      if (hi_pick$from_data) hi <- lo + 0.01
      else stop("max.cutoff (", format(hi), ") must be greater than min.cutoff (",
                format(lo), ") for feature '", gene, "'.", call. = FALSE)
    }
    tol    <- 1e-6 * max(hi - lo, 1e-12)
    scl    <- .nk_feature_color_scales(colors, lo, hi, d_min, max_exp,
                                       low.oob.color, high.oob.color, tol)
    n_low  <- sum(gene_expr < lo - tol, na.rm = TRUE)
    n_high <- sum(gene_expr > hi + tol, na.rm = TRUE)
    color_lim <- hi   # kept for the legend text below

    # Report cells outside the scale. Loud when the default lower cutoff is what
    # excluded them; an explicit cutoff is deliberate, so it is only noted in the
    # legend and figure text.
    if ((n_low > 0 && min_is_default) || auto_adjusted)
      oor_notes[[gene]] <- list(gene = gene, n = sum(!is.na(gene_expr)),
                                n_low = n_low, n_high = n_high, lo = lo, hi = hi,
                                d_min = d_min, d_max = max_exp,
                                auto_adjusted = auto_adjusted)

    # Shared y-axis limits for boxplots:
    # data range (floor -> max_exp) + headroom zone for brackets (top ~22%).
    # The floor is 0 for non-negative features, the data minimum for signed ones.
    if (add_boxplot && !is.null(split.by)) {
      n_p       <- .n_pairs(col_levels)
      box_floor <- min(0, d_min)
      headroom  <- (max_exp - box_floor) * (0.05 + n_p * 0.09)
      y_lim_box <- c(box_floor, max_exp + headroom)
    }

    # ---- FeaturePlot ----
    # Always label = FALSE - labels are added manually below via .add_umap_labels
    basic <- suppressMessages(do.call(Seurat::FeaturePlot, c(
      list(obj_g, features = gene, reduction = reduction,
           split.by = active_split, order = order, label = FALSE,
           pt.size = pt.size),
      fp_extra
    )) & scl$panel)

    # Shared legend: an in-range colorbar, plus keys for the out-of-range colors
    lgd_pos <- if (legend.side %in% c("bottom", "top")) "bottom" else "right"
    legend_src <- suppressMessages(basic[[1]] + scl$legend)
    oor_keys <- c(
      if (scl$has_low)  stats::setNames(low.oob.color,
                          paste0("below ", format(lo, digits = 3))),
      if (scl$has_high) stats::setNames(high.oob.color,
                          paste0("above ", format(hi, digits = 3))))
    if (length(oor_keys)) {
      key_df <- data.frame(x = 0, y = 0,
                           key = factor(names(oor_keys), levels = names(oor_keys)))
      legend_src <- legend_src +
        ggplot2::geom_point(
          data = key_df, mapping = ggplot2::aes(x = .data$x, y = .data$y, fill = .data$key),
          inherit.aes = FALSE, shape = 21, size = 3, color = "grey30") +
        ggplot2::scale_fill_manual(values = oor_keys, name = NULL) +
        ggplot2::guides(fill = ggplot2::guide_legend(order = 2))
    }
    legend <- .nk_get_legend(
      legend_src + theme_NourMin() + Seurat::NoAxes() +
        ggplot2::guides(color = ggplot2::guide_colorbar(
          title          = gene,
          title.position = "top",
          title.theme    = ggplot2::element_text(size = 10),
          direction      = legend.direction,
          order          = 1
        )) +
        ggplot2::theme(legend.position  = lgd_pos,
                       legend.direction = legend.direction)
    )

    n_plots <- length(basic)

    # ====================================================================
    # UMAP grid assembly
    # ====================================================================
    if (layout_method == "metadata") {

      # Choose the column layout per row based on how split.by relates to row.by.
      #
      #   Nested design (e.g. Sample within Response): each split.by level occurs
      #     in exactly one row.by level. Show only the columns that belong to
      #     each row, packed left and padded at the END to the longest row (like
      #     PlotSpatialDimPlots), so no interior empty panels appear.
      #
      #   Crossed design (e.g. Sex x AD): a split.by level occurs in more than
      #     one row. Give every row one slot per split.by level and drop empty
      #     combinations in place (theme_void placeholder) so columns stay
      #     aligned across rows.
      #
      # The design is detected automatically from the data.
      present_by_row <- lapply(row_levels, function(r) {
        cells_r <- as.character(seurat_object@meta.data[[row.by]]) == r
        intersect(col_levels,
                  unique(as.character(seurat_object@meta.data[[split.by]][cells_r])))
      })
      names(present_by_row) <- row_levels
      col_row_counts <- table(unlist(present_by_row))
      is_nested      <- length(col_row_counts) > 0 && all(col_row_counts <= 1L)

      if (is_nested) {
        row_cols_map <- present_by_row
        max_row_len  <- max(vapply(row_cols_map, length, integer(1)))
      } else {
        row_cols_map <- stats::setNames(rep(list(col_levels), length(row_levels)),
                                        row_levels)
        max_row_len  <- length(col_levels)
      }

      row_plot_lists <- list()

      for (r in row_levels) {
        cols_here     <- row_cols_map[[r]]
        row_plots     <- list()
        has_any_panel <- FALSE

        for (co in cols_here) {
          combo        <- paste(r, co, sep = "_")
          panel_found  <- FALSE

          for (pp in seq_len(n_plots)) {
            if (!is.null(basic[[pp]]$labels$title) &&
                basic[[pp]]$labels$title == combo) {
              panel_p <- basic[[pp]] +
                theme_NourMin() + Seurat::NoLegend() + Seurat::NoAxes() +
                ggplot2::ggtitle(co) +
                ggplot2::theme(plot.title = ggplot2::element_text(
                  hjust = 0.5, face = "bold", size = 11))
              panel_p <- .add_umap_labels(panel_p, centroid_df, label.size, repel)
              row_plots[[length(row_plots) + 1]] <- panel_p
              panel_found   <- TRUE
              has_any_panel <- TRUE
              break
            }
          }

          if (!panel_found) {
            # Empty placeholder in place - preserves column alignment for a
            # crossed design when a split.by level is absent for this row.
            row_plots[[length(row_plots) + 1]] <-
              ggplot2::ggplot() + ggplot2::theme_void()
          }
        }

        # Pad the END to max_row_len. In nested mode this fills the trailing
        # slots of shorter rows; in crossed mode rows are already full so this
        # is a no-op.
        while (length(row_plots) < max_row_len)
          row_plots[[length(row_plots) + 1]] <-
            ggplot2::ggplot() + ggplot2::theme_void()

        row_plot_lists[[r]] <- if (has_any_panel) row_plots else list()
      }

      list_of_rows <- list()
      valid_row_levels <- character(0)

      for (r in row_levels) {
        rp <- row_plot_lists[[r]]
        if (length(rp) == 0) next
        valid_row_levels <- c(valid_row_levels, r)
        single_row <- ggpubr::ggarrange(plotlist = rp,
                                         nrow = 1, ncol = max_row_len)
        list_of_rows[[length(list_of_rows) + 1]] <- ggpubr::annotate_figure(
          single_row,
          left = ggpubr::text_grob(r, rot = 90, face = "bold", size = 12)
        )
      }

      n_rows     <- length(list_of_rows)
      n_cols     <- max_row_len
      inner_grid <- ggpubr::ggarrange(plotlist = list_of_rows,
                                       nrow = n_rows, ncol = 1)

      # ---- Boxplot column: one panel per valid row.by level ----
      if (add_boxplot && !is.null(split.by)) {
        box_plots <- lapply(valid_row_levels, function(r) {
          cell_idx <- which(
            as.character(seurat_object@meta.data[[row.by]]) == r
          )
          if (length(cell_idx) < 3)
            return(ggplot2::ggplot() + ggplot2::theme_void())

          df_r <- data.frame(
            expr  = as.numeric(gene_expr[cell_idx]),
            group = factor(
              as.character(seurat_object@meta.data[[split.by]][cell_idx]),
              levels = col_levels
            ),
            stringsAsFactors = FALSE
          )
          df_r <- df_r[!is.na(df_r$group), ]

          .make_expr_boxplot(
            df           = df_r,
            gene         = gene,
            y_lab        = .nk_y_label(gene, gene_src, "data", y.label),
            group_name   = split.by,
            plot_type    = plot_type,
            alpha        = alpha,
            ref_group    = ref_group,
            comparisons  = comparisons,
            group_colors = group_colors,
            label_format = label_format,
            hide_ns      = hide_ns,
            y_lim        = y_lim_box,
            subtitle     = r
          )
        })
        box_panel <- ggpubr::ggarrange(plotlist = box_plots,
                                        nrow = n_rows, ncol = 1,
                                        align = "v")
      }

    } else {
      # ---- Auto layout ----
      n_rows    <- if (n_plots < 5) 1L else if (n_plots < 10) 2L else
        ceiling(n_plots / 4L)
      n_cols    <- ceiling(n_plots / n_rows)
      sub_list  <- lapply(seq_len(n_plots), function(pp) {
        panel_p <- basic[[pp]] + theme_NourMin() + Seurat::NoLegend() +
          Seurat::NoAxes() +
          ggplot2::theme(plot.title = ggplot2::element_text(
            hjust = 0.5, face = "bold", size = 11))
        .add_umap_labels(panel_p, centroid_df, label.size, repel)
      })
      inner_grid <- ggpubr::ggarrange(plotlist = sub_list,
                                       nrow = n_rows, ncol = n_cols)

      # ---- Single boxplot: all cells grouped by split.by ----
      if (add_boxplot && !is.null(split.by)) {
        df_all <- data.frame(
          expr  = as.numeric(gene_expr),
          group = factor(
            as.character(seurat_object@meta.data[[split.by]]),
            levels = col_levels
          ),
          stringsAsFactors = FALSE
        )
        df_all    <- df_all[!is.na(df_all$group), ]
        box_panel <- .make_expr_boxplot(
          df           = df_all,
          gene         = gene,
          y_lab        = .nk_y_label(gene, gene_src, "data", y.label),
          group_name   = split.by,
          plot_type    = plot_type,
          alpha        = alpha,
          ref_group    = ref_group,
          comparisons  = comparisons,
          group_colors = group_colors,
          label_format = label_format,
          hide_ns      = hide_ns,
          y_lim        = y_lim_box
        )
      }
    }

    # ====================================================================
    # Assemble final figure
    # ====================================================================
    spacer  <- ggpubr::ggparagraph(text = " ", size = 0)
    box_w   <- max(1.3, n_cols * 0.35)    # boxplot column width (proportional)
    has_box <- add_boxplot && !is.null(split.by) && !is.null(box_panel)

    if (legend.side %in% c("right", "left")) {
      # Legend as a column: keep existing left-right layout
      if (has_box) {
        parts  <- if (legend.side == "right") list(spacer, inner_grid, box_panel, legend)
                   else list(legend, spacer, inner_grid, box_panel)
        ws     <- if (legend.side == "right") c(0.03, n_cols, box_w, 0.5)
                   else c(0.5, 0.03, n_cols, box_w)
        CustomPlot <- ggpubr::ggarrange(plotlist = parts, nrow = 1, ncol = 4, widths = ws)
      } else {
        parts  <- if (legend.side == "right") list(spacer, inner_grid, legend)
                   else list(legend, spacer, inner_grid)
        ws     <- if (legend.side == "right") c(0.03, n_cols, 0.5)
                   else c(0.5, 0.03, n_cols)
        CustomPlot <- ggpubr::ggarrange(plotlist = parts, nrow = 1, ncol = 3, widths = ws)
      }
    } else {
      # Legend as a row: build main panels row, then stack with legend
      main_parts <- if (has_box) list(spacer, inner_grid, box_panel)
                     else list(spacer, inner_grid)
      main_ws    <- if (has_box) c(0.03, n_cols, box_w) else c(0.03, n_cols)
      main_row   <- ggpubr::ggarrange(plotlist = main_parts, nrow = 1,
                                       ncol = length(main_parts), widths = main_ws)
      parts      <- if (legend.side == "bottom") list(main_row, legend)
                     else list(legend, main_row)
      CustomPlot <- ggpubr::ggarrange(plotlist = parts, nrow = 2, ncol = 1,
                                       heights = c(n_rows * 3, 1.2))
    }

    # ---- Legend text for InspectPlot / PPTX sidecar ----
    split_desc <- if (!is.null(split.by)) paste0(", split by ", split.by) else ""
    row_desc   <- if (!is.null(row.by))  paste0(", rows by ", row.by)   else ""
    box_desc   <- if (add_boxplot && !is.null(split.by)) {
      cmp_desc <- if (!is.null(comparisons))
        paste0("custom pairs: ",
               paste(sapply(comparisons, paste, collapse = " vs "),
                     collapse = "; "))
      else if (!is.null(ref_group))
        paste0("each group vs ", ref_group)
      else "all pairwise"
      paste0(" ",
             switch(plot_type,
               violin = "Violin plots",
               box    = "Box plots",
               both   = "Violin-box plots",
               "Plots"),
             " on the right show the feature's values per ",
             split.by, " group (", cmp_desc,
             "; Wilcoxon rank-sum, BH-adjusted; significant comparisons in ",
             "black, ns in gray).",
             if (plot_type %in% c("box", "both"))
               " Box plot elements: center line = median; box limits = 25th-75th percentile (IQR); whiskers extend to the furthest observation within 1.5x IQR from the box; outliers beyond this range are not shown."
             else "")
    } else ""

    fm_ctx  <- .nk_legend_context(seurat_object, cells = .nk_reduction_cells(seurat_object, reduction),
                                  cells.from = paste0("those with ", reduction, " coordinates"))
    leg_txt <- paste0(
      .nk_obs_sentence(fm_ctx,
                       reduction = reduction,
                       split.by  = split.by,
                       row.by    = if (!is.null(row.by)) row.by else NULL),
      ", showing ", {
        d <- .nk_value_descriptor(gene_src, "data")
        if (is.null(d)) "values" else paste0(d, " expression")
      }, " of ", gene, ". ",
      "Color scale: low (dark blue) to high (dark red), spanning ",
      format(lo, digits = 3), " to ", format(hi, digits = 3), ". ",
      if (n_low > 0)
        paste0(format(n_low, big.mark = ","), " cell(s) below the lower cutoff ",
               if (is.null(low.oob.color)) "are shown in the lowest gradient color. "
               else paste0("are shown in ", low.oob.color, ". "))
      else "",
      if (n_high > 0)
        paste0(format(n_high, big.mark = ","), " cell(s) above the upper cutoff ",
               if (is.null(high.oob.color)) "are shown in the highest gradient color. "
               else paste0("are shown in ", high.oob.color, ". "))
      else "",
      if (!is.null(split.by))
        paste0("Each UMAP panel represents one ", split.by, " level. ")
      else "",
      box_desc
    )
    attr(CustomPlot, "legend_text") <- leg_txt

    # ---- Save or return ----
    box_extra  <- if (has_box) box_w else 0
    grid_h_in  <- n_rows * 3
    grid_w_in  <- (n_cols * 3) + 2 + box_extra
    legend_col <- 2.0   # colorbar column width in inches
    legend_row <- 1.2   # colorbar row height in inches
    if (legend.side %in% c("right", "left")) {
      pdf_w <- grid_w_in + legend_col
      pdf_h <- grid_h_in
    } else {
      pdf_w <- max(grid_w_in, 6)
      pdf_h <- grid_h_in + legend_row
    }

    if (do_join) {
      # join_plots: defer saving/printing until every gene's panel is built.
      # NOTE: width/height (if the user passed them) apply to the COMBINED
      # figure at the join site below, not each panel here.
      attr(CustomPlot, "nk_pdf_dims") <- c(pdf_w, pdf_h)
      join_collect[[gene]] <- CustomPlot
    } else if (!is.null(output_dir)) {
      fbase <- .nk_resolve_pdf_name(
        file_name, c(object_name, subset_name, gene, split.by, row.by, "featuremap"),
        timestamp
      )
      fname <- file.path(output_dir, paste0(fbase, ".pdf"))
      pdf_w <- width  %||% pdf_w
      pdf_h <- height %||% pdf_h
      grDevices::pdf(fname, width = pdf_w, height = pdf_h)
      if (isTRUE(repel) && !is.null(centroid_df)) {
        .safe_print_repel(CustomPlot)
      } else {
        print(CustomPlot)
      }
      grDevices::dev.off()
      .write_legend_sidecar(fname, leg_txt)
    } else {
      # output_dir = NULL: always print so the user sees the plot even if they
      # forgot to capture the return value in a variable.
      last_plot <- CustomPlot
      if (isTRUE(repel) && !is.null(centroid_df)) {
        .safe_print_repel(CustomPlot)
      } else {
        print(CustomPlot)
      }
    }

    message(sprintf("Plotted %s (%d of %d) - layout: %dx%d%s",
                    gene, i, length(features), n_rows, n_cols,
                    if (add_boxplot && !is.null(split.by)) " + boxplot" else ""))
  }

  # One loud, actionable message for every feature that had cells outside the
  # color scale (emitted once, after all panels are drawn).
  .nk_oor_message(oor_notes, low.oob.color, high.oob.color)

  # -- join_plots: tile every per-gene plot into one figure ------------------
  if (do_join) {
    n <- length(join_collect)
    if (is.null(join_ncol) && is.null(join_nrow)) {
      ncol_j <- ceiling(sqrt(n)); nrow_j <- ceiling(n / ncol_j)
    } else if (is.null(join_ncol)) {
      nrow_j <- join_nrow; ncol_j <- ceiling(n / nrow_j)
    } else {
      ncol_j <- join_ncol; nrow_j <- ceiling(n / ncol_j)
    }

    combined <- patchwork::wrap_plots(
      lapply(join_collect, function(p) patchwork::wrap_elements(full = p)),
      nrow = nrow_j, ncol = ncol_j
    )

    one_dim <- attr(join_collect[[1]], "nk_pdf_dims") %||% c(12, 6)
    pdf_w   <- width  %||% (ncol_j * one_dim[1])
    pdf_h   <- height %||% (nrow_j * one_dim[2])

    if (!is.null(output_dir)) {
      fbase <- .nk_resolve_pdf_name(
        file_name,
        c(object_name, subset_name, split.by, row.by,
          paste(features, collapse = "-"), "FeatureMaps"),
        timestamp
      )
      fname <- file.path(output_dir, paste0(fbase, ".pdf"))
      grDevices::pdf(fname, width = pdf_w, height = pdf_h)
      print(combined)
      grDevices::dev.off()
      jn_ctx <- .nk_legend_context(seurat_object, cells = .nk_reduction_cells(seurat_object, reduction),
                                    cells.from = paste0("those with ", reduction, " coordinates"))
      .write_legend_sidecar(fname, paste0(
        .nk_obs_sentence(jn_ctx, reduction = reduction, split.by = split.by),
        ", showing ",
        paste(unique(vapply(features, function(f) {
          d <- .nk_value_descriptor(src_map[[f]], "data")
          if (is.null(d)) "numeric values" else paste0(d, " expression")
        }, character(1))), collapse = " / "),
        " of ", paste(features, collapse = ", "),
        ", arranged in a ", nrow_j, " x ", ncol_j, " grid. ",
        "Each panel uses its own per-feature color scale (dark blue = low, ",
        "dark red = high)."
      ))
      return(invisible(combined))
    }

    print(combined)
    return(invisible(combined))
  }

  invisible(last_plot)
}

# Long-form alias (kept for backward compatibility)
#' @describeIn PlotFeaturePlots Long-form alias.
#' @export
GenerateFeatureMaps <- PlotFeaturePlots
