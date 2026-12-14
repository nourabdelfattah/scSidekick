# =============================================================================
# scSidekick spatial transcriptomics visualization
#
# PlotSpatialFeaturePlots - batch spatial feature plots (genes OR metadata)
# PlotSpatialDimPlots     - batch spatial cell-type/cluster dim plots
# PlotMasterMaps          - per-gene 4-column PDF: UMAP + spatial side-by-side
#
# All functions share the same auto-sizing logic for spatial point sizes
# (median nearest-neighbor distance scaled to plot area) and support both
# Visium V1 (VisiumV1) and Visium HD / Xenium V2 (FOV) architectures.
# =============================================================================

# Internal: compute auto point size from spot coordinates.
# spot_radius: the @radius value from the image's centroids slot (in full-res px).
# Calibrated so that VisiumV2 (radius ~90px, scale_constant=100) is unchanged.
# For VisiumHD (radius ~1.7px) the constant auto-scales to ~3500, matching
# the empirically validated range for 8-micron bin data. VisiumV1 (no radius)
# passes NULL and uses scale_constant as-is.
.auto_pt_size <- function(coords, scale_constant = 100, max_size = 50,
                           min_size = 0.3, spot_radius = NULL) {
  robust_w   <- max(coords[, 1]) - min(coords[, 1])
  robust_h   <- max(coords[, 2]) - min(coords[, 2])
  equiv_dim  <- sqrt(robust_w * robust_h)

  n_spots  <- nrow(coords)
  n_sample <- min(n_spots, 500L)
  idx      <- sample.int(n_spots, n_sample)

  min_dists <- vapply(idx, function(j) {
    d_sq    <- (coords[, 1] - coords[j, 1])^2 + (coords[, 2] - coords[j, 2])^2
    d_sq[j] <- Inf
    sqrt(min(d_sq))
  }, numeric(1))

  median_nn    <- stats::median(min_dists)
  spots_across <- equiv_dim / median_nn

  eff_const <- if (!is.null(spot_radius) && spot_radius > 0 && spot_radius < 90)
    scale_constant * (90 / spot_radius)^0.9
  else
    as.numeric(scale_constant)

  raw_size <- eff_const / spots_across
  max(min(raw_size, max_size), min_size)
}

# Internal: extract coords, cell names, and spot radius from a Seurat image slot.
# VisiumV2 and FOV both store centroids in full-res pixel coordinates.
# VisiumV1 stores spots in full-res coordinates but has no centroids slot
# (radius returned as NULL so .auto_pt_size() uses scale_constant unchanged).
.img_coords <- function(img_obj) {
  if (inherits(img_obj, c("FOV", "VisiumV2"))) {
    cen <- img_obj@boundaries[["centroids"]]
    list(coords = cen@coords, cells = cen@cells, radius = cen@radius)
  } else if (inherits(img_obj, "VisiumV1")) {
    cd <- img_obj@coordinates
    list(coords = as.matrix(cd[, c("imagerow", "imagecol")]),
         cells  = rownames(cd),
         radius = NULL)
  } else {
    stop("Unrecognized image class: ", class(img_obj))
  }
}

# Internal: pick a row count for a horizontal-direction legend that keeps a
# large level count from becoming one very wide (or very tall) strip - the
# failure mode that squeezed the actual panel into a sliver of a very wide,
# short PDF once a `group.by` had, say, 32 levels with legendnrow stuck at its
# old hard-coded default of 2 (16 columns). `budget` is the extent (inches)
# the legend's own size must respect: the panel grid's WIDTH when the legend
# sits bottom/top (so the legend doesn't force the page wider than the
# panels), or its HEIGHT when the legend sits left/right. Without a `budget`
# (a caller that has not computed the panel grid yet) this falls back to a
# roughly square legend grid instead of a fixed row count.
#
# The budget never drops below a floor (6 in wide for a bottom/top legend, 5 in
# tall for a left/right one). A figure with a single panel is only ~4 in wide, and
# a strict 4-in budget fits one column of entries, which turned a 20-level
# legend into one 8-in-tall column; a legend a little wider than the panel is
# much better than that.
.nk_auto_legend_rows <- function(n_lvls, entry_w, legend.side, budget) {
  if (is.null(budget) || !is.finite(budget) || budget <= 0)
    return(max(1L, ceiling(sqrt(n_lvls))))
  if (legend.side %in% c("bottom", "top")) {
    budget <- max(budget, 6)
    # fewest rows that still fit the width budget, but never more than 10 rows
    # (a 10-row legend is already ~4.5 in tall; long labels widen it instead)
    for (nr in seq_len(min(n_lvls, 10L))) {
      per_col <- ceiling(n_lvls / nr)
      if (per_col * entry_w + 1.0 <= budget) return(nr)
    }
    return(min(n_lvls, 10L))
  } else {
    budget <- max(budget, 5)
    best <- 1L
    for (nr in seq_len(n_lvls)) {         # most rows that still fit the height budget
      if (0.5 + nr * 0.4 > budget) break
      best <- nr
    }
    best
  }
}

# Number of columns for a legend drawn as a vertical stack: at most 12 entries
# per column, so a long legend wraps instead of becoming one very tall column.
.nk_vertical_ncol <- function(n_lvls, max_rows = 12L) max(1L, ceiling(n_lvls / max_rows))

# Internal: categorical legend panel size (width, height in inches).
# `legendnrow = "auto"` (the default everywhere this is called) picks the row
# count via .nk_auto_legend_rows(); an explicit number/vector element is still
# honored as-is for anyone who wants to force a specific wrap.
.cat_legend_dims <- function(n_lvls, display_labels, legend.direction, legendnrow,
                              legend.side = "bottom", budget = NULL) {
  max_lbl <- max(nchar(as.character(display_labels)), 1L)
  entry_w <- 0.45 + max_lbl * 0.075
  if (!identical(legend.direction, "horizontal"))
    return(c(w = .nk_vertical_ncol(n_lvls) * entry_w + 1.0,      # stacked, wrapped at 12 entries
             h = 0.5 + min(n_lvls, 12L) * 0.35))

  n_rows <- if (identical(legendnrow, "auto"))
    .nk_auto_legend_rows(n_lvls, entry_w, legend.side, budget)
  else
    min(as.integer(legendnrow), n_lvls)
  per_col <- ceiling(n_lvls / n_rows)
  c(w = per_col * entry_w + 1.0, h = 0.5 + n_rows * 0.4)
}

# Internal: ggarrange + legend panel; sets nk_pdf_dims attr in inches
.ggarrange_with_legend <- function(inner, lgd, legend.side,
                                    grid_h, grid_w, legend_h, legend_w) {
  if (legend.side %in% c("bottom", "top")) {
    parts <- if (legend.side == "bottom") list(inner, lgd) else list(lgd, inner)
    ht    <- if (legend.side == "bottom") c(grid_h, legend_h) else c(legend_h, grid_h)
    p <- ggpubr::ggarrange(plotlist = parts, nrow = 2L, ncol = 1L, heights = ht)
    attr(p, "nk_pdf_dims") <- c(max(grid_w, legend_w), grid_h + legend_h)
  } else {
    parts <- if (legend.side == "right") list(inner, lgd) else list(lgd, inner)
    ws    <- if (legend.side == "right") c(grid_w, legend_w) else c(legend_w, grid_w)
    p <- ggpubr::ggarrange(plotlist = parts, nrow = 1L, ncol = 2L, widths = ws)
    attr(p, "nk_pdf_dims") <- c(grid_w + legend_w, max(grid_h, legend_h))
  }
  p
}

# --------------------------------------------------------------------------- #
# PlotSpatialFeaturePlots                                                      #
# --------------------------------------------------------------------------- #

#' Batch spatial feature plots for genes and/or metadata columns
#'
#' Loops over `features` (gene names or numeric metadata columns) and
#' produces [Seurat::SpatialFeaturePlot()] panels for each image in the
#' object. A shared color scale (`min.cutoff` -> `max.cutoff`, by default 0 to the
#' feature maximum, or the full range for signed features) is applied across all images for the same feature. Panels are
#' arranged in a grid and a shared legend is attached.
#'
#' Values outside the color scale are never silently dropped: they are drawn in
#' separate lower / upper out-of-range colors, get their own legend keys, and a
#' message says how many were affected and how to change it. Signed features
#' (pathway scores, z-scores) are shown over their full range by default (`min.cutoff = "auto"`).
#'
#' Features are looked up in `assay` (default: the object's default assay), then
#' in numeric metadata, then in the other assays; a feature found only in
#' another assay is used and the switch is reported. In Visium HD objects
#' (one image per bin size), only the images that carry values for the feature
#' are drawn.
#'
#' Supports two layout modes:
#' \describe{
#'   \item{`"auto"`}{Automatic 1- or 2-row grid.}
#'   \item{`"metadata"`}{Groups images into rows based on a slide-level
#'     metadata variable (`row.by`). The variable must have a single
#'     unique value per image.}
#' }
#'
#' @param seurat_object A Seurat object with spatial images.
#' @param features Character vector of gene names or numeric metadata
#'   column names.
#' @param layout_method Character. `"auto"` (default) or `"metadata"`.
#' @param row.by Character or `NULL`. Slide-level metadata column for
#'   grouping images into rows (required when `layout_method = "metadata"`).
#' @param images_to_plot Character vector or `NULL`. Subset of image names
#'   to include. `NULL` uses all images.
#' @param remove_outliers Logical. Crop outlier cells before plotting.
#'   Default `FALSE`.
#' @param outlier_prob Numeric. Quantile to trim when `remove_outliers = TRUE`.
#'   Default `0.01`.
#' @param size_override Scalar or named numeric list. A plain number (e.g.
#'   \code{size_override = 1.5}) applies to all images; a named list applies
#'   per image. Overrides auto-sizing.
#' @param colors Character vector. Gradient colors from low to high.
#' @param calcptsizesc Numeric. Scaling constant for auto point-size
#'   calculation. Default \code{100}.
#' @param legend.side Character. Where to place the legend panel relative to
#'   the image grid: \code{"right"} (default), \code{"left"}, \code{"bottom"},
#'   or \code{"top"}.
#' @param legend.direction Character. Internal layout of legend entries:
#'   \code{"vertical"} (default, entries stacked) or \code{"horizontal"}
#'   (entries arranged in rows). Also controls colorbar orientation.
#' @param join_plots Logical. When `features` has more than one gene, combine
#'   all per-feature figures into a single page/PDF instead of one each.
#'   Default `FALSE`.
#' @param join_nrow,join_ncol Integer or `NULL`. Grid layout for `join_plots`.
#'   `NULL` auto-arranges into a near-square grid.
#' @param output_dir Character or `NULL`. Output directory for PDFs. Returns
#'   last plot when `NULL`.
#' @param object_name Character. Label appended to PDF filenames. Default `""`.
#' @param subset_name Character. Optional second label appended to PDF
#'   filenames after \code{object_name}. Default `""`.
#' @param file_name Character or \code{NULL}. Base name (no extension) for
#'   the saved PDF. \code{NULL} (default) auto-deduces from
#'   \code{object_name}, \code{subset_name}, \code{row.by}, and the feature
#'   name(s).
#' @param width,height Numeric or \code{NULL}. Override the auto-calculated
#'   PDF dimensions in inches. \code{NULL} (default) auto-sizes to fit the
#'   image grid and legend.
#' @param timestamp Logical. When \code{TRUE}, append a
#'   \code{_YYYYMMDD-HHMMSS} stamp to the saved file name so repeated runs are
#'   versioned instead of overwriting the previous PDF. Default \code{FALSE}.
#' @param assay Character or `NULL`. Assay to read gene values from; `NULL`
#'   uses the default assay.
#' @param min.cutoff,max.cutoff Lower / upper limits of the color scale, as in
#'   [Seurat::SpatialFeaturePlot()]: a number, `NA` (use the data minimum /
#'   maximum), or a quantile string such as `"q5"` / `"q95"`. May be one value,
#'   one per feature, or named by feature. Defaults: `"auto"` and `NA`. `"auto"` is 0 for
#'   non-negative features and the data minimum for signed ones (pathway scores,
#'   z-scores), so negative values are never clipped unless you set a limit.
#' @param low.oob.color,high.oob.color Colors for values below the lower / above
#'   the upper cutoff. `NULL` clamps them to the end colors of the gradient
#'   instead (Seurat's behavior). Defaults `"grey60"` and `"gold"`.
#' @param na.value Color for spots with no value. Default `"transparent"`.
#' @param image.alpha Numeric. Opacity of the tissue image (0-1). Default `0.5`.
#' @param alpha Numeric. Spot opacity, passed to [Seurat::SpatialFeaturePlot()].
#'   Default `1`.
#' @param ... Further arguments passed to [Seurat::SpatialFeaturePlot()] (for
#'   example `stroke` or `shape`); `crop` defaults to `TRUE`.
#'
#' @param autosave Logical or `NULL`. Whether to fall back to the output folder
#'   registered with [PrepObject()] when `output_dir` is not given. `NULL`
#'   (default) follows the object's `AutoSavePlots` setting; `TRUE` saves to
#'   the registered folder even if `AutoSavePlots` is off; `FALSE` never uses it.
#'   Has no effect when `output_dir` is supplied (an explicit folder is always
#'   used) and does not turn `output_dir = NULL` into a save.
#' @return Invisibly returns the last plot when `output_dir = NULL`. When
#'   `join_plots = TRUE`, invisibly returns the combined tiled figure.
#' @export
#'
#' @examples
#' # Not run: needs a spatial object with tissue images.
#' \dontrun{
#' PlotSpatialFeaturePlots(srt, features = c("GFAP", "MBP"), output_dir = "Figures")
#' }
PlotSpatialFeaturePlots <- function(seurat_object,
                                        features,
                                        layout_method  = "auto",
                                        row.by        = NULL,
                                        images_to_plot = NULL,
                                        remove_outliers = FALSE,
                                        outlier_prob   = 0.01,
                                        size_override  = NULL,
                                        colors         = c("#053061", "#2166AC",
                                                           "#D1E5F0", "#FDDBC7",
                                                           "#F4A582", "#D6604D",
                                                           "#B2182B", "#67001F"),na.value = "transparent",
                                        calcptsizesc   = 100,
                                        legend.side    = "right",
                                        legend.direction = "vertical",
                                        join_plots     = FALSE,
                                        join_nrow      = NULL,
                                        join_ncol      = NULL,
                                        output_dir     = NULL,
                                        object_name    = "",image.alpha = 0.5,alpha=1,
                                        subset_name    = "",
                                        file_name      = NULL,
                                        width          = NULL,
                                        height         = NULL,
                                        timestamp      = FALSE,
                                        assay          = NULL,
                                        min.cutoff     = "auto",
                                        max.cutoff     = NA,
                                        low.oob.color  = "grey60",
                                        high.oob.color = "gold",
                                        autosave = NULL,
                                        ...) {

  if (!layout_method %in% c("auto", "metadata"))
    stop("layout_method must be 'auto' or 'metadata'.")
  if (layout_method == "metadata" && is.null(row.by))
    stop("'row.by' must be specified for layout_method = 'metadata'.")

  # A chosen lower cutoff is deliberate; the default 0 floor silently excluding
  # negative scores is the case worth shouting about.
  min_is_default <- missing(min.cutoff)

  # Extra arguments go to Seurat::SpatialFeaturePlot(); refuse the ones this
  # function owns and say where the equivalent option lives.
  sfp_extra <- .nk_check_extra_args(list(...), c(
    features = "features", images = "images_to_plot", alpha = "alpha",
    image.alpha = "image.alpha", pt.size.factor = "size_override / calcptsizesc",
    min.cutoff = "min.cutoff", max.cutoff = "max.cutoff",
    slot = "assay (the color scale is built from the 'data' layer)",
    layer = "assay (the color scale is built from the 'data' layer)",
    combine = "PlotSpatialFeaturePlots always combines panels"),
    "PlotSpatialFeaturePlots")

  # Walk up to PrepObject-stored defaults only when the caller did not pass
  # output_dir at all. An explicit output_dir = NULL means "show, don't save."
  if (missing(output_dir))
    output_dir <- if (.nk_autosave(seurat_object, autosave))
      .nk_setting(seurat_object, "output_dir") else NULL
  if (!is.null(output_dir)) dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  object_name <- if (nchar(object_name) > 0) object_name else
    .nk_setting(seurat_object, "object_name") %||% ""

  .nk_warn_donor(seurat_object)
  all_imgs  <- Seurat::Images(seurat_object)
  img_names <- if (!is.null(images_to_plot)) {

    intersect(images_to_plot, all_imgs)
  } else all_imgs
  if (length(img_names) == 0) stop("No matching images found.")

  last_plot    <- NULL
  do_join      <- isTRUE(join_plots) && length(features) > 1L
  join_collect <- if (do_join) list() else NULL
  oor_notes    <- list()   # features with values outside the color scale
  src_map      <- list()   # feature -> "assay:<name>" | "metadata"

  for (i in seq_along(features)) {
    feat <- features[i]

    # Categorical metadata is drawn with the group palette; everything numeric
    # (a gene in the chosen / default assay, another assay, or a numeric metadata
    # column) goes through the shared resolver and gets a cutoff-aware scale.
    cat_meta <- feat %in% colnames(seurat_object@meta.data) &&
      !is.numeric(seurat_object@meta.data[[feat]]) &&
      !feat %in% rownames(seurat_object)
    feat_vals <- NULL; feat_src <- "metadata"
    if (cat_meta) {
      is_numeric_feat <- FALSE
    } else {
      feat_err  <- NULL
      feat_vals <- tryCatch(.nk_feature_values(seurat_object, feat, assay = assay,
                                               layer = "data"),
                            error = function(e) { feat_err <<- conditionMessage(e); NULL })
      if (is.null(feat_vals)) {
        warning("Feature '", feat, "' skipped: ", feat_err, call. = FALSE)
        next
      }
      feat_src        <- attr(feat_vals, "source")
      is_numeric_feat <- TRUE
    }
    src_map[[feat]] <- feat_src
    # SpatialFeaturePlot reads a feature from the DEFAULT assay, so a feature that
    # lives in another assay is plotted from a copy whose default is that assay.
    obj_f <- seurat_object
    if (!is.na(feat_src) && startsWith(feat_src, "assay:"))
      Seurat::DefaultAssay(obj_f) <- sub("^assay:", "", feat_src)

    rs <- NULL
    if (is_numeric_feat) {
      if (!any(is.finite(feat_vals)))
        stop("Feature '", feat, "' has no finite values.", call. = FALSE)
      rs <- .nk_resolve_cutoff_scale(
        feat_vals, feat, i, length(features), colors, min.cutoff, max.cutoff,
        min_is_default, low.oob.color, high.oob.color,
        aesthetic = "fill", na_val = na.value)
      if (!is.null(rs$note)) oor_notes[[feat]] <- rs$note
    }
    shared_scale <- if (!is.null(rs)) rs$scl$panel else NULL

    # Multi-bin objects (Visium HD) hold one image per bin size; a feature from
    # one bin size has no values on the other size's image, so only images that
    # carry values are drawn.
    img_use <- img_names
    if (!is.null(feat_vals)) {
      has_vals <- vapply(img_names, function(im) {
        cl <- .img_coords(seurat_object@images[[im]])$cells
        any(!is.na(feat_vals[cl]))
      }, logical(1))
      if (!any(has_vals))
        stop("No image holds values for '", feat, "'.", call. = FALSE)
      if (any(!has_vals)) {
        message("  ", feat, ": skipping image(s) with no values (",
                paste(img_names[!has_vals], collapse = ", "),
                ") - the feature comes from ", sub("^assay:", "assay ", feat_src), ".")
        img_use <- img_names[has_vals]
      }
    }

    plot_list <- list()

    for (img in img_use) {
      img_obj  <- seurat_object@images[[img]]
      ic       <- .img_coords(img_obj)
      coords   <- ic$coords
      cells    <- ic$cells

      if (layout_method == "metadata") {
        vals <- unique(as.character(seurat_object@meta.data[cells, row.by]))
        if (length(vals) > 1)
          stop("Image '", img, "': '", row.by, "' has multiple values. ",
               "row.by must be a slide-level variable.")
      }

      if (remove_outliers) {
        qX      <- stats::quantile(coords[, 1], c(outlier_prob, 1 - outlier_prob))
        qY      <- stats::quantile(coords[, 2], c(outlier_prob, 1 - outlier_prob))
        keep    <- coords[, 1] >= qX[1] & coords[, 1] <= qX[2] &
          coords[, 2] >= qY[1] & coords[, 2] <= qY[2]
        cells   <- cells[keep]
        coords  <- coords[keep, , drop = FALSE]
        plot_obj <- suppressMessages(subset(obj_f, cells = cells))
      } else {
        plot_obj <- obj_f
      }

      pt_size <- if (!is.null(size_override)) {
        if (length(size_override) == 1L && is.null(names(size_override))) as.numeric(size_override)
        else if (img %in% names(size_override)) size_override[[img]]
        else .auto_pt_size(coords, scale_constant = calcptsizesc, spot_radius = ic$radius)
      } else {
        .auto_pt_size(coords, scale_constant = calcptsizesc, spot_radius = ic$radius)
      }

      sfp_args <- c(
        list(plot_obj, features = feat, images = img, alpha = alpha,
             image.alpha = image.alpha, pt.size.factor = pt_size),
        sfp_extra[setdiff(names(sfp_extra), "crop")],
        list(crop = sfp_extra$crop %||% TRUE))
      p <- suppressMessages(do.call(Seurat::SpatialFeaturePlot, sfp_args)) +
        ggplot2::ggtitle(img) +
        ggplot2::theme(plot.title = ggplot2::element_text(
          hjust = 0.5, face = "bold", size = 14))

      if (!is.null(shared_scale)) p <- suppressMessages(p + shared_scale)
      plot_list[[img]] <- p
    }

    # Extract legend
    lgd_pos <- if (legend.side %in% c("bottom", "top")) "bottom" else "right"
    legend_guide <- if (is_numeric_feat) {
      ggplot2::guides(fill = ggplot2::guide_colorbar(
        title          = feat, title.position = "top",
        title.theme    = ggplot2::element_text(size = 12, face = "bold"),
        direction      = legend.direction
      ))
    } else {
      # Pick the row count from the SAME panel-grid budget the ".cat_legend_dims()"
      # PDF-size estimate uses further down (grid dims only need plot_list's
      # names/count, already final at this point) - keeps the rendered legend and
      # the saved PDF's size in agreement, and the fix for many feature levels
      # otherwise always wrapping at a fixed 3 rows regardless of level count.
      cat_n_rows <- if (layout_method == "metadata") {
        length(unique(vapply(names(plot_list), function(im) {
          cl <- .img_coords(seurat_object@images[[im]])$cells[1]
          as.character(seurat_object@meta.data[cl, row.by])
        }, character(1))))
      } else if (length(plot_list) <= 4) 1L else 2L
      cat_n_cols <- if (layout_method == "metadata") {
        max(table(vapply(names(plot_list), function(im) {
          cl <- .img_coords(seurat_object@images[[im]])$cells[1]
          as.character(seurat_object@meta.data[cl, row.by])
        }, character(1))))
      } else ceiling(length(plot_list) / cat_n_rows)
      cat_n_lvls <- length(unique(as.character(seurat_object@meta.data[[feat]])))
      entry_w    <- 0.45 + max(nchar(unique(as.character(seurat_object@meta.data[[feat]]))), 1L) * 0.075
      legendnrow <- .nk_auto_legend_rows(
        cat_n_lvls, entry_w, legend.side,
        budget = if (legend.side %in% c("bottom", "top")) (cat_n_cols * 4) + 2
                 else cat_n_rows * 5)
      ggplot2::guides(fill = ggplot2::guide_legend(
        title          = feat, title.position = "top",
        title.theme    = ggplot2::element_text(size = 12, face = "bold"),
        override.aes   = list(size = 5, alpha = 1),
        nrow           = if (legend.direction == "horizontal") legendnrow else NULL,
        ncol           = if (legend.direction == "vertical")   .nk_vertical_ncol(cat_n_lvls) else NULL
      ))
    }
    legend_src <- plot_list[[1]]
    if (!is.null(rs)) {
      # in-range colorbar (legend scale) plus keys for the out-of-range colors
      legend_src <- suppressMessages(legend_src + rs$scl$legend)
      oor_keys <- c(
        if (rs$scl$has_low)  stats::setNames(low.oob.color,
                               paste0("below ", format(rs$lo, digits = 3))),
        if (rs$scl$has_high) stats::setNames(high.oob.color,
                               paste0("above ", format(rs$hi, digits = 3))))
      if (length(oor_keys)) {
        key_df <- data.frame(x = 0, y = 0,
                             key = factor(names(oor_keys), levels = names(oor_keys)))
        legend_src <- legend_src +
          ggplot2::geom_point(
            data = key_df, mapping = ggplot2::aes(x = .data$x, y = .data$y, color = .data$key),
            inherit.aes = FALSE, shape = 15, size = 3) +
          ggplot2::scale_color_manual(values = oor_keys, name = NULL) +
          ggplot2::guides(color = ggplot2::guide_legend(order = 2))
      }
    }
    PlotLegend <- .nk_get_legend(
      legend_src + legend_guide +
        ggplot2::theme(legend.position = lgd_pos,
                       legend.direction = legend.direction)
    )

    plot_list <- lapply(plot_list, function(pp)
      pp + ggplot2::theme_void() + Seurat::NoLegend() +
        ggplot2::theme(plot.title = ggplot2::element_text(
          hjust = 0.5, face = "bold", size = 14)))

    # Assemble grid
    if (layout_method == "metadata") {
      row_plot_lists <- list()
      for (img in names(plot_list)) {
        first_cell <- .img_coords(seurat_object@images[[img]])$cells[1]
        r_val      <- as.character(seurat_object@meta.data[first_cell, row.by])
        row_plot_lists[[r_val]] <- c(row_plot_lists[[r_val]],
                                     list(plot_list[[img]]))
      }
      max_row_len <- max(lengths(row_plot_lists))
      list_of_rows <- list()
      valid_rows   <- 0
      for (r in names(row_plot_lists)) {
        rp <- row_plot_lists[[r]]
        if (length(rp) == 0) next
        valid_rows <- valid_rows + 1
        while (length(rp) < max_row_len)
          rp[[length(rp) + 1]] <- ggplot2::ggplot() + ggplot2::theme_void()
        single_row <- ggpubr::ggarrange(plotlist = rp, nrow = 1, ncol = max_row_len)
        list_of_rows[[length(list_of_rows) + 1]] <- ggpubr::annotate_figure(
          single_row,
          left = ggpubr::text_grob(r, rot = 90, face = "bold", size = 16)
        )
      }
      n_rows    <- valid_rows
      n_cols    <- max_row_len
      inner_grid <- ggpubr::ggarrange(plotlist = list_of_rows, nrow = n_rows, ncol = 1)
    } else {
      n_plots   <- length(plot_list)
      n_rows    <- if (n_plots <= 4) 1L else 2L
      n_cols    <- ceiling(n_plots / n_rows)
      inner_grid <- ggpubr::ggarrange(plotlist = plot_list, nrow = n_rows, ncol = n_cols)
    }

    grid_h_in  <- n_rows * 5
    grid_w_in  <- (n_cols * 4) + 2
    if (is_numeric_feat) {
      if (legend.direction == "vertical") {
        legend_w <- 1.5; legend_h <- min(grid_h_in * 0.7, 5.0)
      } else {
        legend_w <- max(n_cols * 2.5, 5.0); legend_h <- 1.2
      }
    } else {
      n_lvls   <- length(unique(as.character(seurat_object@meta.data[[feat]])))
      ld       <- .cat_legend_dims(n_lvls, unique(as.character(seurat_object@meta.data[[feat]])),
                                    legend.direction, legendnrow = "auto",
                                    legend.side = legend.side,
                                    budget = if (legend.side %in% c("bottom", "top")) grid_w_in
                                             else grid_h_in)
      legend_w <- ld[["w"]]; legend_h <- ld[["h"]]
    }

    CustomPlot <- .ggarrange_with_legend(inner_grid, PlotLegend, legend.side,
                                          grid_h_in, grid_w_in, legend_h, legend_w)
    pdf_h <- attr(CustomPlot, "nk_pdf_dims")[2]
    pdf_w <- attr(CustomPlot, "nk_pdf_dims")[1]

    if (do_join) {
      # join_plots: defer saving/printing until every feature's panel is built.
      # NOTE: width/height (if the user passed them) apply to the COMBINED
      # figure below, not each panel here - so nk_pdf_dims stays the natural,
      # un-overridden per-panel size for the join-tiling math to use.
      attr(CustomPlot, "nk_pdf_dims") <- c(pdf_w, pdf_h)
      join_collect[[feat]] <- CustomPlot
    } else if (!is.null(output_dir)) {
      fbase <- .nk_resolve_pdf_name(
        file_name, c(object_name, subset_name, row.by, feat, "SpatialFeatureMap"),
        timestamp
      )
      fname <- file.path(output_dir, paste0(fbase, ".pdf"))
      pdf_w <- width  %||% pdf_w
      pdf_h <- height %||% pdf_h
      grDevices::pdf(fname, width = pdf_w, height = pdf_h)
      print(CustomPlot)
      grDevices::dev.off()
      sp_ctx <- .nk_legend_context(seurat_object)
      sp_unit <- sp_ctx$unit   # "spots" / "bins" per assay_type
      .write_legend_sidecar(fname, paste0(
        "Spatial transcriptomics map of ", sp_ctx$n_obs, " ", sp_unit,
        if (!is.null(sp_ctx$n_donors))
          paste0(" from ", format(sp_ctx$n_donors, big.mark = ","), " tissue sections")
        else paste0(" across ", length(img_use), " tissue section(s)"),
        if (nchar(sp_ctx$obj_name) > 0) paste0(" [", sp_ctx$obj_name, "]") else "",
        ", showing ",
        (function(d) if (is.null(d)) "values" else paste0(d, " expression"))(
          .nk_value_descriptor(feat_src, "data")),
        " of ", feat, ". ",
        "Each ", sub("s$", "", sp_unit), " is colored on a continuous scale from low (dark blue) ",
        "to high (dark red).", .nk_cutoff_sentence(rs, low.oob.color, high.oob.color, sp_unit),
        if (remove_outliers) paste0(
          " Outlier ", sp_unit, " above the ", round((1 - outlier_prob) * 100),
          "th percentile are excluded from the color scale to highlight ",
          "the main expression range.") else ""
      ))
    } else {
      print(CustomPlot)
      last_plot <- CustomPlot
    }
    message(sprintf("Spatial feature map: %s (%d of %d) - %dx%d",
                    feat, i, length(features), n_rows, n_cols))
  }

  # -- join_plots: tile every per-feature plot into one figure ---------------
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

    .nk_oor_message(oor_notes, low.oob.color, high.oob.color,
                    caller = "PlotSpatialFeaturePlots",
                    unit = .nk_unit_label(seurat_object))
    if (!is.null(output_dir)) {
      fbase <- .nk_resolve_pdf_name(
        file_name,
        c(object_name, subset_name, row.by, paste(features, collapse = "-"),
          "SpatialFeatureMaps"),
        timestamp
      )
      fname <- file.path(output_dir, paste0(fbase, ".pdf"))
      grDevices::pdf(fname, width = pdf_w, height = pdf_h)
      print(combined)
      grDevices::dev.off()
      spj_ctx <- .nk_legend_context(seurat_object)
      spj_unit <- spj_ctx$unit
      .write_legend_sidecar(fname, paste0(
        "Spatial transcriptomics maps of ", spj_ctx$n_obs, " ", spj_unit,
        if (!is.null(spj_ctx$n_donors))
          paste0(" from ", format(spj_ctx$n_donors, big.mark = ","), " tissue sections")
        else paste0(" across ", length(img_names), " tissue section(s)"),
        if (nchar(spj_ctx$obj_name) > 0) paste0(" [", spj_ctx$obj_name, "]") else "",
        ", showing ",
        paste(unique(vapply(features, function(f) {
          d <- .nk_value_descriptor(src_map[[f]], "data")
          if (is.null(d)) "numeric values" else paste0(d, " expression")
        }, character(1))), collapse = " / "), " of ",
        paste(features, collapse = ", "),
        ", arranged in a ", nrow_j, " x ", ncol_j, " grid. ",
        "Each panel uses its own continuous color scale (dark blue = low, ",
        "dark red = high) capped at that feature's maximum value."
      ))
      return(invisible(combined))
    }

    print(combined)
    return(invisible(combined))
  }

  .nk_oor_message(oor_notes, low.oob.color, high.oob.color,
                  caller = "PlotSpatialFeaturePlots",
                  unit = .nk_unit_label(seurat_object))
  invisible(last_plot)
}

# --------------------------------------------------------------------------- #
# PlotSpatialDimPlots                                                          #
# --------------------------------------------------------------------------- #

#' Batch spatial dimensionality-reduction (cell-type) plots
#'
#' Produces [Seurat::SpatialDimPlot()] panels for each image in the object,
#' one figure per metadata variable in \code{group_by_vars}. Supports the same
#' \code{"auto"} / \code{"metadata"} layout modes as
#' [PlotSpatialFeaturePlots()]. When multiple variables are supplied,
#' \code{join_plots = TRUE} tiles them into a single page.
#'
#' @param seurat_object A Seurat object with spatial images.
#' @param group_by_vars Character vector. Metadata columns to plot.
#' @param layout_method Character. \code{"auto"} or \code{"metadata"}.
#'   Default \code{"auto"}.
#' @param row.by Character or \code{NULL}. Slide-level metadata column for row
#'   grouping (required for \code{"metadata"} layout).
#' @param images_to_plot Character vector or \code{NULL}. Images to include.
#' @param remove_outliers Logical. Trim outlier cells. Default \code{FALSE}.
#' @param outlier_prob Numeric. Quantile trim level. Default \code{0.01}.
#' @param size_override Scalar or named numeric list. A plain number applies
#'   to all images; a named list applies per image.
#' @param colors Named character vector. Colors for each group level.
#'   \code{NULL} auto-resolves from PrepObject or \code{Nour_pal}.
#'   Supersedes the deprecated \code{cluster_colors}.
#' @param number_labels Logical. Prefix each legend label with a zero-padded
#'   index (e.g., "01. CellType"). Default \code{FALSE}.
#' @param show_counts Logical. Append the number of spots / bins in each group to
#'   its legend entry, e.g. \code{Tumor (12,345)}, counted over the plotted
#'   images. Default \code{FALSE}.
#' @param legendnrow Integer, vector, or \code{"auto"} (default). Number of rows
#'   the categorical legend wraps into; PDF dimensions scale automatically to
#'   fit. \code{"auto"} picks the fewest rows that keep the legend from
#'   forcing the page wider (for \code{legend.side = "bottom"}/\code{"top"})
#'   or taller (for \code{"left"}/\code{"right"}) than the panel grid itself -
#'   important once \code{group.by} has many levels, where a small fixed row
#'   count used to squeeze the panels into a sliver of a very wide, short PDF.
#'   When \code{group_by_vars} has multiple variables, pass a vector aligned
#'   positionally (e.g. \code{c(3, 1)}) or named by variable (e.g.
#'   \code{c(seurat_clusters = 3, Diagnosis = 1)}) to set a different row
#'   count per variable; a single value (including \code{"auto"}) applies to all.
#' @param legend.side Character. Where to place the legend panel: \code{"bottom"}
#'   (default), \code{"top"}, \code{"left"}, or \code{"right"}.
#' @param legend.direction Character. Internal layout of legend entries:
#'   \code{"horizontal"} (default, entries in rows) or \code{"vertical"}
#'   (entries stacked in one column).
#' @param join_plots Logical. When \code{group_by_vars} has more than one
#'   variable, combine all per-variable figures into a single page instead of
#'   one page each. Default \code{FALSE}.
#' @param join_nrow,join_ncol Integer or \code{NULL}. Grid layout for
#'   \code{join_plots}. \code{NULL} auto-arranges into a near-square grid.
#' @param output_dir Character or \code{NULL}. PDF output directory. When
#'   \code{NULL} the plot is printed to the active device and returned
#'   invisibly.
#' @param rowannsize Numeric. Font size for the row-group annotation label.
#'   Default \code{16}.
#' @param imgalpha Numeric. Tissue image transparency. Default \code{1}.
#' @param alpha Numeric. Spot transparency. Default \code{1}.
#' @param uniform_size Logical. Use the median point size across all images.
#'   Default \code{FALSE}.
#' @param calcptsizesc Numeric. Scaling constant for automatic point-size
#'   calculation; larger values yield larger spots. Radius-aware, so the same
#'   value works across Visium and Visium HD. Default \code{100}.
#' @param object_name Character. Label appended to PDF filenames. Default
#'   \code{""}.
#' @param group.by Character vector. Preferred alias for \code{group_by_vars}.
#' @param cluster_colors Named character vector. Deprecated alias for
#'   \code{colors}.
#' @param subset_name Character. Optional second label appended to PDF
#'   filenames after \code{object_name}. Default \code{""}.
#' @param file_name Character or \code{NULL}. Base name (no extension) for
#'   the saved PDF. \code{NULL} (default) auto-deduces from
#'   \code{object_name}, \code{subset_name}, \code{row.by}, and the grouping
#'   variable(s).
#' @param width,height Numeric or \code{NULL}. Override the auto-calculated
#'   PDF dimensions in inches. \code{NULL} (default) auto-sizes to fit the
#'   image grid and legend.
#' @param timestamp Logical. When \code{TRUE}, append a
#'   \code{_YYYYMMDD-HHMMSS} stamp to the saved file name so repeated runs are
#'   versioned instead of overwriting the previous PDF. Default \code{FALSE}.
#'
#' @param autosave Logical or `NULL`. Whether to fall back to the output folder
#'   registered with [PrepObject()] when `output_dir` is not given. `NULL`
#'   (default) follows the object's `AutoSavePlots` setting; `TRUE` saves to
#'   the registered folder even if `AutoSavePlots` is off; `FALSE` never uses it.
#'   Has no effect when `output_dir` is supplied (an explicit folder is always
#'   used) and does not turn `output_dir = NULL` into a save.
#' @return Invisibly returns the plot, or a named list of plots when
#'   \code{join_plots = FALSE} and multiple variables are supplied.
#' @export
#'
#' @examples
#' # Not run: needs a spatial object with tissue images.
#' \dontrun{
#' PlotSpatialDimPlots(srt, group.by = "seurat_clusters", output_dir = "Figures")
#' }
PlotSpatialDimPlots <- function(seurat_object,
                                    group_by_vars   = NULL,
                                    layout_method   = "auto",
                                    row.by          = NULL,
                                    images_to_plot  = NULL,
                                    remove_outliers = FALSE,
                                    outlier_prob    = 0.01,
                                    size_override   = NULL,
                                    uniform_size    = FALSE,
                                    calcptsizesc    = 100,
                                    colors          = NULL,
                                    number_labels   = FALSE,
                                    legendnrow      = "auto",
                                    legend.side     = "bottom",
                                    legend.direction = "horizontal",
                                    join_plots      = FALSE,
                                    join_nrow       = NULL,
                                    join_ncol       = NULL,
                                    output_dir      = NULL,
                                    rowannsize      = 16,
                                    imgalpha        = 1,
                                    alpha           = 1,
                                    object_name     = "",
                                    group.by        = NULL,
                                    cluster_colors  = NULL,
                                    subset_name     = "",
                                    file_name       = NULL,
                                    width           = NULL,
                                    height          = NULL,
                                    timestamp       = FALSE,
                                    show_counts     = FALSE,
                                    autosave = NULL) {

  if (is.null(group_by_vars) && !is.null(group.by)) group_by_vars <- group.by
  if (!is.null(cluster_colors) && is.null(colors)) colors <- cluster_colors
  if (is.null(group_by_vars)) group_by_vars <- "seurat_clusters"

  if (!layout_method %in% c("auto", "metadata"))
    stop("layout_method must be 'auto' or 'metadata'.")
  if (layout_method == "metadata" && is.null(row.by))
    stop("'row.by' must be specified for layout_method = 'metadata'.")

  # Walk up to PrepObject-stored defaults only when the caller omitted it
  # entirely. NA_character_ is a sentinel from join recursion meaning "no
  # save"; explicit NULL means "show, don't save."
  if (identical(output_dir, NA_character_)) {
    output_dir <- NULL
  } else if (missing(output_dir)) {
    output_dir <- if (.nk_autosave(seurat_object, autosave))
      .nk_setting(seurat_object, "output_dir") else NULL
  }
  if (!is.null(output_dir)) dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  object_name <- if (nchar(object_name) > 0) object_name else
    .nk_setting(seurat_object, "object_name") %||% ""
  .nk_warn_donor(seurat_object)

  all_imgs  <- Seurat::Images(seurat_object)
  img_names <- if (!is.null(images_to_plot)) intersect(images_to_plot, all_imgs) else all_imgs
  if (length(img_names) == 0) stop("No matching images found.")

  # -- Multiple group.by: recurse once per variable ---------------------------
  if (length(group_by_vars) > 1L) {
    sub_dir <- if (isTRUE(join_plots)) NA_character_ else output_dir

    plots <- lapply(seq_along(group_by_vars), function(i) {
      gb <- group_by_vars[i]
      # legendnrow may be a single number (applies to all), a vector aligned
      # positionally with group_by_vars, or a vector named by variable
      gb_legendnrow <- if (!is.null(names(legendnrow)) && gb %in% names(legendnrow)) {
        legendnrow[[gb]]
      } else {
        legendnrow[[((i - 1) %% length(legendnrow)) + 1]]
      }
      PlotSpatialDimPlots(
        seurat_object   = seurat_object,
        group_by_vars   = gb,
        layout_method   = layout_method,
        row.by          = row.by,
        images_to_plot  = images_to_plot,
        remove_outliers = remove_outliers,
        outlier_prob    = outlier_prob,
        size_override   = size_override,
        uniform_size    = uniform_size,
        colors          = colors,
        number_labels    = number_labels,
        show_counts      = show_counts,
        legendnrow       = gb_legendnrow,
        legend.side      = legend.side,
        legend.direction = legend.direction,
        output_dir       = sub_dir,
        rowannsize       = rowannsize,
        imgalpha        = imgalpha,
        alpha           = alpha,
        object_name     = object_name
      )
    })
    names(plots) <- group_by_vars

    if (!isTRUE(join_plots)) return(invisible(plots))

    # -- Join: tile every per-variable plot into one figure -------------------
    n <- length(plots)
    if (is.null(join_ncol) && is.null(join_nrow)) {
      ncol_j <- ceiling(sqrt(n)); nrow_j <- ceiling(n / ncol_j)
    } else if (is.null(join_ncol)) {
      nrow_j <- join_nrow; ncol_j <- ceiling(n / nrow_j)
    } else {
      ncol_j <- join_ncol; nrow_j <- ceiling(n / ncol_j)
    }

    combined <- patchwork::wrap_plots(
      lapply(plots, function(p) patchwork::wrap_elements(full = p)),
      nrow = nrow_j, ncol = ncol_j
    )

    if (!is.null(output_dir)) {
      one_dim <- attr(plots[[1]], "nk_pdf_dims") %||% c(12, 8)
      pdf_w   <- width  %||% (ncol_j * one_dim[1])
      pdf_h   <- height %||% (nrow_j * one_dim[2])
      fbase   <- .nk_resolve_pdf_name(
        file_name,
        c(object_name, subset_name, row.by, paste(group_by_vars, collapse = "-"),
          "SpatialDimMaps"),
        timestamp
      )
      fname   <- file.path(output_dir, paste0(fbase, ".pdf"))
      grDevices::pdf(fname, width = pdf_w, height = pdf_h)
      print(combined)
      grDevices::dev.off()
      sdj_ctx <- .nk_legend_context(seurat_object)
      sdj_unit <- sdj_ctx$unit
      .write_legend_sidecar(fname, paste0(
        "Spatial transcriptomics maps of ", sdj_ctx$n_obs, " ", sdj_unit,
        if (!is.null(sdj_ctx$n_donors))
          paste0(" from ", format(sdj_ctx$n_donors, big.mark = ","), " tissue sections")
        else paste0(" across ", length(img_names), " tissue section(s)"),
        if (nchar(sdj_ctx$obj_name) > 0) paste0(" [", sdj_ctx$obj_name, "]") else "",
        ", color-coded by ", paste(group_by_vars, collapse = " and "),
        ", arranged in a ", nrow_j, " x ", ncol_j, " grid. ",
        "Each column corresponds to one metadata variable; each row to one tissue section."
      ))
      return(invisible(combined))
    }

    print(combined)
    return(invisible(combined))
  }

  # -- Single variable --------------------------------------------------------
  grp <- group_by_vars

    # -- Resolve colors once per variable ----------------------------------
    grp_colors <- colors %||% .nk_colors(seurat_object, grp)

    # Determine all levels (for factor-setting and legend)
    all_lvls <- if (!is.null(grp_colors)) {
      names(grp_colors)
    } else {
      sort(unique(as.character(seurat_object@meta.data[[grp]])))
    }

    # -- Pre-compute point sizes (optionally uniform across images) ---------
    raw_sizes <- vapply(img_names, function(img) {
      if (!is.null(size_override)) {
        if (length(size_override) == 1L && is.null(names(size_override))) {
          as.numeric(size_override)                    # scalar: apply to all
        } else if (img %in% names(size_override)) {
          size_override[[img]]                         # named: per-image
        } else {
          ic2 <- .img_coords(seurat_object@images[[img]])
          .auto_pt_size(ic2$coords, scale_constant = calcptsizesc, spot_radius = ic2$radius)
        }
      } else {
        ic2 <- .img_coords(seurat_object@images[[img]])
        .auto_pt_size(ic2$coords, scale_constant = calcptsizesc, spot_radius = ic2$radius)
      }
    }, numeric(1))
    if (uniform_size) raw_sizes[] <- stats::median(raw_sizes)
    names(raw_sizes) <- img_names

    # -- Build legend from the full color vector (not from a subset plot) ---
    # This guarantees every level appears in the legend regardless of which
    # cell types happen to be present in the first image.
    lgd_colors <- if (!is.null(grp_colors)) grp_colors else
      stats::setNames(
        Nour_pal(if (length(all_lvls) <= 8) "all" else "spectrum")(length(all_lvls)),
        all_lvls
      )
    # number_labels: show "01. Level", "02. Level" in the legend
    display_lvls <- if (number_labels) {
      stats::setNames(
        paste0(sprintf("%02d", seq_along(all_lvls)), ". ", all_lvls),
        all_lvls
      )
    } else {
      stats::setNames(all_lvls, all_lvls)
    }
    # show_counts: "Level (n)", counted over the cells of the plotted images
    if (isTRUE(show_counts)) {
      plotted <- unique(unlist(lapply(img_names, function(im)
        .img_coords(seurat_object@images[[im]])$cells)))
      display_lvls <- .nk_count_labels(
        display_lvls, seurat_object@meta.data[plotted, grp])
    }
    # Resolve "auto" against the panel grid before lgd_plot's guide_legend(nrow =)
    # (just below) needs a concrete number - same budget .cat_legend_dims()
    # reuses for the final PDF sizing further down. This is the fix for many
    # `group.by` levels otherwise forcing a very wide, short saved PDF (a
    # small fixed row count regardless of level count squeezed the actual
    # spatial panels into a sliver of the page).
    if (identical(legendnrow, "auto")) {
      if (layout_method == "metadata") {
        row_of   <- vapply(img_names, function(im) {
          cl <- .img_coords(seurat_object@images[[im]])$cells[1]
          as.character(seurat_object@meta.data[cl, row.by])
        }, character(1))
        n_rows_g <- length(unique(row_of))
        n_cols_g <- max(table(row_of))
      } else {
        n_rows_g <- if (length(img_names) <= 4) 1L else 2L
        n_cols_g <- ceiling(length(img_names) / n_rows_g)
      }
      grid_h_g   <- n_rows_g * 4
      grid_w_g   <- max(n_cols_g * 4, 12)
      entry_w    <- 0.45 + max(nchar(as.character(display_lvls)), 1L) * 0.075
      legendnrow <- .nk_auto_legend_rows(
        length(all_lvls), entry_w, legend.side,
        budget = if (legend.side %in% c("bottom", "top")) grid_w_g else grid_h_g)
    }

    lgd_dat <- data.frame(
      x     = 1L,
      y     = seq_along(all_lvls),
      label = factor(display_lvls[all_lvls], levels = display_lvls)
    )
    # Map display labels to original colors (colors are keyed by original names)
    lgd_colors_display <- stats::setNames(lgd_colors, display_lvls[names(lgd_colors)])

    lgd_extract_pos <- if (legend.side %in% c("bottom", "top")) "bottom" else "right"
    lgd_plot <- ggplot2::ggplot(lgd_dat,
        ggplot2::aes(x = x, y = y, fill = label)) +
      ggplot2::geom_point(shape = 21, size = 5) +
      ggplot2::scale_fill_manual(values = lgd_colors_display) +
      ggplot2::guides(fill = ggplot2::guide_legend(
        title          = grp,
        override.aes   = list(size = 5, alpha = 1),
        title.theme    = ggplot2::element_text(size = 15, face = "bold"),
        title.position = "top",
        label.theme    = ggplot2::element_text(size = 15),
        nrow           = if (legend.direction == "horizontal") legendnrow else NULL,
        ncol           = if (legend.direction == "vertical")   .nk_vertical_ncol(length(all_lvls)) else NULL
      )) +
      ggplot2::theme_void() +
      ggplot2::theme(legend.position  = lgd_extract_pos,
                     legend.direction = legend.direction)
    PlotLegend <- .nk_get_legend(lgd_plot)

    plot_list <- list()

    for (img in img_names) {
      img_obj <- seurat_object@images[[img]]
      ic      <- .img_coords(img_obj)
      coords  <- ic$coords
      cells   <- ic$cells

      if (layout_method == "metadata") {
        vals <- unique(as.character(seurat_object@meta.data[cells, row.by]))
        if (length(vals) > 1)
          stop("Image '", img, "': row.by has multiple values.")
      }

      if (remove_outliers) {
        qX     <- stats::quantile(coords[, 1], c(outlier_prob, 1 - outlier_prob))
        qY     <- stats::quantile(coords[, 2], c(outlier_prob, 1 - outlier_prob))
        keep   <- coords[, 1] >= qX[1] & coords[, 1] <= qX[2] &
          coords[, 2] >= qY[1] & coords[, 2] <= qY[2]
        cells  <- cells[keep]
        plot_obj <- subset(seurat_object, cells = cells)
      } else {
        plot_obj <- seurat_object
      }

      # Ensure all factor levels are present in the (possibly subsetted) object
      # so SpatialDimPlot's internal scale covers all categories
      plot_obj@meta.data[[grp]] <- factor(
        as.character(plot_obj@meta.data[[grp]]),
        levels = all_lvls
      )

      pt_size <- raw_sizes[[img]]

      # Pass colors via `cols` to avoid "scale already present" warnings
      p_args <- list(
        object         = plot_obj,
        group.by       = grp,
        images         = img,
        image.alpha    = imgalpha,
        pt.size.factor = pt_size,
        crop           = TRUE,
        alpha          = alpha
      )
      if (!is.null(grp_colors)) p_args[["cols"]] <- grp_colors
      p <- do.call(Seurat::SpatialDimPlot, p_args) +
        ggplot2::ggtitle(img) +
        ggplot2::theme(plot.title = ggplot2::element_text(
          hjust = 0.5, face = "bold", size = 14))

      plot_list[[img]] <- p
    }

    plot_list <- lapply(plot_list, function(pp)
      pp + ggplot2::theme_void() + Seurat::NoLegend() +
        ggplot2::theme(plot.title = ggplot2::element_text(
          hjust = 0.5, face = "bold", size = 14)))

    if (layout_method == "metadata") {
      row_plot_lists <- list()
      for (img in names(plot_list)) {
        first_cell <- .img_coords(seurat_object@images[[img]])$cells[1]
        r_val      <- as.character(seurat_object@meta.data[first_cell, row.by])
        row_plot_lists[[r_val]] <- c(row_plot_lists[[r_val]], list(plot_list[[img]]))
      }
      max_row_len  <- max(lengths(row_plot_lists))
      list_of_rows <- list()
      valid_rows   <- 0
      for (r in names(row_plot_lists)) {
        rp <- row_plot_lists[[r]]
        if (length(rp) == 0) next
        valid_rows <- valid_rows + 1
        while (length(rp) < max_row_len)
          rp[[length(rp) + 1]] <- ggplot2::ggplot() + ggplot2::theme_void()
        single_row <- ggpubr::ggarrange(plotlist = rp, nrow = 1, ncol = max_row_len)
        list_of_rows[[length(list_of_rows) + 1]] <- ggpubr::annotate_figure(
          single_row,
          left = ggpubr::text_grob(r, rot = 90, face = "bold", size = rowannsize)
        )
      }
      n_rows    <- valid_rows
      n_cols    <- max_row_len
      inner_grid <- ggpubr::ggarrange(plotlist = list_of_rows, nrow = n_rows, ncol = 1)
    } else {
      n_plots   <- length(plot_list)
      n_rows    <- if (n_plots <= 4) 1L else 2L
      n_cols    <- ceiling(n_plots / n_rows)
      inner_grid <- ggpubr::ggarrange(plotlist = plot_list, nrow = n_rows, ncol = n_cols)
    }

    # -- Legend and grid dimensions ---------------------------------------------
    grid_h_in   <- n_rows * 4
    grid_w_in   <- max(n_cols * 4, 12)
    ld          <- .cat_legend_dims(length(all_lvls), display_lvls, legend.direction, legendnrow,
                                    legend.side = legend.side,
                                    budget = if (legend.side %in% c("bottom", "top")) grid_w_in
                                             else grid_h_in)
    legend_w_in <- ld[["w"]]
    legend_h_in <- ld[["h"]]

    CustomPlot <- .ggarrange_with_legend(inner_grid, PlotLegend, legend.side,
                                          grid_h_in, grid_w_in, legend_h_in, legend_w_in)

  pdf_w <- width  %||% attr(CustomPlot, "nk_pdf_dims")[1]
  pdf_h <- height %||% attr(CustomPlot, "nk_pdf_dims")[2]

  if (!is.null(output_dir)) {
    fbase <- .nk_resolve_pdf_name(
      file_name, c(object_name, subset_name, row.by, grp, "SpatialDimMap"), timestamp
    )
    fname <- file.path(output_dir, paste0(fbase, ".pdf"))
    grDevices::pdf(fname, width = pdf_w, height = pdf_h)
    print(CustomPlot)
    grDevices::dev.off()
    sd_ctx <- .nk_legend_context(seurat_object)
    sd_unit <- sd_ctx$unit
    .write_legend_sidecar(fname, paste0(
      "Spatial transcriptomics map of ", sd_ctx$n_obs, " ", sd_unit,
      if (!is.null(sd_ctx$n_donors))
        paste0(" from ", format(sd_ctx$n_donors, big.mark = ","), " tissue sections")
      else paste0(" across ", length(img_names), " tissue section(s)"),
      if (nchar(sd_ctx$obj_name) > 0) paste0(" [", sd_ctx$obj_name, "]") else "",
      ", color-coded by ", grp, ". ",
      "Each ", sd_unit, " is colored by its assigned ", grp, " identity, enabling ",
      "direct comparison of transcriptional boundaries with tissue anatomy. ",
      "The shared color legend is displayed ",
      if (legend.side %in% c("bottom", "top")) legend.side else "to the right",
      " of the section grid."
    ))
    message(sprintf("Spatial DimMap: %s - %dx%d", grp, n_rows, n_cols))
    return(invisible(CustomPlot))
  }

  message(sprintf("Spatial DimMap: %s - %dx%d", grp, n_rows, n_cols))
  print(CustomPlot)
  invisible(CustomPlot)
}

# --------------------------------------------------------------------------- #
# PlotMasterMaps                                                               #
# --------------------------------------------------------------------------- #

#' 4-column master gene map: UMAP clusters + UMAP expression + Spatial clusters + Spatial expression
#'
#' For each gene, generates one PDF with one row per spatial image, and four
#' columns: UMAP colored by clusters, UMAP colored by gene expression, spatial
#' plot colored by clusters, and spatial plot colored by gene expression. A
#' single pair of legends (categorical + continuous) is attached to the right.
#'
#' Accepts a vector for \code{group.by}: one PDF set is produced per variable.
#'
#' @param seurat_object A Seurat object with both \code{"umap"} reduction and
#'   spatial images.
#' @param features Character vector of gene names (or numeric metadata columns).
#' @param imgalpha Numeric. Tissue image transparency. Default \code{1}.
#' @param alpha Numeric. Spot transparency. Default \code{1}.
#' @param group.by Character (or vector). Metadata column(s) for cluster
#'   coloring. Default \code{"seurat_clusters"}. When a vector is supplied,
#'   the function recurses and produces one PDF set per variable.
#' @param images_to_plot Character vector or \code{NULL}. Images to include.
#' @param remove_outliers Logical. Default \code{FALSE}.
#' @param outlier_prob Numeric. Default \code{0.01}.
#' @param size_override Scalar or named numeric list. A plain number applies
#'   to all images; a named list applies per image.
#' @param calcptsizesc Numeric. Scaling constant for automatic point-size
#'   calculation; larger values yield larger spots. Radius-aware, so the same
#'   value works across Visium and Visium HD. Default \code{100}.
#' @param colors Named character vector. Colors for \code{group.by} levels.
#'   \code{NULL} auto-resolves from PrepObject or \code{Nour_pal}.
#' @param gene_colors Character vector. Gradient for gene expression.
#' @param legend.side Character. Where to place the paired legends: \code{"right"}
#'   (default, stacked vertically) or \code{"bottom"} (side by side).
#' @param legend.direction Character. Internal layout of the categorical
#'   cluster legend: \code{"vertical"} (default) or \code{"horizontal"}.
#' @param output_dir Character or \code{NULL}. Output directory for PDFs.
#'   When \code{NULL} the plot is printed to the active device and returned
#'   invisibly. Walk-up from PrepObject applies when omitted entirely.
#' @param object_name Character. Label for PDF filenames. Default \code{""}.
#' @param subset_name Character. Optional second label appended to PDF
#'   filenames after \code{object_name}. Default \code{""}.
#' @param file_name Character or \code{NULL}. Base name (no extension) for
#'   the saved PDF. \code{NULL} (default) auto-deduces from
#'   \code{object_name}, \code{subset_name}, the gene, and \code{group.by}.
#' @param width,height Numeric or \code{NULL}. Override the auto-calculated
#'   PDF dimensions in inches. \code{NULL} (default) auto-sizes to fit the
#'   row grid and legend.
#' @param value.label Character. Word used in the panel titles \code{"UMAP: <label>"}
#'   and \code{"Spatial: <label>"}. Default \code{"Expression"}; use e.g.
#'   \code{"Score"} when \code{features} are pathway or module scores.
#' @param timestamp Logical. When \code{TRUE}, append a
#'   \code{_YYYYMMDD-HHMMSS} stamp to the saved file name so repeated runs are
#'   versioned instead of overwriting the previous PDF. Default \code{FALSE}.
#' @param assay Character or `NULL`. Assay to read the feature from; `NULL`
#'   uses the default assay. A feature not found there is looked up in numeric
#'   metadata, then in the other assays, and the switch is reported.
#' @param min.cutoff,max.cutoff Lower / upper limits of the expression color
#'   scale (both the UMAP and the spatial panel): a number, `NA` (data minimum /
#'   maximum) or a quantile string such as `"q5"` / `"q95"`; one value, one per
#'   feature, or named by feature. Defaults `"auto"` (0, or the data minimum when the
#'   feature has negative values) and `NA`.
#' @param low.oob.color,high.oob.color Colors for values below the lower / above
#'   the upper cutoff, with their own legend keys and a message. `NULL` clamps
#'   them to the gradient's end colors. Defaults `"grey60"` and `"gold"`.
#' @param show_counts Logical. Append the number of spots / bins in each
#'   \code{group.by} level to the cluster legend, e.g. \code{Tumor (12,345)}.
#'   Default \code{FALSE}.
#' @param cluster_col Deprecated alias for \code{group.by}.
#' @param cluster_colors Deprecated alias for \code{colors}.
#' @param ... Further arguments passed to [Seurat::SpatialFeaturePlot()] for the
#'   spatial expression panel (for example `stroke`); `crop` defaults to `TRUE`.
#'
#' @param autosave Logical or `NULL`. Whether to fall back to the output folder
#'   registered with [PrepObject()] when `output_dir` is not given. `NULL`
#'   (default) follows the object's `AutoSavePlots` setting; `TRUE` saves to
#'   the registered folder even if `AutoSavePlots` is off; `FALSE` never uses it.
#'   Has no effect when `output_dir` is supplied (an explicit folder is always
#'   used) and does not turn `output_dir = NULL` into a save.
#' @return Invisibly returns the last assembled plot when \code{output_dir =
#'   NULL}; otherwise writes PDFs and returns \code{NULL} invisibly.
#' @export
#'
#' @examples
#' # Not run: needs a spatial object with tissue images.
#' \dontrun{
#' PlotMasterMaps(srt, features = c("GFAP", "MBP"), group.by = "seurat_clusters",
#'                output_dir = "Figures")
#' }
PlotMasterMaps <- function(seurat_object,
                                    features,
                                    imgalpha        = 1,
                                    alpha           = 1,
                                    group.by        = "seurat_clusters",
                                    images_to_plot  = NULL,
                                    remove_outliers = FALSE,
                                    outlier_prob    = 0.01,
                                    size_override   = NULL,
                                    calcptsizesc    = 100,
                                    colors          = NULL,
                                    gene_colors     = c("#053061", "#2166AC",
                                                        "#D1E5F0", "#FDDBC7",
                                                        "#F4A582", "#D6604D",
                                                        "#B2182B", "#67001F"),
                                    legend.side      = "right",
                                    legend.direction = "vertical",
                                    output_dir      = NULL,
                                    object_name     = "",
                                    subset_name     = "",
                                    file_name       = NULL,
                                    width           = NULL,
                                    height          = NULL,
                                    timestamp       = FALSE,
                                    value.label     = "Expression",
                                    assay           = NULL,
                                    min.cutoff      = "auto",
                                    max.cutoff      = NA,
                                    low.oob.color   = "grey60",
                                    high.oob.color  = "gold",
                                    show_counts     = FALSE,
                                    # deprecated aliases
                                    cluster_col     = NULL,
                                    cluster_colors  = NULL,
                                    autosave = NULL,
                                    ...) {

  # A chosen lower cutoff is deliberate; the default 0 floor silently excluding
  # negative scores is the case worth shouting about. The recursion below flags
  # a defaulted cutoff with an attribute because missing() does not survive it.
  min_is_default <- missing(min.cutoff) || isTRUE(attr(min.cutoff, "nk_default"))

  # Extra arguments go to Seurat::SpatialFeaturePlot() (the expression panel).
  sfp_extra <- .nk_check_extra_args(list(...), c(
    features = "features", images = "images_to_plot", alpha = "alpha",
    image.alpha = "imgalpha", pt.size.factor = "size_override / calcptsizesc",
    min.cutoff = "min.cutoff", max.cutoff = "max.cutoff",
    slot = "assay (the color scale is built from the 'data' layer)",
    layer = "assay (the color scale is built from the 'data' layer)",
    combine = "PlotMasterMaps always combines panels"), "PlotMasterMaps")

  # -- Deprecated aliases -----------------------------------------------------
  if (!is.null(cluster_col)    && identical(group.by, "seurat_clusters"))
    group.by <- cluster_col
  if (!is.null(cluster_colors) && is.null(colors))
    colors <- cluster_colors

  # -- Walk-up PrepObject defaults --------------------------------------------
  if (missing(output_dir))
    output_dir <- if (.nk_autosave(seurat_object, autosave))
      .nk_setting(seurat_object, "output_dir") else NULL
  if (!is.null(output_dir)) dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  object_name <- if (nchar(object_name) > 0) object_name else
    .nk_setting(seurat_object, "object_name") %||% ""

  # -- Multiple group.by: recurse once per variable ---------------------------
  if (length(group.by) > 1L) {
    for (gb in group.by) {
      PlotMasterMaps(
        seurat_object   = seurat_object,
        features        = features,
        imgalpha        = imgalpha,
        alpha           = alpha,
        group.by        = gb,
        images_to_plot  = images_to_plot,
        remove_outliers = remove_outliers,
        outlier_prob    = outlier_prob,
        size_override   = size_override,
        colors           = colors,
        gene_colors      = gene_colors,
        legend.side      = legend.side,
        legend.direction = legend.direction,
        output_dir       = output_dir,
        object_name      = object_name,
        subset_name      = subset_name,
        file_name        = file_name,
        width            = width,
        height           = height,
        timestamp        = timestamp,
        calcptsizesc     = calcptsizesc,
        value.label      = value.label,
        assay            = assay,
        min.cutoff       = if (min_is_default) structure(min.cutoff, nk_default = TRUE)
                           else min.cutoff,
        max.cutoff       = max.cutoff,
        low.oob.color    = low.oob.color,
        high.oob.color   = high.oob.color,
        show_counts      = show_counts,
        ...
      )
    }
    return(invisible(NULL))
  }

  # -- Resolve group colors ---------------------------------------------------
  # Use local alias `grp_colors` to avoid shadowing ggplot2 `colors` argument
  grp_colors <- colors %||% .nk_colors(seurat_object, group.by)

  all_imgs  <- Seurat::Images(seurat_object)
  img_names <- if (!is.null(images_to_plot)) intersect(images_to_plot, all_imgs) else all_imgs
  if (length(img_names) == 0) stop("No matching images found.")

  last_plot <- NULL
  oor_notes <- list()   # features with values outside the color scale
  src_map   <- list()   # feature -> "assay:<name>" | "metadata"
  rs_map    <- list()

  for (gene_idx in seq_along(features)) {
    gene <- features[gene_idx]

    # The gene (or numeric metadata column) in `assay`, the default assay, another
    # assay, or metadata - with the source recorded for legends and messages.
    feat_err  <- NULL
    gene_vals <- tryCatch(.nk_feature_values(seurat_object, gene, assay = assay,
                                             layer = "data"),
                          error = function(e) { feat_err <<- conditionMessage(e); NULL })
    if (is.null(gene_vals)) {
      warning("Feature '", gene, "' skipped: ", feat_err, call. = FALSE)
      next
    }
    gene_src <- attr(gene_vals, "source")
    src_map[[gene]] <- gene_src
    # Seurat reads a feature from the DEFAULT assay, so plot from a copy whose
    # default is the assay the feature was found in.
    obj_g <- seurat_object
    if (!is.na(gene_src) && startsWith(gene_src, "assay:"))
      Seurat::DefaultAssay(obj_g) <- sub("^assay:", "", gene_src)
    if (!any(is.finite(gene_vals)))
      stop("Feature '", gene, "' has no finite values.", call. = FALSE)

    rs_col <- .nk_resolve_cutoff_scale(
      gene_vals, gene, gene_idx, length(features), gene_colors, min.cutoff,
      max.cutoff, min_is_default, low.oob.color, high.oob.color,
      aesthetic = "color", na_val = "lightgrey")
    rs_fil <- .nk_resolve_cutoff_scale(
      gene_vals, gene, gene_idx, length(features), gene_colors, min.cutoff,
      max.cutoff, min_is_default, low.oob.color, high.oob.color,
      aesthetic = "fill", na_val = "transparent")
    if (!is.null(rs_col$note)) oor_notes[[gene]] <- rs_col$note
    rs_map[[gene]] <- rs_col
    umap_gene_scale    <- rs_col$scl$panel
    spatial_gene_scale <- rs_fil$scl$panel

    # Multi-bin objects (Visium HD) hold one image per bin size: draw only the
    # images that carry values for this feature.
    has_vals <- vapply(img_names, function(im) {
      cl <- .img_coords(seurat_object@images[[im]])$cells
      any(!is.na(gene_vals[cl]))
    }, logical(1))
    if (!any(has_vals)) stop("No image holds values for '", gene, "'.", call. = FALSE)
    img_use <- img_names[has_vals]
    if (any(!has_vals))
      message("  ", gene, ": skipping image(s) with no values (",
              paste(img_names[!has_vals], collapse = ", "),
              ") - the feature comes from ", sub("^assay:", "assay ", gene_src), ".")

    # Cells of all images drawn for this feature: the cluster legend is shared by
    # them, so it has to be built from all of them.
    plotted <- unique(unlist(lapply(img_use, function(im)
      .img_coords(seurat_object@images[[im]])$cells)))

    # show_counts: "Level (n)" in the cluster legend, over those cells
    cluster_labels <- NULL
    if (isTRUE(show_counts)) {
      lv_all  <- levels(factor(seurat_object@meta.data[[group.by]]))
      cluster_labels <- .nk_count_labels(stats::setNames(lv_all, lv_all),
                                         seurat_object@meta.data[plotted, group.by])
    }

    list_of_rows  <- list()
    ClusterLegend <- NULL
    GeneLegend    <- NULL

    for (i in seq_along(img_use)) {
      img     <- img_use[i]
      ic      <- .img_coords(seurat_object@images[[img]])
      coords  <- ic$coords
      cells   <- ic$cells

      if (remove_outliers) {
        qX      <- stats::quantile(coords[, 1], c(outlier_prob, 1 - outlier_prob))
        qY      <- stats::quantile(coords[, 2], c(outlier_prob, 1 - outlier_prob))
        keep    <- coords[, 1] >= qX[1] & coords[, 1] <= qX[2] &
          coords[, 2] >= qY[1] & coords[, 2] <= qY[2]
        cells  <- cells[keep]
        coords <- coords[keep, , drop = FALSE]
      }
      plot_obj <- suppressMessages(subset(obj_g, cells = cells))

      pt_size <- if (!is.null(size_override)) {
        if (length(size_override) == 1L && is.null(names(size_override))) as.numeric(size_override)
        else if (img %in% names(size_override)) size_override[[img]]
        else .auto_pt_size(coords, scale_constant = calcptsizesc, spot_radius = ic$radius)
      } else {
        .auto_pt_size(coords, scale_constant = calcptsizesc, spot_radius = ic$radius)
      }

      p1 <- Seurat::DimPlot(plot_obj, reduction = "umap",
                            group.by = group.by, label = TRUE) +
        theme_NourMin() + Seurat::NoAxes() + Seurat::NoLegend()
      if (!is.null(grp_colors))
        p1 <- p1 + ggplot2::scale_color_manual(values = grp_colors, drop = FALSE)
      if (i == 1)
        p1 <- p1 + ggplot2::ggtitle("UMAP: Clusters") +
        ggplot2::theme(plot.title = ggplot2::element_text(hjust = 0.5, face = "bold"))

      p2 <- suppressMessages(Seurat::FeaturePlot(plot_obj, features = gene,
                                reduction = "umap", order = TRUE) +
        umap_gene_scale) + theme_NourMin() + Seurat::NoAxes() + Seurat::NoLegend()
      if (i == 1)
        p2 <- p2 + ggplot2::ggtitle(paste0("UMAP: ", value.label)) +
        ggplot2::theme(plot.title = ggplot2::element_text(hjust = 0.5, face = "bold"))

      # Pass colors via cols= to avoid duplicate scale warnings
      p3_args <- list(object = plot_obj, group.by = group.by, images = img,
                      image.alpha = imgalpha, pt.size.factor = pt_size,
                      crop = TRUE, alpha = alpha)
      if (!is.null(grp_colors)) p3_args[["cols"]] <- grp_colors
      p3 <- do.call(Seurat::SpatialDimPlot, p3_args) +
        ggplot2::theme_void() + Seurat::NoLegend()
      if (i == 1)
        p3 <- p3 + ggplot2::ggtitle("Spatial: Clusters") +
        ggplot2::theme(plot.title = ggplot2::element_text(hjust = 0.5, face = "bold"))

      p4_args <- c(
        list(plot_obj, features = gene, images = img, image.alpha = imgalpha,
             pt.size.factor = pt_size, alpha = alpha),
        sfp_extra[setdiff(names(sfp_extra), "crop")],
        list(crop = sfp_extra$crop %||% TRUE))
      p4 <- suppressMessages(do.call(Seurat::SpatialFeaturePlot, p4_args) +
        spatial_gene_scale) + ggplot2::theme_void() + Seurat::NoLegend()
      if (i == 1)
        p4 <- p4 + ggplot2::ggtitle(paste0("Spatial: ", value.label)) +
        ggplot2::theme(plot.title = ggplot2::element_text(hjust = 0.5, face = "bold"))

      if (i == 1) {
        lgd_pos   <- if (legend.side %in% c("bottom", "top")) "bottom" else "right"
        dummy_cat <- Seurat::DimPlot(obj_g, cells = plotted, group.by = group.by) +
          ggplot2::guides(color = ggplot2::guide_legend(
            title          = group.by,
            override.aes   = list(size = 5, alpha = 1),
            title.theme    = ggplot2::element_text(size = 14, face = "bold"),
            label.theme    = ggplot2::element_text(size = 12),
            ncol           = if (legend.direction == "vertical")
              .nk_vertical_ncol(nlevels(factor(obj_g@meta.data[plotted, group.by]))) else NULL,
            nrow           = if (legend.direction == "horizontal") 3L else NULL)) +
          ggplot2::theme(legend.position  = lgd_pos,
                         legend.direction = legend.direction)
        if (!is.null(grp_colors)) {
          dummy_cat <- dummy_cat +
            ggplot2::scale_color_manual(values = grp_colors, drop = FALSE,
                                        labels = cluster_labels %||% ggplot2::waiver())
        } else if (!is.null(cluster_labels)) {
          dummy_cat <- dummy_cat + ggplot2::scale_color_discrete(labels = cluster_labels)
        }
        ClusterLegend <- .nk_get_legend(dummy_cat)

        bar_dir   <- if (legend.side %in% c("bottom", "top")) "horizontal" else "vertical"
        bar_h     <- if (bar_dir == "vertical")   ggplot2::unit(3, "in") else ggplot2::unit(0.5, "in")
        bar_w     <- if (bar_dir == "horizontal") ggplot2::unit(4, "in") else ggplot2::unit(0.5, "in")
        dummy_cont <- suppressMessages(Seurat::FeaturePlot(plot_obj, features = gene) +
          rs_col$scl$legend)
        oor_keys <- c(
          if (rs_col$scl$has_low)  stats::setNames(low.oob.color,
                                     paste0("below ", format(rs_col$lo, digits = 3))),
          if (rs_col$scl$has_high) stats::setNames(high.oob.color,
                                     paste0("above ", format(rs_col$hi, digits = 3))))
        if (length(oor_keys)) {
          key_df <- data.frame(x = 0, y = 0,
                               key = factor(names(oor_keys), levels = names(oor_keys)))
          dummy_cont <- dummy_cont +
            ggplot2::geom_point(
              data = key_df, mapping = ggplot2::aes(x = .data$x, y = .data$y, fill = .data$key),
              inherit.aes = FALSE, shape = 21, size = 3, color = "grey30") +
            ggplot2::scale_fill_manual(values = oor_keys, name = NULL) +
            ggplot2::guides(fill = ggplot2::guide_legend(order = 2))
        }
        dummy_cont <- dummy_cont +
          ggplot2::guides(color = ggplot2::guide_colorbar(
            title          = gene,
            title.position = "top",
            title.theme    = ggplot2::element_text(size = 14, face = "bold"),
            direction      = bar_dir,
            barheight      = bar_h,
            barwidth       = bar_w)) +
          ggplot2::theme(legend.position = lgd_pos)
        GeneLegend <- .nk_get_legend(dummy_cont)
      }

      row_grid <- ggpubr::ggarrange(p1, p2, p3, p4, nrow = 1, ncol = 4)
      list_of_rows[[img]] <- ggpubr::annotate_figure(
        row_grid,
        left = ggpubr::text_grob(img, rot = 90, face = "bold", size = 16)
      )
    }

    n_rows    <- length(list_of_rows)
    main_grid <- ggpubr::ggarrange(plotlist = list_of_rows, nrow = n_rows, ncol = 1)

    # Combine legends and assemble with main grid based on legend.side
    if (legend.side %in% c("right", "left")) {
      legends_comb <- ggpubr::ggarrange(ClusterLegend, GeneLegend,
                                         nrow = 2, ncol = 1, heights = c(1, 1))
      parts  <- if (legend.side == "right") list(main_grid, legends_comb)
                 else list(legends_comb, main_grid)
      ws     <- if (legend.side == "right") c(4, 0.5) else c(0.5, 4)
      CustomPlot <- ggpubr::ggarrange(plotlist = parts, nrow = 1, ncol = 2, widths = ws)
      pdf_w_val  <- 18; pdf_h_val <- (n_rows * 3.5) + 1
    } else {
      legends_comb <- ggpubr::ggarrange(ClusterLegend, GeneLegend,
                                         nrow = 1, ncol = 2, widths = c(1, 0.4))
      parts  <- if (legend.side == "bottom") list(main_grid, legends_comb)
                 else list(legends_comb, main_grid)
      ht     <- if (legend.side == "bottom") c(n_rows * 3.5, 2) else c(2, n_rows * 3.5)
      CustomPlot <- ggpubr::ggarrange(plotlist = parts, nrow = 2, ncol = 1, heights = ht)
      pdf_w_val  <- 18; pdf_h_val <- (n_rows * 3.5) + 3
    }

    final_plot   <- ggpubr::annotate_figure(
      CustomPlot,
      top = ggpubr::text_grob(paste0("Gene Master Map: ", gene),
                              face = "bold", size = 22, color = "#B2182B")
    )

    if (!is.null(output_dir)) {
      fbase <- .nk_resolve_pdf_name(
        file_name, c(object_name, subset_name, gene, group.by, "Master Gene Map"),
        timestamp
      )
      fname <- file.path(output_dir, paste0(fbase, ".pdf"))
      pdf_w_val <- width  %||% pdf_w_val
      pdf_h_val <- height %||% pdf_h_val
      grDevices::pdf(fname, width = pdf_w_val, height = pdf_h_val)
      print(final_plot)
      grDevices::dev.off()
      mg_ctx  <- .nk_legend_context(seurat_object)
      mg_unit <- mg_ctx$unit
      .write_legend_sidecar(fname, paste0(
        "Master gene map for ", gene, " showing co-localization of expression ",
        "with ", group.by, " identity. ",
        "Data: ", mg_ctx$n_obs, " ", mg_unit,
        if (!is.null(mg_ctx$n_donors))
          paste0(" from ", format(mg_ctx$n_donors, big.mark = ","), " tissue sections")
        else paste0(" across ", length(img_use), " tissue section(s)"),
        if (nchar(mg_ctx$obj_name) > 0) paste0(" [", mg_ctx$obj_name, "]") else "",
        ". Each row corresponds to one tissue section and contains four panels: ",
        "(1) UMAP colored by ", group.by, " clusters, ",
        "(2) UMAP colored by ", gene, " ",
        (function(d) if (is.null(d)) "values" else paste0(d, " expression"))(
          .nk_value_descriptor(gene_src, "data")), ", ",
        "(3) spatial map of ", mg_unit, " colored by ", group.by, " clusters, and ",
        "(4) spatial map of ", mg_unit, " colored by ", gene, " expression ",
        "(dark blue = low, dark red = high).",
        .nk_cutoff_sentence(rs_col, low.oob.color, high.oob.color, mg_unit), " ",
        "Paired categorical and continuous legends are shown ",
        if (legend.side %in% c("bottom", "top")) legend.side else "to the right", "."
      ))
    } else {
      print(final_plot)
      last_plot <- final_plot
    }
    message(sprintf("Master gene map: %s / %s (%d of %d)",
                    gene, group.by, gene_idx, length(features)))
  }
  .nk_oor_message(oor_notes, low.oob.color, high.oob.color,
                  caller = "PlotMasterMaps", unit = .nk_unit_label(seurat_object))
  invisible(last_plot)
}

# =============================================================================
# Long-form aliases  (kept for backward compatibility)
# =============================================================================

#' @describeIn PlotSpatialFeaturePlots Long-form alias.
#' @export
GenerateSpatialFeatureMaps <- PlotSpatialFeaturePlots

#' @describeIn PlotSpatialDimPlots Long-form alias.
#' @export
GenerateSpatialDimMaps <- PlotSpatialDimPlots

#' @describeIn PlotMasterMaps Long-form alias.
#' @export
GenerateMasterGeneMaps <- PlotMasterMaps
