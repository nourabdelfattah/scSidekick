# =============================================================================
# plot_feature.R
#
# PlotFeature() - violin / box / bar plots for gene expression and numeric
#                 metadata variables, with full faceting, statistics, and
#                 PrepObject integration.
#
# Replaces SCP::FeatureStatPlot for scSidekick workflows.
# The violin panel used by PlotFeaturePlots (add_boxplot = TRUE) also
# delegates to the shared internal builder .build_feature_panel().
# =============================================================================


# =============================================================================
# Internal: build one feature panel (one ggplot for one feature)
# =============================================================================
.build_feature_panel <- function(
    df,              # data.frame with columns: Value, Group, (Split), (Row)
    feature_name,    # character - displayed as y-axis label
    is_gene,         # logical - TRUE = add "(log-normalized)" to y label
    group.by,        # character - x-axis column name (for axis label)
    split.by,        # character or NULL
    row.by,          # character or NULL
    plot_type,       # "violin" / "box" / "both" / "bar"
    add_points,
    point_size,
    alpha,
    add_stats,
    comparisons,
    ref_group,
    hide_ns,
    stat_alpha,      # significance threshold (default 0.05)
    label_format,
    fill_colors,     # named character vector
    y_lab = NULL,    # full y-axis title (NULL = feature name + "(log-normalized)" for genes)
    panel_title = NULL
) {

  y_lab <- y_lab %||% (if (is_gene) paste0(feature_name, "\n(log-normalized)") else feature_name)

  p <- ggplot2::ggplot(df,
         ggplot2::aes(x = Group, y = Value, fill = Group))

  # -- Geom layers ----------------------------------------------------------
  if (plot_type %in% c("violin", "both"))
    p <- p + ggplot2::geom_violin(trim   = TRUE, scale = "width",
                                   alpha  = alpha, color = NA)

  if (plot_type %in% c("box", "both")) {
    bw <- if (plot_type == "both") 0.12 else 0.45
    # "both": white fill overlays the colored violin underneath
    # "box":  inherit fill from aes(fill = Group) so groups are colored
    if (plot_type == "both") {
      p <- p + ggplot2::geom_boxplot(
        width = bw, outlier.shape = NA,
        fill  = "white", alpha = 0.7, linewidth = 0.35, color = "gray30"
      )
    } else {
      p <- p + ggplot2::geom_boxplot(
        width = bw, outlier.shape = NA,
        alpha = 0.7, linewidth = 0.35, color = "gray30"
      )
    }
  }

  if (plot_type == "bar") {
    p <- p +
      ggplot2::stat_summary(fun = mean, geom = "bar", alpha = alpha) +
      ggplot2::stat_summary(
        fun.data  = ggplot2::mean_se, geom = "errorbar",
        width     = 0.25, linewidth = 0.5, color = "gray30"
      )
  }

  if (add_points)
    p <- p + ggplot2::geom_jitter(
      width = 0.15, size = point_size,
      alpha = 0.3, color = "black", show.legend = FALSE
    )

  # -- Statistics brackets ---------------------------------------------------
  if (add_stats && requireNamespace("ggsignif", quietly = TRUE)) {
    grp_lvls   <- levels(droplevels(df$Group))
    all_pairs  <- if (!is.null(comparisons)) {
      comparisons
    } else if (!is.null(ref_group) && ref_group %in% grp_lvls) {
      lapply(setdiff(grp_lvls, ref_group), function(g) c(ref_group, g))
    } else {
      utils::combn(grp_lvls, 2L, simplify = FALSE)
    }

    if (length(all_pairs) > 0L) {
      sig_args <- list(
        comparisons      = all_pairs,
        test             = "wilcox.test",
        test.args        = list(exact = FALSE),
        step_increase    = 0.08,
        tip_length       = 0.01,
        size             = 0.4,
        vjust            = 0.3,
        textsize         = if (label_format == "stars") 3.5 else 2.5
      )
      if (label_format == "stars") {
        sig_args$map_signif_level <- c("***" = stat_alpha / 50,
                                       "**"  = stat_alpha / 5,
                                       "*"   = stat_alpha,
                                       "ns"  = 1)
      } else {
        sig_args$map_signif_level <- FALSE
      }
      if (hide_ns)
        sig_args$map_signif_level <- c("***" = stat_alpha / 50,
                                       "**"  = stat_alpha / 5,
                                       "*"   = stat_alpha)

      p <- p + do.call(ggsignif::geom_signif, sig_args) +
        ggplot2::scale_y_continuous(
          expand = ggplot2::expansion(mult = c(0.05, 0.35))
        )
    }
  }

  # -- Scales and labels -----------------------------------------------------
  p <- p +
    ggplot2::scale_fill_manual(values = fill_colors, guide = "none") +
    ggplot2::labs(x = group.by, y = y_lab, title = panel_title) +
    theme_NourMin() +
    ggplot2::theme(
      axis.text.x   = ggplot2::element_text(angle = 45, hjust = 1),
      axis.title.x  = ggplot2::element_text(size = 11),
      axis.title.y  = ggplot2::element_text(angle = 90, vjust = 0.5, size = 11),
      strip.text    = ggplot2::element_text(face = "bold"),
      panel.spacing = ggplot2::unit(0.3, "lines"),
      plot.margin   = ggplot2::margin(t = 5, r = 5, b = 5, l = 10, unit = "mm")
    )

  # -- Faceting --------------------------------------------------------------
  if (!is.null(split.by) && !is.null(row.by)) {
    p <- p + ggplot2::facet_grid(
      rows   = ggplot2::vars(Row),
      cols   = ggplot2::vars(Split),
      scales = "free_y"
    )
  } else if (!is.null(split.by)) {
    p <- p + ggplot2::facet_wrap(~ Split)
  } else if (!is.null(row.by)) {
    p <- p + ggplot2::facet_wrap(~ Row, ncol = 1L)
  }

  p
}


# =============================================================================
# PlotFeature - public function
# =============================================================================

#' Violin / box / bar plots for gene expression and numeric metadata
#'
#' Plots one panel per feature - either a gene expression value pulled from
#' the specified assay layer or a numeric metadata column - grouped by a
#' categorical metadata variable on the x-axis.  Multiple features are
#' assembled with \pkg{patchwork}.
#'
#' Feature type is auto-detected: gene names found in the assay are extracted
#' as log-normalized expression; numeric metadata columns are used directly.
#' Passing a **categorical** metadata column raises a helpful error pointing
#' to the appropriate scSidekick visualization function instead.
#'
#' @param data A Seurat object or a plain data frame.
#' @param features Character vector of gene names and/or numeric metadata
#'   column names.  Mixed vectors are supported.
#' @param group.by Character.  Categorical metadata column for the x-axis
#'   (groups / conditions).
#' @param split.by Character or \code{NULL}.  Creates column facets within
#'   each feature panel - one panel per level of \code{split.by}.
#' @param row.by Character or \code{NULL}.  Creates row facets within each
#'   feature panel.  Combined with \code{split.by} produces a two-way
#'   \code{facet_grid}.
#' @param plot_type One of \code{"violin"} (default), \code{"box"},
#'   \code{"both"} (violin with a thin white box overlay), or \code{"bar"}
#'   (mean +/- SE bar chart).
#' @param add_points Logical.  Overlay jittered individual points.
#'   Default \code{FALSE}.
#' @param point_size Numeric.  Size of jittered points.  Default \code{0.3}.
#' @param alpha Numeric.  Fill transparency for violins / bars.  Default
#'   \code{0.7}.
#' @param add_stats Logical.  Add Wilcoxon significance brackets via
#'   \pkg{ggsignif}.  Default \code{FALSE}.  \strong{Caveat:} these tests are
#'   computed per cell, so with many cells per group they are pseudoreplicated
#'   and p-values are inflated (brackets often read \code{"***"} regardless of
#'   the true effect).  They are useful as a descriptive overlay only; for valid
#'   between-sample inference aggregate to samples with
#'   \code{\link{PlotPseudoBulk}}.  A warning is emitted when \code{add_stats =
#'   TRUE}.
#' @param comparisons List of length-2 character vectors specifying pairs to
#'   compare.  \code{NULL} (default) tests all pairwise combinations, or all
#'   vs \code{ref_group} when that is set.
#' @param ref_group Character or \code{NULL}.  Reference group for
#'   comparisons (all others tested against it).
#' @param hide_ns Logical.  Suppress \code{"ns"} brackets.  Default
#'   \code{FALSE}.
#' @param stat_alpha Numeric.  Significance threshold used for bracket labeling
#'   and for determining star levels (\code{*} at \code{stat_alpha}, \code{**}
#'   at \code{stat_alpha / 5}, \code{***} at \code{stat_alpha / 50}).  Default
#'   \code{0.05}.
#' @param label_format One of \code{"stars"} (default: \code{*},
#'   \code{**}, \code{***}) or \code{"p.format"} (numeric p-value shown).
#' @param ncol Integer or \code{NULL}.  Columns in the patchwork assembly.
#'   \code{NULL} = \code{min(n_features, 3)}.
#' @param downsample Integer or \code{NULL}.  If supplied, downsample to at
#'   most this many cells total (balanced across \code{group.by} levels) before
#'   plotting.  \code{NULL} (default) uses all cells.
#' @param exclude Named list of values to \strong{exclude} before plotting.
#'   Each name is a column name and each value is a character vector of levels
#'   to drop.  Can target \code{group.by}, \code{split.by}, \code{row.by}, or
#'   any other metadata column.
#'   Example: \code{list(Cognitive.Status = "Reference", Sex = "Unknown")}.
#' @param colors Named character vector of fill colors for \code{group.by}
#'   levels.  \code{NULL} auto-resolves from \code{PrepObject} (if a Seurat
#'   object is passed) or \code{SelectColors()}.
#' @param assay Character or \code{NULL}.  Seurat assay to pull gene expression
#'   from.  \code{NULL} (default) uses the object's default assay; a feature
#'   found in neither that assay nor the metadata is looked up in the object's
#'   other assays (for example RNA when the default is ADT) and used, with a
#'   message saying which assay it came from.
#' @param layer Character.  Assay layer / slot.  Default \code{"data"}
#'   (log-normalized counts).
#' @param output_dir Character or \code{NULL}.  Save directory.  Walks up
#'   from \code{PrepObject} when a Seurat object is passed.
#' @param object_name Character.  Filename prefix.  Walks up from
#'   \code{PrepObject} when a Seurat object is passed.
#' @param file_name Character or \code{NULL}.  Base name (no extension) for the
#'   saved PDF.  When supplied it is used verbatim (the \code{object_name},
#'   feature, \code{group.by}/\code{split.by} and \code{plot_type} pieces are
#'   skipped).  \code{NULL} (default) auto-builds the name from those variables.
#' @param pdf_width Numeric or \code{NULL}.  Override the auto-calculated PDF
#'   width in inches.  \code{NULL} (default) sizes automatically from the
#'   number of groups, splits, and features.
#' @param pdf_height Numeric or \code{NULL}.  Override the auto-calculated PDF
#'   height in inches.  \code{NULL} (default) sizes automatically from the
#'   number of row facets and features.
#' @param timestamp Logical.  When \code{TRUE}, append a
#'   \code{_YYYYMMDD-HHMMSS} stamp to the saved file name so repeated runs are
#'   versioned instead of overwriting the previous PDF.  Default \code{FALSE}.
#' @param y.label Character or \code{NULL}.  Y-axis title.  \code{NULL}
#'   (default) is the feature name plus a short description of the values
#'   (\code{"(log-normalized)"} for RNA genes, \code{"(ADT data)"} for another
#'   assay, nothing for numeric metadata such as pathway scores).  Supply your
#'   own text; \code{{feature}} is replaced by the feature name, and when you
#'   omit it and plot several features each panel gets the feature name as its
#'   title.
#'
#' @param autosave Logical or `NULL`. Whether to fall back to the output folder
#'   registered with [PrepObject()] when `output_dir` is not given. `NULL`
#'   (default) follows the object's `AutoSavePlots` setting; `TRUE` saves to
#'   the registered folder even if `AutoSavePlots` is off; `FALSE` never uses it.
#'   Has no effect when `output_dir` is supplied (an explicit folder is always
#'   used) and does not turn `output_dir = NULL` into a save.
#' @return When one feature is requested, a single \code{ggplot2} object.
#'   When multiple features are requested, a \code{patchwork} combined plot.
#'   The plot is also saved as a PDF when \code{output_dir} is available.
#' @export
#'
#' @examplesIf requireNamespace("Seurat", quietly = TRUE)
#' pbmc <- SeuratObject::pbmc_small
#' PlotFeature(pbmc, features = c("CD3E", "LYZ"), group.by = "RNA_snn_res.1")
PlotFeature <- function(data,
                         features,
                         group.by = NULL,
                         split.by     = NULL,
                         row.by       = NULL,
                         exclude      = NULL,
                         plot_type    = c("violin", "box", "both", "bar"),
                         add_points   = FALSE,
                         point_size   = 0.3,
                         alpha        = 0.7,
                         add_stats    = FALSE,
                         comparisons  = NULL,
                         ref_group    = NULL,
                         hide_ns      = FALSE,
                         stat_alpha   = 0.05,
                         label_format = c("stars", "p.format"),
                         ncol         = NULL,
                         downsample   = NULL,
                         colors       = NULL,
                         assay        = NULL,
                         layer        = "data",
                         output_dir   = NULL,
                         object_name  = "",
                         file_name    = NULL,
                         pdf_width    = NULL,
                         pdf_height   = NULL,
                         timestamp    = FALSE,
                         y.label      = NULL,
                         autosave = NULL) {
  group.by <- .nk_require_group_by(data, group.by, "PlotFeature")

  # Accept c("violin") or "violin" - take first element before match.arg
  if (length(plot_type) > 1L) plot_type <- plot_type[1L]
  plot_type    <- match.arg(plot_type, c("violin", "box", "both", "bar"))
  label_format <- match.arg(label_format)

  # Statistics here are computed per CELL. With many cells per group the tests
  # are pseudoreplicated (cells from one sample are not independent replicates),
  # so p-values are inflated and the brackets typically read "***" regardless of
  # the true effect. Warn once so the brackets are not mistaken for valid
  # between-sample inference; for that, aggregate to samples with
  # PlotPseudoBulk().
  if (isTRUE(add_stats))
    warning("PlotFeature: significance brackets use per-cell tests, which are ",
            "pseudoreplicated - with many cells per group p-values are inflated ",
            "(often always '***') and are not valid sample-level inference. ",
            "For between-sample statistics use PlotPseudoBulk().", call. = FALSE)

  # -- Walk-up PrepObject defaults -------------------------------------------
  if (inherits(data, "Seurat")) {
    output_dir  <- output_dir %||%
      if (.nk_autosave(data, autosave)) .nk_setting(data, "output_dir") else NULL
    object_name <- if (nchar(object_name) > 0) object_name else
      .nk_setting(data, "object_name") %||% ""
    .nk_warn_donor(data)
  }

  # -- Extract metadata ------------------------------------------------------
  meta <- if (inherits(data, "Seurat")) data@meta.data else as.data.frame(data)

  # -- Validate group.by -----------------------------------------------------
  .nk_check_columns(c(group.by = group.by), meta, frame = environment())
  if (is.numeric(meta[[group.by]]))
    stop("'group.by' must be a categorical variable. '", group.by,
         "' appears to be numeric. Did you mean to use it as a feature instead?")

  # -- Validate split.by / row.by --------------------------------------------
  .nk_check_columns(c(split.by = split.by, row.by = row.by), meta, frame = environment())

  # -- Apply exclusions ------------------------------------------------------
  if (!is.null(exclude)) {
    for (col in names(exclude)) {
      if (!col %in% colnames(meta)) {
        warning("Exclusion column '", col,
                "' not found in metadata - skipping.")
        next
      }
      meta <- meta[!as.character(meta[[col]]) %in%
                     as.character(exclude[[col]]), , drop = FALSE]
    }
    message("scSidekick PlotFeature: ",
            format(nrow(meta), big.mark = ","),
            " cells remain after exclusions.")
  }

  # -- Get available gene names: the requested (default) assay first ---------
  is_seurat <- inherits(data, "Seurat")
  assay0    <- if (is_seurat) (assay %||% SeuratObject::DefaultAssay(data)) else NULL
  gene_names <- if (is_seurat) {
    tryCatch(
      rownames(data[[assay0]]),
      error = function(e)
        tryCatch(rownames(data[[assay0]]), error = function(e2) character(0))
    )
  } else character(0)

  # -- Classify each feature -------------------------------------------------
  # Order: numeric metadata -> genes in the default/requested assay -> genes in
  # any OTHER assay (flagged, never silent).
  valid_features  <- character(0)
  feature_sources <- list()   # "gene" or "meta"
  feature_assay   <- list()   # gene features: the assay each is read from
  other_hits      <- list()   # assay -> features found outside the default

  for (feat in features) {
    if (feat %in% colnames(meta)) {
      if (!is.numeric(meta[[feat]])) {
        stop(
          "'", feat, "' is a categorical metadata column.\n",
          "PlotFeature() is for numeric variables and gene expression.\n",
          "For categorical variables use:\n",
          "  \u2022 PlotDimPlots()   - UMAP colored by category\n",
          "  \u2022 GroupHeatmap()  - average expression heatmap\n",
          "  \u2022 SplitDotPlot()  - dot plot by marker gene set\n",
          "  \u2022 PlotMetaSummary() - patient-level distribution bars"
        )
      }
      valid_features <- c(valid_features, feat)
      feature_sources[[feat]] <- "meta"

    } else if (feat %in% gene_names) {
      valid_features <- c(valid_features, feat)
      feature_sources[[feat]] <- "gene"
      feature_assay[[feat]]   <- assay0

    } else {
      other <- if (is_seurat) .nk_find_in_other_assays(data, feat, exclude = assay0)
      if (!is.null(other)) {
        valid_features <- c(valid_features, feat)
        feature_sources[[feat]] <- "gene"
        feature_assay[[feat]]   <- other
        other_hits[[other]]     <- c(other_hits[[other]], feat)
      } else {
        warning("Feature '", feat, "' not found in metadata or any assay (",
                if (is_seurat) paste(SeuratObject::Assays(data), collapse = ", ")
                else "no assays: `data` is a data frame",
                ") - skipping.")
      }
    }
  }
  for (a in names(other_hits))
    message("scSidekick: ", paste(other_hits[[a]], collapse = ", "),
            if (length(other_hits[[a]]) == 1L) " was" else " were",
            " not found in assay '", assay0, "' or the metadata; using assay '", a,
            "' instead. Pass assay = \"", a, "\" to choose it explicitly.")

  if (length(valid_features) == 0L)
    stop("No valid features found. Check spelling and assay name (assay = \"",
         assay0 %||% "NULL", "\").")

  # -- Resolve group.by levels and colors ------------------------------------
  grp_vals <- as.character(meta[[group.by]])
  grp_lvls <- if (is.factor(meta[[group.by]])) levels(meta[[group.by]])
              else sort(unique(grp_vals))
  # Drop levels absent from data - critical after exclusions so ggsignif
  # doesn't try to compare against an empty (excluded) group.
  grp_lvls <- intersect(grp_lvls, unique(grp_vals))

  fill_colors <- colors
  if (is.null(fill_colors) && inherits(data, "Seurat"))
    fill_colors <- tryCatch(.nk_colors(data, group.by), error = function(e) NULL)
  if (is.null(fill_colors))
    fill_colors <- SelectColors(
      factor(grp_vals, levels = grp_lvls), palette = "all"
    )

  # -- Resolve cells for gene features (once, before the loop) -------------
  # Keep one lazy matrix reference PER ASSAY in use so each gene is extracted
  # with a single BPCells streaming scan (same pattern as PercentageFeatureSet -
  # fast). Cells are the intersection across those assays and the metadata
  # (a sketch / subset assay plots its own cells only).
  has_gene_feat <- any(vapply(feature_sources, `==`, logical(1), "gene"))

  mats          <- list()   # assay -> lazy BPCells / Seurat matrix reference
  assay_cells   <- list()   # assay -> its cell names
  gene_cell_idx <- list()   # assay -> integer column indices into that matrix

  gene_cells <- if (has_gene_feat) {
    for (a in unique(unlist(feature_assay))) {
      # Grab the lazy matrix - colnames() is metadata-only for BPCells
      mats[[a]] <- .get_layer_data(data, assay = a, layer = layer, lazy = TRUE)
      assay_cells[[a]] <- colnames(mats[[a]])
      n_a <- length(intersect(assay_cells[[a]], rownames(meta)))
      if (n_a == 0L)
        stop("No cells overlap between assay '", a,
             "' and the Seurat metadata. Check the assay name.")
      if (n_a < nrow(meta))
        message("scSidekick: Assay '", a, "' has ",
                format(n_a, big.mark = ","),
                " cells (sketch / subset of ",
                format(nrow(meta), big.mark = ","), " total). ",
                "Plotting those cells only.")
    }
    common <- Reduce(intersect, c(list(rownames(meta)), assay_cells))
    if (length(common) == 0L)
      stop("No cells are shared by the assays used (",
           paste(names(assay_cells), collapse = ", "), ").")

    # Optional downsample (off by default - preserves rare populations)
    if (!is.null(downsample) && length(common) > downsample) {
      grp_for_ds <- as.character(meta[common, group.by])
      lvls_ds    <- unique(grp_for_ds)
      per_grp    <- max(1L, ceiling(downsample / length(lvls_ds)))
      common     <- unlist(lapply(lvls_ds, function(g) {
        cells_g <- common[grp_for_ds == g]
        if (length(cells_g) <= per_grp) cells_g else sample(cells_g, per_grp)
      }), use.names = FALSE)
      message("scSidekick: Downsampled to ",
              format(length(common), big.mark = ","), " cells.")
    }

    # Pre-compute integer indices once - faster than name lookup per gene
    for (a in names(assay_cells))
      gene_cell_idx[[a]] <- match(common, assay_cells[[a]])
    common
  } else rownames(meta)

  gene_meta <- meta[gene_cells, , drop = FALSE]

  # -- Cached split/row factor levels ----------------------------------------
  split_lvls <- if (!is.null(split.by))
    if (is.factor(meta[[split.by]])) levels(meta[[split.by]])
    else sort(unique(as.character(meta[[split.by]])))
  else NULL

  row_lvls <- if (!is.null(row.by))
    if (is.factor(meta[[row.by]])) levels(meta[[row.by]])
    else sort(unique(as.character(meta[[row.by]])))
  else NULL

  # -- Build one panel per feature -------------------------------------------
  plot_list <- lapply(valid_features, function(feat) {

    # -- Extract values using BPCells-efficient streaming ---------------------
    if (feature_sources[[feat]] == "meta") {
      vals     <- as.numeric(meta[[feat]])
      use_meta <- meta
    } else {
      # as.matrix() first: converts BPCells S4 to a plain R object.
      # as.numeric() then: flattens to a vector regardless of whether
      # as.matrix() returned a matrix, named vector, or sparse matrix.
      fa       <- feature_assay[[feat]]
      vals     <- as.numeric(as.matrix(
        mats[[fa]][feat, gene_cell_idx[[fa]], drop = FALSE]
      ))
      use_meta <- gene_meta
    }

    df <- data.frame(
      Value = vals,
      Group = factor(as.character(use_meta[[group.by]]), levels = grp_lvls),
      stringsAsFactors = FALSE
    )
    if (!is.null(split.by))
      df$Split <- factor(as.character(use_meta[[split.by]]), levels = split_lvls)
    if (!is.null(row.by))
      df$Row   <- factor(as.character(use_meta[[row.by]]),   levels = row_lvls)
    df <- df[!is.na(df$Value), , drop = FALSE]

    src_f <- if (feature_sources[[feat]] == "meta") "metadata"
             else paste0("assay:", feature_assay[[feat]])
    .build_feature_panel(
      df           = df,
      feature_name = feat,
      y_lab        = if (is.null(y.label)) .nk_y_label(feat, src_f, layer)
                     else .nk_y_label(feat, src_f, layer, y.label),
      panel_title  = if (!is.null(y.label) && length(valid_features) > 1L &&
                         !grepl("{feature}", y.label, fixed = TRUE)) feat else NULL,
      is_gene      = feature_sources[[feat]] == "gene",
      group.by     = group.by,
      split.by     = split.by,
      row.by       = row.by,
      plot_type    = plot_type,
      add_points   = add_points,
      point_size   = point_size,
      alpha        = alpha,
      add_stats    = add_stats,
      comparisons  = comparisons,
      ref_group    = ref_group,
      hide_ns      = hide_ns,
      stat_alpha   = stat_alpha,
      label_format = label_format,
      fill_colors  = fill_colors
    )
  })
  names(plot_list) <- valid_features

  # -- Assemble with patchwork -----------------------------------------------
  n_feat  <- length(plot_list)
  ncol    <- ncol %||% min(n_feat, 3L)
  combined <- if (n_feat == 1L) plot_list[[1L]]
              else patchwork::wrap_plots(plot_list, ncol = ncol)

  # -- Auto-save PDF + .legend sidecar --------------------------------------
  if (!is.null(output_dir)) {
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

    n_groups <- length(grp_lvls)
    n_splits <- if (!is.null(split.by)) length(split_lvls) else 1L
    n_rows_f <- if (!is.null(row.by))   length(row_lvls)   else 1L
    nrow_pw  <- ceiling(n_feat / ncol)

    # Width: each feature panel has n_splits facet columns,
    #        each column shows n_groups bars.
    #        0.45 in/bar, minimum 1.8 in per facet column.
    facet_col_w <- max(n_groups * 0.45, 1.8)
    panel_w     <- facet_col_w * n_splits + 0.8   # +0.8 for y-axis + strip

    # Height: each feature panel has n_rows_f facet rows,
    #         each row needs room for the violin + rotated x-labels.
    #         2.8 in/row, minimum 2.5 in per facet row.
    facet_row_h <- max(2.8, 2.5)
    panel_h     <- facet_row_h * n_rows_f + 1.0   # +1.0 for x-labels + strip

    # Total patchwork size - cap at 50 in to keep PDFs openable
    # User-supplied pdf_width / pdf_height override the auto-calculation
    pdf_w <- pdf_width  %||% min(panel_w * ncol + 0.5, 50)
    pdf_h <- pdf_height %||% min(panel_h * nrow_pw + 0.5, 50)

    excl_tags <- if (!is.null(exclude) && length(exclude) > 0L)
      unlist(lapply(names(exclude), function(col)
        paste0("no_", paste(exclude[[col]], collapse = "_"))))
    else NULL

    # An explicit file_name is used verbatim (no object_name/feature/group
    # prefixes); otherwise the name is auto-built from the plot's variables.
    fname <- .nk_resolve_pdf_name(
      file_name,
      auto_parts = c(
        if (nchar(object_name) > 0) object_name,
        paste(valid_features, collapse = "_"),
        group.by,
        split.by,
        row.by,
        excl_tags,
        plot_type,
        "PlotFeature"
      ),
      timestamp = timestamp
    )
    fpath <- file.path(output_dir, paste0(fname, ".pdf"))

    grDevices::pdf(fpath, width = pdf_w, height = pdf_h)
    print(combined)
    grDevices::dev.off()
    message("scSidekick: Saved to ", fpath,
            " (", round(pdf_w, 1), " \u00d7 ", round(pdf_h, 1), " in)")

    pf_seurat <- inherits(data, "Seurat")
    # Count the cells actually plotted (after SketchData() the assay can hold
    # fewer cells than the metadata, and `downsample` can lower it further).
    pf_from <- paste(c(
      if (length(assay_cells) && any(lengths(assay_cells) < nrow(meta)))
        paste0("the cells in the ", paste(names(assay_cells), collapse = " and "), " assay"),
      if (!is.null(downsample) && length(gene_cells) <= downsample) "downsampled"),
      collapse = ", ")
    pf_ctx    <- if (pf_seurat) .nk_legend_context(data, cells = gene_cells,
                                                   cells.from = if (nzchar(pf_from)) pf_from else NULL) else
      list(unit = "cells", n_obs = format(length(gene_cells), big.mark = ","),
           n_total = if (length(gene_cells) < nrow(meta)) format(nrow(meta), big.mark = ",") else NULL,
           cells.from = if (nzchar(pf_from)) pf_from else NULL,
           obj_name = object_name, n_donors = NULL)
    .write_legend_sidecar(fpath, paste0(
      switch(plot_type,
        violin = "Violin plot",  box  = "Box plot",
        both   = "Violin-box plot", bar = "Bar chart (mean +/- SE)"),
      " of ", paste(valid_features, collapse = ", "),
      " across ", pf_ctx$n_obs, " ", pf_ctx$unit,
      if (!is.null(pf_ctx$n_total))
        paste0(" (of the ", pf_ctx$n_total, " in the object; ",
               pf_ctx$cells.from %||% "the cells used here", ")")
      else "",
      if (!is.null(pf_ctx$n_donors))
        paste0(" from ", format(pf_ctx$n_donors, big.mark = ","), " samples")
      else "",
      if (nchar(pf_ctx$obj_name) > 0) paste0(" [", pf_ctx$obj_name, "]") else "",
      ", grouped by ", group.by,
      if (!is.null(split.by)) paste0(", split by ", split.by) else "",
      if (!is.null(row.by))   paste0(", with rows by ", row.by) else "",
      ". Values: ",
      paste(unique(vapply(valid_features, function(f) {
        src_f <- if (feature_sources[[f]] == "meta") "metadata"
                 else paste0("assay:", feature_assay[[f]])
        d <- .nk_value_descriptor(src_f, layer)
        if (is.null(d)) "numeric metadata as stored" else paste0(d, " expression")
      }, character(1))), collapse = "; "), ".",
      if (plot_type %in% c("box", "both"))
        " Box elements: center line = median; box = IQR; whiskers extend to 1.5x IQR."
      else "",
      if (add_stats)
        " Statistical comparisons: Wilcoxon rank-sum test with significance brackets."
      else "",
      if (!is.null(exclude) && length(exclude) > 0)
        paste0(" Excluded: ",
               paste(mapply(function(col, vals)
                 paste0(col, " = ", paste(vals, collapse = ", ")),
                 names(exclude), exclude), collapse = "; "), ".")
      else ""
    ))
  }

  combined
}
