# =============================================================================
# scSidekick UMAP / Dim-plot visualization  (umap_plots.R)
#
# PlotDimPlots()       - unified UMAP grid with optional composition trend
# PlotGridUMAP()       - deprecated thin wrapper -> PlotDimPlots
# PlotTrendAndUMAP()   - deprecated thin wrapper -> PlotDimPlots(show_trend=TRUE)
#
# Layout:
#   * UMAP: per-row ggarrange grids (no empty panels; shorter rows padded
#     with theme_void() blanks that have no visible border or fill)
#   * Trend: one ggplot per row group, stacked with ggarrange (nrow=n_rows)
#   * BOTH stacks use ggarrange(nrow=n_rows, ncol=1) -> each row gets the
#     same fraction of height -> corresponding rows are automatically aligned
#   * Legend placed below the combined figure
# =============================================================================

# Internal: case-insensitive Embeddings lookup
.resolve_emb <- function(seurat_object, reduction) {
  avail <- SeuratObject::Reductions(seurat_object)
  hit   <- avail[tolower(avail) == tolower(reduction)]
  if (length(hit) == 0)
    stop("Reduction '", reduction, "' not found. Available: ",
         paste(avail, collapse = ", "))
  SeuratObject::Embeddings(seurat_object, hit[1])
}

# Internal: invisible blank filler panel (no border, no background)
.blank_panel <- function() ggplot2::ggplot() + ggplot2::theme_void()


# =============================================================================
# PlotDimPlots  - main function
# =============================================================================

#' UMAP grid with optional composition trend panel
#'
#' Produces a UMAP grid where **columns** correspond to \code{split.by}
#' levels and **rows** (optionally) to \code{row.by} levels.  No empty
#' panels: samples missing from a row are omitted rather than shown as blank
#' bordered boxes.  The optional composition trend panel
#' (\code{show_trend = TRUE}) is placed to the left and stacked with the same
#' \code{ggarrange} row structure so row heights always align.
#'
#' @param seurat_object A Seurat object.
#' @param group.by Character. Metadata column for point color.
#' @param split.by Character. Metadata column for columns (samples/conditions).
#' @param row.by Character or \code{NULL}. Metadata column for rows.
#' @param number_labels Logical. When \code{TRUE}, both the legend and (if
#'   \code{show_labels = TRUE}) the centroid labels use a zero-padded index
#'   (e.g., legend "01. CellType", centroid "01") instead of the actual
#'   group name - useful when there are many groups and alphanumeric
#'   ordering aids interpretation, or the names are too long to label
#'   directly on the plot. Default \code{FALSE} (legend and centroid labels
#'   show the real group name, unnumbered).
#' @param show_trend Logical. Add a stacked composition trend panel to the
#'   left. Default \code{FALSE}.
#' @param show_labels Logical. Overlay a label at each cluster's centroid -
#'   the group name by default, or a zero-padded index when
#'   \code{number_labels = TRUE}. Default \code{FALSE}.
#' @param label.by Character or \code{NULL}. Column for label centroids.
#'   \code{NULL} -> \code{group.by}.
#' @param colors Named color vector. \code{NULL} auto-resolves from
#'   PrepObject or \code{Nour_pal}.
#' @param reduction Character. Reduction name (case-insensitive).
#' @param pt.size Numeric. Point size. Default \code{0.1}.
#' @param label.size Numeric. Label text size. Default \code{3}.
#' @param bar.width Numeric. Bar width in the trend plot. Default \code{0.6}.
#' @param legendnrow Integer, vector, or \code{"auto"} (default). Legend rows
#'   (when \code{legend.direction = "horizontal"}). \code{"auto"} picks the
#'   fewest rows that keep the legend from forcing the page wider (for
#'   \code{legend.side = "bottom"}/\code{"top"}) or taller (for
#'   \code{"left"}/\code{"right"}) than the UMAP panel grid itself - with a
#'   small fixed row count, a `group.by` with many levels used to squeeze the
#'   panels into a sliver of a very wide, short PDF. When \code{group.by} has
#'   multiple variables, pass a vector positionally or named by variable; a
#'   single value (including \code{"auto"}) applies to all.
#' @param legend.side Character. Where to place the legend panel: \code{"bottom"}
#'   (default), \code{"top"}, \code{"left"}, or \code{"right"}.
#' @param legend.direction Character. Internal layout of legend entries:
#'   \code{"horizontal"} (default, entries in rows) or \code{"vertical"}
#'   (entries stacked; a legend with more than 12 entries wraps into extra
#'   columns instead of becoming one very tall column).
#' @param show_counts Logical. Append the number of cells (spots, nuclei, ...)
#'   in each group to its legend entry, e.g. \code{Microglia (12,345)}. Counts
#'   cover the cells plotted, so they follow any subsetting. Default \code{FALSE}.
#' @param vector_merge Logical or `"auto"`. **Off by default; turning it on is an active
#'   choice.** Draws each group's cells as ONE merged vector path instead of one shape per
#'   cell, which makes the saved PDF smaller without rasterizing (it stays vector). The
#'   cost is real: each group becomes a solid block painted in legend order (later groups
#'   on top), so where groups overlap the later one hides the earlier one instead of the
#'   cells being interleaved, and groups can look MORE SEPARATED than the data are. Use it
#'   only when file size forces it, and say so. When on, the figure legend states it.
#'   `TRUE`/`"always"` turns it on; `"auto"` turns it on only at or above
#'   `vector_merge_threshold` cells; `FALSE`/`"never"` (default) keeps individual cells.
#' @param point.alpha Numeric in 0 to 1. Opacity of the cells. Default `1`, so each
#'   cell is exactly its legend color (earlier versions used `0.7`, which made
#'   sparse cells look lighter than the legend and saturate where they overlapped).
#'   Lower it (for example `0.7`) to see density in crowded regions. Cells are drawn
#'   in a fixed random order so overlapping clusters are not hidden by plotting order.
#'   The legend keys are always fully opaque.
#' @param draw.order `NULL`, `"size"`, `"levels"` or a character vector of group levels. The
#'   order cells are painted in, which decides which group is visible where groups overlap
#'   (later = on top). `NULL` (default): cells are drawn in a fixed random order, so no group
#'   is systematically on top, and `vector_merge` groups are painted in legend order.
#'   `"size"`: largest group first, smallest last, so small groups are never buried.
#'   `"levels"`: legend order. A vector of levels: those groups are drawn last (the last
#'   one on top), the rest before them. Any non-default order changes what the eye sees at
#'   overlaps, so it is stated in the `.legend` text and the PDF metadata.
#' @param cull.hidden Logical. **Off by default; an active choice.** For very large objects:
#'   do not draw cells that are completely hidden under other cells. With opaque cells only
#'   the top-most cell in each tiny spot is visible, so the picture is what the full plot
#'   shows (at a resolution finer than the dots), and because cells are drawn in a fixed
#'   random order the mixing of groups is kept. The saved file is much smaller and faster to
#'   open (about 5 times smaller at 1 million cells in our benchmark), but it **does not
#'   contain every cell**: anyone zooming in, selecting dots or counting them works from a
#'   subset. Ignored when `point.alpha < 1`. When on, this is stated in a footnote below the
#'   figure, in the `.legend` file (with drawn/total cells per group) and in the PDF
#'   metadata; a warning is given if a group is mostly hidden. Do not use a simplified
#'   figure to argue that clusters are cleaner than they are.
#' @param drawing.footnote Logical. When `cull.hidden` or `vector_merge` is used, print a short
#'   disclosure as a footnote below the figure, outside the plot area (so it can be cropped).
#'   Default `TRUE`. `FALSE` removes it; the `.legend` text is always written.
#' @param embed.legend `NULL`, `TRUE`, `FALSE` or `"auto"`. Write the figure legend into the saved
#'   PDF (Document Properties Subject/Keywords, a custom `scSidekickLegend` entry readable with
#'   `pdftools::pdf_info()`, and the XMP description that Illustrator and Acrobat read). `NULL`
#'   (default) follows `PrepObject(embed.legend = )`, then `options(scSidekick.embed.legend = )`,
#'   then `TRUE`; `"auto"` embeds only when the drawing was simplified. A simplified figure
#'   (`cull.hidden`, `vector_merge`) always reports it. The file is checked afterwards and left
#'   unchanged if anything goes wrong.
#' @param vector_merge_threshold Integer. Cell count at which
#'   `vector_merge = "auto"` turns itself on (it is never on unless you ask). Default `100000`.
#' @param legendtitle Character or \code{NA}. Legend title.
#' @param trend_width Numeric. Relative width of the trend panel vs. one UMAP
#'   column. Default \code{1}.
#' @param split.col.levels Character vector. Explicit ordering for
#'   \code{split.by} levels.
#' @param width Numeric or \code{NULL}. Saved PDF width in inches. \code{NULL}
#'   (default) auto-sizes to fit the panel grid and the legend.
#' @param height Numeric or \code{NULL}. Saved PDF height in inches. \code{NULL}
#'   (default) auto-sizes from the number of rows plus the legend strip.
#' @param output_dir Character or \code{NULL}. Directory to save a PDF.
#' @param object_name Character. Output file-name prefix.
#' @param subset_name Character. Optional second prefix.
#' @param file_name Character or \code{NULL}. Base name (no extension) for the
#'   saved PDF. \code{NULL} (default) auto-deduces from \code{object_name},
#'   \code{subset_name}, \code{group.by}, \code{split.by}, and \code{row.by}.
#' @param timestamp Logical. When \code{TRUE}, append a
#'   \code{_YYYYMMDD-HHMMSS} stamp to the saved file name so repeated runs are
#'   versioned instead of overwriting the previous PDF. Default \code{FALSE}.
#' @param join_plots Logical. When \code{group.by} has more than one variable,
#'   combine the per-variable plots into a \emph{single} figure / PDF instead of
#'   one file each. Default \code{FALSE}.
#' @param join_nrow,join_ncol Integer or \code{NULL}. Grid layout for
#'   \code{join_plots}. \code{NULL} auto-arranges into a near-square grid.
#' @param ... Ignored (forward compatibility).
#'
#' @param autosave Logical or `NULL`. Whether to fall back to the output folder
#'   registered with [PrepObject()] when `output_dir` is not given. `NULL`
#'   (default) follows the object's `AutoSavePlots` setting; `TRUE` saves to
#'   the registered folder even if `AutoSavePlots` is off; `FALSE` never uses it.
#'   Has no effect when `output_dir` is supplied (an explicit folder is always
#'   used) and does not turn `output_dir = NULL` into a save.
#' @param col.split,row.split Deprecated aliases of `split.by` and `row.by` in
#'   `PlotGridUMAP()`.
#' @param split.cols,split.rows Deprecated aliases of `split.by` and `row.by` in
#'   `PlotTrendAndUMAP()` (`split.rows = "all"` means no row split).
#' @param legendmargin Accepted for backward compatibility and ignored.
#' @param plotwidths Deprecated. Numeric vector `c(trend, umap)`; its first
#'   value is used as `trend_width`.
#' @return A \code{patchwork} combined plot.  With multiple \code{group.by} and
#'   \code{join_plots = FALSE}, a named list of plots (one per variable).
#' @export
#'
#' @examplesIf requireNamespace("Seurat", quietly = TRUE)
#' pbmc <- SeuratObject::pbmc_small
#' PlotDimPlots(pbmc, group.by = "RNA_snn_res.1", split.by = "groups",
#'              reduction = "tsne", pt.size = 1)
PlotDimPlots <- function(seurat_object,
                          group.by         = NULL,
                          split.by         = NULL,
                          row.by           = NULL,
                          number_labels    = FALSE,
                          show_trend       = FALSE,
                          show_labels      = FALSE,
                          label.by         = NULL,
                          colors           = NULL,
                          reduction        = "umap",
                          pt.size          = 0.1,
                          label.size       = 3,
                          bar.width        = 0.6,
                          legendnrow       = "auto",
                          legend.side      = "bottom",
                          legend.direction = "horizontal",
                          legendtitle      = NA,
                          trend_width      = 1,
                          split.col.levels = NULL,
                          width            = NULL,
                          height           = NULL,
                          join_plots       = FALSE,
                          join_nrow        = NULL,
                          join_ncol        = NULL,
                          output_dir       = NULL,
                          object_name      = "",
                          subset_name      = "",
                          file_name        = NULL,
                          timestamp        = FALSE,
                          show_counts      = FALSE,
                          vector_merge     = FALSE,
                          vector_merge_threshold = 100000L,
                          point.alpha      = 1,
                          draw.order       = NULL,
                          cull.hidden      = FALSE,
                          drawing.footnote = TRUE,
                          embed.legend     = NULL,
                          autosave = NULL,
                          ...) {

  # -- Walk-up PrepObject defaults --------------------------------------------
  # NA_character_ is a sentinel passed by the outer join call meaning
  # "explicitly no save: do not walk up". Convert it to NULL before use.
  # An explicit output_dir = NULL from the user also means "show, don't save."
  # Walk up only when the caller omitted the argument entirely.
  if (identical(output_dir, NA_character_)) {
    output_dir <- NULL
  } else if (missing(output_dir)) {
    output_dir <- if (.nk_autosave(seurat_object, autosave))
      .nk_setting(seurat_object, "output_dir") else NULL
  }
  object_name <- if (nchar(object_name) > 0) object_name else
    .nk_setting(seurat_object, "object_name") %||% ""
  group.by <- group.by %||% .nk_setting(seurat_object, "group.by") %||%
    stop("'group.by' is required. Provide it directly or store via PrepObject().")
  # Use %||% (NULL-check) rather than missing() so an explicit split.by value
  # is always respected regardless of whether the call comes from the console,
  # a lapply, or the multi-group recursive path.
  # split.by is optional, so an explicit split.by = NULL must mean "no split";
  # the registered default is used only when the argument is omitted.
  if (missing(split.by)) split.by <- .nk_setting(seurat_object, "split.by")
  .nk_warn_donor(seurat_object)

  # -- Multiple group.by ------------------------------------------------------
  if (length(group.by) > 1L) {

    # Build one plot per variable. In join mode they are NOT saved individually
    # (output_dir = NULL) and width/height apply to the COMBINED figure, not
    # each panel; otherwise each variable saves its own PDF as before.
    sub_dir <- if (isTRUE(join_plots)) NA_character_ else output_dir

    plots <- lapply(seq_along(group.by), function(i) {
      gb <- group.by[i]
      # legendnrow may be a single number (applies to all), a vector aligned
      # positionally with group.by, or a vector named by variable
      gb_legendnrow <- if (!is.null(names(legendnrow)) && gb %in% names(legendnrow)) {
        legendnrow[[gb]]
      } else {
        legendnrow[[((i - 1) %% length(legendnrow)) + 1]]
      }
      PlotDimPlots(
        seurat_object    = seurat_object,
        group.by         = gb,
        split.by         = split.by,
        row.by           = row.by,
        number_labels    = number_labels,
        show_trend       = show_trend,
        show_labels      = show_labels,
        label.by         = label.by,
        colors           = colors,
        reduction        = reduction,
        pt.size          = pt.size,
        label.size       = label.size,
        bar.width        = bar.width,
        legendnrow       = gb_legendnrow,
        legend.side      = legend.side,
        legend.direction = legend.direction,
        legendtitle      = legendtitle,
        trend_width      = trend_width,
        split.col.levels = split.col.levels,
        width            = if (isTRUE(join_plots)) NULL else width,
        height           = if (isTRUE(join_plots)) NULL else height,
        output_dir       = sub_dir,
        object_name      = object_name,
        subset_name      = subset_name,
        file_name        = if (isTRUE(join_plots)) NULL else file_name,
        timestamp        = timestamp,
        show_counts      = show_counts,
        vector_merge     = vector_merge,
        vector_merge_threshold = vector_merge_threshold,
        point.alpha      = point.alpha,
        draw.order       = draw.order,
        cull.hidden      = cull.hidden,
        drawing.footnote = drawing.footnote,
        embed.legend     = embed.legend
      )
    })
    names(plots) <- group.by

    if (!isTRUE(join_plots)) return(invisible(plots))

    # -- Join: tile every per-variable plot into one figure ------------------
    n <- length(plots)
    if (is.null(join_ncol) && is.null(join_nrow)) {
      ncol_j <- ceiling(sqrt(n)); nrow_j <- ceiling(n / ncol_j)
    } else if (is.null(join_ncol)) {
      nrow_j <- join_nrow; ncol_j <- ceiling(n / nrow_j)
    } else {
      ncol_j <- join_ncol; nrow_j <- ceiling(n / ncol_j)
    }

    combined <- patchwork::wrap_plots(plots, nrow = nrow_j, ncol = ncol_j)

    ctx <- .nk_legend_context(seurat_object, cells = .nk_reduction_cells(seurat_object, reduction),
                              cells.from = paste0("those with ", reduction, " coordinates"))
    legend_txt <- paste0(
      .nk_obs_sentence(ctx,
                       reduction = reduction,
                       group.by  = group.by,
                       split.by  = split.by),
      ", arranged in a ", nrow_j, " x ", ncol_j, " grid. ",
      "Each panel shares a single color legend keyed to ",
      paste(group.by, collapse = " and "), "."
    )
    simps <- Filter(Negate(is.null), lapply(plots, attr, "nk_simplified"))
    simp_j <- if (length(simps)) list(
      legend   = paste(unique(vapply(simps, `[[`, "", "legend")), collapse = ""),
      footnote = paste(unique(vapply(simps, `[[`, "", "footnote")), collapse = " "),
      subject  = paste(unique(vapply(simps, `[[`, "", "subject")), collapse = " "),
      keywords = paste(unique(unlist(strsplit(vapply(simps, `[[`, "", "keywords"), "; "))), collapse = "; "))
    if (!is.null(simp_j)) legend_txt <- paste0(legend_txt, " ", simp_j$legend)
    attr(combined, "legend_text") <- legend_txt

    if (!is.null(output_dir)) {
      dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
      fname <- .nk_resolve_pdf_name(
        file_name,
        c(object_name, subset_name, split.by, row.by,
          paste(group.by, collapse = "-"), "DimPlots"),
        timestamp
      )
      fpath <- file.path(output_dir, paste0(fname, ".pdf"))

      # Per-plot footprint (same split.by/row.by for all) -> tile it.
      one_dim <- attr(plots[[1]], "nk_pdf_dims") %||% c(8, 6)
      pdf_w <- width  %||% (ncol_j * one_dim[1])
      pdf_h <- height %||% (nrow_j * one_dim[2])
      if (!is.null(simp_j) && isTRUE(drawing.footnote)) {
        fn <- .nk_add_footnote(combined, simp_j$footnote, pdf_w)
        combined <- fn$plot
        if (is.null(height)) pdf_h <- pdf_h + fn$extra_h
      }

      grDevices::pdf(fpath, width = pdf_w, height = pdf_h)
      print(combined)
      grDevices::dev.off()
      message("scSidekick: Saved to ", fpath,
              " (", round(pdf_w, 1), " x ", round(pdf_h, 1), " in)")
      .write_legend_sidecar(fpath, legend_txt, embed = FALSE)
      .nk_embed_after_save(fpath, legend_txt, simp_j, embed.legend, seurat_object)
      return(invisible(combined))
    }
    return(combined)
  }

  # -- Embeddings (case-insensitive) ------------------------------------------
  raw_emb  <- .resolve_emb(seurat_object, reduction)
  emb      <- as.data.frame(raw_emb[, 1:2, drop = FALSE])
  dim_labs <- colnames(raw_emb)[1:2]
  colnames(emb) <- c("Dim1", "Dim2")

  # -- Metadata ---------------------------------------------------------------
  has_split <- !is.null(split.by)
  meta      <- seurat_object@meta.data
  req_cols  <- unique(c(group.by, if (has_split) split.by, row.by))
  .nk_check_columns(c(group.by = group.by, split.by = if (has_split) split.by, row.by = row.by),
                    seurat_object, frame = environment())

  dat <- cbind(emb, meta[rownames(emb), req_cols, drop = FALSE])

  grp_lvls  <- if (is.factor(meta[[group.by]])) levels(meta[[group.by]])
               else sort(unique(as.character(meta[[group.by]])))
  dat$Group <- factor(as.character(dat[[group.by]]), levels = grp_lvls)

  if (has_split) {
    col_lvls     <- if (!is.null(split.col.levels)) split.col.levels
                    else if (is.factor(meta[[split.by]])) levels(meta[[split.by]])
                    else sort(unique(as.character(meta[[split.by]])))
    dat$ColSplit <- factor(as.character(dat[[split.by]]), levels = col_lvls)
  } else {
    col_lvls     <- group.by   # single panel; title = variable name
    dat$ColSplit <- factor(group.by, levels = col_lvls)
  }

  has_row <- !is.null(row.by)
  if (has_row) {
    row_lvls     <- if (is.factor(meta[[row.by]])) levels(meta[[row.by]])
                    else sort(unique(as.character(meta[[row.by]])))
    dat$RowSplit <- factor(as.character(dat[[row.by]]), levels = row_lvls)
  } else {
    row_lvls <- "All"   # single synthetic row for no-row case
  }

  n_rows <- length(row_lvls)

  # -- Colors -----------------------------------------------------------------
  colors <- colors %||% .nk_colors(seurat_object, group.by) %||%
    stats::setNames(
      Nour_pal(if (length(grp_lvls) <= 8) "all" else "spectrum")(length(grp_lvls)),
      grp_lvls
    )
  leg_title    <- if (is.na(legendtitle)) group.by else legendtitle
  num_pad      <- sprintf("%02d", seq_along(grp_lvls))
  # Numbering is strictly opt-in via number_labels - it used to apply
  # (unpadded) even when number_labels = FALSE, so show_labels = TRUE alone
  # showed bare numbers ("1", "2", ...) at centroids instead of the actual
  # cluster names, with no way to turn that off short of also hiding labels.
  # number_labels = TRUE: legend shows "01. Full Name"; centroid shows "01".
  # number_labels = FALSE (default): legend and centroids both show the
  # actual cluster name, unnumbered.
  legend_labels <- if (number_labels) {
    stats::setNames(paste0(num_pad, ". ", grp_lvls), grp_lvls)
  } else {
    stats::setNames(grp_lvls, grp_lvls)
  }
  # show_counts: "Name (n)" in the legend (centroid labels stay unchanged).
  # Counts are the cells plotted, so they follow any subsetting.
  if (isTRUE(show_counts))
    legend_labels <- .nk_count_labels(legend_labels, dat$Group)
  num_lookup <- if (number_labels) {
    stats::setNames(num_pad, grp_lvls)        # "01", "02", ... on centroids
  } else {
    stats::setNames(grp_lvls, grp_lvls)       # actual cluster name on centroids
  }

  # -- Centroids (only when show_labels = TRUE) -------------------------------
  centroid_df <- NULL
  if (show_labels) {
    c_grp <- if (has_row) dplyr::group_by(dat, RowSplit, ColSplit, Group)
             else         dplyr::group_by(dat, ColSplit, Group)
    centroid_df <- dplyr::summarize(c_grp,
      Dim1 = stats::median(Dim1), Dim2 = stats::median(Dim2), .groups = "drop")
    centroid_df <- dplyr::mutate(centroid_df,
      LabelNum = num_lookup[as.character(Group)])
    centroid_df <- centroid_df[!is.na(centroid_df$LabelNum), , drop = FALSE]
  }

  # -- Per-row column map ----------------------------------------------------
  # Choose the column layout per row based on how split.by relates to row.by:
  #
  #   Nested design  (e.g. Sample within Response): each split.by level occurs
  #     in exactly one row.by level. Show only the columns that belong to each
  #     row, packed left and padded at the end (like PlotSpatialDimPlots) so no
  #     interior empty panels appear.
  #
  #   Crossed design (e.g. Sex x AD): a split.by level occurs in more than one
  #     row. Show ALL split-by columns in every row so absent combinations
  #     render as titled empty panels and columns stay aligned across rows.
  #
  # The design is detected automatically from the data.
  if (has_row) {
    present_by_row <- lapply(row_lvls, function(rl) {
      sub <- dat[as.character(dat$RowSplit) == rl, , drop = FALSE]
      intersect(col_lvls, unique(as.character(sub$ColSplit)))
    })
    names(present_by_row) <- row_lvls
    # Count how many rows each split level appears in; nested => all counts 1.
    col_row_counts <- table(unlist(present_by_row))
    is_nested      <- length(col_row_counts) > 0 && all(col_row_counts <= 1L)
    row_col_map <- if (is_nested) present_by_row
                   else stats::setNames(rep(list(col_lvls), length(row_lvls)), row_lvls)
  } else {
    row_col_map <- list(All = col_lvls)
  }
  max_cols <- max(vapply(row_col_map, length, integer(1)))

  # Panel-grid dims, computed once here and reused below both to resolve
  # legendnrow = "auto" (needed before .make_umap() builds the guide that
  # reads it directly - guide_legend(nrow =) needs a number) and to budget
  # .cat_legend_dims() for the "Auto PDF size" block.
  grid_w_in <- max_cols * 3 + (if (show_trend) trend_width * 2 + 1 else 0) + 1
  grid_h_in <- n_rows * 3
  if (identical(legendnrow, "auto")) {
    entry_w    <- 0.45 + max(nchar(as.character(legend_labels)), 1L) * 0.075
    legendnrow <- .nk_auto_legend_rows(
      length(grp_lvls), entry_w, legend.side,
      budget = if (legend.side %in% c("bottom", "top")) grid_w_in else grid_h_in)
  }

  # vector_merge: for a very large `group.by`, draw each color's points as one
  # merged vector path instead of one shape per cell, to keep the saved PDF
  # smaller without rasterizing. See vector_merge.R for the size/quality
  # trade-off this makes (it changes how densely overlapping colors blend).
  draw_info <- .nk_draw_order(grp_lvls, table(dat$Group), draw.order)
  use_merge <- .nk_use_vector_merge(vector_merge, ncol(seurat_object), vector_merge_threshold)
  if (use_merge)
    message("scSidekick: vector_merge is ON - each group is drawn as ONE merged vector path, ",
            "so groups are painted as blocks in legend order (later groups on top) and cells ",
            "of different groups that overlap are NOT interleaved. Clusters can look more ",
            "separated than they are. This is stated in the figure legend.")

  # cull.hidden: omit cells that are completely hidden under other cells. Only
  # valid for opaque points (transparent cells still show through each other).
  # The grid is tied to the DOT size (a quarter of a dot diameter), not to the
  # data: a coarser grid leaves visible gaps between dots when the PDF is zoomed.
  cull_on <- isTRUE(cull.hidden)
  if (cull_on && point.alpha < 1) {
    message("scSidekick: cull.hidden is ignored because point.alpha < 1 (transparent cells ",
            "show through each other, so no cell is truly hidden).")
    cull_on <- FALSE
  }
  cull_cell_pt  <- 0.25 * 0.75 * (pt.size * ggplot2::.pt + 0.5 * ggplot2::.stroke / 2)
  cull_panel_pt <- 72 * (if (!is.null(width)) max(1, width / max_cols) else 3)
  cull_stats <- new.env()
  cull_stats$total <- cull_stats$drawn <- stats::setNames(numeric(length(grp_lvls)), grp_lvls)
  if (cull_on)
    message("scSidekick: cull.hidden is ON - cells completely hidden under other cells are not ",
            "drawn, so the PDF does not contain every cell. This is stated in a footnote below the ",
            "figure, in the .legend file and in the PDF metadata.")

  # -- Internal: one UMAP panel -----------------------------------------------
  .make_umap <- function(panel_dat, title_txt, centroid_sub = NULL,
                          show_legend_here = FALSE) {
    # Cells are drawn in a fixed random order (not data order), so with opaque
    # points no cluster is systematically painted on top of the others where
    # they overlap. The seed is local; the user's RNG state is untouched.
    if (nrow(panel_dat) > 1L)
      panel_dat <- panel_dat[.surv_with_seed(1L, sample.int(nrow(panel_dat))), , drop = FALSE]
    # draw.order: a set painting order (later = on top). Listed groups come last;
    # the others keep the random mixing (or, merged, legend order). Re-leveling
    # Group sets the order of merged groups; the legend order is fixed by the scale.
    if (!is.null(draw_info) && nrow(panel_dat) > 1L) {
      rk <- stats::setNames(match(draw_info$levels, draw_info$listed, nomatch = 0L), draw_info$levels)
      panel_dat <- panel_dat[order(rk[as.character(panel_dat$Group)]), , drop = FALSE]
      panel_dat$Group <- factor(as.character(panel_dat$Group), levels = draw_info$levels)
    }
    # Merged groups are painted as one block per color, not in the row order set
    # above. Put the rows in that painting order, because cull.hidden keeps the
    # last row of each grid cell as the visible one.
    if (use_merge && nrow(panel_dat) > 1L) {
      lv  <- if (is.null(draw_info)) grp_lvls else draw_info$levels
      col <- if (is.null(names(colors))) colors[match(lv, grp_lvls)] else colors[lv]
      rk  <- stats::setNames(match(col, unique(col)), lv)
      panel_dat <- panel_dat[order(rk[as.character(panel_dat$Group)]), , drop = FALSE]
    }
    if (cull_on && !show_legend_here && nrow(panel_dat) > 1L) {
      g  <- max(50, ceiling(cull_panel_pt / cull_cell_pt))
      rx <- diff(range(panel_dat$Dim1)); ry <- diff(range(panel_dat$Dim2))
      ix <- if (rx > 0) floor((panel_dat$Dim1 - min(panel_dat$Dim1)) / rx * g) else 0
      iy <- if (ry > 0) floor((panel_dat$Dim2 - min(panel_dat$Dim2)) / ry * g) else 0
      keep <- !duplicated(ix * (g + 1) + iy, fromLast = TRUE)   # last drawn = the visible one
      tot  <- table(factor(as.character(panel_dat$Group), levels = grp_lvls))
      drw  <- table(factor(as.character(panel_dat$Group[keep]), levels = grp_lvls))
      cull_stats$total <- cull_stats$total + as.numeric(tot[grp_lvls])
      cull_stats$drawn <- cull_stats$drawn + as.numeric(drw[grp_lvls])
      panel_dat <- panel_dat[keep, , drop = FALSE]
    }
    point_layer <- if (use_merge)
      .nk_geom_point_merged(size = pt.size, alpha = point.alpha)
    else
      ggplot2::geom_point(size = pt.size, alpha = point.alpha)
    p <- ggplot2::ggplot(panel_dat,
                         ggplot2::aes(x = Dim1, y = Dim2, color = Group)) +
      point_layer +
      ggplot2::scale_color_manual(
        values = colors,
        labels = legend_labels,
        # name the levels explicitly so a panel with no cells (e.g. a donor x
        # condition combination that does not exist) still matches the colors
        # instead of warning "No shared levels found" when it is drawn
        limits = grp_lvls,
        drop   = FALSE
      ) +
      ggplot2::labs(x = dim_labs[1], y = dim_labs[2]) +
      ggplot2::ggtitle(title_txt) +
      ggplot2::theme_classic() +
      ggplot2::scale_y_continuous(breaks = NULL) +
      ggplot2::scale_x_continuous(breaks = NULL) +
      ggplot2::theme(
        strip.background = ggplot2::element_blank(),
        plot.title       = ggplot2::element_text(hjust = 0.5, face = "bold",
                                                 size = 13),
        panel.border     = ggplot2::element_rect(color = "darkgray", fill = NA),
        # axis.line is blank: panel.border already provides the frame, and
        # having both creates double-lines at edges that visually clip points.
        axis.line        = ggplot2::element_blank()
      )

    if (!is.null(centroid_sub) && nrow(centroid_sub) > 0)
      p <- p + ggrepel::geom_text_repel(
        data         = centroid_sub,
        ggplot2::aes(x = Dim1, y = Dim2, label = LabelNum),
        color        = "black", size = label.size, fontface = "bold",
        max.overlaps = Inf, segment.size = 0.3,
        bg.color     = "white", bg.r = 0.1, inherit.aes = FALSE
      )

    if (!show_legend_here) {
      p <- p + Seurat::NoLegend()
    } else {
      lgd_pos <- if (legend.side %in% c("bottom", "top")) "bottom" else "right"
      p <- p +
        ggplot2::guides(color = ggplot2::guide_legend(
          override.aes   = list(size = 5, alpha = 1),
          nrow           = if (legend.direction == "horizontal") legendnrow else NULL,
          ncol           = if (legend.direction == "vertical")   .nk_vertical_ncol(length(grp_lvls)) else NULL,
          title.position = "top",
          title          = leg_title
        )) +
        ggplot2::theme(legend.position  = lgd_pos,
                       legend.direction = legend.direction)
    }
    p
  }

  # -- Helpers: trend data + plot --------------------------------------------
  # (defined here so they are available whether or not show_trend is TRUE)

  # Build bar + area data for one row group with LOCAL column numbering
  .trend_data <- function(row_dat, rc_lvls) {
    num_map <- stats::setNames(seq_along(rc_lvls), as.character(rc_lvls))
    bd <- dplyr::group_by(row_dat, ColSplit, Group, .drop = FALSE)
    bd <- dplyr::summarize(bd, Count = dplyr::n(), .groups = "drop")
    bd <- dplyr::group_by(bd, ColSplit)
    bd <- dplyr::mutate(bd,
      Fraction = Count / pmax(sum(Count), 1L),
      ColNum   = num_map[as.character(ColSplit)]
    )
    ad <- dplyr::bind_rows(
      dplyr::mutate(bd, X_Position = ColNum - bar.width / 2),
      dplyr::mutate(bd, X_Position = ColNum + bar.width / 2)
    )
    ad <- dplyr::arrange(ad, ColNum, X_Position)
    list(bar = bd, area = ad, num_map = num_map, rc_lvls = rc_lvls)
  }

  # Build one trend ggplot from pre-built data
  .make_trend <- function(td, show_y_label = TRUE) {
    ggplot2::ggplot() +
      ggplot2::geom_area(
        data    = td$area,
        ggplot2::aes(x = X_Position, y = Fraction, fill = Group),
        alpha   = 0.5, position = "stack", color = "darkgray"
      ) +
      ggplot2::geom_bar(
        data    = td$bar,
        ggplot2::aes(x = ColNum, y = Fraction, fill = Group),
        stat = "identity", position = "stack",
        width = bar.width, alpha = 1, color = "black", linewidth = 0.2
      ) +
      ggplot2::scale_fill_manual(values = colors, labels = legend_labels) +
      ggplot2::scale_y_continuous(labels = scales::percent, expand = c(0, 0)) +
      ggplot2::scale_x_continuous(
        breaks = td$num_map, labels = td$rc_lvls, expand = c(0, 0)
      ) +
      ggplot2::theme_classic() +
      ggplot2::labs(y = if (show_y_label) "Percentage" else NULL, x = NULL) +
      ggplot2::theme(
        axis.text.x     = ggplot2::element_text(angle = 45, hjust = 1,
                                                size = 11, color = "black"),
        axis.text.y     = ggplot2::element_text(color = "black"),
        legend.position = "none",
        # b = 30 gives rotated x-axis labels room; patchwork will add matching
        # top whitespace so the trend panel aligns with UMAP panel areas.
        plot.margin     = ggplot2::margin(r = 10, b = 30)
      )
  }

  # -- Build individual UMAP panels per row ----------------------------------
  # Keeping them as individual ggplots (not pre-assembled with ggarrange) lets
  # patchwork align their panel areas with the trend panel in the same row.
  umap_panels_by_row <- stats::setNames(
    lapply(row_lvls, function(rl) {
      row_dat <- if (has_row) dat[as.character(dat$RowSplit) == rl, , drop = FALSE]
                 else dat
      cols_here <- row_col_map[[rl]]

      panels <- lapply(cols_here, function(cv) {
        pd  <- row_dat[as.character(row_dat$ColSplit) == cv, , drop = FALSE]
        ctr <- if (!is.null(centroid_df)) {
          if (has_row) centroid_df[centroid_df$ColSplit == cv &
                                   centroid_df$RowSplit == rl, ]
          else         centroid_df[centroid_df$ColSplit == cv, ]
        } else NULL
        .make_umap(pd, cv, ctr, show_legend_here = FALSE)
      })

      # Pad shorter rows with invisible blank panels
      while (length(panels) < max_cols)
        panels[[length(panels) + 1L]] <- .blank_panel()

      panels
    }),
    row_lvls
  )

  # -- Build trend row plots (optional) --------------------------------------
  trend_row_plots <- if (show_trend) {
    lapply(seq_along(row_lvls), function(i) {
      rl      <- row_lvls[i]
      row_dat <- if (has_row) dat[as.character(dat$RowSplit) == rl, , drop = FALSE]
                 else dat
      td <- .trend_data(row_dat, row_col_map[[rl]])
      .make_trend(td, show_y_label = (i == 1L))
    })
  } else NULL

  # -- Combine per row using patchwork (guarantees panel-area alignment) -----
  # patchwork reads each ggplot's gtable and adds matching whitespace so that
  # data rectangles line up, even when plots have different title/axis heights.
  .make_row_combo <- function(i) {
    rl          <- row_lvls[i]
    umap_panels <- umap_panels_by_row[[rl]]

    # Flatten all content panels into one list (trend + UMAPs)
    content <- if (show_trend)
      c(list(trend_row_plots[[i]]), umap_panels)
    else
      umap_panels

    if (has_row) {
      # Add row label as a flat element at the same patchwork level, which avoids
      # ggpubr::annotate_figure() which only annotates the rightmost panel of a
      # wrap_plots result and destroys the multi-column structure.
      lbl <- patchwork::wrap_elements(
        full = grid::textGrob(rl, rot = 270,
                              gp = grid::gpar(fontface = "bold", fontsize = 14))
      )
      panels <- c(content, list(lbl))
      widths <- if (show_trend)
        c(trend_width, rep(1, max_cols), 0.1)
      else
        c(rep(1, max_cols), 0.1)
      patchwork::wrap_plots(panels, nrow = 1L, widths = widths)
    } else {
      widths <- if (show_trend) c(trend_width, rep(1L, max_cols)) else NULL
      patchwork::wrap_plots(content, nrow = 1L, widths = widths)
    }
  }

  row_combos <- lapply(seq_along(row_lvls), .make_row_combo)

  # Stack rows (single row: return as-is; multi-row: wrap with equal heights)
  inner <- if (n_rows == 1L) row_combos[[1L]]
           else patchwork::wrap_plots(row_combos, ncol = 1L,
                                      heights = rep(1L, n_rows))

  # -- Shared legend ----------------------------------------------------------
  lgd_plot   <- .make_umap(dat, "", centroid_sub = NULL, show_legend_here = TRUE)
  shared_lgd <- .nk_get_legend(lgd_plot)

  # Estimate the space the legend needs from the number of levels and the
  # longest label, so it is never squeezed into a fixed fraction (the old
  # ggarrange heights = c(1, 0.12) cropped large legends).
  leg_labels    <- legend_labels
  ld            <- .cat_legend_dims(length(grp_lvls), leg_labels, legend.direction, legendnrow,
                                    legend.side = legend.side,
                                    budget = if (legend.side %in% c("bottom", "top")) grid_w_in
                                             else grid_h_in)
  legend_w_in   <- ld[["w"]]
  legend_h_in   <- ld[["h"]]

  # -- Disclosure for simplified drawing (cull.hidden / vector_merge) -----------
  simp <- .nk_simplification(
    cull_stats = if (cull_on) list(drawn = cull_stats$drawn, total = cull_stats$total,
                                   cell_pt = cull_cell_pt) else NULL,
    merged = use_merge, unit = .nk_unit_label(seurat_object), draw = draw_info)
  if (!is.null(simp) && length(simp$low_groups))
    warning("cull.hidden: much less of ", paste(simp$low_groups, collapse = ", "),
            " is drawn than of the other groups (it is mostly hidden under other groups in this ",
            "plot). That is also true of the full plot, but check it before using this figure to ",
            "judge separation; the per-group counts are in the .legend file.", call. = FALSE)
  if (!is.null(simp) && cull_on)
    message("scSidekick: cull.hidden drew ", format(sum(cull_stats$drawn), big.mark = ","), " of ",
            format(sum(cull_stats$total), big.mark = ","), " cells.")

  # -- Final assembly via patchwork ------------------------------------------
  lgd_el <- patchwork::wrap_elements(full = shared_lgd)
  if (legend.side %in% c("bottom", "top")) {
    panels  <- if (legend.side == "bottom") list(inner, lgd_el) else list(lgd_el, inner)
    heights <- if (legend.side == "bottom")
      grid::unit.c(grid::unit(1, "null"), grid::unit(legend_h_in, "in"))
    else
      grid::unit.c(grid::unit(legend_h_in, "in"), grid::unit(1, "null"))
    result <- patchwork::wrap_plots(panels, ncol = 1, heights = heights)
  } else {
    panels <- if (legend.side == "right") list(inner, lgd_el) else list(lgd_el, inner)
    widths <- if (legend.side == "right")
      grid::unit.c(grid::unit(1, "null"), grid::unit(legend_w_in, "in"))
    else
      grid::unit.c(grid::unit(legend_w_in, "in"), grid::unit(1, "null"))
    result <- patchwork::wrap_plots(panels, nrow = 1, widths = widths)
  }

  # -- Auto PDF size (computed always so join mode can tile by it) ------------
  if (legend.side %in% c("bottom", "top")) {
    pdf_w <- width  %||% max(grid_w_in, legend_w_in)
    pdf_h <- height %||% (grid_h_in + legend_h_in + 0.5)
  } else {
    pdf_w <- width  %||% (grid_w_in + legend_w_in + 0.5)
    pdf_h <- height %||% max(grid_h_in, legend_h_in)
  }
  # Footnote below everything, outside the plot area (so it can be cropped).
  # On by default whenever the drawing was simplified; drawing.footnote = FALSE
  # removes it (the .legend text and PDF metadata are kept regardless).
  if (!is.null(simp) && isTRUE(drawing.footnote)) {
    fn <- .nk_add_footnote(result, simp$footnote, pdf_w)
    result <- fn$plot
    if (is.null(height)) pdf_h <- pdf_h + fn$extra_h
  }
  attr(result, "nk_pdf_dims") <- c(pdf_w, pdf_h)

  # -- Legend text (built once; used for the sidecar AND stamped on the
  #    returned object so InspectPlot() can describe it) ---------------------
  ctx <- .nk_legend_context(seurat_object, cells = rownames(dat),
                            cells.from = paste0("those with ", reduction, " coordinates"))
  legend_txt <- paste0(
    .nk_obs_sentence(ctx,
                     reduction = reduction,
                     group.by  = group.by,
                     split.by  = split.by,
                     row.by    = if (has_row) row.by else NULL),
    ". ",
    if (show_trend) "The leftmost panel shows the stacked cellular composition trend across levels. " else "",
    if (!is.null(simp)) simp$legend,
    if (!is.null(draw_info) && is.null(simp))
      paste0("Cells are drawn in a set order (", draw_info$text, "), so where groups overlap the ",
             "later group is the one that is visible. "),
    "A single shared color legend is shown ",
    switch(legend.side, bottom = "below", top = "above", left = "to the left of", "to the right of"),
    " the panels",
    if (isTRUE(show_counts)) paste0("; the number of ", ctx$unit, " in each group is given in parentheses") else "",
    if (show_labels)
      paste0("; cluster identities are marked with ",
             if (number_labels) "numeric labels keyed to the legend" else "name labels")
    else if (number_labels) "; the groups are numbered in the legend" else "",
    "."
  )
  attr(result, "legend_text") <- legend_txt
  attr(result, "nk_simplified") <- simp

  # -- Save or return ----------------------------------------------------------
  if (!is.null(output_dir)) {
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

    fname <- .nk_resolve_pdf_name(
      file_name, c(object_name, subset_name, group.by, split.by, row.by, "DimPlots"),
      timestamp
    )
    fpath <- file.path(output_dir, paste0(fname, ".pdf"))

    grDevices::pdf(fpath, width = pdf_w, height = pdf_h)
    print(result)
    grDevices::dev.off()
    message("scSidekick: Saved to ", fpath,
            " (", round(pdf_w, 1), " x ", round(pdf_h, 1), " in)")
    .write_legend_sidecar(fpath, legend_txt, embed = FALSE)
    .nk_embed_after_save(fpath, legend_txt, simp, embed.legend, seurat_object)
    return(invisible(result))
  }

  result
}


# =============================================================================
# Backward-compatible wrappers
# =============================================================================

#' @describeIn PlotDimPlots Deprecated - use \code{PlotDimPlots(show_trend=FALSE)}.
#' @export
PlotGridUMAP <- function(seurat_object,
                          group.by = NULL,
                          split.by  = NULL,
                          row.by    = NULL,
                          colors    = NULL,
                          reduction = "umap",
                          pt.size   = 0.1,
                          col.split = NULL,
                          row.split = NULL) {
  group.by <- .nk_require_group_by(seurat_object, group.by, "PlotGridUMAP")
  if (is.null(split.by) && !is.null(col.split)) split.by <- col.split
  if (is.null(row.by)   && !is.null(row.split)) row.by   <- row.split
  if (is.null(split.by)) stop("'split.by' (column variable) is required.")
  PlotDimPlots(seurat_object,
               group.by   = group.by,
               split.by   = split.by,
               row.by     = row.by,
               colors     = colors,
               reduction  = reduction,
               pt.size    = pt.size,
               show_trend = FALSE)
}

#' @describeIn PlotDimPlots Deprecated - use \code{PlotDimPlots(show_trend=TRUE)}.
#' @export
PlotTrendAndUMAP <- function(seurat_object,
                              group.by = NULL,
                              split.by         = NULL,
                              row.by           = NULL,
                              colors           = NULL,
                              reduction        = "umap",
                              pt.size          = 0.1,
                              bar.width        = 0.6,
                              label.size       = 3,
                              legendnrow       = "auto",
                              legendtitle      = NA,
                              trend_width      = 1,
                              legendmargin     = NULL,  # accepted for back-compat; not forwarded
                              plotwidths       = NULL,  # c(trend, umap): trend_width <- plotwidths[1]
                              split.col.levels = NULL,
                              split.cols       = NULL,
                              split.rows       = NULL) {
  group.by <- .nk_require_group_by(seurat_object, group.by, "PlotTrendAndUMAP")

  # -- Map legacy parameter names ---------------------------------------------
  if (is.null(split.by) && !is.null(split.cols)) split.by <- split.cols

  # split.rows = "all" (or NULL) means no row grouping; never treat "all" as
  # a metadata column name (which was the previous bug causing a crash).
  if (is.null(row.by) && !is.null(split.rows) && split.rows != "all")
    row.by <- split.rows

  if (is.null(split.by)) stop("'split.by' (column variable) is required.")

  # plotwidths = c(trend_frac, umap_frac): use the first value as trend_width
  # when the caller hasn't already set trend_width explicitly.
  if (!is.null(plotwidths) && trend_width == 1L)
    trend_width <- plotwidths[1L]

  PlotDimPlots(seurat_object,
               group.by         = group.by,
               split.by         = split.by,
               row.by           = row.by,
               show_trend       = TRUE,
               colors           = colors,
               reduction        = reduction,
               pt.size          = pt.size,
               bar.width        = bar.width,
               label.size       = label.size,
               legendnrow       = legendnrow,
               legendtitle      = legendtitle,
               trend_width      = trend_width,
               split.col.levels = split.col.levels)
}
