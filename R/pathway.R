# =============================================================================
# scSidekick GSEA pathway analysis wrapper

# Named AUC vector (descending) used to pre-rank one group's genes for fgsea.
# `logfc_thresh = NULL` keeps every tested gene - the standard way to run GSEA;
# a number drops genes with |logFC| below it first. Returns list(ranks,
# n_before, n_removed); `ranks` is NULL when the filter leaves nothing.
.nk_gsea_ranks <- function(de_all, cl, logfc_thresh = NULL) {
  de_cl    <- dplyr::filter(de_all, group == cl)
  n_before <- nrow(de_cl)
  if (!is.null(logfc_thresh))
    de_cl <- dplyr::filter(de_cl, abs(logFC) >= logfc_thresh)
  if (nrow(de_cl) == 0L)
    return(list(ranks = NULL, n_before = n_before, n_removed = n_before))
  ranks <- de_cl |>
    dplyr::arrange(dplyr::desc(auc)) |>
    dplyr::select(feature, auc) |>
    tibble::deframe()
  list(ranks = ranks, n_before = n_before, n_removed = n_before - nrow(de_cl))
}

# ---------------------------------------------------------------------------
# .gsea_ht()
# Internal helper: build one ComplexHeatmap NES heatmap with auto-sized PDF.
#
# Design choices:
#   - Diverging color (blue-white-red) symmetric around 0 - NES sign matters
#   - Cell height and font shrink gracefully for large matrices
#   - PDF dimensions computed from content so pathway names are never clipped
#   - heatmap_params (named list) are merged via modifyList so the caller can
#     override any default without repeating all arguments
# ---------------------------------------------------------------------------
.gsea_ht <- function(mat, title, filepath, heatmap_params = list(),
                     heatmap_colors = NULL, padj_mat = NULL,
                     width = NULL, height = NULL) {
  if (!requireNamespace("ComplexHeatmap", quietly = TRUE))
    stop("Package 'ComplexHeatmap' is required for GSEA heatmaps.")
  if (!requireNamespace("circlize", quietly = TRUE))
    stop("Package 'circlize' is required for GSEA heatmaps.")

  n_rows <- nrow(mat)
  n_cols <- ncol(mat)

  # Significance stars (each pathway x cluster cell already has its own padj
  # from that cluster's independent fgsea run - see the caller). Matches the
  # cell_fun pattern used by RunGSEA_pseudobulk's NES heatmaps.
  cell_fn <- NULL
  if (!is.null(padj_mat)) {
    pm_aligned <- padj_mat[rownames(mat), colnames(mat), drop = FALSE]
    stars_mat  <- ifelse(
      is.na(pm_aligned), "",
      ifelse(pm_aligned < 0.001, "***",
      ifelse(pm_aligned < 0.01,  "**",
      ifelse(pm_aligned < 0.05,  "*",  ""))))
    sf <- stars_mat   # captured in closure
    cell_fn <- function(j, i, x, y, width, height, fill) {
      s <- sf[i, j]
      if (nzchar(s))
        grid::grid.text(s, x, y, gp = grid::gpar(fontsize = 8, col = "black"))
    }
  }

  # Truncate very long pathway names so the PDF stays a manageable width
  max_rn_chars <- 80L
  long <- nchar(rownames(mat)) > max_rn_chars
  if (any(long))
    rownames(mat)[long] <- paste0(substr(rownames(mat)[long], 1L, max_rn_chars - 3L), "...")

  # Diverging color centered on 0 - matches the biological meaning of NES
  nes_lim <- max(1, min(4, max(abs(mat), na.rm = TRUE)))
  col_fun <- if (is.null(heatmap_colors)) {
    circlize::colorRamp2(
      c(-nes_lim, -nes_lim / 2, 0, nes_lim / 2, nes_lim),
      c("#007dd1", "#b3d9f5", "white", "#f5c08a", "#ab3000")
    )
  } else {
    heatmap_colors
  }

  # Adaptive cell size (pt): shrink for large matrices, cap for small ones
  cell_h_pt <- max(7,  min(14, 400 / max(n_rows, 1)))
  cell_w_pt <- max(12, min(25, 200 / max(n_cols, 1)))
  rn_fs     <- max(5,  min(9,  cell_h_pt * 0.75))   # row-name font size
  cn_fs     <- 9                                     # column-name font size
  cn_rot    <- 45                                    # column-name rotation

  # Effective row_names_side: honour caller override (default "right")
  eff_rn_side <- heatmap_params[["row_names_side"]] %||% "right"

  # PDF dimensions: size the device from the body PLUS the longest row name AND
  # the longest column name, so neither pathway names (rows) nor sample/cluster
  # names (columns, rotated 45 deg on the bottom) are ever clipped.
  # Use eff_rn_side so extra width goes to the side that actually shows names.
  .dims <- .heatmap_pdf_dims(
    body_w_in        = n_cols * cell_w_pt / 72,
    body_h_in        = n_rows * cell_h_pt / 72,
    row_names        = rownames(mat),
    col_names        = colnames(mat),
    row_fontsize     = rn_fs,
    col_fontsize     = cn_fs,
    row_names_side   = eff_rn_side,
    column_names_side = "bottom",
    column_names_rot = cn_rot,
    legend_in        = 1.2,
    title_in         = 0.4
  )
  pdf_h <- .dims$height
  pdf_w <- .dims$width

  default_args <- list(
    mat,
    name              = "NES",
    col               = col_fun,
    cluster_rows      = TRUE,
    cluster_columns   = FALSE,
    show_row_names    = TRUE,
    show_column_names = TRUE,
    row_names_gp      = grid::gpar(fontsize = rn_fs),
    column_names_gp   = grid::gpar(fontsize = 9),
    column_names_rot  = 45,
    column_title      = title,
    column_title_gp   = grid::gpar(fontsize = 10, fontface = "bold"),
    border            = FALSE,
    use_raster        = FALSE,
    cell_fun          = cell_fn,
    width             = grid::unit(n_cols * cell_w_pt, "pt"),
    height            = grid::unit(n_rows * cell_h_pt, "pt"),
    heatmap_legend_param = list(
      title         = "NES",
      at            = c(-nes_lim, 0, nes_lim),
      labels        = c(sprintf("%.1f", -nes_lim), "0", sprintf("%.1f", nes_lim)),
      legend_height = grid::unit(30, "mm"),
      title_gp      = grid::gpar(fontsize = 9),
      labels_gp     = grid::gpar(fontsize = 8)
    )
  )

  ht_args <- utils::modifyList(default_args, heatmap_params)
  ht      <- do.call(ComplexHeatmap::Heatmap, ht_args)

  grDevices::pdf(filepath, width = width %||% pdf_w, height = height %||% pdf_h)
  ComplexHeatmap::draw(ht, padding = grid::unit(c(5, 5, 5, 5), "mm"))
  grDevices::dev.off()

  invisible(ht)
}
#
# RunGSEA - runs Wilcoxon rank-sum DE (via presto::wilcoxauc), then fgsea
#   against one or more MSigDB collections, and produces per-cluster lollipop
#   plots and NES heatmaps. Returns a nested results list and optionally writes
#   CSVs + PDFs to disk.
#
# Replaces the ad-hoc setwd()-based scripts with a clean function interface.
# =============================================================================

#' Run GSEA pathway analysis on a Seurat object
#'
#' Performs the following steps for each combination of `label.by` (outer
#' loop) and `split.by` (inner loop) levels:
#' \enumerate{
#'   \item Subset the object to the current level.
#'   \item Run Wilcoxon rank-sum DE with [presto::wilcoxauc()].
#'   \item For each pathway database in `pathway_sets`, run
#'         [fgsea::fgsea()] using AUC scores as ranking statistics.
#'   \item Generate a lollipop NES plot (top/bottom 10 pathways per cluster).
#'   \item Build NES heatmaps showing top `top_n` pathways per cluster.
#' }
#'
#' **No `setwd()` calls are made.** All output paths are constructed from
#' `output_dir`.
#'
#' @param seurat_object A Seurat object.
#' @param group.by Character. Metadata column whose levels are compared within
#'   each subset (used as DE groups). Default `"Assignment"`.
#' @param split.by Character or `NULL`. Metadata column whose levels each get
#'   their own independent GSEA (e.g., run GSEA separately per broad cell type
#'   such as `"GlobalAssignment"`). `NULL` runs a single GSEA on the whole
#'   object (or on each `label.by` subset), comparing all `group.by` levels
#'   without any further cell-type subsetting. Default `"GlobalAssignment"`.
#' @param label.by Character or `NULL`. Outer metadata column for further
#'   subsetting (e.g., condition). `NULL` treats the whole object as one group.
#' @param gene_sets Named list of character vectors, where each name is a gene
#'   set label and each vector contains gene symbols. When supplied, MSigDB is
#'   not queried and `pathway_sets` is ignored. Takes priority over `deg_df`.
#'   Default `NULL`.
#' @param deg_df Data frame of differential expression results. When supplied
#'   (and `gene_sets` is `NULL`), gene sets are built by taking the top
#'   `deg_top_n` up- and down-regulated genes per group from this table. Columns
#'   are identified by `deg_gene_column`, `deg_group_column`, `deg_fc_column`,
#'   and `deg_padj_column`. Default `NULL`.
#' @param deg_gene_column Character. Column in `deg_df` containing gene symbols.
#'   Default `"feature"`.
#' @param deg_group_column Character. Column in `deg_df` containing the group
#'   label used to split genes into per-group sets. Default `"group"`.
#' @param deg_fc_column Character. Column in `deg_df` containing log-fold
#'   change values used to rank genes within each group. Default `"logFC"`.
#' @param deg_padj_column Character. Column in `deg_df` containing adjusted
#'   p-values used to filter genes before ranking. Default `"padj"`.
#' @param deg_padj_cutoff Numeric. Adjusted p-value threshold applied to
#'   `deg_df` rows before building gene sets. Default `0.05`.
#' @param deg_top_n Integer. Maximum number of genes per group taken from
#'   `deg_df` after filtering and ranking. Default `20`.
#' @param pathway_sets Named list of MSigDB gene-set databases to test. Each
#'   element is a list with a `category` field and an optional `subcategory`
#'   field; the element name becomes the short label used in output filenames
#'   and the return list. The default covers four curated collections:
#'   ```r
#'   list(
#'     Hallmark = list(category = "H"),
#'     KEGG     = list(category = "C2", subcategory = "CP:KEGG"),
#'     Reactome = list(category = "C2", subcategory = "CP:REACTOME"),
#'     WP       = list(category = "C2", subcategory = "CP:WIKIPATHWAYS")
#'   )
#'   ```
#'   Other useful collections (pass as additional list elements):
#'   \itemize{
#'     \item `list(category = "C2", subcategory = "CP:BIOCARTA")` - BioCarta
#'     \item `list(category = "C2", subcategory = "CP:PID")` - NCI Pathway
#'       Interaction Database
#'     \item `list(category = "C5", subcategory = "GO:BP")` - Gene Ontology
#'       Biological Process
#'     \item `list(category = "C5", subcategory = "GO:MF")` - GO Molecular
#'       Function
#'     \item `list(category = "C5", subcategory = "GO:CC")` - GO Cellular
#'       Component
#'     \item `list(category = "C7", subcategory = "IMMUNESIGDB")` - ImmuneSigDB
#'       (immune gene sets; recommended for immune datasets)
#'     \item `list(category = "C8")` - Cell-type signature gene sets
#'   }
#'   See `msigdbr::msigdbr_collections()` for the full catalog.
#' @param search_terms Optional keyword filter for gene-set names (case-
#'   insensitive, regex), applied after fetching each database in `pathway_sets`
#'   (or to the names of a custom `gene_sets` list). Two forms: a character
#'   vector is an OR search where any set matching at least one term is kept
#'   (e.g. `c("APOPTOSIS", "CELL_DEATH")`); a list of character vectors is a
#'   union of AND-groups where all terms in an element must appear in the same
#'   name (e.g. `list(c("T_CELL", "ACTIVATION"), "APOPTOSIS")`). Ignored when
#'   `deg_df` is supplied. `NULL` (default) tests all gene sets.
#' @param species Character. Species passed to [msigdbr::msigdbr()]. Must
#'   match the species names recognized by that function. Common values:
#'   \itemize{
#'     \item `"Homo sapiens"` - human (default)
#'     \item `"Mus musculus"` - mouse
#'     \item `"Rattus norvegicus"` - rat
#'     \item `"Danio rerio"` - zebrafish
#'   }
#'   Run `msigdbr::msigdbr_species()` for the complete list.
#' @param assay Character. Seurat assay for DE via `presto::wilcoxauc()`.
#'   Default `"RNA"`. For BPCells sketch workflows use `"sketch"`.
#' @param min_cells Integer. Skip subsets with fewer cells. Default `20`.
#'   A separate guard also skips any `(label, split)` combination that has
#'   fewer than 2 levels of `group.by` after subsetting - this prevents
#'   `presto::wilcoxauc` from crashing when e.g. one `label.by` level contains
#'   only one `group.by` category (e.g., a Cognitive.Status group with a single
#'   Sex). A message is emitted for each skipped combination.
#' @param padj_thresh Numeric. Adjusted p-value threshold applied to the
#'   fgsea PATHWAY results (which pathways are drawn in lollipop plots and
#'   marked significant in heatmaps). It is not a gene-level filter: genes are
#'   ranked without any p-value pre-filter. Default `0.05`.
#' @param logfc_thresh Numeric or `NULL`. Optional gene-level pre-filter: when
#'   a number, genes with `|logFC| < logfc_thresh` (Wilcoxon one-vs-rest log
#'   fold change) are removed from each group's ranked list before fgsea. The
#'   default `NULL` ranks ALL tested genes by AUC, which is the standard way
#'   to run GSEA (filtering genes first discards the low-signal end of the
#'   ranking that GSEA uses). Whatever is used is stated in the generated
#'   Methods text and recorded in the parameters file. In versions before
#'   1.3.0 this argument defaulted to `0.1` but was never applied; results are
#'   unchanged by this fix.
#' @param top_n Integer. Number of top and bottom pathways per cluster shown
#'   in summary heatmaps. Default `5`.
#' @param nes.cutoff Numeric. After selecting the union of top/bottom `top_n`
#'   pathways per cluster, rows whose maximum `|NES|` across all clusters falls
#'   below this threshold are removed from the summary heatmap. Set to `0` to
#'   skip the filter. Default `1.0`.
#' @param output_dir Character or `NULL`. If provided, CSVs and PDFs are
#'   written here in a structured subdirectory tree. If `NULL`, results are
#'   only returned as an R list.
#' @param heatmap_params Named list of additional arguments forwarded to
#'   [ComplexHeatmap::Heatmap()] for both the full and summary NES heatmaps.
#'   Any default set by scSidekick can be overridden here - e.g. clustering
#'   distance, font size, or row ordering.
#' @param heatmap_colors A `circlize::colorRamp2` color function for the
#'   heatmap fill scale. `NULL` (default) uses a 5-stop blue-white-red
#'   diverging palette where the limits are auto-scaled to the data range
#'   (capped at +/-4):
#'   \preformatted{
#'   circlize::colorRamp2(
#'     c(-lim, -lim/2, 0, lim/2, lim),
#'     c("#007dd1", "#b3d9f5", "white", "#f5c08a", "#ab3000")
#'   )}
#'   Supply any `colorRamp2` object to override. The breaks you set in the
#'   custom function are used as-is (no auto-scaling). Examples:
#'   \itemize{
#'     \item \strong{Classic RdBu (3-stop):}
#'       `circlize::colorRamp2(c(-3, 0, 3), c("#2166ac", "white", "#b2182b"))`
#'     \item \strong{Viridis plasma (sequential, for one-sided scores):}
#'       `circlize::colorRamp2(seq(0, 3, length.out = 9), viridis::plasma(9))`
#'     \item \strong{Purple-green (PRGn, for a cooler look):}
#'       `circlize::colorRamp2(c(-3, 0, 3), RColorBrewer::brewer.pal(3, "PRGn"))`
#'     \item \strong{Same palette, tighter breaks (good for subtle signals):}
#'       `circlize::colorRamp2(c(-1.5, -0.75, 0, 0.75, 1.5), c("#007dd1", "#b3d9f5", "white", "#f5c08a", "#ab3000"))`
#'   }
#'   Note: for NES heatmaps, diverging palettes (centered at 0) are
#'   semantically correct because 0 means "no enrichment".
#' @param resume Logical or `"last"`. Controls both WHICH subfolder this call
#'   uses and whether cached work is reused:
#'   \describe{
#'     \item{`FALSE` (default)}{Always start a fresh, new timestamped
#'       subfolder (see `timestamp`).}
#'     \item{`TRUE`}{Scan `output_dir` for previous `RunGSEA_*` subfolders
#'       whose call-time parameters (`group.by`, `split.by`, `species`, gene
#'       sets, etc.) match this call exactly. Zero matches falls back to a
#'       fresh subfolder; one match resumes it; several matches prompt
#'       interactively (`utils::menu()`) when the session is interactive, or
#'       `stop()` with instructions otherwise.}
#'     \item{`"last"`}{Same scan, but silently resumes the most recent match
#'       instead of asking.}
#'   }
#'   Within a resumed subfolder, work already completed is additionally
#'   skipped:
#'   \itemize{
#'     \item **DE cache**: Wilcoxon DE results for each `(label, split)` pair
#'       are saved to `output_dir/label/de_cache_<split>_<label>.rds` and
#'       reloaded on subsequent runs instead of re-running `presto::wilcoxauc`.
#'     \item **Per-group results**: a `group.by` level whose result CSV is
#'       complete is read back instead of re-running `fgsea`. A CSV that was
#'       cut off while being written is recomputed.
#'     \item **DB-level skip**: If the full NES heatmap PDF for a
#'       `(label, split, db_name)` triple already exists, that database is
#'       skipped entirely (its slot in the return list is set to `NULL`).
#'   }
#' @param resume_folder Character or `NULL`. Explicitly resume this exact
#'   subfolder (a bare folder name under `output_dir`, or a full path),
#'   skipping the scan/match described under `resume`.
#' @param timestamp Logical. When `TRUE` (default), every fresh call gets its
#'   own subfolder named `RunGSEA_<YYYYMMDD-HHMMSS>` under `output_dir`, so
#'   re-running with different settings into the same `output_dir` never
#'   overwrites a previous run's files or methods JSON. Set `FALSE` to use
#'   `output_dir` directly (legacy behavior).
#' @param width,height Numeric or `NULL`. Override the auto-calculated PDF
#'   dimensions (in inches) applied to every NES heatmap this run saves.
#'   `NULL` (default) auto-sizes each heatmap from its own row/column count
#'   and label lengths.
#' @param caffeinate Logical. If `TRUE`, prevents the Mac from sleeping during
#'   the run via `caffeinate`. Useful for long multi-database runs overnight.
#'   Default `FALSE`.
#'
#' @param autosave Logical or `NULL`. Whether to fall back to the output folder
#'   registered with [PrepObject()] when `output_dir` is not given. `NULL`
#'   (default) follows the object's `AutoSavePlots` setting; `TRUE` saves to
#'   the registered folder even if `AutoSavePlots` is off; `FALSE` never uses it.
#'   Has no effect when `output_dir` is supplied (an explicit folder is always
#'   used) and does not turn `output_dir = NULL` into a save.
#' @return A nested named list structured as
#'   `results[[label]][[split]][[db_name]]` (`label` is `"All"` when
#'   `label.by = NULL`) with elements:
#'   \describe{
#'     \item{`de_table`}{Full DE results from `presto::wilcoxauc`.}
#'     \item{`nes_matrix`}{Wide NES matrix (pathways x clusters).}
#'     \item{`lollipop_plots`}{Named list of ggplot2 lollipop plots per cluster.}
#'   }
#'   The full fgsea table (all pathways, with p-values and leading edges) is
#'   not returned; it is saved as one CSV per group in `output_dir`.
#'
#' @export
#'
#' @examplesIf requireNamespace("Seurat", quietly = TRUE) && requireNamespace("presto", quietly = TRUE) && requireNamespace("fgsea", quietly = TRUE)
#' pbmc <- SeuratObject::pbmc_small
#' gene_sets <- list(
#'   T_cell  = c("CD3D", "CD3E", "CD2", "IL7R", "LCK", "CD7", "CCR7", "MAL",
#'               "LDHB", "CD247", "IL32", "GZMK", "PTPN22", "SATB1", "TCF7"),
#'   B_cell  = c("MS4A1", "CD79A", "CD79B", "CD19", "TCL1A", "BANK1", "FCER2",
#'               "CD180", "HVCN1", "FCRLA", "CD200", "IGLL5", "EAF2"),
#'   Myeloid = c("LYZ", "S100A8", "S100A9", "CD14", "FCN1", "TYROBP", "CST3",
#'               "CTSS", "FCGR3A", "MS4A7", "AIF1", "LST1", "CD68", "FCER1G"),
#'   NK      = c("GNLY", "NKG7", "GZMB", "GZMA", "PRF1", "CST7", "CTSW", "KLRD1",
#'               "FGFBP2", "GZMH", "CCL4", "SPON2", "CLIC3", "IL2RB", "XCL2")
#' )
#' \donttest{
#' gsea_dir <- file.path(tempdir(), "gsea_example")
#' RunGSEA(pbmc, group.by = "RNA_snn_res.1", split.by = NULL,
#'         gene_sets = gene_sets, min_cells = 5, output_dir = gsea_dir,
#'         timestamp = FALSE)
#' list.files(gsea_dir, recursive = TRUE, pattern = "[.]csv$")
#' }
RunGSEA <- function(seurat_object,
                     group.by       = "Assignment",
                     split.by       = "GlobalAssignment",
                     label.by       = NULL,
                     # -- Gene set input (pick one; pathway_sets used when all are NULL) --
                     gene_sets            = NULL,          # named list of gene vectors
                     deg_df               = NULL,          # DE results data.frame
                     deg_gene_column      = "feature",
                     deg_group_column     = "group",
                     deg_fc_column        = "logFC",
                     deg_padj_column      = "padj",
                     deg_padj_cutoff      = 0.05,
                     deg_top_n            = 20L,
                     pathway_sets   = list(
                       Hallmark  = list(category = "H"),
                       KEGG      = list(category = "C2", subcategory = "CP:KEGG"),
                       Reactome  = list(category = "C2", subcategory = "CP:REACTOME"),
                       WP        = list(category = "C2", subcategory = "CP:WIKIPATHWAYS")
                     ),
                     search_terms   = NULL,
                     species        = "Homo sapiens",
                     assay          = "RNA",
                     min_cells      = 20L,
                     padj_thresh    = 0.05,
                     logfc_thresh   = NULL,
                     top_n          = 5L,
                     nes.cutoff     = 1.0,
                     output_dir     = NULL,
                     resume         = FALSE,
                     resume_folder  = NULL,
                     timestamp      = TRUE,
                     heatmap_params = list(row_names_side      = "left",
                                           show_row_dend       = FALSE,
                                           row_names_max_width = grid::unit(15, "cm")),
                     heatmap_colors = NULL,
                     width          = NULL,
                     height         = NULL,
                     caffeinate     = FALSE,
                     autosave = NULL) {

  # Captured first, exactly as the user typed it (unevaluated) - see
  # .nk_call_text() - so the methods JSON can record the literal call.
  call_text <- .nk_call_text(match.call(), "RunGSEA")

  resume_not_set <- missing(resume)   # captured before any reassignment below
  if (caffeinate) { .caff <- .nk_caffeinate(); on.exit(.nk_decaffeinate(.caff), add = TRUE) }

  # Walk up output_dir from PrepObject when not explicitly supplied
  output_dir <- output_dir %||%
    if (.nk_autosave(seurat_object, autosave)) .nk_setting(seurat_object, "output_dir") else NULL

  .nk_warn_donor(seurat_object)
  gsea_ctx <- .nk_legend_context(seurat_object)

  # Warn early: RunGSEA saves nothing (no CSVs or PDFs) when output_dir is NULL.
  # Results are still returned as a list, but will be lost if the caller does
  # not assign them.  Set output_dir or run PrepObject(output_dir = "...").
  if (is.null(output_dir))
    warning("RunGSEA: output_dir is NULL, no CSVs or PDF plots will be saved. ",
            "Assign the return value (results <- RunGSEA(...)) or set ",
            "output_dir in this call or via PrepObject(output_dir = ...).",
            call. = FALSE)

  # -- Resolve the run directory (default: one timestamped subfolder per call,
  # so re-running with different settings into the same output_dir never
  # overwrites a previous run's CSVs/PDFs/JSON). See .nk_resolve_run_dir().
  if (!is.null(output_dir) &&
      (isTRUE(timestamp) || !is.null(resume_folder) || !identical(resume, FALSE))) {
    fp <- list(
      group.by = group.by, split.by = split.by, label.by = label.by,
      species = species, assay = assay, min_cells = min_cells,
      logfc_thresh = logfc_thresh,
      data = .nk_data_signature(seurat_object, c(group.by, split.by, label.by)),
      gene_sets_names = if (!is.null(gene_sets)) sort(names(gene_sets)) else NULL,
      deg_df_dim  = if (!is.null(deg_df)) dim(deg_df) else NULL,
      deg_df_cols = if (!is.null(deg_df)) sort(colnames(deg_df)) else NULL,
      pathway_sets = if (is.null(gene_sets) && is.null(deg_df)) pathway_sets else NULL,
      search_terms = search_terms
    )
    resolved   <- .nk_resolve_run_dir(output_dir, "RunGSEA", timestamp = timestamp,
                                      resume = resume, resume_folder = resume_folder,
                                      current_params = fp)
    output_dir <- resolved$dir
    # Normalize resume to a clean TRUE/FALSE for the rest of the function
    # (it may currently be "last", which the file-existence checks below - a
    # bare `resume && ...` - cannot evaluate). Respect an explicit resume =
    # FALSE from the caller; otherwise TRUE if the resolver matched a previous
    # run OR the caller asked for TRUE/"last" (harmless no-op checks against a
    # brand-new, empty folder when no previous run matched).
    user_forced_no_resume <- !resume_not_set && identical(resume, FALSE)
    resume <- !user_forced_no_resume &&
      (resolved$resumed || isTRUE(resume) || identical(resume, "last"))
  }

  # Validate required packages (msigdbr only needed for MSigDB mode)
  use_custom <- !is.null(gene_sets) || !is.null(deg_df)
  for (pkg in c("presto", "fgsea", "ComplexHeatmap", "circlize")) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      install_cmd <- if (pkg %in% c("fgsea", "ComplexHeatmap"))
        paste0("BiocManager::install('", pkg, "')")
      else
        paste0("install.packages('", pkg, "')")
      stop("Package '", pkg, "' is required. Install it with ", install_cmd, ".")
    }
  }
  if (!use_custom && !requireNamespace("msigdbr", quietly = TRUE))
    stop("Package 'msigdbr' is required for MSigDB gene sets. ",
         "Install it with install.packages('msigdbr'), or supply gene_sets / deg_df.")

  # Pre-load gene sets: three modes (custom list > deg_df > MSigDB)
  if (use_custom) {
    gs_res    <- .build_gene_sets_sc(
      gene_sets        = gene_sets,
      deg_df           = deg_df,
      deg_gene_column  = deg_gene_column,
      deg_group_column = deg_group_column,
      deg_fc_column    = deg_fc_column,
      deg_padj_column  = deg_padj_column,
      deg_padj_cutoff  = deg_padj_cutoff,
      deg_top_n        = deg_top_n
    )
    fgsea_dbs <- list(DEG = gs_res$gene_sets)
    # Filter custom named gene_sets by search_terms (ignored for deg_df)
    if (!is.null(search_terms) && !is.null(gene_sets)) {
      keep <- .apply_search_terms(names(fgsea_dbs$DEG), search_terms)
      fgsea_dbs$DEG <- fgsea_dbs$DEG[keep]
      message("search_terms matched ", sum(keep), " of ", length(keep), " custom gene sets.")
      if (sum(keep) == 0)
        stop("No custom gene sets matched: ", .format_search_terms(search_terms))
    } else if (!is.null(search_terms) && !is.null(deg_df)) {
      message("Note: search_terms is ignored when deg_df is supplied.")
    }
  } else {
    message("Loading pathway gene sets from MSigDB...")
    fgsea_dbs <- lapply(names(pathway_sets), function(db_name) {
      ps  <- pathway_sets[[db_name]]
      mdf <- .msigdbr_get(species = species, category = ps$category,
                          subcategory = ps$subcategory)
      if (!is.null(search_terms)) {
        keep <- .apply_search_terms(mdf$gs_name, search_terms)
        mdf  <- mdf[keep, , drop = FALSE]
        if (nrow(mdf) == 0) {
          warning("No gene sets in '", db_name, "' matched: ",
                  .format_search_terms(search_terms), " -- skipping.", call. = FALSE)
          return(NULL)
        }
        message("  [", db_name, "] ", length(unique(mdf$gs_name)),
                " gene sets matched: ", .format_search_terms(search_terms))
      }
      split(mdf$gene_symbol, mdf$gs_name)
    })
    names(fgsea_dbs) <- names(pathway_sets)
    fgsea_dbs <- Filter(Negate(is.null), fgsea_dbs)
    if (length(fgsea_dbs) == 0)
      stop("No gene sets matched the search_terms in any database. ",
           "Check spelling or broaden the terms.")

    # -- Pool matched pathways across databases when searching by keyword ------
    # With search_terms the intent is to look up a pathway by name regardless of
    # which collection it lives in. Rather than scoring and plotting each
    # database separately (one folder/heatmap each), merge every matched gene
    # set into a single collection named after the search term, so all hits are
    # ranked and shown together in one heatmap. Mirrors RunSCssGSEA. MSigDB
    # gene-set names are globally unique (prefixed by collection, e.g.
    # KEGG_/REACTOME_/WP_/HALLMARK_), so the source database stays visible in
    # each pathway row name.
    if (!is.null(search_terms)) {
      pooled  <- do.call(c, unname(fgsea_dbs))
      pooled  <- pooled[!duplicated(names(pooled))]
      terms   <- unlist(search_terms, use.names = FALSE)
      pool_nm <- toupper(gsub("[^A-Za-z0-9]+", "_", paste(terms, collapse = "_")))
      pool_nm <- gsub("^_+|_+$", "", pool_nm)
      if (!nzchar(pool_nm)) pool_nm <- "search"
      fgsea_dbs <- stats::setNames(list(pooled), pool_nm)
      message("Pooled ", length(pooled), " matched gene set(s) from ",
              length(pathway_sets), " collection(s) into one: '", pool_nm, "'.")
    }
  }

  # Gene sets and data have to use the same gene identifiers. Ensembl IDs or the
  # wrong species would otherwise give a result that is zero everywhere.
  .check_gene_overlap(fgsea_dbs, rownames(seurat_object[[assay]]))

  # Determine outer loop levels
  if (!is.null(label.by)) {
    label_levels <- levels(factor(seurat_object@meta.data[[label.by]]))
  } else {
    label_levels <- "All"
  }

  # -- Write method params to output_dir so create_analysis_pptx() finds them -
  # Inherits shared fields (n_cells, resolution, dataset ...) from the parent
  # analysis_params.json via .write_subdir_params(); adds GSEA-specific fields.
  # Uses gsea_methods_text (not methods_text) so it does not overwrite the
  # preprocessing methods paragraph written by log_analysis_params().
  if (!is.null(output_dir)) {
    at_lc <- tolower(
      tryCatch(seurat_object@misc$nk_settings$assay_type,     error = function(e) NULL) %||%
      tryCatch(seurat_object@misc$scSidekick_params$assay_type, error = function(e) NULL) %||% ""
    )
    unit_label <- if (grepl("visiumhd|visium.?hd", at_lc)) "bins"
                  else if (grepl("^visium$|^spatial$", at_lc)) "spots"
                  else if (grepl("^sn", at_lc) && !grepl("spatial", at_lc)) "nuclei"
                  else "cells"

    db_list_str <- paste(names(pathway_sets), collapse = ", ")
    .write_subdir_params(output_dir, list(
      date              = format(Sys.Date()),
      function_call     = call_text,
      gsea_method       = "single-cell (Wilcoxon/presto + fgsea)",
      gsea_group_by     = group.by,
      gsea_split_by     = split.by,
      gsea_label_by     = label.by,
      gsea_assay        = assay,
      gsea_min_cells    = min_cells,
      gsea_databases    = if (use_custom) "custom" else names(pathway_sets),
      gsea_species      = species,
      gsea_padj_thresh  = padj_thresh,
      gsea_logfc_thresh = if (is.null(logfc_thresh)) "none (all genes ranked by AUC)" else logfc_thresh,
      gsea_top_n        = top_n,
      gsea_nes_cutoff   = nes.cutoff,
      gsea_search_terms = if (!is.null(search_terms)) .format_search_terms(search_terms) else NULL,
      gsea_methods_text = paste0(
        "Gene set enrichment analysis (GSEA) was performed using ",
        .nk_rrid_cite("RunGSEA"), ", via fgsea ",
        "(Korotkevich et al., 2021) with Wilcoxon rank-sum AUC pre-ranking ",
        "via presto (assay: '", assay, "'). ",
        "Differential expression was computed comparing ", group.by, " groups",
        if (!is.null(split.by))
          paste0(" within each ", split.by, " subset")
        else "",
        if (!is.null(label.by))
          paste0(", independently for each level of ", label.by)
        else "",
        ". Subsets with fewer than ", min_cells, " ", unit_label, " were skipped. ",
        if (use_custom && !is.null(gene_sets))
          paste0("Gene sets were supplied directly by the user (custom gene_sets list)",
                 if (!is.null(search_terms))
                   paste0("; filtered by keyword: ", .format_search_terms(search_terms))
                 else "", ".")
        else if (use_custom && !is.null(deg_df))
          paste0("Gene sets were derived from a user-supplied DE table: top ",
                 deg_top_n, " up- and down-regulated genes per group ",
                 "(adjusted p < ", deg_padj_cutoff, ").")
        else
          paste0("The following MSigDB gene-set collections were tested: ",
                 db_list_str,
                 if (!is.null(search_terms))
                   paste0("; gene sets matching the keyword filter ",
                          .format_search_terms(search_terms),
                          " were pooled across all collections and analyzed ",
                          "together as a single set")
                 else "", "."),
        " Gene sets with fewer than 10 members were excluded. ",
        "Genes were ranked by Wilcoxon rank-sum AUC (one group versus all ",
        "others), ",
        if (is.null(logfc_thresh))
          "using all tested genes with no fold-change or p-value pre-filter. "
        else
          paste0("after removing genes with |log fold change| < ", logfc_thresh, ". "),
        "Pathway significance threshold: adjusted p < ", padj_thresh, ". ",
        "Lollipop plots show the top/bottom 10 significant pathways per ",
        group.by, " group ranked by Normalized Enrichment Score (NES). ",
        "Summary heatmaps show the union of the top & bottom ", top_n,
        " pathways per group",
        if (nes.cutoff > 0)
          paste0(", filtered to pathways with max |NES| >= ", nes.cutoff,
                 " across all groups")
        else "",
        "."
      )
    ))
  }

  results <- list()

  for (lab in label_levels) {
    message("\n===== Label: ", lab, " =====")

    if (!is.null(label.by)) {
      Seurat::Idents(seurat_object) <- seurat_object@meta.data[[label.by]]
      obj_sub <- subset(seurat_object, idents = lab)
    } else {
      obj_sub <- seurat_object
    }

    # split.by = NULL means "no subsetting - run GSEA on all cells at once".
    # A single dummy level "All" is used so the loop body executes exactly once.
    use_split  <- !is.null(split.by) && split.by %in% colnames(obj_sub@meta.data)
    split_levels <- if (use_split)
      levels(factor(obj_sub@meta.data[[split.by]]))
    else
      "All"
    results[[lab]] <- list()

    for (sp in split_levels) {
      message("  Split: ", sp)

      if (use_split) {
        Seurat::Idents(obj_sub) <- obj_sub@meta.data[[split.by]]
        cells_sp <- Seurat::WhichCells(obj_sub, idents = sp)
      } else {
        cells_sp <- colnames(obj_sub)   # all cells - no subsetting
      }

      if (length(cells_sp) < min_cells) {
        message("    Skipping - fewer than ", min_cells, " cells.")
        next
      }

      obj_sp   <- subset(obj_sub, cells = cells_sp)
      Seurat::Idents(obj_sp) <- obj_sp@meta.data[[group.by]]
      clusters <- levels(factor(obj_sp@meta.data[[group.by]]))
      sp_safe  <- gsub("/", ".", sp)          # safe for filenames

      # -- Guard: need >= 2 group.by levels for DE + fgsea to run -------------
      # This fires when label.by subsetting leaves only one level of group.by
      # in the current split - e.g., one Cognitive.Status group has only one
      # Sex, so wilcoxauc cannot compare anything.
      if (length(clusters) < 2) {
        message("    Skipping ", sp, " [", lab, "] - only ",
                length(clusters), " level(s) of '", group.by, "' (",
                paste(clusters, collapse = ", "),
                "); need \u2265 2 to compare.")
        next
      }

      # -- DE via presto (cached to disk when output_dir is set) -------------
      # On resume = TRUE, reload the cached RDS instead of re-running wilcoxauc.
      de_cache_path <- if (!is.null(output_dir))
        file.path(output_dir, lab,
                  paste0("de_cache_", sp_safe, "_", lab, ".rds"))
      else NULL

      if (resume && !is.null(de_cache_path) && file.exists(de_cache_path)) {
        message("    Loading cached DE: ", basename(de_cache_path))
        de_all <- readRDS(de_cache_path)
      } else {
        # Use scSidekick's own wrapper instead of presto::wilcoxauc(<Seurat>):
        # the latter dispatches to wilcoxauc.Seurat, which uses a deprecated
        # assay/slot extraction that crashes on Seurat v5 / BPCells objects.
        # RunWilcoxAUC extracts the matrix via .get_layer_data() first, then
        # calls presto on a plain matrix - same output columns, no crash.
        de_all <- RunWilcoxAUC(obj_sp, group.by = group.by,
                               assay = assay, layer = "data")
        if (!is.null(de_cache_path)) {
          dir.create(dirname(de_cache_path), recursive = TRUE,
                     showWarnings = FALSE)
          saveRDS(de_all, de_cache_path)
        }
      }

      results[[lab]][[sp]] <- list()

      for (db_name in names(fgsea_dbs)) {
        message("    DB: ", db_name)

        # -- Resume: skip this (lab, sp, db_name) if full heatmap exists -----
        if (resume && !is.null(output_dir)) {
          full_hm_check <- file.path(
            output_dir, lab, db_name,
            paste0("GSEA ", db_name, " ", sp_safe, " ", lab,
                   " (NES)-Heatmap.pdf")
          )
          if (file.exists(full_hm_check)) {
            message("      Resuming: heatmap exists - skipping ", db_name)
            results[[lab]][[sp]][[db_name]] <- list(
              de_table       = de_all,
              nes_matrix     = NULL,   # not reconstructed from disk
              lollipop_plots = list()
            )
            next
          }
        }
        fgsea_sets <- fgsea_dbs[[db_name]]

        # db_dir is deterministic - hoist it so the cluster-level resume check
        # can reference it before the directory is necessarily created.
        db_dir <- if (!is.null(output_dir))
          file.path(output_dir, lab, db_name) else NULL

        # NES accumulator (pathways x clusters)
        all_pathways <- names(fgsea_sets)
        nes_mat      <- data.frame(pathway = all_pathways,
                                   stringsAsFactors = FALSE)
        # padj accumulator (pathways x clusters), parallel to nes_mat, so the
        # final heatmap can draw a significance star per pathway-per-cluster
        # cell - each cluster is its own independent fgsea run and already has
        # a padj for every pathway; it was previously computed but discarded.
        padj_mat       <- data.frame(pathway = all_pathways,
                                     stringsAsFactors = FALSE)
        lollipop_plots <- list()

        for (cl in clusters) {
          cl_safe <- gsub("/", ".", cl)

          rk <- .nk_gsea_ranks(de_all, cl, logfc_thresh)

          # -- Resume: skip fgsea if per-cluster CSV already exists -----------
          # The CSV is the finest-grained checkpoint - it's written immediately
          # after fgsea() completes.  Loading NES from it is fast and avoids
          # re-running the expensive fgsea call. A run can be stopped while the
          # file is being written, so it is reused only when it holds one row
          # for every gene set that can be tested; otherwise it is recomputed.
          # Note: lollipop plot objects are NOT restored from disk; the PDFs
          # already exist and the in-memory list is left empty for that cluster.
          if (resume && !is.null(db_dir) && !is.null(rk$ranks)) {
            cl_csv_check <- file.path(db_dir,
                                      paste0(db_name, " ", cl_safe, " ",
                                             sp_safe, " ", lab, ".csv"))
            if (file.exists(cl_csv_check)) {
              cached <- tryCatch(
                suppressWarnings(utils::read.csv(cl_csv_check, row.names = 1,
                                                 stringsAsFactors = FALSE)),
                error = function(e) NULL
              )
              n_expected <- .n_testable_sets(fgsea_sets, names(rk$ranks),
                                             min_size = 10)
              if (!is.null(cached) &&
                  all(c("pathway", "NES") %in% colnames(cached)) &&
                  nrow(cached) == n_expected) {
                message("        Cluster ", cl, ": CSV cached - skipping fgsea")
                nes_col_df <- data.frame(
                  pathway = cached$pathway,
                  NES     = suppressWarnings(as.numeric(cached$NES)),
                  stringsAsFactors = FALSE
                )
                colnames(nes_col_df)[2] <- cl
                if ("padj" %in% colnames(cached)) {
                  padj_col_df <- data.frame(
                    pathway = cached$pathway,
                    padj    = suppressWarnings(as.numeric(cached$padj)),
                    stringsAsFactors = FALSE
                  )
                  colnames(padj_col_df)[2] <- cl
                  padj_mat <- dplyr::left_join(padj_mat, padj_col_df, by = "pathway")
                }
                nes_mat <- dplyr::left_join(nes_mat, nes_col_df,
                                            by = "pathway")
                next
              }
              message("        Cluster ", cl, ": saved CSV is incomplete (",
                      if (is.null(cached)) 0L else nrow(cached), " of ",
                      n_expected, " gene sets) - recomputing")
            }
          }

          if (is.null(rk$ranks)) {
            message("        Cluster ", cl, ": no genes pass |logFC| >= ",
                    logfc_thresh, " - skipping")
            next
          }
          if (rk$n_removed > 0L)
            message("        Cluster ", cl, ": ", rk$n_removed, " of ", rk$n_before,
                    " genes removed by logfc_thresh")
          ranks <- rk$ranks

          gsea_res <- fgsea::fgsea(fgsea_sets, stats = ranks,
                                   minSize = 10)

          gsea_tidy <- gsea_res |>
            tibble::as_tibble() |>
            dplyr::arrange(dplyr::desc(NES)) |>
            dplyr::mutate(Enrichment = ifelse(NES > 0, "Up-regulated",
                                              "Down-regulated"))

          # Write per-cluster CSV (creates db_dir if needed)
          if (!is.null(db_dir)) {
            dir.create(db_dir, recursive = TRUE, showWarnings = FALSE)
            cl_csv <- file.path(db_dir,
                                paste0(db_name, " ", cl_safe, " ", sp_safe,
                                       " ", lab, ".csv"))
            utils::write.csv(apply(gsea_tidy, 2, as.character), cl_csv)
          }

          # Lollipop plot (top/bottom 10 significant)
          sig        <- dplyr::filter(gsea_tidy, padj < padj_thresh)
          filt_res   <- dplyr::bind_rows(
            dplyr::slice_head(dplyr::filter(sig, Enrichment == "Up-regulated"),   n = 10),
            dplyr::slice_head(dplyr::filter(sig, Enrichment == "Down-regulated"), n = 10)
          )

          if (nrow(filt_res) > 0) {
            lp <- ggplot2::ggplot(filt_res,
                                  ggplot2::aes(reorder(pathway, NES), NES)) +
              ggplot2::geom_segment(
                ggplot2::aes(reorder(pathway, NES), xend = pathway,
                             y = 0, yend = NES)
              ) +
              ggplot2::geom_point(
                size = 3,
                ggplot2::aes(fill = Enrichment),
                shape = 21, stroke = 1
              ) +
              ggplot2::scale_fill_manual(
                values = c("Down-regulated" = "#007dd1",
                           "Up-regulated"   = "#ab3000")
              ) +
              ggplot2::scale_y_continuous(
                expand = ggplot2::expansion(mult = 0.2)
              ) +
              ggplot2::coord_flip() +
              ggplot2::labs(x = "Pathway", y = "NES",
                            title = paste(db_name, "-", cl, sp)) +
              theme_NourMin()

            lollipop_plots[[cl]] <- lp

            if (!is.null(db_dir)) {
              lp_path <- file.path(db_dir,
                                   paste0(db_name, " - ", lab, " ",
                                          cl_safe, " ", sp_safe, ".pdf"))
              ggplot2::ggsave(plot = lp, filename = lp_path,
                              width = 10, height = 10)
              .write_legend_sidecar(lp_path, paste0(
                "GSEA lollipop plot for the ", db_name, " pathway database, ",
                group.by, " = ", cl,
                if (sp != "All") paste0(", ", split.by, " = ", sp) else "",
                if (lab != "All") paste0(", ", label.by, " = ", lab) else "",
                ". Dataset: ", gsea_ctx$n_obs, " ", gsea_ctx$unit,
                if (!is.null(gsea_ctx$n_donors))
                  paste0(" from ", format(gsea_ctx$n_donors, big.mark = ","), " donors")
                else "",
                if (nchar(gsea_ctx$obj_name) > 0)
                  paste0(" [", gsea_ctx$obj_name, "]")
                else "",
                ". Bars are ranked by Normalized Enrichment Score (NES); ",
                "positive NES (red) = pathways enriched in ", cl,
                " vs. all other ", group.by, " groups; ",
                "negative NES (blue) = depleted. ",
                "Only gene sets with adjusted p < ", padj_thresh, " are shown."
              ))
            }
          }

          # Accumulate NES and padj columns (padj powers the heatmap stars)
          nes_col <- gsea_tidy |>
            dplyr::select(pathway, NES) |>
            dplyr::rename(!!cl := NES)
          nes_mat <- dplyr::left_join(nes_mat, nes_col, by = "pathway")

          padj_col <- gsea_tidy |>
            dplyr::select(pathway, padj) |>
            dplyr::rename(!!cl := padj)
          padj_mat <- dplyr::left_join(padj_mat, padj_col, by = "pathway")
        }

        # Build NES matrix and heatmaps.
        # Convert to a base R *matrix* (not tibble/data.frame) so that
        # nes_mat[, ci] always returns a *named* vector - dplyr::left_join
        # can silently return a tibble that drops row names, which makes
        # names(sort(col_vec)) return NULL and breaks the top_n selection.
        pathway_names     <- nes_mat$pathway
        nes_mat           <- as.matrix(
          nes_mat[, setdiff(colnames(nes_mat), "pathway"), drop = FALSE]
        )
        rownames(nes_mat) <- pathway_names
        # Reorder columns to match cluster factor ordering
        col_order         <- clusters[clusters %in% colnames(nes_mat)]
        nes_mat           <- nes_mat[, col_order, drop = FALSE]
        nes_mat[is.na(nes_mat)] <- 0

        # Finalize padj_mat the same way, aligned to nes_mat's final row/col
        # order. Missing cells default to 1 (non-significant) rather than 0.
        padj_mat <- tryCatch({
          pj <- as.matrix(padj_mat[, setdiff(colnames(padj_mat), "pathway"), drop = FALSE])
          rownames(pj) <- pathway_names
          pj <- pj[rownames(nes_mat), col_order, drop = FALSE]
          pj[is.na(pj)] <- 1
          pj
        }, error = function(e) NULL)

        if (!is.null(db_dir) && ncol(nes_mat) > 0) {

          # Full heatmap - ComplexHeatmap with auto-sized PDF so pathway
          # names are never clipped and the matrix is never squished.
          full_hm_path <- file.path(db_dir,
                                    paste0("GSEA ", db_name, " ", sp_safe,
                                           " ", lab, " (NES)-Heatmap.pdf"))
          .gsea_ht(nes_mat,
                   title          = paste(db_name, sp_safe, lab, "(NES)"),
                   filepath       = full_hm_path,
                   heatmap_params = heatmap_params,
                   heatmap_colors = heatmap_colors,
                   padj_mat       = padj_mat,
                   width          = width,
                   height         = height)
          .write_legend_sidecar(full_hm_path, paste0(
            "NES heatmap (all pathways) from GSEA using the ", db_name,
            " pathway database",
            if (sp_safe != "All") paste0(", ", split.by, " = ", sp_safe) else "",
            if (lab != "All") paste0(", ", label.by, " = ", lab) else "",
            ". Dataset: ", gsea_ctx$n_obs, " ", gsea_ctx$unit,
            if (!is.null(gsea_ctx$n_donors))
              paste0(" from ", format(gsea_ctx$n_donors, big.mark = ","), " donors")
            else "",
            if (nchar(gsea_ctx$obj_name) > 0)
              paste0(" [", gsea_ctx$obj_name, "]")
            else "",
            ". Pathways (rows) are hierarchically clustered by NES pattern; ",
            "columns are ", group.by, " groups tested one-vs-all via Wilcoxon rank-sum. ",
            "Blue = depleted (negative NES); red = enriched (positive NES). ",
            "Color scale is symmetric around 0.",
            if (!is.null(padj_mat))
              " Significance stars: * padj < 0.05, ** padj < 0.01, *** padj < 0.001 (per pathway, per group's one-vs-all test)."
            else ""
          ))

          # Summary heatmap - top/bottom top_n per cluster.
          summary_rows <- unique(unlist(lapply(seq_len(ncol(nes_mat)), function(ci) {
            col_vec <- nes_mat[, ci]
            c(names(utils::head(sort(col_vec, decreasing = TRUE), top_n)),
              names(utils::head(sort(col_vec),                     top_n)))
          })))
          if (length(summary_rows) > 0) {
            summary_rows <- summary_rows[summary_rows %in% rownames(nes_mat)]
            sub_mat      <- nes_mat[summary_rows, , drop = FALSE]
            sub_mat[is.na(sub_mat)] <- 0
            sub_padj     <- if (!is.null(padj_mat))
              padj_mat[summary_rows, , drop = FALSE] else NULL
            if (nes.cutoff > 0) {
              keep         <- apply(abs(sub_mat), 1, max, na.rm = TRUE) >= nes.cutoff
              sub_mat      <- sub_mat[keep, , drop = FALSE]
              if (!is.null(sub_padj)) sub_padj <- sub_padj[keep, , drop = FALSE]
            }
            if (nrow(sub_mat) > 0) {
              summary_hm_path <- file.path(db_dir,
                                           paste0("GSEA ", db_name, " ", sp_safe,
                                                  " ", lab, " top", top_n,
                                                  "-Heatmap.pdf"))
              .gsea_ht(sub_mat,
                       padj_mat       = sub_padj,
                       title          = paste(db_name, sp_safe, lab,
                                              paste0("top & bottom ", top_n), "(NES)"),
                       filepath       = summary_hm_path,
                       heatmap_params = heatmap_params,
                       heatmap_colors = heatmap_colors,
                       width          = width,
                       height         = height)
              .write_legend_sidecar(summary_hm_path, paste0(
                "Summary NES heatmap (top ", top_n, " up/down per group) from GSEA ",
                "using the ", db_name, " pathway database",
                if (sp_safe != "All") paste0(", ", split.by, " = ", sp_safe) else "",
                if (lab != "All") paste0(", ", label.by, " = ", lab) else "",
                ". Dataset: ", gsea_ctx$n_obs, " ", gsea_ctx$unit,
                if (!is.null(gsea_ctx$n_donors))
                  paste0(" from ", format(gsea_ctx$n_donors, big.mark = ","), " donors")
                else "",
                if (nchar(gsea_ctx$obj_name) > 0)
                  paste0(" [", gsea_ctx$obj_name, "]")
                else "",
                ". Rows are the union of the top ", top_n,
                " up-regulated and bottom ", top_n,
                " down-regulated pathways per ", group.by, " group",
                if (nes.cutoff > 0)
                  paste0(", filtered to pathways with max |NES| >= ",
                         nes.cutoff, " across all groups")
                else "",
                ". Pathways are hierarchically clustered. ",
                "Blue = depleted (negative NES); red = enriched (positive NES).",
                if (!is.null(sub_padj))
                  " Significance stars: * padj < 0.05, ** padj < 0.01, *** padj < 0.001 (per pathway, per group's one-vs-all test)."
                else ""
              ))
            }
          }
        }

        results[[lab]][[sp]][[db_name]] <- list(
          de_table       = de_all,
          nes_matrix     = nes_mat,
          lollipop_plots = lollipop_plots
        )
      }
    }
  }

  message("\nRunGSEA complete.")
  results
}

# Number of gene sets fgsea can test against these ranked genes (one result row
# each): at least `min_size` of its genes are ranked, and not all of them.
.n_testable_sets <- function(gene_sets, ranked, min_size = 10) {
  sets <- lapply(gene_sets, unique)
  set_id <- rep(seq_along(sets), lengths(sets))
  n <- tabulate(set_id[unlist(sets, use.names = FALSE) %in% ranked],
                nbins = length(sets))
  sum(n >= min_size & n <= length(ranked) - 1L)
}

# Compare the genes named in the gene sets with the genes in the data. Nothing in
# common stops the run. A small overlap asks before continuing in an interactive
# session, and warns otherwise.
.check_gene_overlap <- function(gene_dbs, genes, min_fraction = 0.5) {
  set_genes <- unique(unlist(gene_dbs, use.names = FALSE))
  if (!length(set_genes)) return(invisible(NA_real_))
  n_found <- sum(set_genes %in% genes)
  fraction <- n_found / length(set_genes)
  if (n_found > 0 && fraction >= min_fraction) return(invisible(fraction))
  examples <- paste0(
    "Genes in your data look like: ", paste(utils::head(genes, 3), collapse = ", "),
    ". Genes in the gene sets look like: ",
    paste(utils::head(set_genes, 3), collapse = ", "), ".")
  if (n_found == 0)
    stop("None of the ", length(set_genes), " genes in the gene sets are in your data. ",
         examples, " Check the gene identifiers (gene symbols are expected, not ",
         "Ensembl IDs) and the `species` argument.", call. = FALSE)
  msg <- paste0(
    "Only ", n_found, " of ", length(set_genes), " genes in the gene sets (",
    round(100 * fraction, 1), "%) are in your data. ", examples,
    " This is expected for a targeted gene panel; otherwise check the gene ",
    "identifiers and the `species` argument.")
  if (interactive()) {
    if (utils::menu(c("Continue", "Stop"), title = msg) != 1L)
      stop("Stopped: low overlap between the gene sets and the data.", call. = FALSE)
  } else {
    warning(msg, call. = FALSE)
  }
  invisible(fraction)
}
