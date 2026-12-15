# =============================================================================
# scSidekick: Copy Number Variation inference
#
# RunInferCNV:  wrapper around the inferCNV package. Handles downsampling,
#                gene-order generation (via AnnotateFeatures / GetGeneOrder),
#                running the inference, scoring the cells,
#                and producing standard figures. Returns the Seurat object with
#                new metadata columns added.
#
# RunCopyKAT:   wrapper around CopyKAT for fast, reference-optional CNV
#                calling. Useful as a complement or quick first-pass.
#
# Both functions accept caffeinate = TRUE (default FALSE) to prevent the
# laptop from sleeping during long runs.
# =============================================================================

# -- Internal helpers ----------------------------------------------------------

.nk_default_chromosomes <- list(
  mouse     = as.character(1:19),
  human     = as.character(c(1:22, "X", "Y")),
  zebrafish = as.character(1:25)
)

# Auto-ensure gene-order annotations are present then return GetGeneOrder()
.nk_ensure_gene_order <- function(seurat_object, species, chromosomes,
                                   gene_biotype, annotation_file) {
  # [[]] is the feature metadata of both v3 and v5 assays
  feat_meta <- seurat_object[[Seurat::DefaultAssay(seurat_object)]][[]]
  if (!"nk_chr" %in% colnames(feat_meta)) {
    message("scSidekick: Running AnnotateFeatures() for gene order ...")
    seurat_object <- AnnotateFeatures(seurat_object,
      species         = species,
      annotation_file = annotation_file
    )
  }
  list(
    object     = seurat_object,
    gene_order = GetGeneOrder(seurat_object,
      chromosomes  = chromosomes,
      gene_biotype = gene_biotype
    )
  )
}

# Metadata columns written by inferCNV (add_to_seurat) and by the post-processing
.nk_infercnv_cols <- function(x)
  grep("^(CNV_score|CNV_Prediction|infercnv_subcluster|(has|proportion)_|top_(loss|dupli)_)",
       x, value = TRUE)

# Per-cell CNV score = mean((expression - 1)^2) of the final inferCNV expression
# matrix.  Reference cells anchor the threshold:
#   threshold = mean(ref_scores) + cnv_k * sd(ref_scores)
.nk_infercnv_postprocess <- function(seurat_object, out_dir,
                                      cnv_score_threshold, cnv_k) {

  final_file <- file.path(out_dir, "run.final.infercnv_obj")
  if (!file.exists(final_file))
    stop("inferCNV did not finish: run.final.infercnv_obj is not in ", out_dir,
         call. = FALSE)
  final <- readRDS(final_file)

  scores     <- colMeans((as.matrix(final@expr.data) - 1)^2)
  ref_scores <- scores[unlist(final@reference_grouped_cell_indices)]

  if (identical(cnv_score_threshold, "auto")) {
    threshold <- mean(ref_scores) + cnv_k * sd(ref_scores)
    message("scSidekick: Auto threshold = mean(ref) + ", cnv_k, " \u00d7 SD",
            "\n  ref mean = ", round(mean(ref_scores), 5),
            "  ref SD = ",   round(sd(ref_scores), 5),
            "  threshold = ", round(threshold, 5))
  } else {
    threshold <- as.numeric(cnv_score_threshold)
    message("scSidekick: Manual CNV score threshold: ", threshold)
  }

  score_df <- data.frame(
    CNV_score      = as.numeric(scores),
    CNV_Prediction = ifelse(scores > threshold, "Malignant", "Normal"),
    row.names      = names(scores),
    stringsAsFactors = FALSE
  )
  common <- intersect(rownames(score_df), colnames(seurat_object))
  Seurat::AddMetaData(seurat_object, metadata = score_df[common, , drop = FALSE])
}

# Standard CNV visualizations saved to output_dir
.nk_infercnv_plots <- function(seurat_object, cell_type_col, out_dir) {
  cnv_cols <- grep("^proportion_cnv_chr", colnames(seurat_object@meta.data), value = TRUE)
  chrs     <- sub("^proportion_cnv_chr", "", cnv_cols)
  cnv_cols <- cnv_cols[order(suppressWarnings(as.numeric(chrs)), chrs)]

  cell_colors <- .nk_colors(seurat_object, cell_type_col)
  pred_colors <- c(Malignant = "#ab3000", Normal = "#2f4b7c")

  # 1. Proportion CNV heatmap (ComplexHeatmap), from the HMM results
  if (length(cnv_cols) > 0) tryCatch({
    submat  <- as.matrix(seurat_object@meta.data[, cnv_cols])
    colnames(submat) <- gsub("proportion_cnv_", "", colnames(submat))

    col_fun <- circlize::colorRamp2(
      c(0, 0.2, 0.3, 0.4, 0.6),
      c("white", "#feffe6", "#F9BF31", "#FF8B2B", "#ab3000")
    )
    ra <- ComplexHeatmap::rowAnnotation(
      df  = seurat_object@meta.data[, cell_type_col, drop = FALSE],
      col = if (!is.null(cell_colors)) setNames(list(cell_colors), cell_type_col) else list()
    )
    ht <- ComplexHeatmap::Heatmap(
      submat,
      name              = "Proportion CNV",
      col               = col_fun,
      right_annotation  = ra,
      row_split         = seurat_object@meta.data[[cell_type_col]],
      show_row_names    = FALSE,
      show_row_dend     = FALSE,
      cluster_columns   = FALSE,
      row_title_rot     = 0,
      column_names_rot  = 45
    )
    fn_ht <- file.path(out_dir, "CNV_proportion_heatmap.pdf")
    grDevices::pdf(fn_ht, width = 12, height = 8)
    ComplexHeatmap::draw(ht)
    grDevices::dev.off()
    .write_legend_sidecar(fn_ht, paste0(
      "Heatmap of inferred copy-number variation for individual cells (rows), grouped by ",
      cell_type_col, ", across chromosomes (columns). Color is the proportion of genes on ",
      "each chromosome with an inferred copy-number change (white, none; red, high). ",
      "Copy-number states were inferred with the inferCNV HMM. Row annotation shows ",
      "cell-type identity."
    ))
  }, error = function(e) warning("scSidekick: CNV heatmap failed: ", e$message))

  # 2. DimPlot: CNV prediction + cell type
  if ("CNV_Prediction" %in% colnames(seurat_object@meta.data) &&
      length(seurat_object@reductions) > 0) {

    p <- Seurat::DimPlot(seurat_object, group.by = "CNV_Prediction",
                          cols = pred_colors, label = FALSE) +
         Seurat::DimPlot(seurat_object, group.by = cell_type_col,
                          cols = cell_colors, label = TRUE, label.size = 3) +
         patchwork::plot_layout(ncol = 2) &
         ggplot2::theme_classic(base_size = 11) &
         ggplot2::theme(legend.position = "bottom")

    fn_dim <- file.path(out_dir, "CNV_dimplot.pdf")
    grDevices::pdf(fn_dim, width = 12, height = 5)
    print(p)
    grDevices::dev.off()
    .write_legend_sidecar(fn_dim, paste0(
      "UMAP embedding of single cells colored by inferred copy-number status ",
      "(left; malignant/aneuploid versus normal/diploid, as called by inferCNV) and by ",
      cell_type_col, " identity (right). Cells with extensive inferred copy-number ",
      "alterations are candidate malignant cells."
    ))
  }

  # 3. FeaturePlot: CNV score
  if ("CNV_score" %in% colnames(seurat_object@meta.data) &&
      length(seurat_object@reductions) > 0) {
    p_score <- Seurat::FeaturePlot(seurat_object, features = "CNV_score",
                                    order = TRUE) +
               ggplot2::scale_color_viridis_c(option = "plasma") +
               ggplot2::ggtitle("inferCNV score")
    fn_sc <- file.path(out_dir, "CNV_score_featureplot.pdf")
    grDevices::pdf(fn_sc, width = 6, height = 5)
    print(p_score)
    grDevices::dev.off()
    .write_legend_sidecar(fn_sc, paste0(
      "UMAP embedding of single cells colored by inferCNV score, the mean squared ",
      "deviation of each cell's inferCNV expression values from the reference level of 1 ",
      "(higher values indicate a greater overall copy-number burden). Elevated scores ",
      "mark candidate malignant cells."
    ))
  }

  invisible(NULL)
}

# -- RunInferCNV ---------------------------------------------------------------

#' Run inferCNV copy-number inference
#'
#' Wraps the full inferCNV workflow: gene-order table generation (via
#' [AnnotateFeatures()] / [GetGeneOrder()]), downsampling, object creation,
#' inference, scoring of each cell against the reference cells, and
#' standard figure output. Returns the input Seurat object, with all its cells,
#' and new metadata columns `CNV_score` and `CNV_Prediction`. With `HMM = TRUE`
#' it also adds `infercnv_subcluster` and per-chromosome columns such as
#' `proportion_cnv_chrN`. Cells left out by `downsample` are `NA`.
#'
#' @param seurat_object A Seurat object.
#' @param cell_type_col Character. Metadata column containing cell-type labels
#'   used to split cells and define reference groups. Default `"Assignment"`.
#' @param ref_group_names Character vector. Cell-type labels treated as the
#'   normal (diploid) reference, typically immune or stromal populations.
#' @param output_dir Character or `NULL`. Directory for inferCNV output and
#'   saved figures. Walks up from [PrepObject()] settings when `NULL`.
#' @param species Character. `"mouse"`, `"human"`, or `"zebrafish"`. Used to
#'   auto-generate gene order via [AnnotateFeatures()] if not yet annotated.
#' @param chromosomes Character or numeric vector of chromosomes to analyze.
#'   `NULL` uses species-appropriate autosomes (mouse 1-19, human 1-22,
#'   zebrafish 1-25).
#' @param gene_biotype Character. Biotype filter for the gene order table.
#'   Default `"protein_coding"`.
#' @param annotation_file Character or `NULL`. Passed to [AnnotateFeatures()]
#'   when manual gene annotation is preferred over the automatic sources.
#' @param downsample Integer. Maximum cells per cell type that inferCNV runs on;
#'   the other cells get `NA` in the new columns. `NULL` scores all cells (slower
#'   for large objects). Default `200L`.
#' @param cutoff Numeric. inferCNV expression cutoff. Use `0.1` for 10x
#'   Genomics and `1` for Smart-seq2. Default `0.1`.
#' @param HMM Logical. Run inferCNV's HMM for subclonal CNV calls? Dramatically
#'   increases runtime. Default `FALSE`.
#' @param denoise Logical. Apply inferCNV denoising. Default `TRUE`.
#' @param scale_data Logical. Scale expression data before inference.
#'   Default `TRUE`.
#' @param cluster_by_groups Logical. Cluster cells within their annotation
#'   groups. Default `TRUE`.
#' @param num_threads Integer. Threads for inferCNV. Default `4L`.
#' @param cnv_score_threshold Numeric or `"auto"`. When `"auto"` (default),
#'   the threshold is set to `mean(ref_scores) + cnv_k x sd(ref_scores)` using
#'   the reference cells' CNV score distribution; this is the data-driven
#'   approach from Tirosh et al. 2016. Pass a numeric value to override.
#' @param cnv_k Numeric. Number of standard deviations above the reference mean
#'   used for the auto threshold. Higher values = more conservative (fewer
#'   malignant calls). Default `2`.
#' @param resume Logical. If `TRUE` and output files already exist, skip
#'   re-running inferCNV and go straight to post-processing. Default `FALSE`.
#' @param caffeinate Logical. Prevent the machine from sleeping during the run.
#'   Default `FALSE`.
#'
#' @param autosave Logical or `NULL`. Whether to fall back to the output folder
#'   registered with [PrepObject()] when `output_dir` is not given. `NULL`
#'   (default) follows the object's `AutoSavePlots` setting; `TRUE` saves to
#'   the registered folder even if `AutoSavePlots` is off; `FALSE` never uses it.
#'   Has no effect when `output_dir` is supplied (an explicit folder is always
#'   used) and does not turn `output_dir = NULL` into a save.
#' @return The input Seurat object with additional metadata columns.
#' @seealso [RunCopyKAT()], [AnnotateFeatures()], [GetGeneOrder()]
#' @export
#'
#' @examples
#' # Not run: needs the JAGS program and takes several minutes.
#' \dontrun{
#' obj <- RunInferCNV(obj, cell_type_col = "CellType",
#'                    ref_group_names = c("T cells", "B cells"),
#'                    output_dir = "inferCNV_results", species = "human")
#' }
RunInferCNV <- function(seurat_object,
                         cell_type_col       = "Assignment",
                         ref_group_names,
                         output_dir          = NULL,
                         species             = NULL,
                         chromosomes         = NULL,
                         gene_biotype        = "protein_coding",
                         annotation_file     = NULL,
                         downsample          = 200L,
                         cutoff              = 0.1,
                         HMM                 = FALSE,
                         denoise             = TRUE,
                         scale_data          = TRUE,
                         cluster_by_groups   = TRUE,
                         num_threads         = 4L,
                         cnv_score_threshold = "auto",
                         cnv_k               = 2,
                         resume              = FALSE,
                         caffeinate          = FALSE,
                         autosave = NULL) {

  if (caffeinate) { .caff <- .nk_caffeinate(); on.exit(.nk_decaffeinate(.caff), add = TRUE) }

  if (!requireNamespace("infercnv", quietly = TRUE))
    stop("Package 'infercnv' is required.\n",
         "  BiocManager::install('infercnv')")

  # -- Resolve output directory -----------------------------------------------
  if (missing(output_dir))
    output_dir <- if (.nk_autosave(seurat_object, autosave))
      .nk_setting(seurat_object, "output_dir") else NULL
  if (is.null(output_dir))
    stop("'output_dir' must be supplied or stored via PrepObject(output_dir = ...).")
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  # -- Resolve species --------------------------------------------------------
  species <- species %||% seurat_object@misc$nk_annotation_species
  if (is.null(species))
    stop("'species' must be supplied (\"mouse\", \"human\", or \"zebrafish\").")
  species <- match.arg(species, names(.nk_default_chromosomes))

  chromosomes <- chromosomes %||% .nk_default_chromosomes[[species]]

  # -- Gene order table -------------------------------------------------------
  ann_result   <- .nk_ensure_gene_order(seurat_object, species, chromosomes,
                                         gene_biotype, annotation_file)
  seurat_object <- ann_result$object
  gene_order    <- ann_result$gene_order

  # -- Downsample -------------------------------------------------------------
  # inferCNV runs on a subset; its results are copied back to every input cell
  full_object <- seurat_object
  old_cols    <- .nk_infercnv_cols(colnames(seurat_object@meta.data))
  for (col in old_cols) seurat_object@meta.data[[col]] <- NULL
  if (!is.null(downsample)) {
    Seurat::Idents(seurat_object) <- seurat_object@meta.data[[cell_type_col]]
    seurat_object <- subset(seurat_object, downsample = as.integer(downsample))
    message("scSidekick: Downsampled to ", ncol(seurat_object), " cells (",
            downsample, " per group).")
  }

  # -- Align genes: keep only genes present in both object and gene order -----
  # in gene-order order, so chromosomes stay 1, 2, 3 ... in inferCNV's figures
  shared_genes  <- rownames(gene_order)[rownames(gene_order) %in% rownames(seurat_object)]
  gene_order    <- gene_order[shared_genes, ]
  counts_matrix <- .get_layer_data(seurat_object, layer = "counts",
                                   features = shared_genes)
  counts_matrix <- counts_matrix[shared_genes, ]
  meta_sub      <- seurat_object@meta.data[, cell_type_col, drop = FALSE]

  message("scSidekick: ", length(shared_genes), " genes \u00d7 ",
          ncol(counts_matrix), " cells \u2192 inferCNV.")

  # -- Skip inference if resuming ---------------------------------------------
  run_marker <- file.path(output_dir, "run.final.infercnv_obj")
  if (resume && file.exists(run_marker)) {
    message("scSidekick: Resume mode, skipping inferCNV run, loading existing output",
            " (reused as is: NOT checked against the current object or parameters - set resume = FALSE or delete it to recompute).")
  } else {
    # -- Create inferCNV object -----------------------------------------------
    infercnv_obj <- infercnv::CreateInfercnvObject(
      raw_counts_matrix = counts_matrix,
      annotations_file  = meta_sub,
      delim             = "\t",
      gene_order_file   = gene_order,
      ref_group_names   = ref_group_names
    )

    # inferCNV's add_to_seurat() expects Seurat v3 slot layout
    old_assay_opt <- getOption("Seurat.object.assay.version")
    options(Seurat.object.assay.version = "v3")
    on.exit(options(Seurat.object.assay.version = old_assay_opt), add = TRUE)

    # -- Run -----------------------------------------------------------------
    infercnv_obj <- infercnv::run(
      infercnv_obj,
      cutoff            = cutoff,
      out_dir           = output_dir,
      scale_data        = scale_data,
      cluster_by_groups = cluster_by_groups,
      denoise           = denoise,
      HMM               = HMM,
      num_threads       = as.integer(num_threads),
      output_format     = "pdf",
      reassignCNVs      = TRUE
    )
  }

  # -- Add inferCNV results back to Seurat object ----------------------------
  # add_to_seurat() transcribes HMM results, so there is nothing to add without them
  if (any(grepl("HMM_CNV_predictions|17_HMM_pred", list.files(output_dir)))) {
    tryCatch(
      seurat_object <- infercnv::add_to_seurat(
        seurat_obj   = seurat_object,
        assay_name   = Seurat::DefaultAssay(seurat_object),
        infercnv_output_path = output_dir,
        top_n        = 10,
        bp_tolerance = 2e6
      ),
      error = function(e)
        warning("scSidekick: add_to_seurat() failed, so the per-chromosome HMM columns ",
                "are missing: ", e$message, call. = FALSE)
    )
  }

  # -- Score and classify -----------------------------------------------------
  seurat_object <- .nk_infercnv_postprocess(seurat_object, output_dir,
                                              cnv_score_threshold, cnv_k)

  # -- Standard figures ------------------------------------------------------
  .nk_infercnv_plots(seurat_object, cell_type_col, output_dir)

  # -- Copy the results to the full object -----------------------------------
  cells <- match(colnames(full_object), colnames(seurat_object))
  for (col in .nk_infercnv_cols(colnames(seurat_object@meta.data)))
    full_object@meta.data[[col]] <- seurat_object@meta.data[[col]][cells]
  if (anyNA(cells))
    message("scSidekick: ", sum(!is.na(cells)), " of ", ncol(full_object),
            " cells were scored (downsample = ", downsample, "); the rest are NA. ",
            "Use downsample = NULL to score all cells.")
  seurat_object <- full_object

  n_mal <- if ("CNV_Prediction" %in% colnames(seurat_object@meta.data))
    sum(seurat_object$CNV_Prediction == "Malignant", na.rm = TRUE) else NA
  message("scSidekick: inferCNV complete. Malignant cells predicted: ", n_mal,
          if (identical(cnv_score_threshold, "auto"))
            paste0("\n  Threshold was auto-set. Adjust cnv_k (currently ", cnv_k,
                   ") to tune sensitivity.")
          else
            paste0("\n  Manual threshold: ", cnv_score_threshold,
                   ". Inspect CNV_score distribution to validate."))

  seurat_object
}

# -- RunCopyKAT ----------------------------------------------------------------

#' Run CopyKAT copy-number inference
#'
#' Fast, reference-optional CNV calling using the CopyKAT Bayesian model.
#' Useful as a quick first-pass or to validate [RunInferCNV()] results.
#' Adds `copykat_prediction` (`"aneuploid"` / `"diploid"` / `"not.defined"`)
#' and `copykat_score` to Seurat metadata.
#'
#' @param seurat_object A Seurat object.
#' @param cell_type_col Character. Metadata column used to color output plots.
#'   Default `"Assignment"`.
#' @param ref_cells Character vector of cell-type labels to use as the diploid
#'   reference. `NULL` runs in unsupervised mode (CopyKAT infers normals
#'   automatically). Default `NULL`.
#' @param output_dir Character or `NULL`. Directory for CopyKAT output files
#'   and plots. Walks up from [PrepObject()] when `NULL`.
#' @param n_cores Integer. Parallel threads. Default `4L`.
#' @param LOW_DR,UP_DR Numeric. Lower and upper bounds on the dropout rate
#'   filter passed to CopyKAT. Defaults `0.05` / `0.1`.
#' @param win.size Integer. Genomic window size (number of genes) for CNV
#'   smoothing. Default `25`.
#' @param caffeinate Logical. Prevent the machine from sleeping. Default `FALSE`.
#'
#' @param autosave Logical or `NULL`. Whether to fall back to the output folder
#'   registered with [PrepObject()] when `output_dir` is not given. `NULL`
#'   (default) follows the object's `AutoSavePlots` setting; `TRUE` saves to
#'   the registered folder even if `AutoSavePlots` is off; `FALSE` never uses it.
#'   Has no effect when `output_dir` is supplied (an explicit folder is always
#'   used) and does not turn `output_dir = NULL` into a save.
#' @return The input Seurat object with `copykat_prediction` and `copykat_score`
#'   added to metadata.
#' @seealso [RunInferCNV()]
#' @export
#'
#' @examples
#' # Not run: needs copykat, which is installed from GitHub.
#' \dontrun{
#' obj <- RunCopyKAT(obj, cell_type_col = "CellType",
#'                   ref_cells = c("T cells", "B cells"),
#'                   output_dir = "CopyKAT_results")
#' table(obj$CellType, obj$copykat_prediction)
#' }
RunCopyKAT <- function(seurat_object,
                        cell_type_col = "Assignment",
                        ref_cells     = NULL,
                        output_dir    = NULL,
                        n_cores       = 4L,
                        LOW_DR        = 0.05,
                        UP_DR         = 0.1,
                        win.size      = 25L,
                        caffeinate    = FALSE,
                        autosave = NULL) {

  if (caffeinate) { .caff <- .nk_caffeinate(); on.exit(.nk_decaffeinate(.caff), add = TRUE) }

  .nk_need_ext("copykat", "RunCopyKAT()")

  # -- Resolve output directory -----------------------------------------------
  if (missing(output_dir))
    output_dir <- if (.nk_autosave(seurat_object, autosave))
      .nk_setting(seurat_object, "output_dir") else NULL
  if (is.null(output_dir))
    stop("'output_dir' must be supplied or stored via PrepObject(output_dir = ...).")
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  # -- Reference cell barcodes ------------------------------------------------
  ref_barcodes <- if (!is.null(ref_cells)) {
    rownames(seurat_object@meta.data)[
      seurat_object@meta.data[[cell_type_col]] %in% ref_cells
    ]
  } else ""   # empty string = unsupervised

  counts_matrix <- .get_layer_data(seurat_object, layer = "counts")

  # -- Run CopyKAT -----------------------------------------------------------
  message("scSidekick: Running CopyKAT (",
          if (identical(ref_barcodes, "")) "unsupervised" else
            paste(length(ref_barcodes), "reference cells"), ") ...")

  # copykat reads its gene tables (full.anno and others) from the search path
  if (!"package:copykat" %in% search()) {
    attachNamespace("copykat")
    on.exit(detach("package:copykat"), add = TRUE)
  }

  ck <- .nk_ext("copykat", "copykat")(
    rawmat     = as.matrix(counts_matrix),
    id.type    = "S",
    cell.line  = "no",
    ngene.chr  = 5,
    win.size   = as.integer(win.size),
    KS.cut     = 0.1,
    sam.name   = file.path(output_dir, "copykat"),
    distance   = "euclidean",
    norm.cell.names = ref_barcodes,
    n.cores    = as.integer(n_cores),
    LOW.DR     = LOW_DR,
    UP.DR      = UP_DR
  )

  # -- Add predictions to Seurat metadata ------------------------------------
  # CopyKAT may rewrite cell names ("-" to "."), so match on both forms
  as_input <- function(x) colnames(seurat_object)[
    match(make.names(x), make.names(colnames(seurat_object)))]
  if (!is.null(ck$prediction) && nrow(ck$prediction) > 0) {
    pred <- as.data.frame(ck$prediction, stringsAsFactors = FALSE)
    pred_df <- data.frame(
      copykat_prediction = pred$copykat.pred,
      row.names          = as_input(pred$cell.names),
      stringsAsFactors   = FALSE
    )
    seurat_object <- Seurat::AddMetaData(seurat_object, metadata = pred_df)
  }

  # CNA matrix row sums as a continuous score
  if (!is.null(ck$CNAmat) && ncol(ck$CNAmat) > 3) {
    # the first three columns are chrom, chrompos and abspos; the rest are cells
    cna       <- as.matrix(ck$CNAmat[, -(1:3), drop = FALSE])
    cna_score <- colSums(abs(cna))
    score_df  <- data.frame(
      copykat_score = as.numeric(cna_score),
      row.names     = as_input(colnames(cna)),
      stringsAsFactors = FALSE
    )
    seurat_object <- Seurat::AddMetaData(seurat_object, metadata = score_df)
  }

  # -- Plots ------------------------------------------------------------------
  if ("copykat_prediction" %in% colnames(seurat_object@meta.data) &&
      length(seurat_object@reductions) > 0) {
    cell_colors <- .nk_colors(seurat_object, cell_type_col)
    pred_colors <- c(aneuploid = "#ab3000", diploid = "#2f4b7c",
                     not.defined = "gray70")

    p <- Seurat::DimPlot(seurat_object, group.by = "copykat_prediction",
                          cols = pred_colors, label = FALSE) +
         Seurat::DimPlot(seurat_object, group.by = cell_type_col,
                          cols = cell_colors, label = TRUE, label.size = 3) +
         patchwork::plot_layout(ncol = 2) &
         ggplot2::theme_classic(base_size = 11) &
         ggplot2::theme(legend.position = "bottom")

    fn_ck <- file.path(output_dir, "CopyKAT_dimplot.pdf")
    grDevices::pdf(fn_ck, width = 12, height = 5)
    print(p)
    grDevices::dev.off()
    .write_legend_sidecar(fn_ck, paste0(
      "UMAP embedding of single cells colored by CopyKAT copy-number prediction ",
      "(left; aneuploid versus diploid) and by cell-type identity (right). CopyKAT ",
      "infers genome-wide copy-number state from single-cell expression using a Bayesian ",
      "segmentation model; aneuploid cells are candidate malignant cells."
    ))
  }

  n_aneu <- if ("copykat_prediction" %in% colnames(seurat_object@meta.data))
    sum(seurat_object$copykat_prediction == "aneuploid", na.rm = TRUE) else NA
  message("scSidekick: CopyKAT complete. Aneuploid cells: ", n_aneu)

  seurat_object
}
