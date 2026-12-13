# =============================================================================
# scSidekick - Marker Gene Discovery  (markers.R)
#
# Exported:
#   RunWilcoxAUC()  - BPCells-compatible wrapper around presto::wilcoxauc.
#                     Extracts the matrix via .get_layer_data() first, then
#                     calls presto with a plain dgCMatrix so S3 dispatch lands
#                     on wilcoxauc.default cleanly (no ::: required), and
#                     reads on-disk BPCells matrices in blocks to bound memory.
#                     presto 1.0.0 failed on Seurat v5 objects; presto 1.1.0
#                     (CRAN) fixed that, but the blocked reading is still
#                     needed for BPCells.
# =============================================================================


#' Fast Wilcoxon Rank-Sum + AUC Marker Test (BPCells / Seurat-v5 Compatible)
#'
#' @description
#' A wrapper around \code{presto::wilcoxauc(seurat_object, ...)} for
#' **BPCells-backed** and **Seurat v5 multi-layer** objects.
#'
#' It pulls the matrix through \code{.get_layer_data()} (which handles BPCells
#' lazy subsetting, Seurat v3 \code{slot=} vs v5 \code{layer=}, and sparse ->
#' dgCMatrix coercion) and then calls \code{presto::wilcoxauc(matrix, y)}, so
#' S3 dispatch lands on \code{wilcoxauc.default} directly with no internal
#' \code{:::} access.
#'
#' With \pkg{presto} 1.0.0 this was needed because
#' \code{presto::wilcoxauc.Seurat} errored on Seurat v5 objects (it called
#' \code{GetAssayData(slot = )}, which \pkg{SeuratObject} has deprecated).
#' \pkg{presto} 1.1.0 (CRAN) fixed that, and \code{presto::wilcoxauc()} now runs
#' on v5 objects directly. The wrapper is still the way to run the test on a
#' BPCells-backed object with bounded memory: it reads the matrix from disk in
#' blocks of genes (see \code{block.nnz}), which \pkg{presto} does not do. The
#' results from the two \pkg{presto} versions agree (same significant
#' markers; \code{auc}, \code{logFC} and the percentages identical for
#' in-memory data).
#'
#' When \code{split.by} is supplied the test is run independently within each
#' level of that column (e.g. each cell type), and the results are combined into
#' a single data frame with an extra column named after \code{split.by}.
#'
#' @param seurat_object A Seurat object.
#' @param group.by Character. Metadata column whose levels define the
#'   comparison groups (e.g. \code{"Condition"}, \code{"Assignment"}).
#'   When \code{NULL}, \code{\link[Seurat]{Idents}} is used.
#' @param split.by Character or \code{NULL}. Metadata column to split on before
#'   running the test.  The test is run independently within each level
#'   (e.g. \code{split.by = "CellType"} finds condition markers per cell type).
#'   The output gains a column named after \code{split.by} identifying each
#'   level.  Levels with fewer than 2 groups after filtering are skipped with a
#'   message.  Default \code{NULL} (no split).
#' @param groups_use Character vector or \code{NULL}. Restrict the test to
#'   a subset of \code{group.by} levels.  Applied within each split level when
#'   \code{split.by} is set.  \code{NULL} = all levels.
#' @param assay Character. Assay to extract. Default \code{"RNA"}.
#' @param layer Character. Layer / slot to extract. Default \code{"data"}
#'   (log-normalized counts, recommended for AUC statistics).
#'   \code{"counts"} uses raw counts; \code{"scale.data"} uses scaled values
#'   (note: negative values make AUC less interpretable but the test is still
#'   valid).
#' @param block.nnz Numeric. Applies only when the layer is a BPCells (on-disk)
#'   matrix.  The genes are then read and tested in blocks that each hold about
#'   this many non-zero values (default \code{5e7}, about 6 GB at 585,000 cells), so memory
#'   stays bounded instead of growing with the number of cells.  The test is
#'   run gene by gene, so the blocks give the same \code{auc}, \code{pval},
#'   \code{logFC}, \code{pct_in} and \code{pct_out} as one pass, to within
#'   floating-point rounding (differences of about 1e-5 or less on a 30,000-cell
#'   test); \code{padj} is recomputed over all genes afterwards, as in a single
#'   pass.
#'   Use \code{Inf} to read the whole matrix at once (the previous behavior).
#'   Matrices already in memory are never blocked.
#' @param caffeinate Logical. When \code{TRUE}, prevents the machine from
#'   sleeping during the run (macOS only; uses \code{caffeinate -i}).
#'   Default \code{FALSE}.
#' @param ... Additional arguments forwarded to \code{\link[presto]{wilcoxauc}}.
#'
#' @return A \code{data.frame} with one row per (feature x group) combination
#'   containing \code{auc}, \code{pval}, \code{padj}, \code{logFC},
#'   \code{pct_in}, \code{pct_out} - the standard \pkg{presto} output.
#'   When \code{split.by} is set, an additional column named after
#'   \code{split.by} identifies which split level each row came from.
#'
#' @seealso \code{\link[presto]{wilcoxauc}}
#'
#' @export
#'
#' @examplesIf requireNamespace("Seurat", quietly = TRUE) && requireNamespace("presto", quietly = TRUE)
#' pbmc <- SeuratObject::pbmc_small
#' markers <- RunWilcoxAUC(pbmc, group.by = "RNA_snn_res.1")
#' head(markers)
RunWilcoxAUC <- function(
    seurat_object,
    group.by   = NULL,
    split.by   = NULL,
    groups_use = NULL,
    assay      = "RNA",
    layer      = "data",
    block.nnz  = 5e7,
    caffeinate = FALSE,
    ...
) {
  if (caffeinate) { .caff <- .nk_caffeinate(); on.exit(.nk_decaffeinate(.caff), add = TRUE) }
  if (!requireNamespace("presto", quietly = TRUE))
    stop("Package 'presto' is required.\n",
         "Install with: install.packages('presto')")

  meta <- seurat_object@meta.data

  # -- Validate split.by -----------------------------------------------------
  if (!is.null(split.by) && !split.by %in% colnames(meta))
    .nk_stop_no_column(split.by, "split.by", seurat_object, frame = environment())

  # -- Extract expression matrix ---------------------------------------------
  mat <- .get_layer_data(seurat_object, assay = assay, layer = layer,
                         lazy = is.finite(block.nnz))

  # -- Build cell -> group label vector ---------------------------------------
  if (is.null(group.by)) {
    idents <- SeuratObject::Idents(seurat_object)
    y <- stats::setNames(as.character(idents), names(idents))
  } else {
    if (!group.by %in% colnames(meta))
      .nk_stop_no_column(group.by, "group.by", seurat_object, frame = environment())
    y <- stats::setNames(as.character(meta[[group.by]]), rownames(meta))
  }

  # -- Align cells -----------------------------------------------------------
  common <- intersect(colnames(mat), names(y))
  if (length(common) == 0L)
    stop("No cells overlap between expression matrix columns and group labels. ",
         "Check that 'assay' and 'layer' point to the right slot.")
  if (length(common) < ncol(mat))
    message("scSidekick: ", ncol(mat) - length(common),
            " cell(s) in the matrix have no group label and will be excluded.")

  mat <- mat[, common, drop = FALSE]
  y   <- y[common]

  # -- Split path ------------------------------------------------------------
  if (!is.null(split.by)) {
    split_vals   <- stats::setNames(as.character(meta[[split.by]]), rownames(meta))
    split_vals   <- split_vals[common]
    split_levels <- unique(split_vals[!is.na(split_vals)])

    results <- lapply(split_levels, function(lvl) {
      keep_s  <- !is.na(split_vals) & split_vals == lvl
      mat_s   <- mat[, keep_s, drop = FALSE]
      y_s     <- y[keep_s]

      if (!is.null(groups_use)) {
        keep_g <- y_s %in% groups_use
        mat_s  <- mat_s[, keep_g, drop = FALSE]
        y_s    <- y_s[keep_g]
      }

      n_grp <- length(unique(y_s))
      if (ncol(mat_s) == 0L || n_grp < 2L) {
        message("scSidekick: Skipping ", split.by, " = '", lvl,
                "' (", ncol(mat_s), " cell(s), ", n_grp, " group(s), need \u2265 2).")
        return(NULL)
      }

      message("scSidekick: [", lvl, "] wilcoxauc: ",
              nrow(mat_s), " features \u00d7 ", ncol(mat_s), " cells, ",
              n_grp, " groups",
              if (!is.null(groups_use)) paste0(" [", paste(groups_use, collapse = ", "), "]") else "",
              ".")

      res <- .nk_wilcoxauc_blocks(mat_s, y_s, block.nnz = block.nnz, ...)
      res[[split.by]] <- lvl
      res
    })

    out <- do.call(rbind, Filter(Negate(is.null), results))
    # Move split column to front for readability
    out <- out[, c(split.by, setdiff(colnames(out), split.by)), drop = FALSE]
    return(out)
  }

  # -- No-split path ---------------------------------------------------------
  if (!is.null(groups_use)) {
    keep <- y %in% groups_use
    if (!any(keep))
      stop("None of 'groups_use' values found in '",
           if (is.null(group.by)) "Idents()" else group.by, "'.\n",
           "Available: ", paste(unique(y), collapse = ", "))
    mat <- mat[, keep, drop = FALSE]
    y   <- y[keep]
  }

  message("scSidekick: Running wilcoxauc: ",
          nrow(mat), " features \u00d7 ", ncol(mat), " cells, ",
          length(unique(y)), " groups",
          if (!is.null(groups_use)) paste0(" [", paste(groups_use, collapse = ", "), "]") else "",
          ".")

  .nk_wilcoxauc_blocks(mat, y, block.nnz = block.nnz, ...)
}


# -----------------------------------------------------------------------------
# presto::wilcoxauc on a matrix that may live on disk (BPCells).
# In-memory matrices go straight to presto. An on-disk matrix is read in blocks
# of genes (about block.nnz non-zero values each) and tested block by block.
# The Wilcoxon test, AUC, logFC and percentages are computed gene by gene, so
# blocks give the same numbers as a single pass (to within floating-point
# rounding); only padj (Benjamini-Hochberg
# over all genes within each group) needs every gene, so it is recomputed at
# the end. Row order matches presto's (group-major, genes in matrix order).
# -----------------------------------------------------------------------------
.nk_wilcoxauc_blocks <- function(mat, y, block.nnz = 5e7, ...) {
  if (!inherits(mat, "IterableMatrix") || !is.finite(block.nnz))
    return(presto::wilcoxauc(X = mat, y = y, ...))

  n_gene <- nrow(mat)
  # Estimate non-zeros per gene from a small sample of genes, then size blocks.
  probe <- unique(round(seq(1, n_gene, length.out = min(n_gene, 200L))))
  nnz_gene <- max(1, Matrix::nnzero(methods::as(mat[probe, , drop = FALSE], "dgCMatrix")) / length(probe))
  per_block <- max(50L, min(n_gene, floor(block.nnz / nnz_gene)))
  starts <- seq.int(1L, n_gene, by = per_block)
  if (length(starts) == 1L)
    return(presto::wilcoxauc(X = methods::as(mat, "dgCMatrix"), y = y, ...))

  message("scSidekick: reading ", n_gene, " genes from disk in ", length(starts),
          " blocks of up to ", per_block, " genes.")
  res <- lapply(starts, function(s) {
    idx <- s:min(n_gene, s + per_block - 1L)
    presto::wilcoxauc(X = methods::as(mat[idx, , drop = FALSE], "dgCMatrix"), y = y, ...)
  })
  out <- do.call(rbind, res)
  grp <- unique(res[[1L]]$group)
  out <- out[order(match(out$group, grp)), , drop = FALSE]   # stable: genes stay in matrix order
  out$padj <- stats::ave(out$pval, out$group, FUN = function(p) stats::p.adjust(p, "BH"))
  rownames(out) <- NULL
  out
}
