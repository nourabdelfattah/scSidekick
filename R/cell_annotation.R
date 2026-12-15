# =============================================================================
# scSidekick cell-type annotation helpers
#
# AssignCellTypes()            - map a cluster -> cell-type lookup list onto
#                                a metadata column (lightweight, no dependencies)
# .sctype_gene_sets_prepare()  - bundled from scType (MIT)
# .sctype_score()              - bundled from scType (MIT)
# .get_sctype_db()             - locates / downloads ScTypeDB_full.xlsx
# CellTypeAssignmentHelper()   - runs rcellmarker + scType + SingleR,
#                                produces dotplots and UMAP summary figures
#
# scType source:  https://github.com/IanevskiAleksandr/sc-type
# scType citation: Ianevski A, Giri AK, Aittokallio T.
#   "Fully-automated and ultra-fast cell-type identification using specific
#    marker combinations from single-cell transcriptomic data."
#   Nature Communications, 2022. https://doi.org/10.1038/s41467-022-28803-w
# =============================================================================

#' Assign cell-type labels from a cluster map
#'
#' Converts a named list of \code{CellType -> cluster IDs} into a new metadata
#' column on a Seurat object. Clusters absent from \code{assignments} receive
#' \code{NA}.
#'
#' @param object A Seurat object.
#' @param assignments Named list. Names are cell-type labels; each element is a
#'   character vector of cluster IDs belonging to that type. E.g.:
#'   \code{list(Excitatory_Neurons = c("C02","C03"), Astrocytes = "C05")}.
#' @param cluster_col Metadata column containing cluster IDs. Default
#'   \code{"Cluster"}.
#' @param new_col Name of the new metadata column to create. Default
#'   \code{"CellType"}.
#' @param other Character or \code{NULL}. Label assigned to any cluster not
#'   present in \code{assignments}. \code{NULL} (default) leaves them as
#'   \code{NA}.
#'
#' @return The Seurat object with \code{new_col} added to \code{meta.data}.
#' @export
#'
#' @examplesIf requireNamespace("Seurat", quietly = TRUE)
#' pbmc <- SeuratObject::pbmc_small
#' cell_types <- list(
#'   T_and_NK_cells = "0",
#'   Monocytes      = "1"
#' )
#' # Clusters that are not listed are labeled "Other"
#' pbmc <- AssignCellTypes(pbmc, cell_types, cluster_col = "RNA_snn_res.1",
#'                         other = "Other")
#' table(pbmc$RNA_snn_res.1, pbmc$CellType)
AssignCellTypes <- function(object,
                            assignments,
                            cluster_col = "Cluster",
                            new_col     = "CellType",
                            other       = NULL) {
  lookup <- setNames(
    rep(names(assignments), lengths(assignments)),
    unlist(assignments, use.names = FALSE)
  )
  result <- unname(lookup[as.character(object@meta.data[[cluster_col]])])
  if (!is.null(other)) result[is.na(result)] <- other
  object[[new_col]] <- result
  object
}

#' Add clinical or sample metadata from a data frame to a Seurat object
#'
#' Matches a column in \code{seurat_object@meta.data} (typically a donor or
#' sample ID) against a key column in \code{df}, then copies the requested
#' columns onto every cell that carries the matching ID.  This is the
#' data-frame counterpart of \code{\link{AssignCellTypes}}: instead of mapping
#' cluster IDs to labels you supply a table and columns are broadcast to all
#' cells sharing each ID.
#'
#' @param seurat_object A Seurat object.
#' @param df A data frame containing clinical or sample-level metadata.
#' @param by Character. Column in \code{seurat_object@meta.data} whose values
#'   are matched against \code{df.key}. Typically a donor or sample identifier
#'   such as \code{"donor.id"}.
#' @param df.key Character. Column in \code{df} containing the IDs to match.
#'   Must have unique values (one row per donor/sample).
#' @param columns Character vector of column names in \code{df} to copy.
#'   \code{NULL} (default) copies every column except \code{df.key}.
#' @param prefix Character or \code{NULL}. Optional string prepended to every
#'   new column name (e.g. \code{"clin."} gives \code{"clin.Age"}).
#' @param overwrite Logical. If \code{FALSE} (default), columns that already
#'   exist in \code{meta.data} are skipped with a warning. Set \code{TRUE} to
#'   replace them.
#'
#' @return The Seurat object with the requested columns added to
#'   \code{meta.data}.
#' @export
#'
#' @examplesIf requireNamespace("Seurat", quietly = TRUE)
#' pbmc <- SeuratObject::pbmc_small
#' clinical <- data.frame(group_id = c("g1", "g2"), treatment = c("Control", "Drug"))
#' pbmc <- AddClinicalMeta(pbmc, clinical, by = "groups", df.key = "group_id")
#' table(pbmc$groups, pbmc$treatment)
AddClinicalMeta <- function(seurat_object,
                            df,
                            by,
                            df.key,
                            columns   = NULL,
                            prefix    = NULL,
                            overwrite = FALSE) {

  # -- Input validation --------------------------------------------------------
  .nk_check_columns(c(by = by), seurat_object, frame = environment())
  if (!df.key %in% colnames(df))
    stop("'df.key' column '", df.key, "' not found in df.")

  df <- as.data.frame(df)

  if (anyDuplicated(df[[df.key]]))
    stop("'df.key' column '", df.key, "' has duplicate values. ",
         "Each ID must appear exactly once.")

  # -- Resolve columns to copy -------------------------------------------------
  if (is.null(columns)) {
    columns <- setdiff(colnames(df), df.key)
  } else {
    missing_cols <- setdiff(columns, colnames(df))
    if (length(missing_cols))
      stop("Column(s) not found in df: ",
           paste(missing_cols, collapse = ", "))
    columns <- setdiff(columns, df.key)
  }
  if (length(columns) == 0L)
    stop("No columns to add after excluding df.key.")

  # -- Apply prefix ------------------------------------------------------------
  col_out <- if (!is.null(prefix)) paste0(prefix, columns) else columns

  # -- Handle already-existing columns ----------------------------------------
  existing <- col_out[col_out %in% colnames(seurat_object@meta.data)]
  if (length(existing)) {
    if (!overwrite) {
      warning("Skipping column(s) already in meta.data ",
              "(set overwrite = TRUE to replace): ",
              paste(existing, collapse = ", "))
      keep    <- !col_out %in% existing
      columns <- columns[keep]
      col_out <- col_out[keep]
    }
  }
  if (length(columns) == 0L) {
    message("AddClinicalMeta: nothing to add (all columns already present).")
    return(seurat_object)
  }

  # -- Build lookup table keyed by donor/sample ID -----------------------------
  lookup_df <- df[, c(df.key, columns), drop = FALSE]
  rownames(lookup_df) <- as.character(lookup_df[[df.key]])
  lookup_df[[df.key]] <- NULL
  colnames(lookup_df) <- col_out

  # -- Match each cell to its ID -----------------------------------------------
  cell_keys <- as.character(seurat_object@meta.data[[by]])

  unmatched <- setdiff(unique(cell_keys[!is.na(cell_keys)]),
                       rownames(lookup_df))
  if (length(unmatched))
    message("AddClinicalMeta: ", length(unmatched), " ID(s) in '", by,
            "' not found in df (will be NA): ",
            paste(utils::head(unmatched, 5L), collapse = ", "),
            if (length(unmatched) > 5L)
              paste0(" ... and ", length(unmatched) - 5L, " more")
            else "")

  # match() is exact; indexing rows by name would partial-match missing IDs
  matched              <- lookup_df[match(cell_keys, rownames(lookup_df)), , drop = FALSE]
  rownames(matched)    <- colnames(seurat_object)

  seurat_object <- SeuratObject::AddMetaData(seurat_object, metadata = matched)

  message("AddClinicalMeta: added ", length(col_out), " column(s) [",
          paste(col_out, collapse = ", "), "]")
  seurat_object
}

# ---------------------------------------------------------------------------
# .prep_rcm_markers()
# Normalize a marker table to the columns rcellmarker::cellMarker(type="seurat")
# requires: gene, cluster, avg_log2FC, p_val_adj.
#
# cellMarker filters `avg_log2FC >= weight & p_val_adj < padj`, so those four
# columns MUST exist or it errors. presto / wilcoxauc output names them
# differently (feature, group, logFC, padj), so we translate.
#
# Strategy (mirrors the proven manual recipe of mapping logFC -> avg_log2FC):
#   1. Already has all four required columns -> use as-is (Seurat format).
#   2. Standard presto/wilcoxauc 10-column layout -> rename POSITIONALLY, exactly
#      like the working hand recipe (logFC becomes avg_log2FC, auc stays auc).
#   3. Otherwise -> best-effort rename by known aliases, then fall back to auc
#      for the fold-change column if logFC is absent.
# ---------------------------------------------------------------------------
.prep_rcm_markers <- function(markers) {
  m  <- as.data.frame(markers)
  cn <- colnames(m)
  required <- c("gene", "cluster", "avg_log2FC", "p_val_adj")

  # (1) Already correct
  if (all(required %in% cn)) return(m)

  # (2) presto / wilcoxauc layout -> rename POSITIONALLY (exactly like the proven
  # hand recipe). presto always has these 10 columns in this order; Seurat output
  # has 7, so a 10-column table that isn't already in target format is presto.
  presto_cols <- c("feature", "group", "avgExpr", "logFC", "statistic",
                   "auc", "pval", "padj", "pct_in", "pct_out")
  if (ncol(m) == length(presto_cols)) {
    colnames(m) <- c("gene", "cluster", "avgExpr", "avg_log2FC", "statistic",
                     "auc", "pval", "p_val_adj", "pct_in", "pct_out")
    return(m)
  }

  # (3) Best-effort alias remap
  alias <- c(feature = "gene", group = "cluster",
             logFC = "avg_log2FC", avg_logFC = "avg_log2FC",
             padj = "p_val_adj", p_val.adj = "p_val_adj")
  for (from in names(alias)) {
    to <- alias[[from]]
    if (from %in% colnames(m) && !to %in% colnames(m))
      colnames(m)[colnames(m) == from] <- to
  }
  # Fold-change fallback: use auc if no log fold change is available
  if (!"avg_log2FC" %in% colnames(m) && "auc" %in% colnames(m))
    m$avg_log2FC <- m$auc

  m
}

# ---------------------------------------------------------------------------
# .sctype_gene_sets_prepare()
# Reads a ScTypeDB Excel file and returns named gene-set lists.
# Bundled verbatim from https://github.com/IanevskiAleksandr/sc-type (MIT).
# ---------------------------------------------------------------------------
.sctype_gene_sets_prepare <- function(path_to_db_file, cell_type) {
  if (!requireNamespace("openxlsx", quietly = TRUE))
    stop("Package 'openxlsx' is required for scType. ",
         "Install with: install.packages('openxlsx')")

  cm <- openxlsx::read.xlsx(path_to_db_file)
  cm <- cm[cm$tissueType %in% cell_type & !is.na(cm$tissueType), ]

  if (nrow(cm) == 0) {
    warning("No markers found for tissue type(s): ",
            paste(cell_type, collapse = ", "))
    return(list(gs_positive = list(), gs_negative = list()))
  }

  .parse <- function(x) {
    if (is.na(x) || trimws(x) == "") return(character(0))
    g <- trimws(unlist(strsplit(as.character(x), ",")))
    g[nchar(g) > 0]
  }

  ct   <- unique(cm$cellName)
  make_gs <- function(col) {
    stats::setNames(lapply(ct, function(n) {
      unique(unlist(lapply(cm[[col]][cm$cellName == n], .parse)))
    }), ct)
  }

  gs_pos <- Filter(function(x) length(x) > 0, make_gs("geneSymbolmore1"))
  gs_neg <- Filter(function(x) length(x) > 0, make_gs("geneSymbolmore2"))

  list(gs_positive = gs_pos, gs_negative = gs_neg)
}


# ---------------------------------------------------------------------------
# .sctype_score()
# Scores cells against gene sets.
# Bundled verbatim from https://github.com/IanevskiAleksandr/sc-type (MIT).
# ---------------------------------------------------------------------------
.sctype_score <- function(scRNAseqData, scaled = TRUE, gs, gs2 = NULL,
                           gene_names_to_uppercase = TRUE) {
  if (gene_names_to_uppercase) {
    rownames(scRNAseqData) <- toupper(rownames(scRNAseqData))
    gs  <- lapply(gs,  function(x) unique(toupper(x)))
    if (!is.null(gs2))
      gs2 <- lapply(gs2, function(x) unique(toupper(x)))
  }

  n_cells <- ncol(scRNAseqData)

  es <- vapply(names(gs), function(gset) {
    pos <- intersect(gs[[gset]], rownames(scRNAseqData))
    neg <- if (!is.null(gs2) && gset %in% names(gs2))
      intersect(gs2[[gset]], rownames(scRNAseqData)) else character(0)

    if (length(pos) == 0) return(rep(0, n_cells))

    pos_sc <- colSums(scRNAseqData[pos, , drop = FALSE]) / sqrt(length(pos))
    neg_sc <- if (length(neg) > 0)
      colSums(scRNAseqData[neg, , drop = FALSE]) / sqrt(length(neg))
    else
      rep(0, n_cells)

    pos_sc - neg_sc
  }, numeric(n_cells))

  # vapply produces n_cells x n_sets -> transpose to n_sets x n_cells
  if (is.vector(es)) {
    matrix(es, nrow = 1,
           dimnames = list(names(gs), colnames(scRNAseqData)))
  } else {
    t(es)
  }
}


# ---------------------------------------------------------------------------
# .get_sctype_db()
# Returns a path to ScTypeDB_full.xlsx:
#   1. User-supplied path (sctype_db arg)
#   2. inst/extdata/ (bundled with scSidekick)
#   3. R user cache (download once on first use)
# ---------------------------------------------------------------------------
.get_sctype_db <- function(sctype_db = NULL) {
  # Helper: reject files that are 0 bytes (e.g. un-synced Dropbox placeholders)
  .valid_xlsx <- function(p) nzchar(p) && file.exists(p) && file.size(p) > 0

  if (!is.null(sctype_db) && .valid_xlsx(sctype_db)) return(sctype_db)

  bundled <- system.file("extdata", "ScTypeDB_full.xlsx", package = "scSidekick")
  if (.valid_xlsx(bundled)) return(bundled)

  cache_dir  <- tools::R_user_dir("scSidekick", "cache")
  cache_file <- file.path(cache_dir, "ScTypeDB_full.xlsx")

  if (!file.exists(cache_file)) {
    message("ScTypeDB_full.xlsx not found - downloading to user cache ",
            "(one-time setup)...")
    dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
    url <- paste0("https://raw.githubusercontent.com/",
                  "IanevskiAleksandr/sc-type/master/ScTypeDB_full.xlsx")
    tryCatch(
      utils::download.file(url, cache_file, mode = "wb", quiet = FALSE),
      error = function(e) stop(
        "Could not download ScTypeDB_full.xlsx.\n",
        "Download it manually from:\n  ", url,
        "\nand place it at:\n  ", cache_file,
        "\nor pass sctype_db = '<path>' directly."
      )
    )
    message("Cached to: ", cache_file)
  }

  cache_file
}


# ---------------------------------------------------------------------------
# CellTypeAssignmentHelper
# ---------------------------------------------------------------------------

# Gene names from a markers table (presto/wilcoxauc, Seurat FindAllMarkers, or a
# plain data frame): the first of feature / gene / Genes columns, else rownames.
.nk_marker_genes <- function(markers) {
  if (is.null(markers) || !is.data.frame(markers)) return(character(0))
  col <- intersect(c("feature", "gene", "Genes", "Gene", "symbol"), colnames(markers))
  g <- if (length(col)) as.character(markers[[col[1]]])
       else if (!is.null(rownames(markers)) && !all(grepl("^[0-9]+$", rownames(markers))))
         rownames(markers) else character(0)
  unique(g[!is.na(g) & nzchar(g)])
}


#' Automated cell-type annotation with rcellmarker, scType, and SingleR
#'
#' Runs up to three automated cell-type annotation methods on a Seurat object,
#' adds their results as new metadata columns, and produces two summary PDFs:
#' \enumerate{
#'   \item An `AutoAssignment umaps.pdf` with scType, rcellmarker, and cluster
#'         UMAPs side-by-side.
#'   \item An `AutoAssignment umaps with singleR.pdf` + `Assignment Helper.pdf`
#'         combining all annotations and canonical-marker dotplots.
#' }
#'
#' @param seurat_object A Seurat object.
#' @param markers Data frame of DE results from [presto::wilcoxauc()]. Required
#'   for rcellmarker annotation and for the top-marker dotplot. Expected columns:
#'   `feature`, `group`, `avgExpr`, `avg_log2FC` (or `logFC`), `auc`,
#'   `pval`, `padj`, `pct_in`, `pct_out`.
#' @param cluster_column Character. Metadata column holding cluster labels.
#'   Default `"Cluster"`.
#' @param output_dir Character. Directory for PDFs.
#' @param object_name Character. Prefix for PDF filenames.
#' @param subset_name Character. Second prefix component.
#' @param reduction Character. UMAP reduction name. Default `"umap"`.
#' @param assay Character or `NULL`. The ONE assay every downstream step reads:
#'   scType scoring, SingleR reference matching, and the marker dot plots.
#'   `NULL` (default) tries the object's default assay first and keeps it when
#'   it holds at least half of the genes in `markers`. If it does not (for
#'   example the default is `"ADT"`, or an `"SCT"` assay restricted to variable
#'   features, and the markers are RNA genes) the function does NOT switch on its
#'   own: in an interactive session it asks, naming each step (scType, SingleR,
#'   dot plots) that would use the other assay, and stops if you decline;
#'   non-interactive runs proceed with the same notice printed. Set
#'   `options(scSidekick.confirm_assay = FALSE)` to skip the question. If no
#'   assay holds the markers (e.g. a species mismatch) the default is kept and
#'   the downstream error surfaces. Name an assay (for example a BPCells
#'   `"sketch"` assay) to force it; labels are then propagated to every cell in
#'   the object through `cluster_column`. A named assay that does not exist is
#'   an error.
#' @param cluster_colors Named character vector of colors for `cluster_column`
#'   levels. `NULL` auto-generates from `Nour_pal()`.
#' @param species Character. `"human"` (default) or `"mouse"`. Controls:
#'   (1) which gene column is read from the markers CSV (`Human` vs `Mouse`),
#'   (2) the rcellmarker `species` argument, and
#'   (3) which CellChatDB is loaded in downstream CellChat workflows.
#'
#' @param run_rcellmarker Logical. Run rcellmarker automated annotation?
#'   Requires the `rcellmarker` package. Default `TRUE`.
#'
#' @param run_sctype Logical. Run scType automated annotation? Requires
#'   `openxlsx`. Default `TRUE`.
#' @param sctype_tissues Character vector of tissue type(s) to query from the
#'   bundled `ScTypeDB_full.xlsx`. Combine multiple types for broader coverage.
#'   All valid values (from the bundled database):
#'   \itemize{
#'     \item `"Adrenal"` - adrenal gland
#'     \item `"Brain"` - cerebral cortex, broad neuronal/glial types
#'     \item `"Eye"` - retinal and eye-specific cell types
#'     \item `"Heart"` - cardiac cell types
#'     \item `"Hippocampus"` - hippocampal-specific subtypes (use with `"Brain"`
#'       for combined brain data)
#'     \item `"Immune system"` - broad immune cells: T, B, NK, myeloid, etc.
#'     \item `"Intestine"` - intestinal epithelial and stromal types
#'     \item `"Kidney"` - renal cell types
#'     \item `"Liver"` - hepatocytes, Kupffer cells, stellate cells
#'     \item `"Lung"` - airway epithelium, alveolar cells, immune
#'     \item `"Muscle"` - skeletal and smooth muscle
#'     \item `"Pancreas"` - islet and exocrine types
#'     \item `"Placenta"` - trophoblast and decidual types
#'     \item `"Spleen"` - splenic immune populations
#'     \item `"Stomach"` - gastric epithelial types
#'     \item `"Thymus"` - thymocyte and thymic stromal types
#'   }
#'   Recommended combinations: `c("Brain", "Hippocampus")` for brain snRNAseq;
#'   `c("Immune system", "Spleen")` for immune-rich tissues;
#'   `c("Immune system", "Brain")` for neuroinflammation datasets.
#' @param sctype_assay Deprecated: use `assay`, which now drives scType,
#'   SingleR and the dot plots together. If supplied it is used as `assay`
#'   (with a warning). The assay must contain a `scale.data` layer for scType
#'   (`"RNA"`, or a `"sketch"` assay after `ScaleData()`).
#' @param sctype_layer Character. Layer within `assay` that holds
#'   scaled expression values. Default `"scale.data"`. Must be a scaled
#'   (mean-centered) matrix - scType scores are not meaningful on raw counts.
#' @param sctype_db Character or `NULL`. Path to a `ScTypeDB_full.xlsx`
#'   database file. `NULL` (default) uses the copy bundled in
#'   `inst/extdata/ScTypeDB_full.xlsx`; if that is missing it is downloaded
#'   once from the scType GitHub and cached at
#'   `tools::R_user_dir("scSidekick", "cache")`.
#'
#' @param run_singler Logical. Run SingleR cluster-level annotation? Requires
#'   `SingleR`, `scuttle`, `celldex`, `SingleCellExperiment`. Default `TRUE`.
#' @param singler_ref A reference `SummarizedExperiment` for
#'   [SingleR::SingleR()], or `NULL` to use [celldex::BlueprintEncodeData()]
#'   (default). Choose based on tissue type and species:
#'   \describe{
#'     \item{\strong{Human references}:}{}
#'     \item{`celldex::BlueprintEncodeData()`}{Blueprint/ENCODE bulk RNA-seq.
#'       Broad cell types; good general-purpose starting point. **Default.**}
#'     \item{`celldex::HumanPrimaryCellAtlasData()`}{Human Primary Cell Atlas.
#'       Very broad coverage across many tissues; best for highly heterogeneous
#'       datasets with diverse cell populations.}
#'     \item{`celldex::MonacoImmuneData()`}{Monaco et al. Finest immune subtype
#'       resolution (29 populations). Best for PBMCs, spleen, or any
#'       immune-focused study.}
#'     \item{`celldex::DatabaseImmuneCellExpressionData()`}{DICE database.
#'       Good alternative immune reference with activated/resting states.}
#'     \item{`celldex::NovershternHematopoieticData()`}{Hematopoietic lineages.
#'       Best for bone marrow or stem-cell datasets.}
#'     \item{\strong{Mouse references}:}{}
#'     \item{`celldex::ImmGenData()`}{ImmGen consortium. The most comprehensive
#'       mouse immune cell reference (over 250 subtypes).}
#'     \item{`celldex::MouseRNAseqData()`}{Broad mouse tissue types from bulk
#'       RNA-seq. Good for non-immune mouse tissues.}
#'   }
#'   All celldex references are downloaded once and cached by
#'   `BiocFileCache`; subsequent calls are instant.
#' @param singler_col Character. Name for the new metadata column storing
#'   numbered SingleR labels (e.g. `"01.CD8+ T cells"`).
#'   Default `"SingleRAssignment"`.
#'
#' @param markers_csv Character or `NULL`. Path to a canonical-marker CSV.
#'   `NULL` uses the CSV bundled with scSidekick (`inst/extdata/Markers.csv`).
#'   Required columns: `Type`, `Cell types`, plus `Human` and/or `Mouse`
#'   gene symbol columns. The bundled CSV covers brain and immune markers
#'   (see `marker_groups` for the full list of `Type` values).
#' @param marker_groups Named list controlling how many dotplots are produced
#'   and which `Type` values from the markers CSV appear in each. One
#'   [SplitDotPlot()] is generated per list entry. `NULL` produces a single
#'   dotplot with all markers combined.
#'
#'   **`Type` values in the bundled `Markers.csv`:**
#'   \itemize{
#'     \item `"Brain Stroma"` - Astrocytes, Oligodendrocytes, OPC, Microglia,
#'       Endothelial, Pericytes, Neurons (excitatory, inhibitory, dopaminergic,
#'       glutamatergic, serotonergic), VLMC, and stem/progenitor types
#'     \item `"Lymphocytes"` - T cells (naive, cytotoxic, Th1/2/17, Treg,
#'       exhausted, MAIT, GDT), B cells, NK cells
#'     \item `"Monocytes"` - CD14/CD16 monocytes, MDSCs
#'     \item `"Macrophages"` - tissue macrophages
#'     \item `"Dendritic cells"` - cDC1, cDC2, pDCs, LAMP3+ DCs
#'     \item `"Granulocytes"` - neutrophils, basophils, mast cells
#'     \item `"Bone Marrow Derived"` - BMD immune cells
#'     \item `"All"` - proliferating cells (Prol)
#'     \item `"Tumor"` - generic tumor marker
#'   }
#'
#'   Example for brain snRNAseq with separate immune panel:
#'   ```r
#'   marker_groups = list(
#'     "Brain"  = "Brain Stroma",
#'     "Immune" = c("Lymphocytes", "Monocytes", "Macrophages",
#'                  "Dendritic cells", "Granulocytes",
#'                  "Bone Marrow Derived", "All")
#'   )
#'   ```
#' @param top_n_per_cluster Integer. Number of top DE genes per cluster shown
#'   in the cluster-faceted dotplot (uses the `markers` data frame).
#'   Default `3`.
#'
#' @param extra_dimplot_cols Character vector of additional metadata columns
#'   to include as panels in the multi-UMAP summary figure (e.g. `"Subclass"`
#'   for SEAAD reference labels or `"Donor.ID"` for QC). Colors are
#'   auto-generated from `Nour_pal()` unless supplied via `extra_col_colors`.
#' @param extra_col_colors Named list of color vectors for `extra_dimplot_cols`.
#'   Names must match `extra_dimplot_cols`. Example:
#'   `list(Subclass = subclass_colors)`.
#'
#' @param col.min Numeric. Minimum scaled expression value for dotplot color
#'   scale. Default `0`.
#' @param col.max Numeric. Maximum scaled expression value for dotplot color
#'   scale. Default `2`.
#' @param scale.min Numeric. Minimum percentage of expressing cells for the
#'   dotplot size scale. Default `0`.
#' @param scale.max Numeric. Maximum percentage of expressing cells for the
#'   dotplot size scale. Default `100`.
#'
#' @param caffeinate Logical. If `TRUE`, prevent macOS system sleep for the
#'   duration of the function call using `caffeinate`. Default `FALSE`.
#'
#' @param autosave Logical or `NULL`. Whether to fall back to the output folder
#'   registered with [PrepObject()] when `output_dir` is not given. `NULL`
#'   (default) follows the object's `AutoSavePlots` setting; `TRUE` saves to
#'   the registered folder even if `AutoSavePlots` is off; `FALSE` never uses it.
#'   Has no effect when `output_dir` is supplied (an explicit folder is always
#'   used) and does not turn `output_dir = NULL` into a save.
#' @return The modified Seurat object (returned invisibly), with:
#' \describe{
#'   \item{New metadata columns}{\code{scType_CellType},
#'     \code{rcellmarker_CellType}, and/or the column named by
#'     \code{singler_col}, depending on which methods ran.}
#'   \item{\code{seurat_object@misc$annotation_colors}}{Named list of color vectors for
#'     each annotation column: \code{rcellmarker}, \code{sctype},
#'     \code{singler}, plus any \code{extra_dimplot_cols} colors. Retrieve
#'     with \code{seurat_object@misc$annotation_colors$sctype} etc.}
#' }
#' @export
#'
#' @examplesIf requireNamespace("Seurat", quietly = TRUE) && requireNamespace("presto", quietly = TRUE)
#' pbmc <- SeuratObject::pbmc_small
#' markers <- RunWilcoxAUC(pbmc, group.by = "RNA_snn_res.1")
#' # The automatic annotators (rcellmarker, scType, SingleR) download marker
#' # tables or references, so they are switched off here
#' CellTypeAssignmentHelper(pbmc, markers = markers,
#'                          cluster_column = "RNA_snn_res.1", reduction = "tsne",
#'                          run_rcellmarker = FALSE, run_sctype = FALSE,
#'                          run_singler = FALSE,
#'                          output_dir = file.path(tempdir(), "annotation"))
CellTypeAssignmentHelper <- function(
    seurat_object,
    markers,
    cluster_column        = "Cluster",
    output_dir            = NULL,
    object_name           = "",
    subset_name           = "",
    reduction          = "umap",
    cluster_colors     = NULL,
    species            = "human",
    assay              = NULL,

    # rcellmarker
    run_rcellmarker    = TRUE,

    # scType
    run_sctype         = TRUE,
    sctype_tissues     = c("Immune system", "Brain"),
    sctype_assay       = NULL,   # deprecated: use `assay`
    sctype_layer       = "scale.data",
    sctype_db          = NULL,

    # SingleR
    run_singler        = TRUE,
    singler_ref        = NULL,
    singler_col        = "SingleRAssignment",

    # Dotplots
    markers_csv        = NULL,
    marker_groups      = NULL,
    top_n_per_cluster  = 3L,

    # UMAP panels
    extra_dimplot_cols  = NULL,
    extra_col_colors    = NULL,

    # dotplot scale params
    col.min = 0, col.max = 2,
    scale.min = 0, scale.max = 100,

    caffeinate = FALSE,
    autosave = NULL) {

  if (caffeinate) { .caff <- .nk_caffeinate(); on.exit(.nk_decaffeinate(.caff), add = TRUE) }

  # ---- ONE assay for every downstream step (scType, SingleR, dot plots) ------
  if (!is.null(sctype_assay)) {
    warning("`sctype_assay` is deprecated: use `assay`, which now drives scType, ",
            "SingleR and the dot plots together. Using assay = '", sctype_assay, "'.",
            call. = FALSE)
    if (is.null(assay)) assay <- sctype_assay
  }
  obj_assays    <- SeuratObject::Assays(seurat_object)
  default_assay <- SeuratObject::DefaultAssay(seurat_object)
  assay_decision <- NULL   # how a default-assay override was approved (if any)
  assay_reason   <- NULL
  if (!is.null(assay)) {
    if (!assay %in% obj_assays)
      stop("assay '", assay, "' not found in the object (available: ",
           paste(obj_assays, collapse = ", "), ").", call. = FALSE)
  } else {
    # Default assay first. It is only passed over when it clearly lacks the genes
    # the markers table was computed from (the markers identify which assay this
    # analysis used) - and never silently: the user is asked, with the list of
    # steps that would use the other assay. If NO assay holds the markers (e.g. a
    # species mismatch) the default is kept and the downstream error is left to
    # surface loudly rather than guessing further.
    assay <- default_assay
    mk_genes <- .nk_marker_genes(markers)
    if (length(mk_genes)) {
      rs <- .nk_resolve_assay_for_genes(seurat_object, mk_genes, quiet = TRUE)
      if (!identical(rs$assay, default_assay)) {
        steps <- c(if (run_sctype) "scType scoring",
                   if (run_singler) "SingleR",
                   "the marker dot plots")
        assay_decision <- .nk_confirm_assay_switch(
          from = default_assay, to = rs$assay,
          n_from = rs$n_hit[[default_assay]], n_to = rs$n_hit[[rs$assay]],
          n_total = rs$n_total, funcs = steps,
          caller = "CellTypeAssignmentHelper")
        assay <- rs$assay
        assay_reason <- sprintf(
          "it held only %d of %d (%.0f%%) of the marker genes while '%s' held %d (%.0f%%)",
          rs$n_hit[[default_assay]], rs$n_total,
          100 * rs$n_hit[[default_assay]] / max(rs$n_total, 1),
          assay, rs$n_hit[[assay]], 100 * rs$n_hit[[assay]] / max(rs$n_total, 1))
      }
    }
  }
  # scType reads `sctype_assay` internally below; keep one source of truth
  sctype_assay <- assay

  # Walk up to PrepObject-stored defaults
  output_dir  <- output_dir %||%
    if (.nk_autosave(seurat_object, autosave)) .nk_setting(seurat_object, "output_dir") else NULL
  object_name <- if (nchar(object_name) > 0) object_name else
    .nk_setting(seurat_object, "object_name") %||% ""
  if (is.null(output_dir))
    stop("'output_dir' must be supplied, or stored via PrepObject(output_dir = ...).")
  .nk_warn_donor(seurat_object)
  ann_ctx <- .nk_legend_context(seurat_object)

  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  # Build a clean filename prefix and use file.path() for all save paths so
  # the function works regardless of whether output_dir ends with "/" or not.
  file_prefix <- trimws(paste(object_name, subset_name))
  cols_out <- list()

  # Cluster colors: PrepObject stored -> auto Nour_pal fallback
  if (is.null(cluster_colors)) {
    cluster_colors <- .nk_colors(seurat_object, cluster_column) %||% {
      cl_lvls <- if (is.factor(seurat_object@meta.data[[cluster_column]]))
        levels(seurat_object@meta.data[[cluster_column]])
      else sort(unique(as.character(seurat_object@meta.data[[cluster_column]])))
      n <- length(cl_lvls)
      stats::setNames(
        Nour_pal(if (n <= 8) "all" else "spectrum")(n),
        cl_lvls
      )
    }
  }

  # Gene column in markers CSV
  gene_col_csv <- if (species == "mouse") "Mouse" else "Human"

  # A panel that fails to draw is reported immediately and recorded, never
  # dropped as a deferred warning that scrolls past unseen.
  skipped_panels <- character(0)
  .skip_panel <- function(what, e) {
    msg <- conditionMessage(e)
    message("  [SKIPPED] ", what, ": ", msg)
    skipped_panels <<- c(skipped_panels, paste0(what, ": ", msg))
    warning(what, " was skipped: ", msg, call. = FALSE)
    NULL
  }

  # -- 1. rcellmarker ---------------------------------------------------------
  rcm_cols <- NULL
  if (run_rcellmarker) {
    if (!.nk_has_ext("rcellmarker")) {
      warning("Package 'rcellmarker' not installed - skipping rcellmarker. ",
              "Install it with ", .nk_ext_install[["rcellmarker"]], call. = FALSE)
      run_rcellmarker <- FALSE
    } else if (!"package:rcellmarker" %in% search()) {
      # cellMarker() looks up its lazy-loaded reference data (humancells /
      # mousecells / ratcells) by bare name, which only resolves when the
      # package is ATTACHED. Under `::` alone the lookup fails and cellMarker
      # returns nothing, later erroring with "object 'Padj' not found".
      # Attach it for this call and detach again on exit to stay tidy.
      rcm_pkg <- "rcellmarker"
      suppressPackageStartupMessages(attachNamespace(rcm_pkg))
      on.exit(try(detach("package:rcellmarker"), silent = TRUE), add = TRUE)
    }
  }

  if (run_rcellmarker) {
    message("Running rcellmarker...")
    tryCatch({
      # Normalize marker columns to what cellMarker(type="seurat") needs:
      # gene, cluster, avg_log2FC, p_val_adj (handles presto/wilcoxauc + Seurat).
      m_rcm <- .prep_rcm_markers(markers)
      missing_req <- setdiff(c("gene", "cluster", "avg_log2FC", "p_val_adj"),
                             colnames(m_rcm))
      if (length(missing_req) > 0)
        stop("markers table is missing the column(s) cellMarker needs: ",
             paste(missing_req, collapse = ", "),
             ". Provide presto/wilcoxauc output, Seurat FindAllMarkers output, ",
             "or a table whose columns can be mapped to gene/cluster/",
             "avg_log2FC/p_val_adj.")

      res_rcm <- .nk_ext("rcellmarker", "cellMarker")(m_rcm, type = "seurat", species = species,
                                         topn = 1, keytype = "SYMBOL", weight = 0,
                                         padj = 0.05, tissue = NULL, minSize = 2)
      if (!is.null(res_rcm)) {
        # rcellmarker can return several significant cellTypes for one cluster
        # (even at topn = 1). Keep the FIRST (top-ranked) per cluster so the
        # cluster->label map has unique names; otherwise xxy[cluster] silently
        # picks an arbitrary match.
        rcm_ct  <- as.character(res_rcm$cellType)
        rcm_cl  <- as.character(res_rcm$cluster)
        keep1   <- !duplicated(rcm_cl)
        xxy     <- stats::setNames(rcm_ct[keep1], rcm_cl[keep1])

        clusters_chr <- as.character(seurat_object@meta.data[[cluster_column]])
        xxy2 <- xxy[clusters_chr]
        names(xxy2) <- rownames(seurat_object@meta.data)

        # Diagnose a cluster-id mismatch (markers' cluster values not matching
        # the object's cluster_column) - otherwise the column is silently all-NA.
        if (all(is.na(xxy2))) {
          warning("rcellmarker: no cluster IDs matched between the markers ",
                  "table and '", cluster_column, "' - rcellmarker_CellType ",
                  "would be empty. Check that `markers` was computed on the ",
                  "same clustering. Skipping rcellmarker.", call. = FALSE)
          run_rcellmarker <- FALSE
        } else {
          if (anyNA(xxy2))
            message("  rcellmarker: ", sum(is.na(xxy2)),
                    " cell(s) in unmatched clusters left unlabeled.")
          seurat_object$rcellmarker_CellType <- factor(xxy2)
        }
      }
      if (run_rcellmarker && !is.null(res_rcm)) {
        rcm_lvls <- levels(seurat_object$rcellmarker_CellType)
        rcm_cols <- stats::setNames(
          Nour_pal(if (length(rcm_lvls) <= 18L) "all" else "spectrum")(length(rcm_lvls)),
          rcm_lvls)
        cols_out$rcellmarker <- rcm_cols
      } else {
        run_rcellmarker <- FALSE
      }
    }, error = function(e) {
      warning("rcellmarker failed: ", conditionMessage(e), " - skipping.")
      run_rcellmarker <<- FALSE
    })
  }

  # -- 2. scType --------------------------------------------------------------
  sct_cols <- NULL
  if (run_sctype) {
    message("Running scType...")
    db_path <- tryCatch(.get_sctype_db(sctype_db), error = function(e) {
      warning("scType DB unavailable: ", conditionMessage(e)); NULL })

    if (!is.null(db_path)) {
      gs_list <- tryCatch(
        .sctype_gene_sets_prepare(db_path, sctype_tissues),
        error = function(e) {
          warning("scType gene_sets_prepare failed: ", conditionMessage(e)); NULL
        }
      )

      if (!is.null(gs_list) && length(gs_list$gs_positive) > 0) {
        expr_mat <- tryCatch(
          .get_layer_data(seurat_object, assay = sctype_assay, layer = sctype_layer),
          error = function(e) {
            warning("Could not get assay data for scType (assay='", sctype_assay,
                    "', layer='", sctype_layer, "'): ", conditionMessage(e)); NULL
          }
        )

        if (!is.null(expr_mat)) {
          es_max <- .sctype_score(
            scRNAseqData = expr_mat, scaled = TRUE,
            gs = gs_list$gs_positive, gs2 = gs_list$gs_negative
          )

          # es_max columns are the cells in the assay used for scoring
          # (e.g. the 50k sketched cells). seurat_object@meta.data contains ALL cells.
          # Intersect to avoid "subscript out of bounds" when the assay is
          # a subset of the full object.
          scored_cells <- colnames(es_max)

          cl_levels <- unique(seurat_object@meta.data[[cluster_column]])
          cl_res <- do.call(rbind, lapply(cl_levels, function(cl) {
            meta      <- seurat_object@meta.data
            cells_cl  <- rownames(meta[meta[[cluster_column]] == cl, ])
            cells_cl  <- intersect(cells_cl, scored_cells)
            if (length(cells_cl) == 0)
              return(data.frame(cluster = cl, type = "Unknown",
                                scores = 0, ncells = 0, row.names = NULL))
            sc <- sort(rowSums(es_max[, cells_cl, drop = FALSE]),
                       decreasing = TRUE)
            head(data.frame(cluster = cl, type = names(sc),
                            scores  = sc,
                            ncells  = length(cells_cl),
                            row.names = NULL), 10)
          }))

          sctype_scores <- cl_res |>
            dplyr::group_by(cluster) |>
            dplyr::top_n(n = 1, wt = scores) |>
            dplyr::ungroup() |>
            dplyr::arrange(cluster)
          colnames(sctype_scores) <- c("cluster", "sctypeType",
                                       "sctypeScore", "sctypeNcells")

          xxy  <- sctype_scores$sctypeType
          names(xxy) <- sctype_scores$cluster
          xxy2 <- xxy[as.character(seurat_object@meta.data[[cluster_column]])]
          names(xxy2) <- rownames(seurat_object@meta.data)
          seurat_object$scType_CellType <- factor(xxy2)

          sct_lvls <- levels(seurat_object$scType_CellType)
          sct_cols <- stats::setNames(
            Nour_pal(if (length(sct_lvls) <= 18L) "all" else "spectrum")(length(sct_lvls)),
            sct_lvls)
          cols_out$sctype <- sct_cols
        } else { run_sctype <- FALSE }
      } else { run_sctype <- FALSE }
    } else { run_sctype <- FALSE }
  }

  # -- 3. AutoAssignment UMAP (scType + rcellmarker + Cluster) ---------------
  {
    panels_auto <- list()
    .mk_dimplot <- function(grp, cols, ttl)
      Seurat::DimPlot(seurat_object, reduction = reduction, group.by = grp,
                      label = TRUE, cols = cols, pt.size = 0.3) +
        ggplot2::ggtitle(ttl) +
        Seurat::NoLegend()
    if (run_sctype)
      panels_auto[["scType"]] <- .mk_dimplot("scType_CellType", sct_cols, "scType")
    if (run_rcellmarker)
      panels_auto[["rcellmarker"]] <- .mk_dimplot("rcellmarker_CellType", rcm_cols, "rcellmarker")
    panels_auto[["Clusters"]] <- .mk_dimplot(cluster_column, cluster_colors, "Clusters")

    if (length(panels_auto) > 0) {
      f_auto <- file.path(output_dir, paste0(file_prefix, " AutoAssignment umaps.pdf"))
      grDevices::pdf(f_auto, width = 5 * length(panels_auto), height = 6)
      .nk_mute_theme_warning(print(patchwork::wrap_plots(panels_auto, nrow = 1)))
      grDevices::dev.off()
      message("  Saved: ", f_auto)
      .write_legend_sidecar(f_auto, paste0(
        "UMAP projections of ", ann_ctx$n_obs, " ", ann_ctx$unit,
        if (!is.null(ann_ctx$n_donors))
          paste0(" from ", format(ann_ctx$n_donors, big.mark = ","), " donors")
        else "",
        if (nchar(ann_ctx$obj_name) > 0) paste0(" [", ann_ctx$obj_name, "]") else "",
        " colored by automated cell-type annotation results. ",
        if (run_sctype)
          "scType scores cells against curated tissue-specific gene sets. " else "",
        if (run_rcellmarker)
          "rcellmarker assigns cluster-level labels from published marker databases. " else "",
        "Clusters are shown for reference."
      ))
    }
  }

  # -- 4. SingleR -------------------------------------------------------------
  singler_cols_out <- NULL
  p_singler        <- NULL

  if (run_singler) {
    for (pkg in c("SingleR", "scuttle", "celldex", "SingleCellExperiment")) {
      if (!requireNamespace(pkg, quietly = TRUE)) {
        warning("Package '", pkg,
                "' not installed - skipping SingleR. Install from Bioconductor.")
        run_singler <- FALSE
        break
      }
    }
  }

  if (run_singler) {
    message("Running SingleR...")
    ref <- if (is.null(singler_ref)) {
      tryCatch(celldex::BlueprintEncodeData(),
               error = function(e) {
                 warning("Could not load BlueprintEncodeData: ", conditionMessage(e))
                 NULL
               })
    } else if (is.character(singler_ref)) {
      # Accept a celldex function name as a string, e.g. "HumanPrimaryCellAtlasData"
      fn_name <- singler_ref
      if (!grepl("::", fn_name, fixed = TRUE)) fn_name <- paste0("celldex::", fn_name)
      tryCatch(
        eval(parse(text = paste0(fn_name, "()"))),
        error = function(e) {
          warning("Could not load SingleR reference '", singler_ref,
                  "': ", conditionMessage(e), " - falling back to BlueprintEncodeData.")
          tryCatch(celldex::BlueprintEncodeData(), error = function(e2) NULL)
        }
      )
    } else singler_ref

    if (!is.null(ref)) {
      # Build a minimal SCE from the chosen assay (`assay`) only.
      # Seurat::as.SingleCellExperiment() attaches ALL assays as altExps,
      # which fails when different assays have different numbers of cells
      # (e.g. a full RNA assay + a 50k sketch assay in the same object).
      # We need only that assay's normalized data for SingleR, so we create
      # the SCE manually and avoid the altExp dimension mismatch entirely.
      # Cells missing from the assay (a sketch subset) are dropped from the
      # cluster-level aggregate; the resulting cluster labels are then applied
      # to every cell in the object through `cluster_column`.
      expr_singler <- tryCatch(
        .get_layer_data(seurat_object, assay = assay, layer = "data"),
        error = function(e) { message("  SingleR: ", conditionMessage(e)); NULL }
      )
      if (is.null(expr_singler)) {
        warning("Could not extract the '", assay, "' data layer for SingleR - skipping.")
        run_singler <- FALSE
      }

      sce <- if (run_singler) {
        SingleCellExperiment::SingleCellExperiment(
          assays  = list(logcounts = expr_singler),
          colData = S4Vectors::DataFrame(
            row.names = colnames(expr_singler),
            cluster   = seurat_object@meta.data[colnames(expr_singler),
                                      cluster_column, drop = TRUE]
          )
        )
      } else NULL

      se_agg <- if (run_singler) tryCatch(
        scuttle::summarizeAssayByGroup(
          sce, ids = sce$cluster, assay.type = "logcounts"),
        error = function(e) { warning(conditionMessage(e)); NULL }
      ) else NULL

      if (!is.null(se_agg)) {
        anno <- tryCatch(
          SingleR::SingleR(se_agg, ref = ref, labels = ref$label.fine,
                           assay.type.test = "mean"),
          error = function(e) { warning(conditionMessage(e)); NULL })

        if (!is.null(anno)) {
          sr_assign        <- anno$labels
          names(sr_assign) <- rownames(anno)
          seurat_object@meta.data[[singler_col]] <- as.character(sr_assign[seurat_object@meta.data[[cluster_column]]])

          # Number the labels: 01.CellType, 02.CellType ...
          lvls   <- levels(as.factor(seurat_object@meta.data[[singler_col]]))
          labels <- paste0(sprintf("%02d", seq_along(lvls)), ".", lvls)
          names(labels) <- lvls
          seurat_object@meta.data[[singler_col]] <- factor(
            as.character(labels[seurat_object@meta.data[[singler_col]]]))

          mycols_sr <- c(
            "#0D47A1","#3F81BD","#0F6FC6","#009DD9","#1B587C","#4BACC6",
            "#0BD0D9","#10CF9B","#7CCA62","#A5C249","#FFD000","#F79646",
            "#E65100","#FD817E","#FD625E","#C00000","#8872C4","#9B57D3",
            "#9030A0","#300890")
          singler_cols_out <- grDevices::colorRampPalette(mycols_sr)(
            length(levels(seurat_object@meta.data[[singler_col]])))
          names(singler_cols_out) <- levels(seurat_object@meta.data[[singler_col]])
          cols_out$singler <- singler_cols_out

          # Abbreviated numeric DimPlot. Wrapped so a plotting failure cannot
          # discard the SingleR column already written above - the panel is
          # simply skipped (p_singler stays NULL, guarded at assembly time).
          p_singler <- tryCatch({
            xx <- Seurat::DimPlot(seurat_object, reduction = reduction,
                                  group.by = singler_col, label = FALSE,
                                  cols = singler_cols_out, label.size = 7) +
              ggplot2::guides(color = ggplot2::guide_legend(
                override.aes = list(size = 5, alpha = 1), ncol = 2,
                title.theme = ggplot2::element_text(size = 15, face = "bold"),
                title.position = "top",
                label.theme  = ggplot2::element_text(size = 10)))

            num_labels        <- sprintf("%02d", seq_along(lvls))
            names(num_labels) <- labels   # labels are already "01.X", "02.X"...
            # Index by character (not the factor itself - that would use the
            # factor's integer codes and mislabel the panel).
            xx[[1]][["data"]][["Label"]] <- factor(
              num_labels[as.character(xx[[1]][["data"]][[singler_col]])])

            Seurat::LabelClusters(plot = xx, id = "Label", repel = FALSE)
          }, error = function(e) .skip_panel("SingleR UMAP panel", e))
        } else { run_singler <- FALSE }
      } else { run_singler <- FALSE }
    } else { run_singler <- FALSE }
  }

  # -- 5. Multi-panel UMAP (Cluster + extra + SingleR + scType + rcellmarker) -
  {
    umap_panels <- list()

    # Cluster (always first)
    umap_panels[["Cluster"]] <- Seurat::DimPlot(
      seurat_object, reduction = reduction, group.by = cluster_column,
      label = TRUE, cols = cluster_colors) +
      ggplot2::guides(color = ggplot2::guide_legend(
        override.aes = list(size = 5, alpha = 1), ncol = 5))

    # Dataset-specific extra columns
    for (ecol in extra_dimplot_cols) {
      ecols_use <- if (!is.null(extra_col_colors) && ecol %in% names(extra_col_colors))
        extra_col_colors[[ecol]]
      else {
        el <- levels(as.factor(seurat_object@meta.data[[ecol]]))
        stats::setNames(Nour_pal("all")(length(el)), el)
      }
      cols_out[[ecol]] <- ecols_use
      umap_panels[[ecol]] <- Seurat::DimPlot(
        seurat_object, reduction = reduction, group.by = ecol,
        label = TRUE, cols = ecols_use) +
        ggplot2::guides(color = ggplot2::guide_legend(
          override.aes = list(size = 5, alpha = 1), ncol = 3))
    }

    # SingleR
    if (run_singler && !is.null(p_singler))
      umap_panels[[singler_col]] <- p_singler

    # scType
    if (run_sctype)
      umap_panels[["scType"]] <- Seurat::DimPlot(
        seurat_object, reduction = reduction, group.by = "scType_CellType",
        label = TRUE, cols = sct_cols) +
        ggplot2::guides(color = ggplot2::guide_legend(
          override.aes = list(size = 5, alpha = 1), ncol = 2))

    # rcellmarker
    if (run_rcellmarker)
      umap_panels[["rcellmarker"]] <- Seurat::DimPlot(
        seurat_object, reduction = reduction, group.by = "rcellmarker_CellType",
        label = TRUE, cols = rcm_cols) +
        ggplot2::guides(color = ggplot2::guide_legend(
          override.aes = list(size = 5, alpha = 1), ncol = 3))

    p1 <- patchwork::wrap_plots(umap_panels, ncol = length(umap_panels)) &
      theme_NourMin() &
      ggplot2::theme(legend.position = "bottom") &
      Seurat::FontSize(x.title = 20, y.title = 20, main = 20) &
      ggplot2::scale_y_continuous(breaks = NULL) &
      ggplot2::scale_x_continuous(breaks = NULL) &
      ggplot2::xlab("UMAP1") & ggplot2::ylab("UMAP2")

    f_sr <- file.path(output_dir, paste0(file_prefix, " AutoAssignment umaps with singleR.pdf"))
    grDevices::pdf(f_sr, width = 5 * length(umap_panels), height = 7)
    .nk_mute_theme_warning(print(p1))
    grDevices::dev.off()
    message("  Saved: ", f_sr)
    .write_legend_sidecar(f_sr, paste0(
      "Multi-panel UMAP of ", ann_ctx$n_obs, " ", ann_ctx$unit,
      if (!is.null(ann_ctx$n_donors))
        paste0(" from ", format(ann_ctx$n_donors, big.mark = ","), " donors")
      else "",
      if (nchar(ann_ctx$obj_name) > 0) paste0(" [", ann_ctx$obj_name, "]") else "",
      ". Panels show cluster labels",
      if (length(extra_dimplot_cols) > 0)
        paste0(", ", paste(extra_dimplot_cols, collapse = ", ")) else "",
      if (run_singler) paste0(", ", singler_col,
                              " (numbered for readability)") else "",
      if (run_sctype)  ", scType automated annotation" else "",
      if (run_rcellmarker) ", rcellmarker automated annotation" else "",
      "."
    ))
  }

  # -- 6. Canonical-marker dotplots -------------------------------------------
  dotplot_list <- list()
  {
    csv_path <- if (is.null(markers_csv)) {
      system.file("extdata", "Markers.csv", package = "scSidekick")
    } else markers_csv

    if (!nzchar(csv_path) || !file.exists(csv_path)) {
      warning("Markers CSV not found - skipping canonical-marker dotplots.")
    } else {
      mdf_all <- utils::read.csv(csv_path, stringsAsFactors = FALSE)

      # Rename "Cell types" -> "Cell.types" (read.csv already does this, but be safe)
      if ("Cell.types" %in% colnames(mdf_all)) {
        mdf_all$CellType <- mdf_all$Cell.types
      } else if ("Cell types" %in% colnames(mdf_all)) {
        mdf_all$CellType <- mdf_all[["Cell types"]]
      }

      if (!gene_col_csv %in% colnames(mdf_all)) {
        warning("Column '", gene_col_csv,
                "' not found in markers CSV - skipping canonical dotplots.")
      } else {
        # Determine groups
        groups_to_plot <- if (!is.null(marker_groups)) {
          marker_groups
        } else {
          # NULL -> one group with everything
          list("All canonical markers" = unique(mdf_all$Type))
        }

        for (grp_name in names(groups_to_plot)) {
          type_filter <- groups_to_plot[[grp_name]]
          sub_df <- mdf_all[mdf_all$Type %in% type_filter &
                            !is.na(mdf_all[[gene_col_csv]]) &
                            nzchar(mdf_all[[gene_col_csv]]), ]
          if (nrow(sub_df) == 0) next

          markers_df <- data.frame(
            Genes    = sub_df[[gene_col_csv]],
            CellType = factor(sub_df$CellType,
                              levels = unique(sub_df$CellType)),
            stringsAsFactors = FALSE
          )
          dp <- tryCatch(
            SplitDotPlot(seurat_object, markers_df = markers_df,
                         gene_col = "Genes", gene_group_col = "CellType",
                         group.by = cluster_column, split.by = NULL,
                         col.min = col.min, col.max = col.max,
                         scale.min = scale.min, scale.max = scale.max,
                         assay = assay),
            error = function(e)
              .skip_panel(paste0("Marker dot plot '", grp_name, "'"), e)
          )
          if (!is.null(dp))
            dotplot_list[[grp_name]] <- dp
        }
      }
    }
  }

  # -- 7. Top DE markers dotplot (cluster-faceted) ----------------------------
  p_top_markers <- NULL
  {
    # Detect column names from the markers data frame
    fc_col <- if ("logFC" %in% colnames(markers)) "logFC" else
              if ("avg_log2FC" %in% colnames(markers)) "avg_log2FC" else NULL
    grp_col <- if ("group" %in% colnames(markers)) "group" else
               if ("cluster" %in% colnames(markers)) "cluster" else NULL
    feat_col <- if ("feature" %in% colnames(markers)) "feature" else
                if ("gene" %in% colnames(markers)) "gene" else NULL
    padj_col <- if ("padj" %in% colnames(markers)) "padj" else
                if ("p_val_adj" %in% colnames(markers)) "p_val_adj" else NULL

    if (!is.null(fc_col) && !is.null(grp_col) && !is.null(feat_col)) {
      m2 <- markers
      colnames(m2)[colnames(m2) == fc_col]   <- "logFC"
      colnames(m2)[colnames(m2) == grp_col]  <- "group"
      colnames(m2)[colnames(m2) == feat_col] <- "feature"
      if (!is.null(padj_col))
        colnames(m2)[colnames(m2) == padj_col] <- "padj"

      top_dp <- m2
      if ("padj" %in% colnames(top_dp))
        top_dp <- dplyr::filter(top_dp, padj < 0.05)
      if ("avgExpr" %in% colnames(top_dp))
        top_dp <- top_dp |>
          dplyr::group_by(group) |>
          dplyr::top_n(n = 100, wt = avgExpr) |>
          dplyr::top_n(n = -50, wt = if ("padj" %in% colnames(top_dp)) padj else logFC) |>
          dplyr::ungroup()
      top_dp <- top_dp |>
        dplyr::group_by(group) |>
        dplyr::top_n(n = top_n_per_cluster, wt = logFC) |>
        dplyr::ungroup() |>
        dplyr::arrange(group)
      top_dp <- top_dp[!duplicated(top_dp$feature), ]

      if (nrow(top_dp) > 0) {
        top_df <- data.frame(Genes = top_dp$feature,
                             ClusterGroup = top_dp$group,
                             stringsAsFactors = FALSE)
        p_top_markers <- tryCatch(
          SplitDotPlot(seurat_object, markers_df = top_df,
                       gene_col = "Genes", gene_group_col = "ClusterGroup",
                       group.by = cluster_column, split.by = NULL,
                       col.min = col.min, col.max = col.max,
                       scale.min = scale.min, scale.max = scale.max,
                       assay = assay),
          error = function(e) .skip_panel("Top DE markers dot plot", e)
        )
        if (!is.null(p_top_markers))
          dotplot_list[["Top DE markers"]] <- p_top_markers
      }
    }
  }

  # Record of which assay the annotation used (and why), for the legend and
  # for ExtractMethods(); every panel attempt above has finished by now.
  ah_record <- list(
    assay          = assay,
    default_assay  = default_assay,
    switched       = !identical(assay, default_assay) && !is.null(assay_decision),
    reason         = assay_reason,
    decision       = assay_decision,
    steps          = c(if (run_sctype) "scType", if (run_singler) "SingleR",
                       "marker dot plots"),
    skipped_panels = skipped_panels)

  # -- 8. Combined Assignment Helper PDF --------------------------------------
  # Stack everything vertically on ONE page using patchwork's `/` operator,
  # matching the original `p1 / p23/p22 / p2 / p3` pattern.
  # Each entry in dotplot_list is already a patchwork object from SplitDotPlot.
  {
    all_plot_list <- c(list(p1), unname(dotplot_list))
    all_plot_list <- Filter(Negate(is.null), all_plot_list)

    if (length(all_plot_list) > 0) {
      f_helper <- file.path(output_dir,
                            paste0("Assignment Helper ", file_prefix,
                                   " UMAPs and Dotplots.pdf"))

      # Combine into a single stacked figure
      combined <- Reduce(`/`, all_plot_list)

      # Height: ~7 in for the UMAP panel + ~8 in per dotplot panel
      total_h <- max(7, min(80, 7 + length(dotplot_list) * 8))

      grDevices::pdf(f_helper, width = 25, height = total_h)
      .nk_mute_theme_warning(print(combined))
      grDevices::dev.off()
      message("  Saved: ", f_helper)

      .write_legend_sidecar(f_helper, paste0(
        "Combined annotation helper for ", ann_ctx$n_obs, " ", ann_ctx$unit,
        if (!is.null(ann_ctx$n_donors))
          paste0(" from ", format(ann_ctx$n_donors, big.mark = ","), " donors")
        else "",
        if (nchar(ann_ctx$obj_name) > 0) paste0(" [", ann_ctx$obj_name, "]") else "",
        ". Top panel: multi-method UMAP comparison (cluster labels",
        if (run_singler) paste0(", ", singler_col) else "",
        if (run_sctype)  ", scType" else "",
        if (run_rcellmarker) ", rcellmarker" else "",
        if (length(extra_dimplot_cols) > 0)
          paste0(", ", paste(extra_dimplot_cols, collapse = ", ")) else "",
        "). Subsequent panels: canonical marker dot plots",
        if ("Top DE markers" %in% names(dotplot_list))
          paste0(" and top-", top_n_per_cluster, " DE genes per cluster")
        else "",
        ". Dot size = % expressing cells; color = mean scaled expression. ",
        .nk_annotation_assay_sentence(ah_record)
      ))
    }
  }

  seurat_object@misc$annotation_colors <- cols_out
  seurat_object@misc$annotation_helper <- ah_record
  if (length(skipped_panels)) {
    message("CellTypeAssignmentHelper complete, but ", length(skipped_panels),
            " panel(s) were SKIPPED (assay used: '", assay, "'):\n  - ",
            paste(skipped_panels, collapse = "\n  - "),
            "\nThe list is kept in seurat_object@misc$annotation_helper$skipped_panels.")
  } else {
    message("CellTypeAssignmentHelper complete (assay: '", assay, "').")
  }
  invisible(seurat_object)
}
