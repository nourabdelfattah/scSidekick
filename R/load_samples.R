# =============================================================================
# scSidekick sample loading helpers
#
# LoadSamplesRNA()  - per-sample 10X loading, QC (doublets + miQC), and merge
#                     for scRNA-seq / snRNA-seq datasets.
# PlotQCMetrics()   - QC visualisation for the merged (pre-filtration) object:
#                     mito/ribo ratios, density plots, violin plots, barplots.
#
# Supports two metadata styles:
#   1. data.frame (recommended) - one row per sample; every column is added to
#      Seurat @meta.data automatically.
#   2. named lists / NULL - legacy parallel-vector style.
#
# Path construction uses {placeholder} templates so the function works with
# any Cellranger output layout.
# =============================================================================

# Internal: substitute {name} placeholders in a path string
.fill_path <- function(template, ...) {
  vals   <- list(...)
  result <- template
  for (nm in names(vals))
    result <- gsub(paste0("{", nm, "}"), vals[[nm]], result, fixed = TRUE)
  result
}

# Internal: auto-convert "LIB220" -> "LIB_220" (insert _ before trailing digits)
.auto_run_id_x <- function(run_id) {
  gsub("([A-Za-z]+)([0-9]+)$", "\\1_\\2", run_id)
}


# Identity of one sample's processing: the input file(s) (path, size, and
# modification time - cheap, and changes when the file is replaced) plus the
# QC settings. Compared on resume so a cached sample made from different
# inputs or settings is reprocessed instead of silently reused.
.nk_sample_fingerprint <- function(sid, data_path, qc_fp) {
  info <- if (!is.na(data_path) && file.exists(data_path)) {
    fi <- if (dir.exists(data_path))
      file.info(list.files(data_path, full.names = TRUE)) else file.info(data_path)
    list(size = sum(fi$size, na.rm = TRUE),
         mtime = as.character(max(fi$mtime, na.rm = TRUE)))
  } else list(size = NA, mtime = NA)
  list(sample = sid, data_path = as.character(data_path), input = info, qc = qc_fp)
}

# Names of the top-level fingerprint pieces that differ (for the resume message).
.nk_fp_diff <- function(a, b) {
  flat <- function(x, pre = "") unlist(lapply(names(x), function(n)
    if (is.list(x[[n]]) && !is.null(names(x[[n]]))) flat(x[[n]], paste0(pre, n, "$"))
    else stats::setNames(list(paste(format(x[[n]]), collapse = ",")), paste0(pre, n))),
    recursive = FALSE)
  fa <- flat(a); fb <- flat(b)
  nm <- union(names(fa), names(fb))
  d  <- nm[vapply(nm, function(n) !identical(fa[[n]], fb[[n]]), logical(1))]
  if (length(d)) d else "unknown"
}

# Print one line per optional QC step saying how many samples it completed,
# skipped or failed - so a skipped step is visible at the end of a long run
# instead of only as an earlier warning.
.nk_report_qc_steps <- function(qc_steps) {
  if (!nrow(qc_steps)) return(invisible(NULL))
  for (st in unique(qc_steps$step)) {
    x <- qc_steps[qc_steps$step == st, , drop = FALSE]
    tab <- table(factor(x$status, levels = c("completed", "skipped", "failed")))
    msg <- paste0(st, ": completed for ", tab[["completed"]], "/", nrow(x), " sample(s)")
    if (tab[["skipped"]]) msg <- paste0(msg, "; SKIPPED for ", tab[["skipped"]], " (",
                                        paste(unique(x$detail[x$status == "skipped"]), collapse = "; "), ")")
    if (tab[["failed"]])  msg <- paste0(msg, "; FAILED for ", tab[["failed"]], " (",
                                        paste(unique(x$detail[x$status == "failed"]), collapse = "; "), ")")
    message("QC step - ", msg, ".")
  }
  invisible(NULL)
}

# Map LoadSamplesRNA's `modality` label onto the assay_type vocabulary that
# PrepObject / legends / methods text read from @misc$nk_settings$assay_type.
.nk_modality_to_assay_type <- function(modality) {
  switch(modality,
         "scRNA-seq" = "scRNAseq",
         "snRNA-seq" = "snRNAseq",
         modality)
}

# Record the modality where the rest of the package looks for it, so figure
# legends ("nuclei" vs "cells" vs "spots") and methods text pick it up without
# the user having to call PrepObject(assay_type = ...). `modalities` is a named
# character vector: assay name -> what it holds (e.g. c(RNA = "RNA", ADT = "ADT")).
.nk_record_modality <- function(seurat_object, assay_type, modalities = NULL) {
  if (is.null(seurat_object@misc$nk_settings))
    seurat_object@misc$nk_settings <- list(colors = list(), levels = list())
  seurat_object@misc$nk_settings$assay_type <- assay_type
  if (!is.null(modalities))
    seurat_object@misc$nk_settings$modalities <- modalities
  seurat_object
}

# Derive assay_type + the assay -> modality map from what is actually in the
# object, and record both in nk_settings.
.nk_finalize_modality <- function(seurat_object, modality, lt_names = NULL) {
  assays <- SeuratObject::Assays(seurat_object)
  mods <- stats::setNames(rep(NA_character_, length(assays)), assays)
  for (a in assays) {
    cls <- class(seurat_object[[a]])[1]
    mods[a] <- if (grepl("Chromatin", cls)) "ATAC"
               else if (a %in% c("ADT", "HTO")) a
               else if (grepl("^ATAC", a)) "ATAC"
               else if (a %in% lt_names || grepl("^predictions", a)) "label transfer"
               else "RNA"
  }
  has_image <- length(SeuratObject::Images(seurat_object)) > 0
  assay_type <- if (has_image) "Visium"
                else if (any(mods == "ATAC")) "scMultiome"
                else .nk_modality_to_assay_type(modality)
  .nk_record_modality(seurat_object, assay_type, modalities = mods)
}


# Resolve the gene annotation Signac needs for TSS enrichment / gene activity.
# Accepts a GRanges, a function returning one, an EnsDb object, or a species
# shortcut ("mouse" / "human") that uses the installed EnsDb.* package. Sequence
# names are converted to UCSC style ("chr1", "chrM") to match 10x references
# (a plain "chr" prefix would turn MT into "chrMT"). Resolved ONCE per call.
.nk_resolve_atac_annotation <- function(x) {
  if (is.null(x)) return(NULL)
  if (!requireNamespace("Signac", quietly = TRUE))
    stop("`atac_annotation` needs the 'Signac' package.", call. = FALSE)
  ann <- if (inherits(x, "GRanges")) x
    else if (is.function(x)) x()
    else if (inherits(x, "EnsDb")) suppressWarnings(Signac::GetGRangesFromEnsDb(x))
    else if (is.character(x) && length(x) == 1L) {
      pkg <- switch(tolower(x),
        mouse = , mm10 = , mm = , "mus musculus" = "EnsDb.Mmusculus.v79",
        human = , hg38 = , hs = , "homo sapiens" = "EnsDb.Hsapiens.v86",
        stop("`atac_annotation` = \"", x, "\" is not a known species shortcut ",
             "(use \"mouse\", \"human\", a GRanges, or an EnsDb).", call. = FALSE))
      if (!requireNamespace(pkg, quietly = TRUE))
        stop("Package '", pkg, "' is needed for atac_annotation = \"", x, "\".",
             call. = FALSE)
      message("Building the ", x, " gene annotation from ", pkg, " (once)...")
      # GetGRangesFromEnsDb emits dozens of harmless Seqinfo-merge warnings
      suppressWarnings(Signac::GetGRangesFromEnsDb(getExportedValue(pkg, pkg)))
    } else stop("`atac_annotation` must be a GRanges, EnsDb, function, or ",
                "\"mouse\"/\"human\".", call. = FALSE)
  suppressWarnings(GenomeInfoDb::seqlevelsStyle(ann) <- "UCSC")
  ann
}

# Per-sample spatial steps: QC figure, SCTransform, reference label transfer
# ("deconvolution") into one assay per reference, and a spatial map of the
# predictions. Doing the transfer PER SAMPLE, before merging, keeps each slide's
# own SCT model and anchors. Every step is guarded so one failure cannot lose
# the loaded sample.
.nk_spatial_sample_steps <- function(seurat_object, im, sid, output_dir, main_assay) {
  img <- SeuratObject::Images(seurat_object)
  if (!length(img)) return(seurat_object)
  slice <- img[length(img)]

  # ---- QC figure (counts per spot: distribution + where they are) ----
  if (isTRUE(im$spatial_plots)) {
    ncol_feat <- paste0("nCount_", main_assay)
    f_qc <- file.path(output_dir, paste0(sid, " Spatial QC.pdf"))
    ok <- tryCatch({
      # plain ggplot (Seurat::VlnPlot is not used: it fails under ggplot2 >= 4)
      qc_df <- data.frame(sample = sid, count = seurat_object@meta.data[[ncol_feat]])
      p1 <- ggplot2::ggplot(qc_df, ggplot2::aes(x = .data$sample, y = .data$count)) +
        ggplot2::geom_violin(fill = "grey85", color = "grey30", scale = "width") +
        ggplot2::geom_jitter(width = 0.15, size = 0.3, alpha = 0.4) +
        ggplot2::labs(x = NULL, y = ncol_feat) +
        theme_NourMin()
      p2 <- Seurat::SpatialFeaturePlot(seurat_object, features = ncol_feat,
                                       images = slice, image.alpha = 0.5)
      grDevices::pdf(f_qc, width = 10, height = 5)
      print(patchwork::wrap_plots(p1, p2))
      grDevices::dev.off()
      TRUE
    }, error = function(e) {
      try(grDevices::dev.off(), silent = TRUE)
      message("  Spatial QC figure skipped for ", sid, ": ", conditionMessage(e)); FALSE })
    if (ok) {
      .write_legend_sidecar(f_qc, paste0(
        "Total counts per spot (", ncol_feat, ") for sample ", sid, ": violin plot ",
        "of the distribution (left) and the same values over the tissue image ",
        "(right)."))
      message("  Saved: ", f_qc)
    }
  }

  # ---- SCTransform (needed for SCT-based label transfer) ----
  if (isTRUE(im$sct) || length(im$label_transfer)) {
    message("  SCTransform (", main_assay, ")...")
    seurat_object <- tryCatch(
      Seurat::SCTransform(seurat_object, assay = main_assay, verbose = FALSE),
      error = function(e) { warning("SCTransform failed for ", sid, ": ",
                                    conditionMessage(e), call. = FALSE); seurat_object })
  }

  # ---- Reference label transfer, one prediction assay per reference ----
  if (length(im$label_transfer) && "SCT" %in% SeuratObject::Assays(seurat_object)) {
    seurat_object <- tryCatch(
      Seurat::RunPCA(seurat_object, assay = "SCT", verbose = FALSE,
                     reduction.name = "pca.sct", reduction.key = "PCSCT_"),
      error = function(e) { warning("PCA on SCT failed for ", sid, ": ",
                                    conditionMessage(e), call. = FALSE); seurat_object })
    for (nm in names(im$label_transfer)) {
      lt <- im$label_transfer[[nm]]
      message("  Label transfer '", nm, "' (", lt$labels, ")...")
      seurat_object <- tryCatch({
        dims <- lt$dims %||% 1:30
        dims <- dims[dims <= ncol(SeuratObject::Embeddings(seurat_object, "pca.sct"))]
        anchors <- Seurat::FindTransferAnchors(
          reference = lt$reference, query = seurat_object,
          normalization.method = "SCT", verbose = FALSE)
        refdata <- stats::setNames(as.character(lt$reference@meta.data[[lt$labels]]),
                                   rownames(lt$reference@meta.data))
        pred <- Seurat::TransferData(
          anchorset = anchors, refdata = refdata, prediction.assay = TRUE,
          weight.reduction = seurat_object[["pca.sct"]], dims = dims,
          verbose = FALSE)
        seurat_object[[nm]] <- pred
        seurat_object
      }, error = function(e) {
        warning("Label transfer '", nm, "' failed for ", sid, ": ",
                conditionMessage(e), call. = FALSE)
        seurat_object })

      # map of the predicted labels over the tissue
      if (isTRUE(im$spatial_plots) && nm %in% SeuratObject::Assays(seurat_object)) {
        feats <- setdiff(rownames(seurat_object[[nm]]), "max")
        f_sp <- file.path(output_dir, paste0(sid, " ", nm, " SpatialFeaturePlot.pdf"))
        ok <- tryCatch({
          tmp <- seurat_object
          SeuratObject::DefaultAssay(tmp) <- nm
          ncol_p <- min(4L, length(feats))
          nrow_p <- ceiling(length(feats) / ncol_p)
          pl <- Seurat::SpatialFeaturePlot(tmp, features = feats, images = slice,
                  image.alpha = 0.5, crop = TRUE, pt.size.factor = 2, ncol = ncol_p) &
            ggplot2::theme(legend.position = "right")
          grDevices::pdf(f_sp, width = 5 * ncol_p, height = 5 * nrow_p)
          print(pl)
          grDevices::dev.off()
          TRUE
        }, error = function(e) {
          try(grDevices::dev.off(), silent = TRUE)
          message("  Prediction map skipped for ", sid, ": ", conditionMessage(e)); FALSE })
        if (ok) {
          .write_legend_sidecar(f_sp, paste0(
            "Predicted cell-type scores for sample ", sid, " from the '", nm,
            "' label transfer (reference labels: ", lt$labels, "), one panel per ",
            "label, over the tissue image. Scores come from Seurat TransferData ",
            "on SCT-normalized data and were computed on this slide alone."))
          message("  Saved: ", f_sp)
        }
      }
    }
  }
  SeuratObject::DefaultAssay(seurat_object) <- main_assay
  seurat_object
}

# Attach the extra modalities of one sample (ADT, ATAC peaks, Visium image).
# `mat_all` is what Read10X / Read10X_h5 returned (a named list when the file has
# several feature types). Returns list(obj, attached = named chr vector of the
# assays/images added).
.nk_attach_modalities <- function(seurat_object, mat_all, spec, sid,
                                  run_id = NULL, run_id_x = NULL,
                                  base_dir = NULL, data_dir = NULL) {
  attached <- character(0)
  cells    <- colnames(seurat_object)
  is_list  <- is.list(mat_all) && !is.null(names(mat_all))

  # ---- ADT / CITE-seq ("Antibody Capture") -----------------------------------
  a <- spec$adt
  if (!isFALSE(a$mode)) {
    if (is_list && "Antibody Capture" %in% names(mat_all)) {
      adt <- mat_all[["Antibody Capture"]]
      keep <- intersect(cells, colnames(adt))
      adt  <- adt[, keep, drop = FALSE]
      # Seurat feature names cannot contain underscores (10x ADT names often do)
      rownames(adt) <- gsub("_", "-", rownames(adt), fixed = TRUE)
      seurat_object[[a$assay]] <- suppressWarnings(SeuratObject::CreateAssayObject(counts = adt))
      norm <- a$normalization
      if (norm == "CLR") {
        seurat_object <- Seurat::NormalizeData(seurat_object, assay = a$assay,
                          normalization.method = "CLR", margin = 2, verbose = FALSE)
      } else if (norm == "LogNormalize") {
        seurat_object <- Seurat::NormalizeData(seurat_object, assay = a$assay,
                          normalization.method = "LogNormalize", verbose = FALSE)
      }
      SeuratObject::VariableFeatures(seurat_object, assay = a$assay) <- rownames(adt)
      message("  Added ADT assay '", a$assay, "': ", nrow(adt), " proteins, ",
              length(keep), " cells (", norm, " normalization).")
      attached[a$assay] <- "ADT"
    } else if (identical(a$mode, TRUE)) {
      warning("adt = TRUE but no 'Antibody Capture' matrix was found for ", sid, ".",
              call. = FALSE)
    }
  }

  # ---- ATAC peaks ("Peaks", 10x multiome) -------------------------------------
  b <- spec$atac
  if (isTRUE(b$mode) || identical(b$mode, "auto")) {
    if (is_list && "Peaks" %in% names(mat_all)) {
      pk   <- mat_all[["Peaks"]]
      keep <- intersect(cells, colnames(pk))
      pk   <- pk[, keep, drop = FALSE]
      frag <- NULL
      if (!is.null(b$fragments_template)) {
        fp <- .fill_path(b$fragments_template, base_dir = base_dir %||% "",
                         run_id = run_id %||% sid, run_id_x = run_id_x %||% sid,
                         data_dir = data_dir %||% "")
        if (file.exists(fp)) frag <- fp
        else message("  ATAC fragments file not found (continuing without it): ", fp)
      }
      if (requireNamespace("Signac", quietly = TRUE)) {
        chrom <- tryCatch(
          Signac::CreateChromatinAssay(counts = pk, sep = c(":", "-"),
                                       fragments = frag, annotation = b$annotation),
          error = function(e) { message("  Signac ChromatinAssay failed (",
                                        conditionMessage(e), "); using a count assay."); NULL })
        seurat_object[[b$assay]] <- chrom %||% SeuratObject::CreateAssayObject(counts = pk)

        # Per-cell ATAC QC (nucleosome_signal, TSS.enrichment), as in the usual
        # Signac workflow. Needs the fragments file and a gene annotation. The
        # default assay is switched to ATAC only while these run.
        if (isTRUE(b$qc) && !is.null(chrom)) {
          if (is.null(frag) || is.null(b$annotation)) {
            message("  ATAC QC (NucleosomeSignal / TSSEnrichment) skipped: it needs ",
                    "fragments_template and atac_annotation.")
          } else {
            prev <- SeuratObject::DefaultAssay(seurat_object)
            SeuratObject::DefaultAssay(seurat_object) <- b$assay
            # Run the two metrics separately so one failing keeps the other.
            seurat_object <- tryCatch(
              Signac::NucleosomeSignal(seurat_object, verbose = FALSE),
              error = function(e) {
                message("  NucleosomeSignal failed for ", sid, ": ", conditionMessage(e))
                seurat_object })
            seurat_object <- tryCatch(
              Signac::TSSEnrichment(seurat_object, verbose = FALSE),
              error = function(e) {
                msg <- conditionMessage(e)
                message("  TSSEnrichment failed for ", sid, ": ", msg)
                if (grepl("at least two dimensions", msg, fixed = TRUE))
                  message("  This is a known Signac/Matrix incompatibility in older ",
                          "Signac releases (installed: ",
                          as.character(utils::packageVersion("Signac")),
                          "). Updating Signac usually fixes it.")
                seurat_object })
            SeuratObject::DefaultAssay(seurat_object) <- prev
            qc_have <- intersect(c("nucleosome_signal", "TSS.enrichment"),
                                 colnames(seurat_object@meta.data))
            if (length(qc_have))
              message("  ATAC QC added: ", paste(qc_have, collapse = ", "), ".")
          }
        }
      } else {
        message("  Package 'Signac' not installed - storing peaks as a plain count assay.")
        seurat_object[[b$assay]] <- SeuratObject::CreateAssayObject(counts = pk)
      }
      message("  Added ATAC assay '", b$assay, "': ", nrow(pk), " peaks, ",
              length(keep), " cells.")
      attached[b$assay] <- "ATAC"
    } else if (isTRUE(b$mode)) {
      warning("atac = TRUE but no 'Peaks' matrix was found for ", sid, ".", call. = FALSE)
    }
  }

  # ---- Visium image (spatial/ folder) ------------------------------------------
  im <- spec$image
  if (!is.null(im)) {
    dir_i <- im$dir %||% (if (!is.null(im$dirs)) unname(im$dirs[sid]) else NULL)
    if (is.null(dir_i) && !is.null(im$template))
      dir_i <- .fill_path(im$template, base_dir = base_dir %||% "",
                          run_id = run_id %||% sid, run_id_x = run_id_x %||% sid,
                          data_dir = data_dir %||% "")
    if (!is.null(dir_i)) {
      # accept either the spatial/ folder itself or the run folder containing it
      if (!file.exists(file.path(dir_i, "scalefactors_json.json")) &&
          file.exists(file.path(dir_i, "spatial", "scalefactors_json.json")))
        dir_i <- file.path(dir_i, "spatial")
      img <- tryCatch(
        Seurat::Read10X_Image(image.dir = dir_i, filter.matrix = TRUE),
        error = function(e) { warning("Could not read the Visium image for ", sid,
                                      " from ", dir_i, ": ", conditionMessage(e),
                                      call. = FALSE); NULL })
      if (!is.null(img)) {
        common <- intersect(cells, SeuratObject::Cells(img))
        if (length(common) == 0L) {
          warning("No barcodes overlap between the counts and the tissue positions for ",
                  sid, "; image not attached.", call. = FALSE)
        } else {
          if (length(common) < length(cells))
            message("  Visium image: ", length(cells) - length(common),
                    " barcode(s) have no tissue position and are dropped.")
          seurat_object <- seurat_object[, common]
          img <- img[common]
          SeuratObject::DefaultAssay(img) <- SeuratObject::DefaultAssay(seurat_object)
          nm <- im$name %||% make.names(sid)
          seurat_object[[nm]] <- img
          message("  Attached Visium image '", nm, "' (", length(common), " spots).")
          attached[nm] <- "image"
        }
      }
    }
  }
  list(obj = seurat_object, attached = attached)
}


#' Load, QC, and merge 10X scRNA-seq samples
#'
#' Iterates over a list of samples, reads the 10X count data, optionally
#' adds per-cell annotation CSVs, attaches per-sample metadata, runs
#' doublet detection (scDblFinder) and miQC quality control, saves per-sample QC plots,
#' and finally merges all objects into a single Seurat object.
#'
#' @section Input methods:
#' Three ways to point the function at your data:
#' \enumerate{
#'   \item \strong{h5 files via templates} (default, \code{input_type = "h5"}):
#'     paths built from \code{base_dir} + \code{h5_template} using
#'     \code{Read10X_h5()}. Matches Cellranger-multi output.
#'   \item \strong{10X matrix folders via templates}
#'     (\code{input_type = "10x_dir"}): paths built from \code{base_dir} +
#'     \code{matrix_dir_template} and read with \code{Read10X()}. Each folder
#'     must contain \code{barcodes.tsv(.gz)}, \code{features.tsv(.gz)}, and
#'     \code{matrix.mtx(.gz)} (the Cellranger \code{filtered_feature_bc_matrix/}
#'     directory).
#'   \item \strong{Explicit paths} (\code{data_paths = ...}): a character vector
#'     of exact h5 files or matrix folders, one per sample, used verbatim.
#'     Use this when your samples are not organized in a consistent layout.
#'     \code{base_dir} and the templates are then ignored for path building.
#' }
#'
#' @section Metadata (recommended - `metadata` data.frame):
#' Pass a `data.frame` with one row per sample.  The column named by
#' `sample_id_col` must match `sample_ids` exactly.  Every other column is
#' added to `@@meta.data` automatically.
#'
#' ```r
#' sample_meta <- data.frame(
#'   sample_id = c("HC1","HC2","AD1","FTD1"),
#'   run_id    = c("LIB220","LIB221","LIB222","LIB223"),
#'   patient   = c("Firstable","Cododge","Transferism","Promiseable"),
#'   group     = c("HC","HC","AD","FTD"),
#'   sex       = c("M","F","M","F"),
#'   batch     = c(1L, 1L, 1L, 1L)
#' )
#' ```
#'
#' @section Path templates:
#' Paths are built from `base_dir`, `run_id`, and `run_id_x` using
#' `{placeholder}` substitution.  The defaults match Cellranger-multi output:
#' ```
#' {base_dir}/{run_id}/per_sample_outs/{run_id_x}/count/
#'   sample_filtered_feature_bc_matrix.h5
#' ```
#' Override `h5_template` or `cellanno_template` for other layouts.
#'
#' @param sample_ids Character vector of human-readable sample IDs
#'   (e.g. `c("HC1","HC2","AD1")`). Used as Seurat project names and as the
#'   key column when matching `metadata`.
#' @param run_ids Character vector of Cellranger run IDs corresponding to
#'   `sample_ids` (e.g. `paste0("LIB", 220:223)`). Used to build h5 / matrix
#'   paths and as cell-id prefixes on merge. `NULL` (allowed only when
#'   `data_paths` is supplied) falls back to `sample_ids`.
#' @param input_type Character. How to read each sample's counts:
#'   `"h5"` (default) uses `Seurat::Read10X_h5()`; `"10x_dir"` uses
#'   `Seurat::Read10X()` on a matrix folder. Ignored if `data_paths` already
#'   points at the right kind of source (the type is still used to pick the
#'   reader, so set it to match your `data_paths`).
#' @param data_paths Character vector or `NULL`. Exact path to each sample's
#'   data source (an h5 file when `input_type = "h5"`, or a matrix folder when
#'   `input_type = "10x_dir"`), one entry per `sample_ids`. When supplied,
#'   `base_dir` and the path templates are bypassed entirely. Default `NULL`.
#' @param run_ids_x Character vector or `NULL`. The "underscored" form of
#'   `run_ids` used in `per_sample_outs/` subdirectory names
#'   (e.g. `paste0("LIB_", 220:223)`). `NULL` auto-generates by inserting
#'   `_` before the trailing digit block: `"LIB220"` -> `"LIB_220"`.
#' @param metadata Data frame or `NULL`. One row per sample; must contain a
#'   column matching `sample_id_col`. All other columns are attached to
#'   `@@meta.data`. `NULL` skips this step (metadata must be added manually
#'   afterwards).
#' @param sample_id_col Character. Name of the column in `metadata` that
#'   matches `sample_ids`. Default `"sample_id"`.
#' @param base_dir Character or `NULL`. Root directory containing the
#'   Cellranger run folders (one subfolder per `run_id`). Required unless
#'   `data_paths` is supplied.
#' @param h5_template Character. Path template for the h5 file
#'   (`input_type = "h5"`). Available placeholders: `{base_dir}`, `{run_id}`,
#'   `{run_id_x}`. Default matches Cellranger-multi per-sample output layout.
#' @param matrix_dir_template Character. Path template for the 10X matrix
#'   folder (`input_type = "10x_dir"`). Same placeholders as `h5_template`.
#'   Default `"{base_dir}/{run_id}/filtered_feature_bc_matrix"`.
#' @param cellanno_template Character or `NULL`. Path template for the
#'   per-cell annotation CSV (e.g. from Cellranger cell-type calling).
#'   `NULL` disables cell annotation loading. Files that do not exist are
#'   silently skipped per sample - it is safe to provide a template even when
#'   only some samples have the file.
#' @param output_dir Character. Directory for per-sample QC PDF plots.
#' @param robj_dir Character or `NULL`. Directory for saving the final merged
#'   Seurat object. `NULL` skips saving.
#' @param merged_filename Character. Filename for the saved merged object.
#'   Default `"merged_object.rds"`.
#' @param save_individual Logical. Save each fully-processed sample as its own
#'   `<sample_id>.rds` in `individual_dir` as it finishes. Combined with
#'   `resume = TRUE`, this lets a long load survive interruptions. Default
#'   `FALSE`.
#' @param resume Logical. Before processing a sample, check `individual_dir`
#'   for an existing `<sample_id>.rds`; if found, load it and skip all
#'   re-processing (read, QC, doublets, miQC) for that sample. Default `FALSE`.
#' @param individual_dir Character or `NULL`. Directory for the per-sample
#'   `.rds` files used by `save_individual` / `resume`. `NULL` defaults to
#'   `<robj_dir or output_dir>/Individual_Samples`.
#' @param min.features Integer. Minimum features per cell for
#'   `CreateSeuratObject()`. Default `100`.
#' @param mt_pattern Character. Regex pattern for mitochondrial genes.
#'   Default `"^MT-"` (human). Use `"^mt-"` for mouse.
#' @param run_doublet Logical. Run `scDblFinder` doublet detection (seeded, so repeat runs agree)?
#'   Default `TRUE`.
#' @param doublet_rate Numeric or `NULL`. Expected doublet rate per 1 000
#'   cells loaded. `NULL` auto-computes as `ncol(seurat_object) / 1000 * 0.01`.
#' @param run_miqc Logical. Flag low-quality cells with miQC (a two-component
#'   mixture model fitted with `flexmix`)? Default `TRUE`.
#' @param miqc_posterior Numeric. miQC posterior probability cutoff. Cells
#'   above this are flagged as low quality. Default `0.95`.
#' @param force_assay_v3 Logical. Convert the RNA assay to Seurat v3 format
#'   (`as(seurat_object[["RNA"]], "Assay")`) after creation? Needed for compatibility
#'   with older packages. Default `TRUE`.
#' @param merge_samples Logical. Merge all sample objects into one Seurat
#'   object at the end? Default `TRUE`.
#' @param add_cell_ids Character vector or `NULL`. Prefix added to each cell
#'   barcode on merge. `NULL` uses `run_ids`.
#' @param modality Character. Sequencing modality label stored in the merged
#'   object's metadata and `@misc$scSidekick_params`. One of `"scRNA-seq"`
#'   (default) or `"snRNA-seq"`. It is also recorded in
#'   `@misc$nk_settings$assay_type` (the vocabulary `PrepObject()` uses), so
#'   figure legends and methods text say "nuclei" or "cells" without a separate
#'   `PrepObject(assay_type = ...)` call.
#' @param extra_modalities `NULL` or a list describing extra assays to attach
#'   from the same files (ADT, ATAC peaks, a Visium image). Built for you by
#'   [LoadSamplesMultimodal()]; leave `NULL` here for plain RNA loading. When the
#'   files contain other feature types (for example `Antibody Capture`) and this
#'   is `NULL`, they are ignored and a message says so.
#'
#' @return If `merge_samples = TRUE`, the merged Seurat object (invisibly).
#'   If `merge_samples = FALSE`, a named list of individual Seurat objects.
#' @export
#'
#' @examples
#' # Not run: reads Cell Ranger output files from disk.
#' \dontrun{
#' obj <- LoadSamplesRNA(
#'   sample_ids = c("Sample1", "Sample2"),
#'   base_dir   = "~/data/cellranger",
#'   output_dir = "QC")
#' }
LoadSamplesRNA <- function(
    sample_ids,
    run_ids            = NULL,
    run_ids_x          = NULL,
    input_type         = c("h5", "10x_dir"),
    data_paths         = NULL,
    metadata           = NULL,
    sample_id_col      = "sample_id",
    base_dir           = NULL,
    h5_template        = paste0("{base_dir}/{run_id}/per_sample_outs/",
                                "{run_id_x}/count/",
                                "sample_filtered_feature_bc_matrix.h5"),
    matrix_dir_template = "{base_dir}/{run_id}/filtered_feature_bc_matrix",
    cellanno_template  = paste0("{base_dir}/{run_id}/per_sample_outs/",
                                "{run_id_x}/count/",
                                "cell_types/cell_types.csv"),
    output_dir,
    robj_dir           = NULL,
    merged_filename    = "merged_object.rds",
    save_individual    = FALSE,
    resume             = FALSE,
    individual_dir     = NULL,
    min.features       = 100L,
    mt_pattern         = "^MT-",
    run_doublet        = TRUE,
    doublet_rate       = NULL,
    run_miqc           = TRUE,
    miqc_posterior     = 0.95,
    force_assay_v3     = TRUE,
    merge_samples      = TRUE,
    add_cell_ids       = NULL,
    modality           = c("scRNA-seq", "snRNA-seq"),
    extra_modalities   = NULL
) {
  modality   <- match.arg(modality)
  input_type <- match.arg(input_type)

  # -- Validate / prepare ------------------------------------------------------
  # run_ids are optional when explicit data_paths are supplied (fall back to
  # the human-readable sample_ids for cell-id prefixes etc.).
  if (is.null(run_ids)) {
    if (is.null(data_paths))
      stop("`run_ids` is required unless you supply explicit `data_paths`.")
    run_ids <- sample_ids
  }
  stopifnot(length(sample_ids) == length(run_ids))

  # Explicit paths bypass templates; otherwise base_dir is required.
  use_explicit_paths <- !is.null(data_paths)
  if (use_explicit_paths) {
    if (length(data_paths) != length(sample_ids))
      stop("`data_paths` must have one entry per sample (",
           length(sample_ids), " expected, got ", length(data_paths), ").")
  } else if (is.null(base_dir)) {
    stop("`base_dir` is required unless you supply explicit `data_paths`.")
  }

  if (is.null(run_ids_x))
    run_ids_x <- .auto_run_id_x(run_ids)
  stopifnot(length(run_ids_x) == length(run_ids))

  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  if (!is.null(robj_dir))
    dir.create(robj_dir, recursive = TRUE, showWarnings = FALSE)

  # Per-sample RDS directory for save_individual / resume
  if (save_individual || resume) {
    if (is.null(individual_dir))
      individual_dir <- file.path(robj_dir %||% output_dir, "Individual_Samples")
    dir.create(individual_dir, recursive = TRUE, showWarnings = FALSE)
  }

  # Pre-process metadata data.frame (keyed by sample_id_col)
  meta_df <- if (!is.null(metadata) && is.data.frame(metadata)) {
    if (!sample_id_col %in% colnames(metadata))
      stop("'", sample_id_col, "' column not found in `metadata`.")
    rownames(metadata) <- metadata[[sample_id_col]]
    metadata
  } else NULL

  # Columns to skip when attaching metadata (sample_id_col + run_id already handled)
  skip_cols <- c(sample_id_col, "run_id", "run_id_x")

  # Ledger of what each optional QC step actually did, per sample: requested
  # steps can be skipped (missing package, no mitochondrial genes, spatial
  # data) or fail, and the warning alone is easy to miss. The ledger is stored
  # on the returned object(s) so the record says what RAN, not what was asked.
  qc_ledger <- list()
  .qc_note <- function(sample, step, status, detail = "")
    qc_ledger[[length(qc_ledger) + 1L]] <<- data.frame(
      sample = sample, step = step, status = status, detail = detail,
      stringsAsFactors = FALSE)
  doublet_requested <- run_doublet
  miqc_requested    <- run_miqc
  doublet_skip      <- NULL   # reason, when the step cannot run for any sample
  miqc_skip         <- NULL

  # Check optional packages
  missing_db <- c("scDblFinder", "SingleCellExperiment")[
    !vapply(c("scDblFinder", "SingleCellExperiment"), requireNamespace, TRUE, quietly = TRUE)]
  if (run_doublet && length(missing_db)) {
    warning("Package(s) ", paste0("'", missing_db, "'", collapse = ", "),
            " not installed - skipping doublet detection. Install with ",
            "BiocManager::install(c(", paste0("'", missing_db, "'", collapse = ", "), ")).",
            call. = FALSE)
    doublet_skip <- paste0("package(s) ", paste(missing_db, collapse = ", "), " not installed")
    run_doublet <- FALSE
  }
  if (run_miqc &&
      !requireNamespace("flexmix", quietly = TRUE)) {
    warning("Package 'flexmix' not installed - skipping miQC. ",
            "Install it with install.packages('flexmix').",
            call. = FALSE)
    miqc_skip <- "package 'flexmix' is not installed"
    run_miqc <- FALSE
  }

  # The counts assay is "RNA" unless a Visium image is being attached, in which
  # case it follows the Seurat spatial convention ("Spatial").
  is_spatial <- !is.null(extra_modalities$image)
  main_assay <- if (is_spatial) (extra_modalities$image$assay %||% "Spatial") else "RNA"
  if (is_spatial && run_doublet) {
    message("Visium spots hold several cells, so doublet detection is skipped.")
    doublet_skip <- doublet_skip %||% "Visium spots hold several cells"
    run_doublet <- FALSE
  }

  # Where sample i's counts come from (explicit path, or built from the template)
  data_path_for <- function(i) {
    if (use_explicit_paths) data_paths[i]
    else .fill_path(if (input_type == "h5") h5_template else matrix_dir_template,
                    base_dir = base_dir, run_id = run_ids[i], run_id_x = run_ids_x[i])
  }
  # Settings that change a processed sample; part of the resume fingerprint.
  qc_fp <- list(min.features = min.features, mt_pattern = mt_pattern,
                run_doublet = doublet_requested, doublet_rate = doublet_rate,
                run_miqc = miqc_requested, miqc_posterior = miqc_posterior,
                force_assay_v3 = force_assay_v3, modality = modality,
                extra = if (!is.null(extra_modalities))
                  .nk_md5(extra_modalities[c("adt", "atac", "image")]) else NULL)

  # -- Per-sample loop ---------------------------------------------------------
  objects_list <- vector("list", length(sample_ids))
  names(objects_list) <- sample_ids

  for (i in seq_along(sample_ids)) {
    sid   <- sample_ids[i]
    rid   <- run_ids[i]
    ridx  <- run_ids_x[i]

    message("\n========== ", sid, " (", rid, ") ==========")

    # -- 0. Resume: load cached per-sample object and skip re-processing -------
    ind_path <- if (save_individual || resume)
      file.path(individual_dir, paste0(sid, ".rds")) else NULL
    if (resume && !is.null(ind_path) && file.exists(ind_path)) {
      cached <- tryCatch(
        readRDS(ind_path),
        error = function(e) {
          warning("Cached object for ", sid, " is unreadable, reprocessing: ",
                  conditionMessage(e)); NULL
        }
      )
      if (!is.null(cached)) {
        # A cached sample is reused only if it was made from the same input
        # file(s) and the same QC settings; otherwise it is reprocessed.
        # Caches written before this check carry no fingerprint and are reused
        # (with a note), as before.
        now  <- .nk_sample_fingerprint(sid, data_path_for(i), qc_fp)
        then <- cached@misc$nk_resume_fingerprint
        if (is.null(then)) {
          message("  Resuming - loading cached object: ", basename(ind_path),
                  " (no fingerprint stored: input files and QC settings were NOT ",
                  "checked against this call; use resume = FALSE to recompute)")
          objects_list[[sid]] <- cached
          qc_ledger <- c(qc_ledger, list(cached@misc$nk_qc_steps))
          next
        } else if (.nk_fingerprints_match(then, now)) {
          message("  Resuming - cached object matches the current inputs and QC ",
                  "settings: ", basename(ind_path))
          objects_list[[sid]] <- cached
          qc_ledger <- c(qc_ledger, list(cached@misc$nk_qc_steps))
          next
        }
        message("  Cached object for ", sid, " was made from different inputs or ",
                "QC settings (", paste(.nk_fp_diff(then, now), collapse = ", "),
                ") - reprocessing.")
      }
    }

    # -- 1. Read 10X counts (h5 file or matrix folder) -------------------------
    # Resolve the path: explicit data_paths win; otherwise build from template.
    data_path <- if (use_explicit_paths) {
      data_paths[i]
    } else if (input_type == "h5") {
      .fill_path(h5_template, base_dir = base_dir,
                 run_id = rid, run_id_x = ridx)
    } else {
      .fill_path(matrix_dir_template, base_dir = base_dir,
                 run_id = rid, run_id_x = ridx)
    }

    # file.exists() is TRUE for both files and directories
    if (!file.exists(data_path)) {
      warning(if (input_type == "h5") "h5 file" else "matrix folder",
              " not found - skipping ", sid, ":\n  ", data_path)
      next
    }

    mat <- tryCatch(
      if (input_type == "h5")
        Seurat::Read10X_h5(data_path)
      else
        Seurat::Read10X(data.dir = data_path),
      error = function(e) {
        warning("Failed to read counts for ", sid, ": ", conditionMessage(e))
        NULL
      }
    )
    if (is.null(mat)) next

    # Read10X / Read10X_h5 return a named list when the file holds several
    # feature types (Gene Expression + Antibody Capture / Peaks). The RNA counts
    # always come from "Gene Expression"; the rest is kept in `mat_all` so
    # LoadSamplesMultimodal() can attach it instead of silently discarding it.
    mat_all <- mat
    if (is.list(mat)) {
      other_types <- setdiff(names(mat), "Gene Expression")
      if ("Gene Expression" %in% names(mat)) {
        mat <- mat[["Gene Expression"]]
      } else {
        mat <- mat[[1]]
        other_types <- setdiff(names(mat_all), names(mat_all)[1])
      }
      if (length(other_types) && is.null(extra_modalities))
        message("  The file also contains ", paste(other_types, collapse = ", "),
                ", which is NOT loaded here (only Gene Expression). ",
                "Use LoadSamplesMultimodal() to keep it.")
    }

    seurat_object <- Seurat::CreateSeuratObject(counts = mat,
                                      assay        = main_assay,
                                      min.features = min.features,
                                      project      = sid)
    message("  Cells loaded: ", ncol(seurat_object))

    # -- 2. Cell annotation CSV (optional) -------------------------------------
    # Skipped in explicit-paths mode (no base_dir to build the template from).
    if (!is.null(cellanno_template) && !is.null(base_dir)) {
      ca_path <- .fill_path(cellanno_template, base_dir = base_dir,
                            run_id = rid, run_id_x = ridx)
      if (file.exists(ca_path)) {
        message("  Adding cell annotations from: ", basename(ca_path))
        ca <- tryCatch(
          utils::read.csv(ca_path, row.names = 1),
          error = function(e) {
            warning("Could not read cell annotation for ", sid, ": ",
                    conditionMessage(e)); NULL
          }
        )
        if (!is.null(ca))
          seurat_object <- Seurat::AddMetaData(seurat_object, metadata = ca)
      }
      # silently skip if file absent - per-sample annotations are optional
    }

    # -- 3. Per-sample metadata -------------------------------------------------
    if (!is.null(meta_df) && sid %in% rownames(meta_df)) {
      row      <- meta_df[sid, , drop = FALSE]
      add_cols <- setdiff(colnames(row), skip_cols)
      for (col in add_cols)
        seurat_object[[col]] <- row[[col]]
    }
    seurat_object$Sample <- sid   # always add Sample column

    # -- 3b. Extra modalities (ADT / ATAC / Visium image) ----------------------
    sample_attached <- character(0)
    if (!is.null(extra_modalities)) {
      att <- .nk_attach_modalities(seurat_object, mat_all, extra_modalities, sid,
                                   run_id = rid, run_id_x = ridx,
                                   base_dir = base_dir,
                                   data_dir = if (dir.exists(data_path)) data_path
                                              else dirname(data_path))
      seurat_object   <- att$obj
      sample_attached <- att$attached
    }

    # -- 4. Normalize -> PCA ----------------------------------------------------
    message("  Normalizing and running PCA...")
    seurat_object <- Seurat::NormalizeData(seurat_object, normalization.method = "LogNormalize",
                                 scale.factor = 10000, verbose = FALSE)
    seurat_object <- Seurat::FindVariableFeatures(seurat_object, nfeatures = 3000,
                                        selection.method = "vst", verbose = FALSE)
    seurat_object <- Seurat::ScaleData(seurat_object, verbose = FALSE)
    seurat_object <- Seurat::RunPCA(seurat_object, npcs = 50, verbose = FALSE)

    # -- 4b. Convert to Seurat v3 assay (compatibility) ------------------------
    if (force_assay_v3) {
      tryCatch(
        seurat_object[[main_assay]] <- as(object = seurat_object[[main_assay]], Class = "Assay"),
        error = function(e)
          message("  Note: assay v3 conversion skipped (", conditionMessage(e), ")")
      )
    }

    # -- 5. Doublet detection --------------------------------------------------
    if (run_doublet) {
      message("  Running doublet detection...")
      db_rate <- if (is.null(doublet_rate))
        ncol(seurat_object) / 1000 * 0.01 else doublet_rate
      dbl_err <- NULL
      seurat_object <- tryCatch(
        .nk_doublet_detect(seurat_object, assay = main_assay, db_rate = db_rate),
        error = function(e) {
          dbl_err <<- conditionMessage(e)
          warning("doublet detection (scDblFinder) failed for ", sid, ": ", conditionMessage(e))
          seurat_object
        }
      )
      # Standardise column name
      if ("db.scDblFinder_class" %in% colnames(seurat_object@meta.data))
        colnames(seurat_object@meta.data)[
          colnames(seurat_object@meta.data) == "db.scDblFinder_class"] <- "DoubletStatus"
      if ("DoubletStatus" %in% colnames(seurat_object@meta.data))
        .qc_note(sid, "doublet detection", "completed",
                 sprintf("scDblFinder, expected doublet rate %.3g%s", db_rate,
                         if (is.null(doublet_rate)) " (1% per 1,000 cells)" else " (user-set)"))
      else
        .qc_note(sid, "doublet detection", "failed", dbl_err %||% "no DoubletStatus column produced")

      # Doublet DimPlot
      f_dbl <- file.path(output_dir, paste0(sid, " DoubletStatus plot.pdf"))
      if ("DoubletStatus" %in% colnames(seurat_object@meta.data)) {
        grDevices::pdf(f_dbl, width = 12, height = 4.5)
        try(print(Seurat::DimPlot(seurat_object, split.by = "DoubletStatus",
                                  order = TRUE, shuffle = TRUE)),
            silent = TRUE)
        grDevices::dev.off()
        .write_legend_sidecar(f_dbl, paste0(
          "UMAP of ", format(ncol(seurat_object), big.mark = ","),
          " cells in sample ", sid,
          " split by doublet classification (scDblFinder). ",
          "Each panel shows cells assigned to one DoubletStatus class ",
          "(singlet vs. doublet); points are color-matched to the active ",
          "cluster identity and plotted in shuffled order."
        ))
        message("  Saved: ", f_dbl)
      }
    } else if (doublet_requested) {
      .qc_note(sid, "doublet detection", "skipped", doublet_skip %||% "not run")
    }

    # -- 6. Mitochondrial % + miQC ---------------------------------------------
    n_mt_genes <- sum(grepl(mt_pattern, rownames(seurat_object)))
    seurat_object[["percent.mt"]] <- Seurat::PercentageFeatureSet(seurat_object, pattern = mt_pattern)

    # Guard: if mt_pattern matches no genes, percent.mt is all zero. miQC's
    # flexmix model then cannot fit (Log-likelihood: NaN) and silently falls
    # back to a percentile, producing a meaningless miQC.keep column. The usual
    # cause is a species mismatch: human mito genes are "^MT-" (uppercase),
    # mouse are "^mt-" (lowercase). Warn clearly and skip miQC for this sample.
    run_miqc_sample  <- run_miqc
    miqc_sample_skip <- NULL
    if (n_mt_genes == 0) {
      # Detect whether a case-flipped pattern would have matched, so we can name
      # the correct one (human "^MT-" vs mouse "^mt-").
      alt <- if (grepl("MT", mt_pattern)) sub("MT", "mt", mt_pattern)
             else sub("mt", "MT", mt_pattern)
      alt_n  <- sum(grepl(alt, rownames(seurat_object)))
      suggest <- if (alt_n > 0)
        paste0(" Use mt_pattern = '", alt, "' (matches ", alt_n,
               " genes in this object).")
      else " No mitochondrial genes found under either case."
      warning("mt_pattern '", mt_pattern, "' matched 0 genes in ", sid,
              " - percent.mt is all zero, so miQC cannot fit and is skipped.",
              suggest, call. = FALSE)
      message("  [skip] miQC for ", sid, ": mt_pattern '", mt_pattern,
              "' matched 0 genes.",
              if (alt_n > 0) paste0(" Try mt_pattern = '", alt, "'.") else "")
      run_miqc_sample <- FALSE
      miqc_sample_skip <- paste0("mt_pattern '", mt_pattern, "' matched 0 genes")
    }

    if (run_miqc_sample) {
      message("  Running miQC (", n_mt_genes, " mito genes)...")
      miqc_err <- NULL
      seurat_object <- tryCatch(
        .nk_run_miqc(seurat_object,
                     percent.mt       = "percent.mt",
                     nFeature_RNA     = paste0("nFeature_", main_assay),
                     posterior.cutoff = miqc_posterior,
                     model.slot       = "flexmix_model"),
        error = function(e) {
          miqc_err <<- conditionMessage(e)
          warning("miQC failed for ", sid, ": ", conditionMessage(e))
          seurat_object
        }
      )
      if ("miQC.keep" %in% colnames(seurat_object@meta.data))
        .qc_note(sid, "miQC", "completed",
                 if (identical(seurat_object@misc$nk_miqc_method, "percentile"))
                   sprintf("99th percentile of percent.mt (mixture model not fitted), %d mito genes",
                           n_mt_genes)
                 else
                   sprintf("miQC (flexmix mixture model), posterior cutoff %.3g, %d mito genes",
                           miqc_posterior, n_mt_genes))
      else
        .qc_note(sid, "miQC", "failed", miqc_err %||% "no miQC.keep column produced")
    } else if (miqc_requested) {
      .qc_note(sid, "miQC", "skipped", miqc_skip %||% miqc_sample_skip %||% "not run")
    }

    # -- 6b. Spatial: QC figure, SCTransform, reference label transfer ---------
    if (is_spatial && any(sample_attached == "image"))
      seurat_object <- .nk_spatial_sample_steps(seurat_object, extra_modalities$image,
                                                sid, output_dir, main_assay)

    # -- 7. Save per-sample object (so resume can skip it next time) -----------
    if (save_individual && !is.null(ind_path)) {
      seurat_object@misc$nk_resume_fingerprint <-
        .nk_sample_fingerprint(sid, data_path_for(i), qc_fp)
      seurat_object@misc$nk_qc_steps <-
        do.call(rbind, Filter(function(x) identical(x$sample, sid), qc_ledger))
      saveRDS(seurat_object, ind_path)
      message("  Saved per-sample object: ", ind_path)
    }

    objects_list[[sid]] <- seurat_object
    message("  Done: ", sid)
  }

  # Remove NULLs (samples that failed to load)
  objects_list <- Filter(Negate(is.null), objects_list)
  n_ok <- length(objects_list)
  message("\n", n_ok, "/", length(sample_ids),
          " samples loaded successfully.")

  if (n_ok == 0) {
    warning("No samples loaded - returning NULL.")
    return(invisible(NULL))
  }

  qc_steps <- do.call(rbind, qc_ledger)
  if (is.null(qc_steps))
    qc_steps <- data.frame(sample = character(), step = character(), status = character(),
                           detail = character(), stringsAsFactors = FALSE)
  .nk_report_qc_steps(qc_steps)
  qc_params <- list(min.features = min.features, mt_pattern = mt_pattern,
                    run_doublet_requested = doublet_requested,
                    run_miqc_requested = miqc_requested,
                    miqc_posterior = miqc_posterior, doublet_rate = doublet_rate)
  for (nm in names(objects_list)) {
    objects_list[[nm]]@misc$scSidekick_params <- c(
      objects_list[[nm]]@misc$scSidekick_params,
      list(qc_steps  = qc_steps[qc_steps$sample == nm, , drop = FALSE],
           qc_params = qc_params))
  }
  objects_list <- lapply(objects_list, .nk_finalize_modality, modality = modality,
                         lt_names = names(extra_modalities$image$label_transfer))
  if (!merge_samples)
    return(invisible(objects_list))

  # -- Merge ------------------------------------------------------------------
  message("Merging ", n_ok, " samples...")
  ids_for_merge <- if (is.null(add_cell_ids))
    run_ids[sample_ids %in% names(objects_list)]
  else
    add_cell_ids

  merged <- if (n_ok == 1) {
    objects_list[[1]]
  } else {
    # merge() is a base S3 generic; the Seurat method (merge.Seurat) lives in
    # SeuratObject and is dispatched via the generic - there is no exported
    # Seurat::merge. Call the generic so dispatch picks merge.Seurat.
    merge(
      objects_list[[1]],
      y            = objects_list[-1],
      add.cell.ids = ids_for_merge
    )
  }
  message("Merged object: ", ncol(merged), " cells, ", nrow(merged), " genes.")

  # -- Store modality ---------------------------------------------------------
  merged$modality <- modality
  merged@misc$scSidekick_params <- c(
    merged@misc$scSidekick_params,
    list(modality = modality, qc_steps = qc_steps, qc_params = qc_params)
  )
  merged <- .nk_finalize_modality(merged, modality,
                                  lt_names = names(extra_modalities$image$label_transfer))

  # -- Save -------------------------------------------------------------------
  if (!is.null(robj_dir)) {
    save_path <- file.path(robj_dir, merged_filename)
    saveRDS(merged, save_path)
    message("Saved merged object: ", save_path)
  }

  invisible(merged)
}


#' Load, QC, and merge multimodal 10X samples (CITE-seq, multiome, Visium)
#'
#' Runs the same per-sample pipeline as [LoadSamplesRNA()] (read counts,
#' per-sample metadata, normalize + PCA, doublets, miQC, per-sample QC plots,
#' merge) and additionally attaches the other modalities found alongside the
#' RNA:
#' \itemize{
#'   \item **ADT / CITE-seq** - the `Antibody Capture` matrix becomes an `ADT`
#'     assay (restricted to the cells kept for RNA), normalized with CLR by
#'     default and with every protein marked variable.
#'   \item **ATAC peaks (10x multiome)** - the `Peaks` matrix becomes an `ATAC`
#'     assay: a Signac `ChromatinAssay` (with a fragments file when
#'     `fragments_template` is given) if Signac is installed, otherwise a plain
#'     count assay.
#'   \item **Visium image** - the `spatial/` folder (tissue image, scale factors,
#'     tissue positions) is read and attached, one image per sample.
#' }
#' The RNA assay stays the default assay, so every downstream step that is not
#' told otherwise keeps working on RNA. The detected modality is recorded in
#' `@misc$nk_settings` (`assay_type`, plus `modalities`: assay name to
#' modality), so legends and methods text describe the data correctly.
#'
#' @section Example: CITE-seq (one Cellranger-multi h5 per sample)
#' ```r
#' obj <- LoadSamplesMultimodal(
#'   sample_ids = c("PBMC_1", "PBMC_2"),
#'   run_ids    = c("run1", "run2"),
#'   base_dir   = "path/to/cellranger_output",
#'   metadata   = sample_meta,
#'   output_dir = "QC/",
#'   mt_pattern = "^mt-")            # ADT is attached automatically
#' DefaultAssay(obj)                # "RNA"
#' ```
#'
#' @section Example: 10x multiome (RNA + ATAC)
#' ```r
#' obj <- LoadSamplesMultimodal(
#'   sample_ids  = c("Ctrl_1", "Ctrl_2", "Treated_1", "Treated_2"),
#'   run_ids     = paste0("run", 1:4),
#'   base_dir    = "path/to/cellranger_output",
#'   h5_template = "{base_dir}/{run_id}/filtered_feature_bc_matrix.h5",
#'   output_dir  = "QC/", mt_pattern = "^mt-",
#'   atac               = TRUE,
#'   fragments_template = "{base_dir}/{run_id}/atac_fragments.tsv.gz",
#'   atac_annotation    = "mouse")   # gene annotation built once, not per sample
#' # per-cell nucleosome_signal and TSS.enrichment are added to the metadata
#' ```
#' Each sample keeps the peaks Cell Ranger called for it. When you merge samples
#' that were not run through `cellranger-arc aggr`, re-quantify on a common peak
#' set (Signac's `FeatureMatrix()`) before joint ATAC analysis.
#'
#' @section Example: Visium with per-sample deconvolution
#' ```r
#' obj <- LoadSamplesMultimodal(
#'   sample_ids     = paste0("Slide", 1:8),
#'   base_dir       = "path/to/cellranger_output",
#'   run_ids        = paste0("Slide", 1:8),
#'   h5_template    = "{base_dir}/{run_id}/filtered_feature_bc_matrix.h5",
#'   image_template = "{base_dir}/{run_id}",      # folder containing spatial/
#'   output_dir     = "QC/", mt_pattern = "^mt-", run_miqc = FALSE,
#'   label_transfer = list(
#'     Myeloid = list(reference = myeloid_ref, labels = "subAssignment"),
#'     Glioma  = list(reference = glioma_ref,  labels = "Assignment")))
#' # assays: Spatial (default), SCT, Myeloid, Glioma; one image per slide.
#' # Each slide is transferred on its own, before merging, and saved as
#' # "<sample> <Name> SpatialFeaturePlot.pdf" plus "<sample> Spatial QC.pdf".
#' ```
#'
#' @param sample_ids Character vector of sample IDs (see [LoadSamplesRNA()]).
#' @param ... Every other argument of [LoadSamplesRNA()] (`run_ids`,
#'   `data_paths`, `input_type`, `metadata`, `base_dir`, `output_dir`,
#'   `mt_pattern`, `run_doublet`, `run_miqc`, `merge_samples`, ...).
#' @param adt `"auto"` (default: attach the `Antibody Capture` matrix when a
#'   sample has one), `TRUE` (same, but warn when it is missing) or `FALSE`.
#' @param adt_assay Name of the ADT assay. Default `"ADT"`.
#' @param adt_normalization `"CLR"` (default, the standard for ADT counts),
#'   `"LogNormalize"`, or `"none"`.
#' @param atac `FALSE` (default), `"auto"` or `TRUE`: attach the `Peaks` matrix
#'   as an ATAC assay when present.
#' @param atac_assay Name of the ATAC assay. Default `"ATAC"`.
#' @param fragments_template Character or `NULL`. Path template for the ATAC
#'   fragments file, using the same `{base_dir}` / `{run_id}` / `{run_id_x}`
#'   placeholders as the other templates, plus `{data_dir}` (the folder that
#'   holds the sample's h5 / matrix, e.g. `"{data_dir}/atac_fragments.tsv.gz"`).
#' @param atac_annotation Gene annotation for Signac: a `GRanges`, an `EnsDb`
#'   object, a function returning a `GRanges`, or `"mouse"` / `"human"` to build
#'   it from the installed `EnsDb.Mmusculus.v79` / `EnsDb.Hsapiens.v86`. Built
#'   once per call and converted to UCSC sequence names (`chr1`, `chrM`).
#'   Needed for `atac_qc`.
#' @param atac_qc Logical. Compute per-cell `nucleosome_signal` and
#'   `TSS.enrichment` on the ATAC assay (needs `fragments_template` and
#'   `atac_annotation`). Default `TRUE`; skipped with a message otherwise.
#' @param image_dirs Character vector or `NULL`. One Visium `spatial/` folder
#'   (or the run folder that contains it) per sample.
#' @param image_template Character or `NULL`. Path template for the Visium
#'   folder, used when `image_dirs` is `NULL`.
#' @param spatial_assay Name of the counts assay when a Visium image is attached
#'   (Seurat's convention, `"Spatial"`, is the default). Doublet detection is
#'   skipped for spots.
#' @param run_sct Logical or `"auto"`. Run `SCTransform()` on each Visium
#'   sample. `"auto"` (default) does so when `label_transfer` is given.
#' @param label_transfer `NULL` or a named list, one entry per reference:
#'   `list(Name = list(reference = <Seurat object>, labels = "<meta column>",
#'   dims = 1:30))`. Each Visium sample is deconvolved against every reference
#'   on its own, before merging (`FindTransferAnchors` + `TransferData` on SCT
#'   data), and the scores are stored in an assay named after the entry. The
#'   reference must already carry SCT-normalized data.
#' @param spatial_plots Logical. Save, per Visium sample, a QC figure of counts
#'   per spot and a spatial map of each label-transfer result. Default `TRUE`.
#' @param modality `"scRNA-seq"` (default) or `"snRNA-seq"`: the RNA
#'   chemistry. The overall modality (CITE-seq, multiome, Visium) is detected
#'   from what is attached.
#'
#' @return As [LoadSamplesRNA()]: the merged Seurat object (invisibly), or a
#'   named list of objects when `merge_samples = FALSE`.
#' @seealso [LoadSamplesRNA()] for RNA-only data.
#' @export
#'
#' @examples
#' # Not run: reads Cell Ranger output files from disk.
#' \dontrun{
#' # CITE-seq: RNA plus surface proteins
#' obj <- LoadSamplesMultimodal(
#'   sample_ids = c("Sample1", "Sample2"),
#'   base_dir   = "~/data/cellranger",
#'   output_dir = "QC",
#'   adt        = TRUE)
#' }
LoadSamplesMultimodal <- function(sample_ids,
                                  ...,
                                  adt                = "auto",
                                  adt_assay          = "ADT",
                                  adt_normalization  = c("CLR", "LogNormalize", "none"),
                                  atac               = FALSE,
                                  atac_assay         = "ATAC",
                                  fragments_template = NULL,
                                  atac_annotation    = NULL,
                                  atac_qc            = TRUE,
                                  image_dirs         = NULL,
                                  image_template     = NULL,
                                  spatial_assay      = "Spatial",
                                  run_sct            = "auto",
                                  label_transfer     = NULL,
                                  spatial_plots      = TRUE,
                                  modality           = c("scRNA-seq", "snRNA-seq")) {
  adt_normalization <- match.arg(adt_normalization)
  modality          <- match.arg(modality)
  if (!(isTRUE(adt) || isFALSE(adt) || identical(adt, "auto")))
    stop("`adt` must be \"auto\", TRUE or FALSE.", call. = FALSE)
  if (!is.null(image_dirs) && length(image_dirs) != length(sample_ids))
    stop("`image_dirs` needs one entry per sample (", length(sample_ids),
         " expected, got ", length(image_dirs), ").", call. = FALSE)

  if (!is.null(label_transfer)) {
    if (is.null(image_dirs) && is.null(image_template))
      stop("`label_transfer` deconvolves Visium spots: supply `image_dirs` or ",
           "`image_template`.", call. = FALSE)
    if (is.null(names(label_transfer)) || any(!nzchar(names(label_transfer))))
      stop("`label_transfer` must be a NAMED list (the names become assay names).",
           call. = FALSE)
    for (nm in names(label_transfer)) {
      lt <- label_transfer[[nm]]
      if (!inherits(lt$reference, "Seurat") || is.null(lt$labels) ||
          !lt$labels %in% colnames(lt$reference@meta.data))
        stop("label_transfer[[\"", nm, "\"]] needs `reference` (a Seurat object) ",
             "and `labels` (a column of its metadata).", call. = FALSE)
    }
  }
  # Build the (slow) gene annotation once, not once per sample.
  atac_ann <- if (isTRUE(atac) || identical(atac, "auto"))
    .nk_resolve_atac_annotation(atac_annotation) else NULL

  # image_dirs is per sample, but the per-sample loop only sees a template, so
  # give each sample its own directory through a lookup keyed by sample id.
  spec <- list(
    adt   = list(mode = adt, assay = adt_assay, normalization = adt_normalization),
    atac  = list(mode = atac, assay = atac_assay, qc = atac_qc,
                 fragments_template = fragments_template, annotation = atac_ann),
    image = if (!is.null(image_dirs) || !is.null(image_template))
      list(dir = NULL, template = image_template,
           dirs = if (!is.null(image_dirs)) stats::setNames(image_dirs, sample_ids),
           assay = spatial_assay,
           sct = if (identical(run_sct, "auto")) length(label_transfer) > 0
                 else isTRUE(run_sct),
           label_transfer = label_transfer, spatial_plots = spatial_plots)
    else NULL
  )
  LoadSamplesRNA(sample_ids = sample_ids, ..., modality = modality,
                 extra_modalities = spec)
}


# =============================================================================
# PlotQCMetrics()
# =============================================================================

#' Compute QC metrics and generate pre-filtration QC plots
#'
#' Adds `mitoRatio`, `riboRatio`, and `log10GenesPerUMI` to the object, then
#' saves four PDFs:
#' \enumerate{
#'   \item **Doublet barplot** - cells per sample colored by `DoubletStatus`
#'     (only if the doublet step ran).
#'   \item **miQC keep barplot** - cells per sample colored by `miQC.keep`
#'     (only if the miQC step ran).
#'   \item **QC density + violin plots** - four metrics side-by-side with
#'     user-defined cutoff guidelines.
#'   \item **Cell count barplot** - cells per sample before any filtering.
#' }
#'
#' @param seurat_object Seurat object (merged, unfiltered).
#' @param sample_col Character. Metadata column holding sample identity.
#'   Default `"Sample"`.
#' @param sample_levels Character vector or `NULL`. Desired factor level order
#'   for `sample_col`. `NULL` leaves the current order unchanged.
#' @param group_col Character or `NULL`. Column used to color bars in the
#'   doublet and miQC barplots (e.g. `"orig.ident"`). `NULL` uses
#'   `sample_col`.
#' @param output_dir Character or `NULL`. Directory for PDF output. `NULL` (default)
#'   uses the folder registered with [PrepObject()] and stops with a message if there
#'   is none (or autosave is off). Likewise `object_name`, `subset_name`, the colors
#'   for `sample_col`, and (when the default `sample_col = "Sample"` is absent) the
#'   registered `donor.by` are detected when not supplied.
#' @param object_name,subset_name Character. Prefix components for PDF filenames.
#' @param species Character. Controls the default mitochondrial and ribosomal
#'   gene patterns. One of:
#'   \itemize{
#'     \item `"human"` - `mt_pattern = "^MT-"`, `ribo_pattern = "^RP[LS]"`
#'     \item `"mouse"` - `mt_pattern = "^mt-"`, `ribo_pattern = "^Rp[ls]"`
#'   }
#' @param mt_pattern Character or `NULL`. Override the mitochondrial gene
#'   regex. `NULL` derives from `species`.
#' @param ribo_pattern Character or `NULL`. Override the ribosomal gene regex.
#'   `NULL` derives from `species`.
#' @param assay Character or `NULL`. Assay the counts were made in, used for
#'   `PercentageFeatureSet()` and the `nCount_` / `nFeature_` columns. `NULL`
#'   (default) uses the object's default assay (`"RNA"`, `"Spatial"`,
#'   `"Spatial.008um"`, ...).
#' @param sample_colors Named character vector mapping `sample_col` levels to
#'   colors. `NULL` auto-generates from `Nour_pal()`.
#' @param count_vlines Numeric vector. Vertical guide lines on the nCount_RNA
#'   density plot. Default `c(500, 50000)`.
#' @param feature_vlines Numeric vector. Guide lines on the nFeature_RNA
#'   density plot. Default `c(300, 80000)`.
#' @param mito_vline Numeric. Guide line on the mitoRatio density plot.
#'   Default `0.1`.
#' @param complexity_vline Numeric. Guide line on the log10GenesPerUMI
#'   density plot. Default `0.8`.
#' @param autosave Logical or `NULL`. Whether `output_dir` may be taken from the folder
#'   registered with [PrepObject()]. `NULL` follows the object's `AutoSavePlots`;
#'   `FALSE` requires `output_dir` to be passed. An explicit `output_dir` is always used.
#'
#' @return The modified Seurat object with `mitoRatio`, `riboRatio`, and
#'   `log10GenesPerUMI` added to `@@meta.data` (invisibly).
#' @export
#'
#' @examplesIf requireNamespace("Seurat", quietly = TRUE)
#' pbmc <- SeuratObject::pbmc_small
#' PlotQCMetrics(pbmc, sample_col = "groups", output_dir = tempdir())
PlotQCMetrics <- function(
    seurat_object,
    sample_col        = "Sample",
    sample_levels     = NULL,
    group_col         = NULL,
    output_dir        = NULL,
    object_name       = "",
    subset_name       = "",
    species           = "human",
    mt_pattern        = NULL,
    ribo_pattern      = NULL,
    assay             = NULL,
    sample_colors     = NULL,
    count_vlines      = c(500, 50000),
    feature_vlines    = c(300, 80000),
    mito_vline        = 0.1,
    complexity_vline  = 0.8,
    autosave          = NULL
) {

  # -- Auto-detect what PrepObject() registered; error only if it is missing --
  # (explicit arguments always win)
  detected <- character(0)
  if (is.null(output_dir)) {
    if (.nk_autosave(seurat_object, autosave))
      output_dir <- .nk_setting(seurat_object, "output_dir")
    if (is.null(output_dir)) {
      off <- identical(autosave, FALSE) || isFALSE(.nk_setting(seurat_object, "autosave_plots"))
      reg <- .nk_setting(seurat_object, "output_dir")
      .nk_stop_missing_setting(
        "output_dir", frame = environment(), seurat_object = seurat_object,
        reason = if (off && !is.null(reg))
          paste0("PlotQCMetrics(): a folder is registered ('", reg, "') but autosave is off ",
                 "for this ", if (identical(autosave, FALSE)) "call" else "object",
                 ", so it was not used.")
        else NULL)
    }
    detected <- c(detected, paste0("output_dir = '", output_dir, "'"))
  }
  if (!nzchar(object_name)) {
    nm <- .nk_setting(seurat_object, "object_name")
    if (!is.null(nm) && nzchar(nm)) { object_name <- nm; detected <- c(detected, paste0("object_name = '", nm, "'")) }
  }
  if (!nzchar(subset_name)) {
    nm <- .nk_setting(seurat_object, "subset_name")
    if (!is.null(nm) && nzchar(nm)) { subset_name <- nm; detected <- c(detected, paste0("subset_name = '", nm, "'")) }
  }
  # The default sample column is "Sample"; if the object has no such column but
  # PrepObject() registered a donor column, use that.
  if (missing(sample_col) && !sample_col %in% colnames(seurat_object@meta.data)) {
    don <- .nk_setting(seurat_object, "donor.by")
    if (!is.null(don) && don %in% colnames(seurat_object@meta.data)) {
      sample_col <- don; detected <- c(detected, paste0("sample_col = '", don, "' (donor.by)"))
    } else
      .nk_stop_no_column(sample_col, "sample_col", seurat_object, frame = environment())
  }
  if (length(detected))
    message("scSidekick: PlotQCMetrics() is using what PrepObject() registered: ",
            paste(detected, collapse = "; "), ".")

  assay <- assay %||% SeuratObject::DefaultAssay(seurat_object)
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  file_prefix <- trimws(paste(object_name, subset_name))
  pref        <- function(fname) file.path(output_dir, paste0(file_prefix, " ", fname))

  .nk_warn_donor(seurat_object)
  qc_ctx <- .nk_legend_context(seurat_object)

  # -- Species-specific gene patterns -----------------------------------------
  .mt_ribo <- list(
    human = list(mt = "^MT-",  ribo = "^RP[LS]"),
    mouse = list(mt = "^mt-",  ribo = "^Rp[ls]")
  )
  sp_key <- tolower(species)
  if (!sp_key %in% names(.mt_ribo))
    stop("species must be 'human' or 'mouse'. Got: '", species, "'.")
  if (is.null(mt_pattern))   mt_pattern   <- .mt_ribo[[sp_key]]$mt
  if (is.null(ribo_pattern)) ribo_pattern <- .mt_ribo[[sp_key]]$ribo
  if (is.null(group_col))    group_col    <- sample_col

  # -- Factor ordering ---------------------------------------------------------
  if (!is.null(sample_levels))
    seurat_object@meta.data[[sample_col]] <- factor(seurat_object@meta.data[[sample_col]],
                                          levels = sample_levels)

  # -- Sample colors ----------------------------------------------------------
  samp_lvls <- levels(factor(seurat_object@meta.data[[sample_col]]))
  if (is.null(sample_colors)) {
    # colors registered by PrepObject() for this column, if they cover every sample
    stored <- tryCatch(seurat_object@misc$nk_settings$colors[[sample_col]], error = function(e) NULL)
    sample_colors <- if (!is.null(stored) && all(samp_lvls %in% names(stored)))
      stored[samp_lvls]
    else
      stats::setNames(Nour_pal("all")(length(samp_lvls)), samp_lvls)
  }

  # -- Compute QC metrics ------------------------------------------------------
  message("Computing QC metrics (species: ", species, ")...")
  # Column names follow the assay ("nCount_RNA", or "nCount_Spatial" for Visium)
  nc <- paste0("nCount_", assay); nf <- paste0("nFeature_", assay)
  if (!all(c(nc, nf) %in% colnames(seurat_object@meta.data)))
    stop("Columns '", nc, "' / '", nf, "' not found: is `assay = \"", assay,
         "\"` the assay these cells were counted in?", call. = FALSE)
  seurat_object$log10GenesPerUMI <- log10(seurat_object[[nf, drop = TRUE]]) /
                                    log10(seurat_object[[nc, drop = TRUE]])

  seurat_object$mitoRatio <- Seurat::PercentageFeatureSet(seurat_object, pattern = mt_pattern,
                                                assay = assay) / 100
  seurat_object$riboRatio <- Seurat::PercentageFeatureSet(seurat_object, pattern = ribo_pattern,
                                                assay = assay) / 100

  CellInfo <- seurat_object@meta.data

  # -- Helper: clean barplot theme ---------------------------------------------
  .bar_theme <- function() {
    list(
      theme_NourMin(),
      ggplot2::theme(
        axis.text.x  = ggplot2::element_text(angle = 45, hjust = 1, size = 15),
        plot.margin  = ggplot2::unit(c(0.5, 0.5, 0.2, 0.5), "cm")
      ),
      ggplot2::labs(y = "Composition (Number of cells)", x = NULL)
    )
  }

  # -- 1. Doublet barplot ------------------------------------------------------
  if ("DoubletStatus" %in% colnames(CellInfo)) {
    Maxp    <- max(as.matrix(table(CellInfo$DoubletStatus)))
    Heightp <- roundUpNice(Maxp)

    PDS <- CellInfo |>
      ggplot2::ggplot(ggplot2::aes(x = DoubletStatus,
                                   fill = .data[[group_col]])) +
      ggplot2::geom_bar(color = "black", width = 0.7) +
      ggplot2::scale_fill_manual(values = sample_colors) +
      .bar_theme() +
      ggplot2::scale_y_continuous(expand = c(0, 0),
                                  limits = c(0, Heightp),
                                  breaks = seq(0, Heightp, by = roundUpNice(Heightp / 5)))

    f_dbl <- pref("Barplot number of Doublets per sample.pdf")
    grDevices::pdf(f_dbl, width = 8, height = 5.5)
    print(PDS)
    grDevices::dev.off()
    .write_legend_sidecar(f_dbl, paste0(
      "Bar plot of doublet classification by scDblFinder for ",
      qc_ctx$n_obs, " ", qc_ctx$unit,
      if (!is.null(qc_ctx$n_donors))
        paste0(" from ", format(qc_ctx$n_donors, big.mark = ","), " samples")
      else "",
      if (nchar(qc_ctx$obj_name) > 0) paste0(" [", qc_ctx$obj_name, "]") else "",
      ". Bars are stacked singlet vs. doublet and colored by sample of origin."
    ))
    message("  Saved: ", f_dbl)
  }

  # -- 2. miQC keep barplot -----------------------------------------------------
  if ("miQC.keep" %in% colnames(CellInfo)) {
    Maxp    <- max(as.matrix(table(CellInfo[[sample_col]])))
    Heightp <- roundUpNice(Maxp)

    KeepP <- CellInfo |>
      ggplot2::ggplot(ggplot2::aes(x = miQC.keep,
                                   fill = .data[[group_col]])) +
      ggplot2::geom_bar(color = "black", width = 0.7) +
      ggplot2::scale_fill_manual(values = sample_colors) +
      .bar_theme() +
      ggplot2::scale_y_continuous(expand = c(0, 0),
                                  limits = c(0, Heightp),
                                  breaks = seq(0, Heightp, by = roundUpNice(Heightp / 5)))

    f_miqc <- pref("Barplot number of cells to keep per sample calc by miQC.pdf")
    grDevices::pdf(f_miqc, width = 8, height = 5.5)
    print(KeepP)
    grDevices::dev.off()
    .write_legend_sidecar(f_miqc, paste0(
      "Bar plot of miQC quality calls for ",
      qc_ctx$n_obs, " ", qc_ctx$unit,
      if (!is.null(qc_ctx$n_donors))
        paste0(" from ", format(qc_ctx$n_donors, big.mark = ","), " samples")
      else "",
      if (nchar(qc_ctx$obj_name) > 0) paste0(" [", qc_ctx$obj_name, "]") else "",
      ". Cells with a posterior probability of being low quality above the ",
      "cutoff are marked 'discard'."
    ))
    message("  Saved: ", f_miqc)
  }

  # -- 3. Density + violin QC plots ---------------------------------------------
  message("  Building QC density and violin plots...")
  grp_aes <- ggplot2::aes(color = .data[[sample_col]],
                          fill  = .data[[sample_col]])

  x1 <- CellInfo |>
    ggplot2::ggplot(grp_aes) +
    ggplot2::aes(x = .data[[nc]]) +
    ggplot2::geom_density(alpha = 0.2) + ggplot2::theme_classic() +
    ggplot2::ylab("Cell density") +
    ggplot2::geom_vline(xintercept = count_vlines) +
    ggplot2::scale_fill_manual(values = sample_colors) +
    ggplot2::scale_color_manual(values = sample_colors)

  x2 <- CellInfo |>
    ggplot2::ggplot(grp_aes) +
    ggplot2::aes(x = .data[[nf]]) +
    ggplot2::geom_density(alpha = 0.2) + ggplot2::theme_classic() +
    ggplot2::scale_x_log10() +
    ggplot2::geom_vline(xintercept = feature_vlines) +
    ggplot2::scale_fill_manual(values = sample_colors) +
    ggplot2::scale_color_manual(values = sample_colors)

  x3 <- CellInfo |>
    ggplot2::ggplot(grp_aes) +
    ggplot2::aes(x = mitoRatio) +
    ggplot2::geom_density(alpha = 0.1) + ggplot2::theme_classic() +
    ggplot2::scale_x_log10() +
    ggplot2::geom_vline(xintercept = mito_vline) +
    ggplot2::scale_fill_manual(values = sample_colors) +
    ggplot2::scale_color_manual(values = sample_colors)

  x4 <- CellInfo |>
    ggplot2::ggplot(grp_aes) +
    ggplot2::aes(x = log10GenesPerUMI) +
    ggplot2::geom_density(alpha = 0.2) + ggplot2::theme_classic() +
    ggplot2::scale_x_log10() +
    ggplot2::geom_vline(xintercept = complexity_vline) +
    ggplot2::scale_fill_manual(values = sample_colors) +
    ggplot2::scale_color_manual(values = sample_colors)

  density_grid <- patchwork::wrap_plots(x1, x2, x3, x4,
                                        guides = "collect",
                                        ncol = 2, nrow = 2) &
    theme_NourMin()

  # Violin plots
  vln <- tryCatch(Seurat::VlnPlot(
    seurat_object,
    features = c(nf, nc, "mitoRatio", "log10GenesPerUMI"),
    ncol     = 2, pt.size = 0,
    cols     = sample_colors,
    group.by = sample_col
  ), error = .nk_vln_stop) & Seurat::NoLegend() & Seurat::RotatedAxis()

  f_qc <- pref("qualitycontrol.pdf")
  grDevices::pdf(f_qc, width = 10, height = 10)
  print(density_grid / patchwork::wrap_plots(vln))
  grDevices::dev.off()
  .write_legend_sidecar(f_qc, paste0(
    "Quality control metrics for ", qc_ctx$n_obs, " ", qc_ctx$unit,
    if (!is.null(qc_ctx$n_donors))
      paste0(" from ", format(qc_ctx$n_donors, big.mark = ","), " samples")
    else "",
    if (nchar(qc_ctx$obj_name) > 0) paste0(" [", qc_ctx$obj_name, "]") else "",
    " prior to filtering. ",
    "Density distributions (top) and violin plots (bottom) show total UMI counts ",
    paste0("(", nc, "), number of detected genes (", nf, "), mitochondrial read fraction "),
    "(mitoRatio, pattern: ", mt_pattern, "), and transcriptional complexity ",
    "(log10GenesPerUMI), stratified by ", sample_col, ". ",
    "Vertical lines indicate suggested filtering thresholds."
  ))
  message("  Saved: ", f_qc)

  # -- 4. Cell count barplot before filtration ----------------------------------
  Max    <- max(as.matrix(table(CellInfo[[sample_col]])))
  Height <- roundUpNice(Max)

  P1 <- CellInfo |>
    ggplot2::ggplot(ggplot2::aes(x = .data[[sample_col]],
                                 fill = .data[[sample_col]])) +
    ggplot2::scale_fill_manual(values = sample_colors) +
    ggplot2::geom_bar(color = "black", width = 0.7) +
    .bar_theme() +
    ggplot2::scale_y_continuous(expand = c(0, 0),
                                limits = c(0, Height),
                                breaks = seq(0, Height, by = roundUpNice(Height / 5)))

  f_count <- pref("Barplot number of cells per Sample before filtration.pdf")
  grDevices::pdf(f_count, width = 10, height = 5.5)
  print(P1)
  grDevices::dev.off()
  .write_legend_sidecar(f_count, paste0(
    "Bar plot of total recovered ", qc_ctx$unit, " per ", sample_col, " (",
    qc_ctx$n_obs, " total",
    if (!is.null(qc_ctx$n_donors))
      paste0(" across ", format(qc_ctx$n_donors, big.mark = ","), " samples")
    else "",
    if (nchar(qc_ctx$obj_name) > 0) paste0(", ", qc_ctx$obj_name) else "",
    ") prior to quality-based filtering. ",
    "Counts are pre-doublet-removal and pre-miQC filtration."
  ))
  message("  Saved: ", f_count)

  message("PlotQCMetrics complete. Four PDFs written to ", output_dir)
  invisible(seurat_object)
}


# =============================================================================
# .nk_doublet_detect()
# Doublet detection with scDblFinder (Germain et al. 2022) on the raw counts of
# one sample. Adds two metadata columns, db.scDblFinder_score and
# db.scDblFinder_class, which the loaders then rename or plot.
#
# This calls scDblFinder directly. It replaces a call to SCP::db_scDblFinder(),
# which does exactly this (convert to a SingleCellExperiment, call
# scDblFinder(sce, dbr = db_rate, verbose = FALSE), copy the two columns) and
# is a GitHub-only package. The seed is new: scDblFinder uses random numbers,
# and SCP set none, so the calls could differ between runs. The caller's own RNG
# state is restored afterwards.
# =============================================================================
.nk_doublet_detect <- function(seurat_object, assay = NULL, db_rate = NULL, seed = 1L) {
  for (pkg in c("scDblFinder", "SingleCellExperiment"))
    if (!requireNamespace(pkg, quietly = TRUE))
      stop("Package '", pkg, "' is required for doublet detection. ",
           "Install it with BiocManager::install('", pkg, "').", call. = FALSE)
  if (is.null(assay)) assay <- SeuratObject::DefaultAssay(seurat_object)
  if (is.null(db_rate)) db_rate <- ncol(seurat_object) / 1000 * 0.01

  cts <- .get_layer_data(seurat_object, assay = assay, layer = "counts")
  cts <- methods::as(cts, "CsparseMatrix")
  if (length(cts@x) && any(abs(cts@x - round(cts@x)) > 1e-8))
    stop("The counts layer of assay '", assay, "' is not raw integer counts; ",
         "doublet detection needs raw counts.", call. = FALSE)

  sce <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = cts))
  sce <- .surv_with_seed(seed, scDblFinder::scDblFinder(sce, dbr = db_rate, verbose = FALSE))

  md <- data.frame(db.scDblFinder_score = sce$scDblFinder.score,
                   db.scDblFinder_class = sce$scDblFinder.class,
                   row.names = colnames(sce))
  SeuratObject::AddMetaData(seurat_object, metadata = md)
}


# =============================================================================
# .nk_run_miqc()
# miQC (Hippen et al. 2021): a two-component mixture of linear regressions of
# percent.mt on the number of detected genes, fitted with flexmix. Cells whose
# posterior probability of belonging to the high-mitochondrial component is
# above `posterior.cutoff` are marked "discard". Adds miQC.probability and
# miQC.keep to the metadata and stores the model in @misc[[model.slot]].
#
# This replaces a call to SeuratWrappers::RunMiQC(), a GitHub-only package,
# with the same defaults (linear model, k = 2; if flexmix fails or finds one
# component, cells above the 99th percentile of percent.mt are discarded) and
# the same output columns. The fit is now seeded: flexmix starts from a random
# assignment, so unseeded calls could differ between runs. The caller's own RNG
# state is restored afterwards.
# =============================================================================
.nk_run_miqc <- function(seurat_object, percent.mt = "percent.mt",
                         nFeature_RNA = "nFeature_RNA", posterior.cutoff = 0.75,
                         model.slot = "flexmix_model", backup.percentile = 0.99,
                         seed = 1L) {
  md <- seurat_object@meta.data
  missing_cols <- setdiff(c(percent.mt, nFeature_RNA), colnames(md))
  if (length(missing_cols))
    stop("miQC needs the metadata column(s): ", paste(missing_cols, collapse = ", "))
  my_data <- data.frame(percent.mt   = md[[percent.mt]],
                        nFeature_RNA = md[[nFeature_RNA]],
                        row.names    = rownames(md))

  fit <- tryCatch(
    .surv_with_seed(seed, flexmix::flexmix(percent.mt ~ nFeature_RNA, data = my_data, k = 2)),
    error = function(e) {
      message("  flexmix fitting error: ", conditionMessage(e))
      NULL
    })
  n_comp <- if (is.null(fit)) 0L else ncol(flexmix::parameters(fit))

  seurat_object@misc$nk_miqc_method <- if (n_comp == 2L) "mixture" else "percentile"
  if (n_comp == 2L) {
    seurat_object@misc[[model.slot]] <- fit
    params <- flexmix::parameters(fit)
    compromised <- if (params[1, 1] > params[1, 2]) 1L else 2L
    prob <- flexmix::posterior(fit)[, compromised]
    keep <- ifelse(prob <= posterior.cutoff, "keep", "discard")
  } else {
    warning(if (n_comp == 1L) "flexmix returned only 1 cluster" else "flexmix internal failure",
            "; miQC falls back to the ", backup.percentile * 100,
            "th percentile of ", percent.mt, ".", call. = FALSE)
    prob <- rep(0, nrow(my_data))
    cutoff <- stats::quantile(my_data$percent.mt, probs = backup.percentile)
    keep <- ifelse(my_data$percent.mt <= cutoff, "keep", "discard")
  }
  seurat_object$miQC.probability <- stats::setNames(prob, rownames(my_data))
  seurat_object$miQC.keep <- stats::setNames(keep, rownames(my_data))
  seurat_object
}
