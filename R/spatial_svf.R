# =============================================================================
# spatial_svf.R
# Spatially variable features pooled across the slides of a merged object.
# =============================================================================

#' Pool spatially variable features across slides
#'
#' Runs a spatial autocorrelation test (Moran's I by default) on each slide
#' separately and returns the union of the top spatially variable features. Doing
#' it slide by slide matters for a merged object: Moran's I needs one set of
#' coordinates at a time, and pooling afterwards keeps features that are
#' spatially structured in any slide.
#'
#' For each sample the function subsets the object, normalizes it, picks
#' variable features, then tests them on a random **sketch** of `n.sketch`
#' bins (Visium HD slides hold hundreds of thousands of bins, so testing all of
#' them is not practical). The image that belongs to each sample is found from
#' the bins it holds, so image names do not have to match sample names.
#'
#' @param seurat_object A Seurat object with one or more spatial images (for
#'   example from [LoadSamplesVisiumHD()]).
#' @param assay Character. Assay to test, e.g. `"Spatial.008um"`. `NULL` uses
#'   the default assay.
#' @param sample.by Character. Metadata column holding the sample (slide)
#'   identity. Default `"Sample"`.
#' @param samples Character vector or `NULL`. Restrict to these samples;
#'   `NULL` uses all of them.
#' @param n.sketch Integer. Bins tested per slide. Default `5000`.
#' @param n.top Integer. Top features kept per slide. Default `500`.
#' @param nfeatures Integer. Variable features passed to the test. Default
#'   `2000`.
#' @param selection.method Character. `"moransi"` (default) or `"markvariogram"`.
#' @param seed Integer. Seed for the sketch. Default `1`.
#' @param verbose Logical. Print progress. Default `TRUE`.
#'
#' @return A list with `pooled` (character vector, the union), `per_sample`
#'   (named list of the top features of each slide), and `n_shared` (how many
#'   slides each pooled feature appeared in, sorted decreasing).
#'
#' @export
#'
#' @examples
#' # Not run: needs a spatial object with tissue images.
#' \dontrun{
#' svf <- FindPooledSVFs(srt, assay = "Spatial.008um", n.top = 300)
#' length(svf$pooled)
#' head(svf$n_shared)           # features found in many slides come first
#' VariableFeatures(srt) <- svf$pooled
#' }
FindPooledSVFs <- function(seurat_object,
                           assay            = NULL,
                           sample.by        = "Sample",
                           samples          = NULL,
                           n.sketch         = 5000L,
                           n.top            = 500L,
                           nfeatures        = 2000L,
                           selection.method = c("moransi", "markvariogram"),
                           seed             = 1L,
                           verbose          = TRUE) {
  selection.method <- match.arg(selection.method)
  assay <- assay %||% SeuratObject::DefaultAssay(seurat_object)
  if (!assay %in% SeuratObject::Assays(seurat_object))
    stop("Assay '", assay, "' not found. Available: ",
         paste(SeuratObject::Assays(seurat_object), collapse = ", "), call. = FALSE)
  .nk_check_columns(c(sample.by = sample.by), seurat_object, frame = environment())
  if (!length(SeuratObject::Images(seurat_object)))
    stop("The object has no spatial images.", call. = FALSE)
  if (selection.method == "moransi" && !requireNamespace("Rfast2", quietly = TRUE))
    stop("Moran's I needs the 'Rfast2' package: install.packages(\"Rfast2\").", call. = FALSE)

  cells_assay <- SeuratObject::Cells(seurat_object, assay = assay)
  smp_all <- as.character(seurat_object@meta.data[cells_assay, sample.by])
  samples <- samples %||% unique(smp_all)
  rank_col <- paste0(selection.method, ".spatially.variable.rank")

  per_sample <- list()
  for (s in samples) {
    cs <- cells_assay[smp_all == s]
    if (!length(cs)) { message("  ", s, ": no bins in assay '", assay, "', skipped."); next }
    # the image that holds this sample's bins
    img <- NULL
    for (im in SeuratObject::Images(seurat_object))
      if (any(cs %in% SeuratObject::Cells(seurat_object[[im]]))) { img <- im; break }
    if (is.null(img)) { message("  ", s, ": no image found, skipped."); next }
    if (verbose) message("Processing ", s, " (image ", img, ", ", length(cs), " bins)")

    per_sample[[s]] <- tryCatch({
      # Rebuild a plain (v3) assay from this slide's raw counts. Going through
      # counts avoids depending on how the layers of a merged v5 assay are named.
      cnt <- .get_layer_data(seurat_object, assay = assay, layer = "counts", lazy = TRUE)
      cnt <- .nk_materialize(cnt[, cs[cs %in% colnames(cnt)], drop = FALSE])
      sub <- SeuratObject::CreateSeuratObject(
        SeuratObject::CreateAssayObject(counts = cnt), assay = assay)
      sub <- Seurat::NormalizeData(sub, verbose = FALSE)
      sub <- Seurat::FindVariableFeatures(sub, nfeatures = nfeatures, verbose = FALSE)
      hv  <- SeuratObject::VariableFeatures(sub)
      set.seed(seed)
      # keep the original bin order: the test pairs data columns with image
      # coordinates by position, so a shuffled sketch would scramble them
      keep <- colnames(sub)[colnames(sub) %in% sample(colnames(sub), min(n.sketch, ncol(sub)))]
      sk <- sub[, keep]
      sk <- Seurat::ScaleData(sk, features = hv, verbose = FALSE)   # the test reads scale.data
      im_obj <- seurat_object[[img]][keep]
      SeuratObject::DefaultAssay(im_obj) <- assay
      sk[[img]] <- im_obj
      # Seurat warns about the non-numeric barcode column of the coordinates
      sk <- withCallingHandlers(
        Seurat::FindSpatiallyVariableFeatures(
          sk, assay = assay, features = hv,
          selection.method = selection.method, image = img, verbose = FALSE),
        warning = function(w)
          if (grepl("NAs introduced by coercion", conditionMessage(w), fixed = TRUE))
            invokeRestart("muffleWarning"))
      fm <- sk[[assay]][[]]
      if (!rank_col %in% colnames(fm))
        stop("test did not return '", rank_col, "'")
      fm <- fm[!is.na(fm[[rank_col]]), , drop = FALSE]
      head(rownames(fm)[order(fm[[rank_col]])], n.top)
    }, error = function(e) {
      warning("Spatial test failed for ", s, ": ", conditionMessage(e), call. = FALSE); NULL })
  }
  per_sample <- per_sample[!vapply(per_sample, is.null, logical(1))]
  if (!length(per_sample)) stop("No sample produced spatially variable features.", call. = FALSE)
  tab <- sort(table(unlist(per_sample)), decreasing = TRUE)
  n_shared <- stats::setNames(as.integer(tab), names(tab))
  if (verbose) message("Pooled ", length(n_shared), " unique features from ",
                       length(per_sample), " slide(s).")
  list(pooled = names(n_shared), per_sample = per_sample, n_shared = n_shared)
}
