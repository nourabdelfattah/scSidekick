# =============================================================================
# load_visiumhd.R
#
# Loader for Visium HD. HD differs from standard Visium: the counts come from
# user-chosen square bins (2, 8, 16 um ...), each bin size is its own assay
# ("Spatial.008um"), and Seurat expects every bin folder to carry its own
# spatial/ subfolder, which Space Ranger does not write by default.
# =============================================================================

# "008um" style label used by Seurat for assay/slice suffixes.
.nk_hd_bin_label <- function(bin) paste0(sprintf("%03d", as.integer(bin)), "um")

# Link a file into a staging folder (cheap, no data duplicated); fall back to a
# copy on file systems that refuse symlinks.
.nk_link_or_copy <- function(from, to) {
  if (file.exists(to)) return(invisible(TRUE))
  ok <- suppressWarnings(tryCatch(file.symlink(from, to), error = function(e) FALSE))
  if (!isTRUE(ok)) ok <- file.copy(from, to)
  invisible(isTRUE(ok))
}

# Find the folder that holds binned_outputs/ (the run folder itself, or its
# "outs" subfolder, which is what Space Ranger writes).
.nk_hd_locate_root <- function(dir) {
  for (cand in c(dir, file.path(dir, "outs")))
    if (dir.exists(file.path(cand, "binned_outputs"))) return(cand)
  NULL
}

# Check that every requested bin has what Seurat::Load10X_Spatial() reads and,
# when pieces are missing, stage a corrected layout in a temporary folder.
#
# Load10X_Spatial() reads   <root>/binned_outputs/square_XXXum/<h5>
# and                       <root>/binned_outputs/square_XXXum/spatial/
#                             scalefactors_json.json, tissue_positions.*,
#                             tissue_lowres_image.png
# Space Ranger writes the images once, in <root>/spatial/, so a plain call
# fails with a confusing "No such file" error. Staging links the files into the
# expected places WITHOUT touching the user's data folder.
.nk_hd_prepare_layout <- function(root, bin.size, filename, fix = TRUE, sid = "") {
  need_img <- "tissue_lowres_image.png"
  need_sf  <- "scalefactors_json.json"
  top_sp   <- file.path(root, "spatial")
  plan <- list(); problems <- character(0)

  for (b in bin.size) {
    bl   <- .nk_hd_bin_label(b)
    bdir <- file.path(root, "binned_outputs", paste0("square_", bl))
    if (!dir.exists(bdir)) {
      have <- list.files(file.path(root, "binned_outputs"), pattern = "^square_")
      problems <- c(problems, paste0("bin folder not found: ", bdir,
        if (length(have)) paste0(" (available: ", paste(have, collapse = ", "), ")")))
      next
    }
    h5 <- file.path(bdir, filename)
    if (!file.exists(h5)) problems <- c(problems, paste0("counts file not found: ", h5))
    sp <- file.path(bdir, "spatial")
    have_here <- if (dir.exists(sp)) list.files(sp) else character(0)
    have_top  <- if (dir.exists(top_sp)) list.files(top_sp) else character(0)

    pick <- function(pattern, exact = NULL) {
      here <- if (!is.null(exact)) intersect(exact, have_here) else grep(pattern, have_here, value = TRUE)
      if (length(here)) return(list(name = here[1], from = file.path(sp, here[1]), staged = FALSE))
      up <- if (!is.null(exact)) intersect(exact, have_top) else grep(pattern, have_top, value = TRUE)
      if (length(up)) return(list(name = up[1], from = file.path(top_sp, up[1]), staged = TRUE))
      NULL
    }
    parts <- list(sf = pick(NULL, need_sf), img = pick(NULL, need_img),
                  pos = pick("tissue_positions"))
    miss <- c(if (is.null(parts$sf)) need_sf, if (is.null(parts$img)) need_img,
              if (is.null(parts$pos)) "tissue_positions.(parquet|csv)")
    if (length(miss))
      problems <- c(problems, paste0(bl, ": missing ", paste(miss, collapse = ", "),
                                     " in both ", sp, " and ", top_sp))
    if (!is.null(parts$pos) && grepl("\\.parquet$", parts$pos$name) &&
        !requireNamespace("arrow", quietly = TRUE))
      problems <- c(problems, paste0(bl, ": tissue positions are a .parquet file; ",
                                     "install the 'arrow' package to read them"))
    plan[[bl]] <- list(bdir = bdir, h5 = h5, parts = parts)
  }
  if (length(problems))
    stop("Visium HD folder check failed for ", sid, ":\n  - ",
         paste(problems, collapse = "\n  - "), call. = FALSE)

  needs_stage <- any(vapply(plan, function(p)
    any(vapply(p$parts, function(x) isTRUE(x$staged), logical(1))), logical(1)))
  if (!needs_stage) return(list(data.dir = root, staged = FALSE))
  if (!isTRUE(fix))
    stop("Visium HD folder for ", sid, " keeps its images in ", top_sp,
         " but Seurat looks inside each binned_outputs/square_XXXum/spatial/. ",
         "Set fix_layout = TRUE, or copy those files into each bin's spatial folder.",
         call. = FALSE)

  stage <- tempfile(paste0("nk_hd_", make.names(sid), "_"))
  for (bl in names(plan)) {
    p  <- plan[[bl]]
    bs <- file.path(stage, "binned_outputs", paste0("square_", bl))
    dir.create(file.path(bs, "spatial"), recursive = TRUE)
    .nk_link_or_copy(normalizePath(p$h5), file.path(bs, basename(p$h5)))
    for (f in list.files(p$bdir, full.names = TRUE))            # other bin-level files
      if (!dir.exists(f)) .nk_link_or_copy(normalizePath(f), file.path(bs, basename(f)))
    sp <- file.path(p$bdir, "spatial")
    if (dir.exists(sp))
      for (f in list.files(sp, full.names = TRUE))
        .nk_link_or_copy(normalizePath(f), file.path(bs, "spatial", basename(f)))
    for (x in p$parts)
      if (isTRUE(x$staged))
        .nk_link_or_copy(normalizePath(x$from), file.path(bs, "spatial", x$name))
  }
  message("  Visium HD: spatial files were found in '", top_sp, "' rather than inside ",
          "each bin folder. Using them from a temporary staged layout ",
          "(your data folder is not modified).")
  list(data.dir = stage, staged = TRUE)
}


#' Load, label, and merge Visium HD samples
#'
#' Reads Visium HD samples at one or more bin sizes (for example 8 um and
#' 16 um), attaches the tissue image of every bin size, renames the bins with
#' the sample id so barcodes stay unique, adds per-sample metadata, and merges
#' the samples. Each bin size becomes its own assay named
#' `<assay>.<NNN>um` (`Spatial.008um`, `Spatial.016um`), and each has its own
#' image (`<sample>.008um`, ...).
#'
#' **Folder layout.** `Seurat::Load10X_Spatial()` reads the images and tissue
#' positions from `binned_outputs/square_XXXum/spatial/`, but Space Ranger
#' writes the images once, in `spatial/` beside `binned_outputs/`. Loading then
#' fails with an unhelpful missing-file error unless the files are copied into
#' every bin folder by hand. This function checks each bin folder, and when
#' pieces are only present in the top-level `spatial/` folder it links them into
#' a temporary staged copy of the layout and loads from that (`fix_layout =
#' TRUE`). Your data folder is never modified. If something is genuinely missing
#' (no image, no scale factors, no positions, missing bin folder) the error
#' names the file and where it looked.
#'
#' @param sample_ids Character vector of sample names. Used for the `Sample`
#'   column, the cell-name prefix, and the image (slice) names.
#' @param data_dirs Character vector, one Space Ranger output folder per sample
#'   (the folder that contains `binned_outputs/`, or its parent when the run
#'   folder has an `outs/` subfolder). `NULL` builds paths from `base_dir` and
#'   `dir_template`.
#' @param base_dir Character. Parent folder used by `dir_template`.
#' @param dir_template Character. Path template with `{base_dir}` and
#'   `{sample_id}` placeholders. Default `"{base_dir}/{sample_id}"`.
#' @param bin.size Numeric vector of bin sizes in micrometers (`8`, `c(8, 16)`).
#'   Default `8`. Each must exist under `binned_outputs/`.
#' @param default_bin Numeric. Bin size whose assay becomes the default assay.
#'   `NULL` uses the first entry of `bin.size`.
#' @param filename Character. Name of the counts file inside each bin folder.
#'   Default `"filtered_feature_bc_matrix.h5"`.
#' @param assay Character. Assay-name prefix. Default `"Spatial"`.
#' @param metadata Data frame or `NULL`. One row per sample with a
#'   `sample_id_col` key column; the other columns are added to every bin of
#'   that sample.
#' @param sample_id_col Character. Key column in `metadata`. Default
#'   `"sample_id"`.
#' @param fix_layout Logical. Stage the folder layout when images live in the
#'   top-level `spatial/` folder (see above). Default `TRUE`.
#' @param merge_samples Logical. Merge the samples into one object. If `FALSE`
#'   a named list of per-sample objects is returned. Default `TRUE`.
#' @param output_dir Character or `NULL`. Where the per-sample QC PDFs are
#'   written. `NULL` skips the figures.
#' @param spatial_plots Logical. Also draw counts over the tissue image for the
#'   default bin size in the QC figure (can be slow at 2 um / 8 um). Default
#'   `TRUE`.
#' @param robj_dir,merged_filename Where to save the merged object as an RDS.
#'   `robj_dir = NULL` does not save.
#'
#' @return A merged Seurat object (or a named list when
#'   `merge_samples = FALSE`). `@misc$nk_settings$assay_type` is set to
#'   `"VisiumHD"` so figure legends and methods text say "bins".
#'
#' @export
#'
#' @examples
#' # Not run: reads Space Ranger output files from disk.
#' \dontrun{
#' samples <- paste0("HD", 1:8)
#' srt <- LoadSamplesVisiumHD(
#'   sample_ids = samples,
#'   base_dir   = "~/data/visiumhd",     # one folder per sample inside
#'   bin.size   = c(8, 16),
#'   output_dir = "QC")
#' DefaultAssay(srt)     # "Spatial.008um"
#' Images(srt)           # "HD1.008um" "HD1.016um" ...
#' }
LoadSamplesVisiumHD <- function(sample_ids,
                                data_dirs       = NULL,
                                base_dir        = NULL,
                                dir_template    = "{base_dir}/{sample_id}",
                                bin.size        = 8,
                                default_bin     = NULL,
                                filename        = "filtered_feature_bc_matrix.h5",
                                assay           = "Spatial",
                                metadata        = NULL,
                                sample_id_col   = "sample_id",
                                fix_layout      = TRUE,
                                merge_samples   = TRUE,
                                output_dir      = NULL,
                                spatial_plots   = TRUE,
                                robj_dir        = NULL,
                                merged_filename = "merged_object.rds") {
  if (is.null(data_dirs) && is.null(base_dir))
    stop("Supply `data_dirs` (one folder per sample) or `base_dir`.", call. = FALSE)
  if (!is.null(data_dirs) && length(data_dirs) != length(sample_ids))
    stop("`data_dirs` needs one entry per sample (", length(sample_ids),
         " expected, got ", length(data_dirs), ").", call. = FALSE)
  if (anyDuplicated(sample_ids)) stop("`sample_ids` must be unique.", call. = FALSE)
  bin.size    <- sort(unique(as.numeric(bin.size)))
  default_bin <- default_bin %||% bin.size[1]
  if (!default_bin %in% bin.size)
    stop("`default_bin` (", default_bin, ") must be one of `bin.size`.", call. = FALSE)
  assay_names <- paste0(assay, ".", .nk_hd_bin_label(bin.size))

  meta_df <- NULL
  if (!is.null(metadata)) {
    if (!sample_id_col %in% colnames(metadata))
      stop("'", sample_id_col, "' column not found in `metadata`.", call. = FALSE)
    meta_df <- metadata; rownames(meta_df) <- meta_df[[sample_id_col]]
  }
  if (!is.null(output_dir)) dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  objs <- stats::setNames(vector("list", length(sample_ids)), sample_ids)
  for (i in seq_along(sample_ids)) {
    sid <- sample_ids[i]
    message("\n========== ", sid, " (Visium HD, ", paste(bin.size, collapse = " + "), " um) ==========")
    dir_i <- if (!is.null(data_dirs)) data_dirs[i]
             else .fill_path(dir_template, base_dir = base_dir, sample_id = sid)
    root <- if (dir.exists(dir_i)) .nk_hd_locate_root(dir_i) else NULL
    if (is.null(root)) {
      warning("No 'binned_outputs' folder found under ", dir_i, " - skipping ", sid, ".",
              call. = FALSE)
      next
    }
    obj <- tryCatch({
      lay <- .nk_hd_prepare_layout(root, bin.size, filename, fix = fix_layout, sid = sid)
      # counts and images are read into memory, so the staged folder can go
      # as soon as loading finishes (or fails)
      on.exit_clean <- function() if (isTRUE(lay$staged)) unlink(lay$data.dir, recursive = TRUE)
      tryCatch(
        suppressWarnings(Seurat::Load10X_Spatial(
          data.dir = lay$data.dir, filename = filename, assay = assay,
          slice = sid, bin.size = bin.size, filter.matrix = TRUE)),
        finally = on.exit_clean())
    }, error = function(e) {
      warning("Failed to load ", sid, ": ", conditionMessage(e), call. = FALSE); NULL })
    if (is.null(obj)) next

    if (!is.null(meta_df) && sid %in% rownames(meta_df)) {
      row <- meta_df[sid, , drop = FALSE]
      for (col in setdiff(colnames(row), sample_id_col)) obj[[col]] <- row[[col]]
    }
    obj$Sample <- sid
    obj <- SeuratObject::RenameCells(obj, add.cell.id = sid)
    SeuratObject::DefaultAssay(obj) <- paste0(assay, ".", .nk_hd_bin_label(default_bin))
    for (a in intersect(assay_names, SeuratObject::Assays(obj)))
      message("  ", a, ": ", ncol(obj[[a]]), " bins")
    if (!is.null(output_dir)) .nk_hd_qc_figure(obj, sid, assay_names, output_dir, spatial_plots)
    objs[[sid]] <- obj
  }
  objs <- objs[!vapply(objs, is.null, logical(1))]
  if (!length(objs)) stop("No samples could be loaded.", call. = FALSE)

  if (!isTRUE(merge_samples)) return(objs)
  merged <- if (length(objs) == 1L) objs[[1]]
            else merge(objs[[1]], y = unname(objs[-1]))
  SeuratObject::DefaultAssay(merged) <- paste0(assay, ".", .nk_hd_bin_label(default_bin))
  merged <- .nk_record_modality(merged, "VisiumHD",
              modalities = stats::setNames(rep("RNA", length(assay_names)), assay_names))
  merged@misc$nk_settings$bin_sizes <- bin.size
  message("\nMerged object: ", length(objs), " sample(s); assays: ",
          paste(SeuratObject::Assays(merged), collapse = ", "),
          "; default: ", SeuratObject::DefaultAssay(merged))
  if (!is.null(robj_dir)) {
    dir.create(robj_dir, recursive = TRUE, showWarnings = FALSE)
    saveRDS(merged, file.path(robj_dir, merged_filename))
    message("Saved: ", file.path(robj_dir, merged_filename))
  }
  merged
}


# Per-sample QC figure: counts per bin for every bin size (histogram), plus the
# counts over the tissue for the default bin size.
.nk_hd_qc_figure <- function(obj, sid, assay_names, output_dir, spatial_plots = TRUE) {
  f <- file.path(output_dir, paste0(sid, " VisiumHD QC.pdf"))
  ok <- tryCatch({
    dfl <- lapply(intersect(assay_names, SeuratObject::Assays(obj)), function(a) {
      col <- paste0("nCount_", a)
      v <- obj@meta.data[[col]]; v <- v[!is.na(v) & v > 0]
      if (length(v)) data.frame(bin = sub("^[^.]*\\.", "", a), count = v)
    })
    df <- do.call(rbind, dfl)
    p1 <- ggplot2::ggplot(df, ggplot2::aes(x = .data$count)) +
      ggplot2::geom_histogram(bins = 60, fill = "grey70", color = "grey30") +
      ggplot2::scale_x_log10() +
      ggplot2::facet_wrap(~ bin, scales = "free_y", ncol = 1) +
      ggplot2::labs(x = "Total counts per bin (log10)", y = "Bins") +
      theme_NourMin()
    plots <- list(p1)
    if (isTRUE(spatial_plots)) {
      da <- SeuratObject::DefaultAssay(obj)
      im <- grep(paste0("\\.", sub("^[^.]*\\.", "", da), "$"), SeuratObject::Images(obj),
                 value = TRUE)[1]
      if (!is.na(im))
        plots$map <- Seurat::SpatialFeaturePlot(obj, features = paste0("nCount_", da),
                                                images = im, image.alpha = 0.5)
    }
    grDevices::pdf(f, width = 5 + 5 * (length(plots) > 1), height = 5)
    print(patchwork::wrap_plots(plots))
    grDevices::dev.off()
    TRUE
  }, error = function(e) {
    try(grDevices::dev.off(), silent = TRUE)
    message("  QC figure skipped for ", sid, ": ", conditionMessage(e)); FALSE })
  if (ok) {
    .write_legend_sidecar(f, paste0(
      "Total counts per bin for Visium HD sample ", sid, " at each loaded bin size",
      if (isTRUE(spatial_plots)) " (left) and over the tissue image for the default bin size (right)" else "",
      "."))
    message("  Saved: ", f)
  }
  invisible(ok)
}
