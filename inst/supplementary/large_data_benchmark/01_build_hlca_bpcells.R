# =============================================================================
# Step 1 of the large-data benchmark: raw counts -> an on-disk BPCells matrix and
# a BPCells-backed Seurat object, from the Human Lung Cell Atlas (core) .h5ad.
#
#   Rscript 01_build_hlca_bpcells.R <path/to/688185ad-11c2-4172-a53a-f4f1f4076860.h5ad> <work_folder>
#
# Download: https://datasets.cellxgene.cziscience.com/688185ad-11c2-4172-a53a-f4f1f4076860.h5ad
# (5.9 GB; md5 3d9352bec0733c42ef0ad53b125faba8). Writes counts_bpcells/ (about 2 GB)
# and hlca_counts.rds (about 130 MB) into <work_folder>, which should NOT be a
# cloud-synced folder. Needs Seurat, BPCells and rhdf5.
# =============================================================================
suppressMessages({library(BPCells); library(Seurat); library(rhdf5)})
args <- commandArgs(trailingOnly = TRUE)
h5  <- args[[1]]                     # the downloaded .h5ad
scr <- normalizePath(args[[2]], mustWork = FALSE); dir.create(scr, recursive = TRUE, showWarnings = FALSE)   # work folder (needs ~3 GB)
tm <- function(label, expr) { t0 <- Sys.time(); r <- force(expr); cat(sprintf("[%-34s] %7.1f s\n", label, as.numeric(difftime(Sys.time(), t0, units = "secs")))); invisible(r) }
cat("R", as.character(getRversion()), " Seurat", as.character(packageVersion("Seurat")), " BPCells", as.character(packageVersion("BPCells")), "\n")
# ---- 1. raw counts -> BPCells directory (compressed, on disk)
m <- open_matrix_anndata_hdf5(h5, group = "raw/X")
dir_counts <- file.path(scr, "counts_bpcells")
if (dir.exists(dir_counts)) unlink(dir_counts, recursive = TRUE)
m_int <- convert_matrix_type(m, "uint32_t")   # raw counts are integers; float storage compresses poorly
tm("write BPCells directory", write_matrix_dir(m_int, dir_counts, compress = TRUE, overwrite = TRUE))
cat("on-disk counts size (GB):", round(sum(file.size(list.files(dir_counts, full.names = TRUE, recursive = TRUE))) / 1e9, 2), "\n")
# ---- 2. metadata and gene symbols from the h5ad
dec <- function(col) {
  p <- paste0("/obs/", col)
  cats <- tryCatch(as.character(h5read(h5, paste0(p, "/categories"))), error = function(e) NULL)
  if (!is.null(cats)) { codes <- as.integer(h5read(h5, paste0(p, "/codes"))); codes[codes < 0] <- NA; return(factor(cats[codes + 1L], levels = cats)) }
  as.vector(h5read(h5, p))
}
cols <- c("donor_id", "sample", "dataset", "study", "sex", "smoking_status", "tissue", "assay", "fresh_or_frozen", "lung_condition",
          "ann_level_1", "ann_level_2", "ann_level_3", "ann_level_4", "ann_level_5", "ann_finest_level", "ann_coarse_for_GWAS_and_modeling",
          "age_or_mean_of_age_range", "BMI", "log10_total_counts", "n_genes_detected")
md <- tm("read metadata", { l <- lapply(cols, dec); names(l) <- cols; as.data.frame(l, stringsAsFactors = FALSE, check.names = FALSE) })
cells <- as.character(h5read(h5, "/obs/_index")); rownames(md) <- cells
gcat <- as.character(h5read(h5, "/var/feature_name/categories")); gcode <- as.integer(h5read(h5, "/var/feature_name/codes"))
sym <- make.unique(gcat[gcode + 1L]); cat("genes:", length(sym), " duplicated symbols made unique:", sum(duplicated(gcat[gcode + 1L])), "\n")
stopifnot(!anyDuplicated(cells), nrow(md) == 584944L)
# ---- 3. Seurat object (BPCells-backed)
mat <- open_matrix_dir(dir_counts); stopifnot(identical(colnames(mat), cells))
rownames(mat) <- sym
obj <- tm("CreateSeuratObject", CreateSeuratObject(counts = mat, meta.data = md, min.cells = 0, min.features = 0))
um <- t(h5read(h5, "/obsm/X_umap")); rownames(um) <- cells; colnames(um) <- c("UMAP_1", "UMAP_2")
obj[["umap"]] <- CreateDimReducObject(embeddings = um, key = "UMAP_", assay = "RNA")
sc <- t(h5read(h5, "/obsm/X_scanvi_emb")); rownames(sc) <- cells; colnames(sc) <- paste0("scANVI_", 1:30)
obj[["scanvi"]] <- CreateDimReducObject(embeddings = sc, key = "scANVI_", assay = "RNA")
print(obj)
tm("saveRDS (BPCells references only)", saveRDS(obj, file.path(scr, "hlca_counts.rds")))
cat("object file MB:", round(file.size(file.path(scr, "hlca_counts.rds")) / 1e6, 1), "\n")
cat("donors:", nlevels(factor(obj$donor_id)), " samples:", nlevels(factor(obj$sample)), " datasets:", nlevels(factor(obj$dataset)), "\n")
