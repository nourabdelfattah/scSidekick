# =============================================================================
# Step 2: one MEASURED operation per process, so that peak memory belongs to that
# operation alone. Run through 03_run_benchmark.sh, or directly:
#   HLCA_WORKDIR=<work_folder> Rscript 02_bench.R <operation>
# Operations: norm hvg dot umap_individual umap_cull umap_merge umap_cullmerge
#             pseudobulk sketch wilcox wilcox_unblocked inmem gsea_pb
# (wilcox reads the matrix in gene blocks, the default; wilcox_unblocked sets
#  block.nnz = Inf, which materializes the whole normalized matrix first.)
# (norm must run before hvg, and hvg before pseudobulk and sketch.)
# =============================================================================
# One measured operation per process: Rscript bench.R <op>
args <- commandArgs(trailingOnly = TRUE); op <- args[1]
suppressMessages({library(Seurat); library(BPCells); library(Matrix)})
suppressMessages(library(scSidekick))
scr <- Sys.getenv("HLCA_WORKDIR", getwd()); out <- file.path(scr, "out"); dir.create(out, showWarnings = FALSE)
genes20 <- c("SFTPC","SCGB1A1","FOXJ1","KRT5","MARCO","MS4A1","CD3E","CD8A","NKG7","LYZ","VWF","PECAM1","COL1A1","ACTA2","EPCAM","PTPRC","AGER","KRT17","MUC5B","CLDN5")
res <- function(extra = "") cat(sprintf("RESULT,%s,%.1f,%s\n", op, as.numeric(difftime(Sys.time(), t0, units = "secs")), extra))
load_obj <- function(f) readRDS(file.path(scr, f))
t0 <- Sys.time()
if (op == "norm") {
  obj <- load_obj("hlca_counts.rds"); t0 <- Sys.time()
  obj <- NormalizeData(obj, verbose = FALSE)
  res(paste0("layers=", paste(Layers(obj), collapse = "|")))
  saveRDS(obj, file.path(scr, "hlca_norm.rds"))
} else if (op == "hvg") {
  obj <- load_obj("hlca_norm.rds"); t0 <- Sys.time()
  obj <- FindVariableFeatures(obj, nfeatures = 2000, verbose = FALSE)
  res(paste0("n_variable=", length(VariableFeatures(obj))))
  saveRDS(obj, file.path(scr, "hlca_hvg.rds"))
} else if (op == "wilcox") {
  obj <- load_obj("hlca_norm.rds"); t0 <- Sys.time()
  mk <- suppressMessages(RunWilcoxAUC(obj, group.by = "ann_finest_level"))
  res(paste0("rows=", nrow(mk), ";groups=", length(unique(mk$group))))
  saveRDS(mk, file.path(scr, "wilcox_result.rds"))
} else if (op == "wilcox_unblocked") {
  obj <- load_obj("hlca_norm.rds"); t0 <- Sys.time()
  mk <- suppressMessages(RunWilcoxAUC(obj, group.by = "ann_finest_level", block.nnz = Inf))
  res(paste0("rows=", nrow(mk), ";groups=", length(unique(mk$group))))
  saveRDS(mk, file.path(scr, "wilcox_unblocked_result.rds"))
} else if (op == "dot") {
  obj <- load_obj("hlca_norm.rds"); genes <- intersect(genes20, rownames(obj)); t0 <- Sys.time()
  p <- suppressMessages(suppressWarnings(FastDotPlot(obj, features = genes, group.by = "ann_level_3", output_dir = out, file_name = "hlca_dot")))
  res(paste0("genes=", length(genes)))
} else if (grepl("^umap_", op)) {
  mode <- sub("^umap_", "", op); obj <- load_obj("hlca_counts.rds"); obj$cluster <- obj$ann_level_3; t0 <- Sys.time()
  f <- paste0("hlca_", mode)
  suppressMessages(suppressWarnings(PlotDimPlots(obj, group.by = "cluster", output_dir = out, file_name = f, pt.size = 0.3,
    cull.hidden = mode %in% c("cull", "cullmerge"), vector_merge = mode %in% c("merge", "cullmerge"))))
  res(sprintf("pdf_MB=%.1f", file.size(file.path(out, paste0(f, ".pdf"))) / 1e6))
} else if (op == "pseudobulk") {
  obj <- load_obj("hlca_hvg.rds"); t0 <- Sys.time()
  obj <- suppressMessages(ComputePseudobulk(obj, group.by = c("donor_id", "ann_level_3")))
  pb <- obj@misc$pseudobulk; res(paste0("slot=", paste(names(pb), collapse = "|")))
} else if (op == "sketch") {
  obj <- load_obj("hlca_hvg.rds"); t0 <- Sys.time()
  obj <- SketchData(obj, ncells = 50000, method = "LeverageScore", sketched.assay = "sketch", seed = 1, verbose = FALSE)
  t1 <- Sys.time(); cat(sprintf("  SketchData (50,000 cells): %.1f s; sketch assay cells=%d\n", as.numeric(difftime(t1, t0, units = "secs")), ncol(obj[["sketch"]])))
  mk <- suppressMessages(RunWilcoxAUC(obj, assay = "sketch", group.by = "ann_finest_level"))
  saveRDS(mk, file.path(scr, "wilcox_sketch_result.rds")); saveRDS(Cells(obj[["sketch"]]), file.path(scr, "sketch_cells.rds"))
  res(sprintf("sketch_cells=%d;rows=%d;groups=%d", ncol(obj[["sketch"]]), nrow(mk), length(unique(mk$group))))
} else if (op == "gsea_pb") {
  obj <- load_obj("hlca_counts.rds"); obj$sex <- droplevels(obj$sex); t0 <- Sys.time()
  r <- RunGSEA_pseudobulk(seurat_object = obj, group.by = "ann_level_3", sample.by = "donor_id", contrast.by = "sex",
         covariates = c("age_or_mean_of_age_range", "smoking_status"), pathway_sets = list(Hallmark = list(category = "H")),
         species = "human", output_dir = file.path(out, "gsea_pb"), run.ssgsea = TRUE, min.cells = 10L, min.samples.per.group = 3L, timestamp = FALSE)
  res(paste0("returned=", paste(names(r), collapse = "|")))
} else if (op == "inmem") {
  obj <- load_obj("hlca_counts.rds"); t0 <- Sys.time()
  mat <- as(LayerData(obj, layer = "counts"), "dgCMatrix")                 # materialize all counts in memory
  t1 <- Sys.time(); cat(sprintf("  load counts into memory: %.1f s; nnz=%d; matrix GB=%.1f\n", as.numeric(difftime(t1, t0, units = "secs")), length(mat@x), as.numeric(object.size(mat)) / 1e9))
  mem <- CreateSeuratObject(counts = mat, meta.data = obj@meta.data); rm(mat); invisible(gc())
  mem <- NormalizeData(mem, verbose = FALSE)
  t2 <- Sys.time(); cat(sprintf("  object + normalize in memory: %.1f s\n", as.numeric(difftime(t2, t1, units = "secs"))))
  mk <- suppressMessages(RunWilcoxAUC(mem, group.by = "ann_finest_level")); res(paste0("rows=", nrow(mk)))
} else stop("unknown op")
