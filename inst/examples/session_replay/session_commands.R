# Commands typed by the "analyst" in the logged session of the session replay
# example. They are fed to a fresh interactive R process, one top-level
# command per line, exactly as if typed at the console. The session logger
# (start_session_logger(), started by the runner the way a user would start it
# from ~/.Rprofile) records each command with its status.
#
# Two things in here are deliberate:
#   * head() and nrow() are inspection-only commands, so the clean script
#     leaves them out.
#   * The first PlotDimPlots() call has a typo in group.by. It fails, is
#     recorded in the log with status ERR, and is NOT replayed.

library(scSidekick)
library(Seurat)
out <- Sys.getenv("REPLAY_OUT")
dir.create(out, showWarnings = FALSE, recursive = TRUE)
set.seed(2026)
obj <- SeuratObject::pbmc_small
obj <- NormalizeData(obj, verbose = FALSE)
obj <- FindVariableFeatures(obj, nfeatures = 50, verbose = FALSE)
obj <- ScaleData(obj, verbose = FALSE)
obj <- RunPCA(obj, npcs = 10, seed.use = 1, verbose = FALSE)
obj <- FindNeighbors(obj, dims = 1:8, verbose = FALSE)
obj <- FindClusters(obj, resolution = 0.8, random.seed = 1, verbose = FALSE)
obj <- RunUMAP(obj, dims = 1:8, n.neighbors = 15, seed.use = 1, verbose = FALSE)
head(obj@meta.data)
markers <- FindAllMarkers(obj, only.pos = TRUE, logfc.threshold = 0.25, verbose = FALSE)
nrow(markers)
p <- PlotDimPlots(obj, group.by = "seurat_cluster", output_dir = out, file_name = "umap_clusters")
p <- PlotDimPlots(obj, group.by = "seurat_clusters", output_dir = out, file_name = "umap_clusters")
write.csv(markers, file.path(out, "markers.csv"), row.names = FALSE)
write.csv(as.data.frame(table(cluster = obj$seurat_clusters)), file.path(out, "cluster_sizes.csv"), row.names = FALSE)
write.csv(Embeddings(obj, "umap"), file.path(out, "umap_embedding.csv"))
saveRDS(obj, file.path(out, "object.rds"))
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
