# Step 4: how well do the markers from the 50,000-cell sketch agree with the full-data markers?
#   HLCA_WORKDIR=<work_folder> Rscript 04_compare_sketch.R   (after 03_run_benchmark.sh)
suppressMessages(library(Seurat))
scr <- Sys.getenv("HLCA_WORKDIR", getwd())
obj <- readRDS(file.path(scr, "hlca_counts.rds")); cells <- readRDS(file.path(scr, "sketch_cells.rds")); lab <- as.character(obj$ann_finest_level)
n_full <- table(lab); n_sk <- table(lab[match(cells, colnames(obj))])
full <- readRDS(file.path(scr, "wilcox_result.rds")); sk <- readRDS(file.path(scr, "wilcox_sketch_result.rds"))
groups <- intersect(unique(full$group), unique(sk$group))
out <- do.call(rbind, lapply(groups, function(g) {
  a <- full[full$group == g, ]; b <- sk[sk$group == g, ]
  m <- merge(a[, c("feature", "auc")], b[, c("feature", "auc")], by = "feature", suffixes = c(".full", ".sk"))
  data.frame(group = g, n_full = as.integer(n_full[g]), n_sketch = as.integer(n_sk[g]),
             auc_cor = cor(m$auc.full, m$auc.sk, use = "complete"),
             top20_overlap = length(intersect(head(a$feature[order(-a$auc)], 20), head(b$feature[order(-b$auc)], 20)))) }))
write.csv(out, file.path(scr, "sketch_vs_full.csv"), row.names = FALSE)
cat("median AUC correlation:", round(median(out$auc_cor, na.rm = TRUE), 3), "  median top-20 overlap:", median(out$top20_overlap), "of 20\n")
