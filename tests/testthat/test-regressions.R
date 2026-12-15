# Regression tests for behaviors that were found to be wrong and fixed in 1.3.0.
# Each test pins one corrected behavior.

# ---- Determine_nDims: variance explained uses stdev^2 -----------------------
test_that("Determine_nDims computes variance from squared standard deviations", {
  skip_if_not_installed("Seurat")
  sdev <- exp(-seq(0, 5, length.out = 50))      # a steadily decaying spectrum
  emb  <- matrix(rnorm(40 * 50), 40, 50,
                 dimnames = list(paste0("c", 1:40), paste0("PC_", 1:50)))
  dr <- SeuratObject::CreateDimReducObject(
    embeddings = emb, stdev = sdev, key = "PC_", assay = "RNA")
  obj <- SeuratObject::CreateSeuratObject(
    matrix(rpois(20 * 40, 3), 20, 40,
           dimnames = list(paste0("g", 1:20), paste0("c", 1:40))))
  obj[["pca"]] <- dr

  res <- suppressMessages(Determine_nDims(obj, elbow_plot = FALSE))

  # reference: the same two heuristics applied to variance
  pv <- sdev^2 / sum(sdev^2) * 100
  cv <- cumsum(pv)
  h1 <- which(cv > 90 & pv < 5)[1]
  h2 <- sort(which(abs(diff(pv)) > 0.1), decreasing = TRUE)[1] + 1L
  expect_equal(res$n_dims, min(h1, h2))
  # and it differs from the old stdev-based answer (23 dims for this spectrum)
  expect_false(res$n_dims == 23L)
  expect_equal(res$n_dims, 12L)                  # for this spectrum: 23 before the fix, 12 now
})

test_that("Determine_nDims(select=) returns the chosen heuristic and keeps reporting both", {
  skip_if_not_installed("Seurat")
  sdev <- exp(-seq(0, 5, length.out = 50))
  emb <- matrix(rnorm(40 * 50), 40, 50, dimnames = list(paste0("c", 1:40), paste0("PC_", 1:50)))
  o <- SeuratObject::CreateSeuratObject(matrix(rpois(20 * 40, 3), 20, 40,
         dimnames = list(paste0("g", 1:20), paste0("c", 1:40))))
  o[["pca"]] <- SeuratObject::CreateDimReducObject(embeddings = emb, stdev = sdev, key = "PC_", assay = "RNA")
  m <- suppressMessages(Determine_nDims(o, elbow_plot = FALSE))
  e <- suppressMessages(Determine_nDims(o, elbow_plot = FALSE, select = "elbow"))
  cu <- suppressMessages(Determine_nDims(o, elbow_plot = FALSE, select = "cumulative"))
  expect_equal(c(m$cum_thresh, m$elbow_thresh), c(12L, 19L))     # both always reported
  expect_equal(m$n_dims, 12L)
  expect_equal(e$n_dims, 19L)
  expect_equal(cu$n_dims, 12L)
  expect_error(Determine_nDims(o, select = "median"), "should be one of")
  p <- suppressMessages(Determine_nDims(o, select = "elbow"))$plot
  expect_match(p$labels$subtitle, "Selected: 19 dimensions \\(elbow rule\\)")
})

test_that("the Determine_nDims plot names BOTH heuristics' dimensions and the selection", {
  skip_if_not_installed("Seurat")
  mk <- function(sdev) {
    emb <- matrix(rnorm(40 * length(sdev)), 40, length(sdev),
                  dimnames = list(paste0("c", 1:40), paste0("PC_", seq_along(sdev))))
    o <- SeuratObject::CreateSeuratObject(matrix(rpois(20 * 40, 3), 20, 40,
           dimnames = list(paste0("g", 1:20), paste0("c", 1:40))))
    o[["pca"]] <- SeuratObject::CreateDimReducObject(embeddings = emb, stdev = sdev, key = "PC_", assay = "RNA")
    o
  }
  labs_of <- function(res) {                     # the names that appear in the legend
    ld <- Filter(function(d) is.data.frame(d) && "heuristic" %in% names(d),
                 lapply(res$plot$layers, function(l) l$data))
    as.character(ld[[1]]$heuristic)
  }
  # cumulative rule and elbow rule pick different dimensions
  sdev_ref <- exp(-seq(0, 5, length.out = 50))
  res <- suppressMessages(Determine_nDims(mk(sdev_ref)))
  expect_true(res$cum_thresh != res$elbow_thresh)
  lb <- labs_of(res)
  expect_true(any(grepl(paste0("dim ", res$cum_thresh, "$"), lb)))
  expect_true(any(grepl(paste0("dim ", res$elbow_thresh, "$"), lb)))
  expect_match(res$plot$labels$subtitle, paste0("Selected: ", res$n_dims, " dimensions"))
  # each heuristic has its OWN vertical line, at that dimension's cumulative variance
  vl <- Filter(function(d) is.data.frame(d) && all(c("heuristic", "cum_var") %in% names(d)),
               lapply(Filter(function(l) inherits(l$geom, "GeomVline"), res$plot$layers), function(l) l$data))
  expect_length(vl, 1L)
  expect_equal(nrow(vl[[1]]), 2L)
  pv <- sdev_ref^2 / sum(sdev_ref^2) * 100
  expect_equal(sort(vl[[1]]$cum_var), sort(cumsum(pv)[c(res$cum_thresh, res$elbow_thresh)]))
  # a non-integer cumulative threshold must not break the labels, and the plot must draw
  res2 <- suppressMessages(Determine_nDims(mk(exp(-seq(0, 5, length.out = 50))), threshold_cum_pct = 92.5))
  expect_match(res2$plot$labels$caption, "92.5% cumulative variance")
  tf <- tempfile(fileext = ".png")
  expect_no_error(suppressWarnings(ggplot2::ggsave(tf, res$plot, width = 5, height = 4)))
})

# ---- SurvPlot: cutpoint-corrected p-value ----------------------------------
test_that("optimal-cutpoint p-value is corrected and calibrated under the null", {
  skip_if_not_installed("survminer"); skip_if_not_installed("maxstat")
  skip_if_not_installed("survival")
  cl <- scSidekick:::.surv_classify
  set.seed(2026)
  B <- 200; n <- 100
  p <- t(vapply(seq_len(B), function(i) {
    expr <- rnorm(n); t0 <- rexp(n, .1); ce <- rexp(n, .05)
    t_obs <- pmin(t0, ce); st <- as.numeric(t0 <= ce)     # independent of expr
    o <- suppressWarnings(cl(expr, "optimal", NULL, t_obs, st, 5L))
    d <- survival::survdiff(survival::Surv(t_obs, st) ~ factor(o$labels))
    c(naive = stats::pchisq(d$chisq, 1, lower.tail = FALSE), adj = o$pval_adj)
  }, numeric(2)))
  # the ordinary log-rank p is badly anti-conservative after cutpoint search ...
  expect_gt(mean(p[, "naive"] < 0.05), 0.15)
  # ... the corrected one is close to nominal (generous bounds for B = 200)
  expect_lt(mean(p[, "adj"] < 0.05), 0.12)
  expect_false(anyNA(p[, "adj"]))
})

test_that("the plotted optimal split is the split that was searched", {
  skip_if_not_installed("survminer")
  set.seed(7)
  d <- data.frame(val = rnorm(150), time = rexp(150, .1), status = rbinom(150, 1, .7))
  o <- suppressWarnings(scSidekick:::.surv_classify(
    d$val, "optimal", NULL, d$time, d$status, 5L))
  rc <- survminer::surv_cutpoint(d, "time", "status", "val", minprop = 0.2)
  expect_equal(o$cutoff, rc$cutpoint$cutpoint)
  # groups are x <= cutpoint vs x > cutpoint, as in maxstat
  expect_equal(o$labels == "High", d$val > o$cutoff)
})

test_that("SurvPlot records both p-values and says which is displayed", {
  skip_if_not_installed("survminer"); skip_if_not_installed("maxstat")
  set.seed(5); n <- 100
  expr <- rbind(G1 = rnorm(n)); colnames(expr) <- paste0("S", 1:n)
  t0 <- rexp(n, .1); ce <- rexp(n, .05)
  meta <- data.frame(row.names = colnames(expr), time = pmin(t0, ce),
                     status = as.numeric(t0 <= ce))
  out <- file.path(tempfile("surv"), "s.pdf"); dir.create(dirname(out))
  for (pt in c("auto", "both", "naive")) {
    f <- sub("s.pdf", paste0(pt, ".pdf"), out, fixed = TRUE)
    suppressWarnings(suppressMessages(SurvPlot(
      expr_mat = expr, meta = meta, genes = "G1", split_method = "optimal",
      pval_type = pt, output_file = f, time_col = "time", status_col = "status")))
    sc <- utils::read.csv(sub("\\.pdf$", "_sidecar.csv", f))
    expect_true(all(c("pval", "pval_adj", "pval_shown") %in% names(sc)))
    expect_true(is.finite(sc$pval_adj) && sc$pval_adj >= sc$pval)
    expect_equal(sc$pval_shown, if (pt == "auto") "corrected" else pt)
  }
  # a non-optimal split keeps the ordinary p and leaves the adjusted one empty
  f <- sub("s.pdf", "med.pdf", out, fixed = TRUE)
  suppressWarnings(suppressMessages(SurvPlot(
    expr_mat = expr, meta = meta, genes = "G1", split_method = "median",
    output_file = f, time_col = "time", status_col = "status")))
  sc <- utils::read.csv(sub("\\.pdf$", "_sidecar.csv", f))
  expect_true(is.na(sc$pval_adj))
})

# ---- RunGSEA: logfc_thresh agrees across docs, computation and methods text --
test_that("RunGSEA ranks all genes by default and applies logfc_thresh when set", {
  de <- data.frame(
    feature = paste0("g", 1:6), group = "A",
    auc     = c(0.9, 0.7, 0.55, 0.5, 0.3, 0.1),
    logFC   = c(2, 0.5, 0.05, -0.02, -0.5, -2),
    stringsAsFactors = FALSE)

  all_genes <- scSidekick:::.nk_gsea_ranks(de, "A", NULL)
  expect_equal(names(all_genes$ranks), paste0("g", 1:6))     # nothing dropped
  expect_equal(all_genes$n_removed, 0L)
  expect_true(!is.unsorted(rev(all_genes$ranks)))             # descending AUC

  filt <- scSidekick:::.nk_gsea_ranks(de, "A", 0.1)
  expect_equal(names(filt$ranks), c("g1", "g2", "g5", "g6"))   # |logFC| >= 0.1
  expect_equal(filt$n_removed, 2L)

  none <- scSidekick:::.nk_gsea_ranks(de, "A", 10)
  expect_null(none$ranks)
})

test_that("RunGSEA's default and generated methods text match the computation", {
  expect_null(formals(scSidekick::RunGSEA)$logfc_thresh)       # default: no pre-filter
  src <- paste(gsub("\\s+", " ", deparse(body(scSidekick::RunGSEA))), collapse = " ")
  # the methods sentence is conditional on logfc_thresh, not a fixed claim
  expect_match(src, "no fold-change or p-value pre-filter", fixed = TRUE)
  expect_match(src, "after removing genes with |log fold change| <", fixed = TRUE)
})

# ---- Session reconstruction replays in a clean R session --------------------
.replay <- function(script) {
  rs <- file.path(R.home("bin"), "Rscript")
  suppressWarnings(system2(rs, c("--vanilla", shQuote(script)),
                           stdout = FALSE, stderr = FALSE))
}

test_that("reconstructed script keeps assignments and seeds and replays cleanly", {
  skip_on_cran()
  td <- tempfile("sess"); dir.create(td)
  out_rds <- file.path(td, "x.rds")

  # the minimal case: an assignment, set.seed(), and a save
  hist <- c("x <- 42L",
            "set.seed(123)",
            "y <- sample(100, 5)",
            "head(x)",                                   # inspection: not replayed
            sprintf("saveRDS(list(x = x, y = y), '%s')", out_rds))
  hf <- file.path(td, "hist.Rhistory"); writeLines(hist, hf)

  res <- suppressMessages(summarize_r_session(rhistory = hf, output_dir = td, open = FALSE))
  script <- readLines(res$r)
  expect_true(any(grepl("^x <- 42L", script)))
  expect_true(any(grepl("^set\\.seed\\(123\\)", script)))
  expect_false(any(grepl("^head\\(x\\)", script)))
  expect_true(any(grepl("does not record which commands failed", script)))

  expect_equal(.replay(res$r), 0L)                          # clean R session
  got <- readRDS(out_rds)
  expect_equal(got$x, 42L)
  set.seed(123); expect_equal(got$y, sample(100, 5))        # seed was honored
})

test_that("a structured session log excludes commands that errored", {
  skip_on_cran()
  td <- tempfile("sess"); dir.create(td)
  out_rds <- file.path(td, "x.rds")
  cmd <- function(status, command)
    paste("CMD", "2026-01-01 10:00:00", status, td, command, sep = "\t")
  lines <- c("SESSION_START\ttest",
             cmd("OK",    "x <- 42L"),
             cmd("OK",    "set.seed(1)"),
             cmd("ERROR", "stop('boom')"),
             cmd("OK",    sprintf("saveRDS(x, '%s')", out_rds)),
             "SESSION_END\t2026-01-01 10:05:00")
  lf <- file.path(td, "t_session.log"); writeLines(lines, lf)

  res <- suppressMessages(summarize_r_session(log_file = lf, output_dir = td, open = FALSE))
  script <- readLines(res$r)
  expect_true(any(grepl("^# \\[not replayed - errored", script)))   # recorded as a comment
  expect_false(any(grepl("^stop\\(", script)))                      # but not executed
  expect_equal(.replay(res$r), 0L)
  expect_equal(readRDS(out_rds), 42L)
})

# ---- Loader: records which optional QC steps ran, skipped or failed ----------
test_that("LoadSamplesRNA stores a ledger of completed/skipped QC steps", {
  skip_on_cran(); skip_if_not_installed("Seurat")
  td <- tempfile("tenx"); d <- file.path(td, "S1"); dir.create(d, recursive = TRUE)
  set.seed(1); ng <- 200; nc <- 120
  cnt <- matrix(rpois(ng * nc, 2), ng, nc)
  genes <- paste0("G", seq_len(ng)); bcs <- paste0("AAAC", seq_len(nc), "-1")
  mm <- tempfile(fileext = ".mtx")
  Matrix::writeMM(Matrix::Matrix(cnt, sparse = TRUE), mm)
  gzcopy <- function(from, to) { x <- readBin(from, "raw", file.size(from))
                                 con <- gzfile(to, "wb"); writeBin(x, con); close(con) }
  gzcopy(mm, file.path(d, "matrix.mtx.gz"))
  con <- gzfile(file.path(d, "barcodes.tsv.gz"), "w"); writeLines(bcs, con); close(con)
  con <- gzfile(file.path(d, "features.tsv.gz"), "w")
  writeLines(paste(genes, genes, "Gene Expression", sep = "\t"), con); close(con)

  obj <- suppressWarnings(suppressMessages(LoadSamplesRNA(
    sample_ids = "S1", data_paths = d, input_type = "10x_dir",
    output_dir = file.path(td, "qc"), min.features = 5L,
    run_doublet = TRUE, run_miqc = TRUE, mt_pattern = "^NOMITO-")))   # matches no genes

  led <- obj@misc$scSidekick_params$qc_steps
  expect_s3_class(led, "data.frame")
  expect_setequal(led$step, c("doublet detection", "miQC"))
  # miQC cannot have run: no mitochondrial genes match (or its packages are absent)
  expect_equal(led$status[led$step == "miQC"], "skipped")
  expect_true(nzchar(led$detail[led$step == "miQC"]))
  # every requested step has a recorded outcome; none is silently missing
  expect_true(all(led$status %in% c("completed", "skipped", "failed")))
  expect_true(obj@misc$scSidekick_params$qc_params$run_miqc_requested)
})

# ---- AskSidekick: generated code must not overwrite the user's object -------
.fake_ctx <- list(
  `meta:returns_other`  = list(text = "CorrelateGene\nPlotMultiFeature", hidden = TRUE),
  `meta:returns_seurat` = list(text = "SplitByGene\nPrepObject",         hidden = TRUE))

test_that("a non-Seurat result is never assigned onto the user's object", {
  bad <- paste0('SeuratObj <- scSidekick::CorrelateGene(\n  seurat_object = SeuratObj,\n',
                '  gene = "STAT3", group.by = "CellType"\n)\n')
  fx <- scSidekick:::.sidekick_fix_overwrites(bad, .fake_ctx, "SeuratObj")
  expect_false(grepl("^SeuratObj <-", fx$reply))
  expect_match(fx$reply, "^correlate_gene_res <- scSidekick::CorrelateGene\\(")
  expect_match(fx$reply, "seurat_object = SeuratObj")      # the INPUT is untouched
  expect_length(fx$notes, 1L)

  # a Seurat-returning function may (and should) be assigned back
  ok <- 'SeuratObj <- scSidekick::SplitByGene(SeuratObj, gene = "A", group.by = "ct")'
  expect_identical(scSidekick:::.sidekick_fix_overwrites(ok, .fake_ctx, "SeuratObj")$reply, ok)
  # a non-Seurat result assigned to its own variable is left alone
  own <- 'cor_res <- scSidekick::CorrelateGene(SeuratObj, gene = "A", group.by = "ct")'
  expect_identical(scSidekick:::.sidekick_fix_overwrites(own, .fake_ctx, "SeuratObj")$reply, own)
})

test_that("calls to nonexistent functions or arguments are flagged", {
  skip_if_not_installed("scSidekick")
  expect_match(scSidekick:::.sidekick_check_calls("scSidekick::PlotNoSuchThing(x)"),
               "does not exist")
  msg <- scSidekick:::.sidekick_check_calls(
    'scSidekick::CorrelateGene(obj, gene = "A", group.by = "g", not_an_arg = 1)')
  expect_match(msg, "not_an_arg")
  expect_null(scSidekick:::.sidekick_check_calls(
    'scSidekick::CorrelateGene(obj, gene = "A", group.by = "g", level = "sc")'))
})

test_that("rare question words outrank filler words in retrieval", {
  chunks <- list(
    a = list(label = "a", text = "plot genes look best way show easy"),
    b = list(label = "b", text = "plot genes look best way show easy"),
    c = list(label = "c", text = "plot genes look best way show easy"),
    target = list(label = "t", text = "Co-expression of two genes on one embedding"))
  got <- scSidekick:::.sidekick_retrieve("What's the best way to look for coexpression of two genes?", chunks)
  expect_equal(got[1], "target")                          # hyphen-normalized + rare word
})

# ---- Resume: reuse only when inputs and settings still match -----------------
test_that("the data signature changes when cells or group labels change", {
  skip_if_not_installed("Seurat")
  set.seed(1)
  m <- matrix(rpois(30 * 40, 3), 30, 40, dimnames = list(paste0("g", 1:30), paste0("c", 1:40)))
  o <- suppressWarnings(SeuratObject::CreateSeuratObject(m))
  o$grp <- rep(c("a", "b"), 20)
  s1 <- scSidekick:::.nk_data_signature(o, "grp")
  expect_true(scSidekick:::.nk_fingerprints_match(s1, scSidekick:::.nk_data_signature(o, "grp")))

  o2 <- o; o2$grp[1:5] <- "b"                                  # re-annotated labels
  expect_false(scSidekick:::.nk_fingerprints_match(s1, scSidekick:::.nk_data_signature(o2, "grp")))
  expect_false(scSidekick:::.nk_fingerprints_match(s1, scSidekick:::.nk_data_signature(o[, 1:30], "grp")))
})

test_that("a changed logfc_thresh or group labels do not resume an old GSEA run", {
  skip_if_not_installed("jsonlite")
  td <- tempfile("runs"); dir.create(td)
  fp <- function(logfc, grp_md5)
    list(group.by = "g", logfc_thresh = logfc, data = list(meta_md5 = list(g = grp_md5)))
  old <- file.path(td, "RunGSEA_20260101-000000"); dir.create(old)
  scSidekick:::.nk_write_run_fingerprint(old, fp(NULL, "aaa"))
  same <- scSidekick:::.nk_resolve_run_dir(td, "RunGSEA", resume = TRUE, current_params = fp(NULL, "aaa"))
  expect_true(same$resumed)
  diff_thr <- suppressMessages(scSidekick:::.nk_resolve_run_dir(td, "RunGSEA", resume = TRUE,
                                                               current_params = fp(0.25, "aaa")))
  expect_false(diff_thr$resumed)
  diff_lab <- suppressMessages(scSidekick:::.nk_resolve_run_dir(td, "RunGSEA", resume = TRUE,
                                                               current_params = fp(NULL, "bbb")))
  expect_false(diff_lab$resumed)
})

test_that("the loader reprocesses a cached sample when QC settings change", {
  skip_on_cran(); skip_if_not_installed("Seurat")
  td <- tempfile("tenx"); d <- file.path(td, "S1"); dir.create(d, recursive = TRUE)
  set.seed(1); ng <- 200; nc <- 120
  genes <- paste0("G", seq_len(ng)); bcs <- paste0("AAAC", seq_len(nc), "-1")
  mm <- tempfile(fileext = ".mtx")
  Matrix::writeMM(Matrix::Matrix(matrix(rpois(ng * nc, 2), ng, nc), sparse = TRUE), mm)
  x <- readBin(mm, "raw", file.size(mm))
  con <- gzfile(file.path(d, "matrix.mtx.gz"), "wb"); writeBin(x, con); close(con)
  con <- gzfile(file.path(d, "barcodes.tsv.gz"), "w"); writeLines(bcs, con); close(con)
  con <- gzfile(file.path(d, "features.tsv.gz"), "w")
  writeLines(paste(genes, genes, "Gene Expression", sep = "\t"), con); close(con)

  run <- function(min_features, resume)
    capture.output(suppressWarnings(LoadSamplesRNA(
      sample_ids = "S1", data_paths = d, input_type = "10x_dir", output_dir = file.path(td, "qc"),
      min.features = min_features, run_doublet = FALSE, run_miqc = FALSE,
      save_individual = TRUE, individual_dir = file.path(td, "ind"), resume = resume)),
      type = "message")

  run(5L, FALSE)                                    # builds the cache + fingerprint
  expect_true(any(grepl("matches the current inputs", run(5L, TRUE))))
  msgs <- run(10L, TRUE)                             # a QC setting changed
  expect_true(any(grepl("different inputs or QC settings", msgs)))
  expect_true(any(grepl("min.features", msgs)))
})

# ---- Registered defaults: group.by / split.by / donor.by / output_dir --------
.demo_obj <- function() {
  skip_if_not_installed("Seurat")
  set.seed(3)
  m <- matrix(rpois(30 * 60, 3), 30, 60, dimnames = list(paste0("g", 1:30), paste0("c", 1:60)))
  o <- suppressWarnings(SeuratObject::CreateSeuratObject(m))
  o$ct <- rep(c("a", "b", "c"), 20); o$cond <- rep(c("x", "y"), 30)
  o
}

test_that("group.by falls back to the PrepObject default, and errors clearly without one", {
  o <- .demo_obj()
  expect_error(scSidekick:::.nk_require_group_by(o, NULL, "PlotThing"), "none is registered")
  expect_equal(scSidekick:::.nk_require_group_by(o, "cond", "PlotThing"), "cond")   # explicit wins
  o@misc$nk_settings <- list(group.by = "ct", split.by = "cond")
  expect_message(g <- scSidekick:::.nk_require_group_by(o, NULL, "PlotThing"), "registered by PrepObject")
  expect_equal(g, "ct")
  expect_equal(scSidekick:::.nk_require_group_by(o, "cond", "PlotThing"), "cond")   # still explicit
  o@misc$nk_settings$group.by <- "not_a_column"
  expect_error(scSidekick:::.nk_require_group_by(o, NULL, "PlotThing"), "not a column")
})

test_that("functions that used to require group.by / split.by now use the registered ones", {
  for (fn in c("PlotComposition", "PlotPieUMAP", "PlotTrendLabeled", "GroupHeatmap", "CorrelateGene"))
    expect_null(formals(get(fn, asNamespace("scSidekick")))$group.by, info = fn)
  for (fn in c("PlotComposition", "PlotPieUMAP", "PlotTrendLabeled"))
    expect_null(formals(get(fn, asNamespace("scSidekick")))$split.by, info = fn)
})

test_that("PlotComposition saves to the registered output_dir only when it was not passed", {
  skip_if_not_installed("Seurat")
  o <- .demo_obj(); out <- tempfile("figs"); dir.create(out)
  o@misc$nk_settings <- list(group.by = "ct", split.by = "cond", output_dir = out,
                             object_name = "t", autosave_plots = TRUE)
  suppressMessages(suppressWarnings(PlotComposition(o)))
  expect_gt(length(list.files(out, "\\.pdf$")), 0L)
  unlink(list.files(out, full.names = TRUE))
  suppressMessages(suppressWarnings(PlotComposition(o, output_dir = NULL)))   # explicit: show only
  expect_length(list.files(out, "\\.pdf$"), 0L)
})

# ---- autosave argument, and optional arguments are never forced -------------
.prepped <- function(autosave_plots) {
  skip_if_not_installed("Seurat")
  set.seed(3)
  m <- matrix(rpois(30 * 90, 3), 30, 90, dimnames = list(paste0("g", 1:30), paste0("c", 1:90)))
  o <- suppressWarnings(SeuratObject::CreateSeuratObject(m)); o$ct <- rep(c("a","b","c"), 30); o$cond <- rep(c("x","y"), 45)
  o <- suppressMessages(suppressWarnings(Seurat::NormalizeData(o))); o <- suppressMessages(suppressWarnings(Seurat::FindVariableFeatures(o)))
  o <- suppressMessages(suppressWarnings(Seurat::ScaleData(o))); o <- suppressMessages(suppressWarnings(Seurat::RunPCA(o, npcs = 5)))
  o <- suppressMessages(suppressWarnings(Seurat::RunUMAP(o, dims = 1:3)))
  out <- tempfile("figs"); dir.create(out)
  o <- suppressMessages(PrepObject(o, variables = c("ct", "cond"), group.by = "ct", split.by = "cond",
                                   output_dir = out, object_name = "t", AutoSavePlots = autosave_plots))
  list(o = o, out = out)
}
.n_pdf <- function(d) length(list.files(d, "\\.pdf$"))

test_that("autosave overrides the object's AutoSavePlots per call", {
  x <- .prepped(FALSE)
  suppressMessages(suppressWarnings(PlotDimPlots(x$o)))
  expect_equal(.n_pdf(x$out), 0L)                                    # object says off
  suppressMessages(suppressWarnings(PlotDimPlots(x$o, autosave = TRUE)))
  expect_equal(.n_pdf(x$out), 1L)                                    # this call says on
  y <- .prepped(TRUE)
  suppressMessages(suppressWarnings(PlotDimPlots(y$o, autosave = FALSE)))
  expect_equal(.n_pdf(y$out), 0L)                                    # this call says off
  suppressMessages(suppressWarnings(PlotDimPlots(y$o)))
  expect_equal(.n_pdf(y$out), 1L)
  # explicit output_dir = NULL still means show only, even with autosave = TRUE
  suppressMessages(suppressWarnings(PlotDimPlots(y$o, output_dir = NULL, autosave = TRUE)))
  expect_equal(.n_pdf(y$out), 1L)
})

test_that("an explicit output_dir is used even when AutoSavePlots is off", {
  x <- .prepped(FALSE); other <- tempfile("explicit"); dir.create(other)
  suppressMessages(suppressWarnings(PlotDimPlots(x$o, output_dir = other)))
  expect_equal(.n_pdf(other), 1L); expect_equal(.n_pdf(x$out), 0L)
  skip_if_not_installed("patchwork")
  o2 <- x$o; o2$score <- seq_len(ncol(o2))
  suppressMessages(suppressWarnings(PlotTrendLabeled(o2, group.by = "ct", split.by = "cond",
                                                     stat.by = "score", output_dir = other)))
  expect_gt(.n_pdf(other), 1L)                                       # PlotTrendLabeled honored it
})

test_that("an explicit split.by = NULL means no split (not the registered default)", {
  x <- .prepped(FALSE)
  p_default <- suppressMessages(suppressWarnings(PlotDimPlots(x$o)))
  p_none    <- suppressMessages(suppressWarnings(PlotDimPlots(x$o, split.by = NULL)))
  expect_match(attr(p_default, "legend_text"), "split by cond")
  expect_false(grepl("split by", attr(p_none, "legend_text")))
})

test_that("autosave = TRUE without a registered folder warns instead of silently not saving", {
  skip_if_not_installed("Seurat")
  o <- suppressWarnings(SeuratObject::CreateSeuratObject(matrix(1, 3, 3, dimnames = list(letters[1:3], LETTERS[1:3]))))
  expect_warning(scSidekick:::.nk_autosave(o, TRUE), "no output folder is registered")
})

# ---- GroupHeatmap: add_bg removes the cell background ------------------------
test_that("GroupHeatmap add_bg = FALSE draws a different figure from TRUE", {
  skip_if_not_installed("ComplexHeatmap"); skip_if_not_installed("Seurat"); skip_if_not_installed("circlize")
  set.seed(1)
  m <- matrix(rpois(20 * 90, 1), 20, 90, dimnames = list(paste0("g", 1:20), paste0("c", 1:90)))
  m[1:3, 1:30] <- m[1:3, 1:30] + 6L
  o <- suppressWarnings(SeuratObject::CreateSeuratObject(m)); o$ct <- rep(c("a", "b", "c"), each = 30)
  o <- suppressMessages(suppressWarnings(Seurat::NormalizeData(o)))
  d <- tempfile("gh"); dir.create(d)
  run <- function(bg, nm) suppressMessages(suppressWarnings(GroupHeatmap(
    o, group.by = "ct", features = c("g1", "g2", "g3", "g10"), add_bg = bg,
    output_dir = d, file_name = nm)))
  run(TRUE, "with_bg"); run(FALSE, "no_bg")
  f <- file.path(d, c("with_bg.pdf", "no_bg.pdf"))
  expect_true(all(file.exists(f)))
  expect_false(identical(unname(tools::md5sum(f[1])), unname(tools::md5sum(f[2]))))
  # without dots there is nothing to draw, so the background is kept (with a note)
  expect_message(suppressWarnings(GroupHeatmap(o, group.by = "ct", features = c("g1", "g2"),
    add_dot = FALSE, add_bg = FALSE, output_dir = d, file_name = "nodot")), "keeping the cell background")
})

# ---- PlotQCMetrics detects registered settings ------------------------------
test_that("PlotQCMetrics uses registered output_dir/object_name and errors only when none exists", {
  skip_if_not_installed("Seurat"); skip_if_not_installed("patchwork")
  set.seed(2)
  m <- matrix(rpois(60 * 120, 2), 60, 120, dimnames = list(c("MT-A", paste0("g", 2:60)), paste0("c", 1:120)))
  o <- suppressWarnings(SeuratObject::CreateSeuratObject(m))
  o$Sample <- rep(c("S1", "S2"), 60)
  # nothing registered -> clear error
  expect_error(PlotQCMetrics(o), "none is registered")
  out <- tempfile("qc"); dir.create(out)
  o2 <- suppressMessages(PrepObject(o, variables = "Sample", output_dir = out, object_name = "demo"))
  expect_message(suppressWarnings(PlotQCMetrics(o2)), "registered")
  expect_gt(length(list.files(out, "demo")), 0L)                       # object_name used in file names
  # explicit output_dir wins; autosave = FALSE refuses the registered one
  other <- tempfile("qc2")
  suppressMessages(suppressWarnings(PlotQCMetrics(o2, output_dir = other)))
  expect_gt(length(list.files(other)), 0L)
  expect_error(PlotQCMetrics(o2, autosave = FALSE), "autosave is off")
  # missing default sample column falls back to the registered donor.by
  o3 <- o2; o3$Sample <- NULL; o3$donor <- rep(c("D1", "D2"), 60)
  o3 <- suppressMessages(PrepObject(o3, variables = "donor", donor.by = "donor"))
  expect_message(suppressWarnings(PlotQCMetrics(o3)), "donor.by")
})

# ---- Errors tell the user how to fix the problem -----------------------------
test_that("a missing registered setting says exactly what to type, with the user's object name", {
  skip_if_not_installed("Seurat")
  set.seed(1)
  m <- matrix(rpois(30 * 60, 3), 30, 60, dimnames = list(paste0("g", 1:30), paste0("c", 1:60)))
  my_srt <- suppressWarnings(SeuratObject::CreateSeuratObject(m))
  my_srt$celltype <- rep(c("a", "b", "c"), 20); my_srt$cond <- rep(c("x", "y"), 30)

  msg <- tryCatch(PlotComposition(my_srt), error = function(e) conditionMessage(e))
  expect_match(msg, "no `split.by` was given and none is registered on `my_srt`", fixed = TRUE)
  expect_match(msg, 'PlotComposition(my_srt, split.by = "<column>")', fixed = TRUE)
  expect_match(msg, 'my_srt <- PrepObject(my_srt, variables = "<column>", split.by = "<column>")', fixed = TRUE)
  expect_match(msg, "celltype")                                    # lists usable columns

  q <- tryCatch(PlotQCMetrics(my_srt, sample_col = "celltype"), error = function(e) conditionMessage(e))
  expect_match(q, 'PlotQCMetrics(my_srt, output_dir = "<folder>")', fixed = TRUE)
  expect_match(q, "PrepObject(my_srt", fixed = TRUE)

  # autosave off while a folder exists: the message says why the folder was not used
  my_srt <- suppressMessages(PrepObject(my_srt, variables = "celltype", output_dir = tempdir(),
                                        AutoSavePlots = FALSE))
  q2 <- tryCatch(PlotQCMetrics(my_srt, sample_col = "celltype"), error = function(e) conditionMessage(e))
  expect_match(q2, "autosave is off")
})

test_that("a misspelled column suggests the closest real ones", {
  skip_if_not_installed("Seurat")
  m <- matrix(rpois(30 * 60, 3), 30, 60, dimnames = list(paste0("g", 1:30), paste0("c", 1:60)))
  s2 <- suppressWarnings(SeuratObject::CreateSeuratObject(m)); s2$celltype <- rep(c("a", "b", "c"), 20)
  msg <- tryCatch(CorrelateGene(s2, gene = "g1", group.by = "cell_type"), error = function(e) conditionMessage(e))
  expect_match(msg, "'cell_type' (group.by) is not a column of the metadata", fixed = TRUE)
  expect_match(msg, "Did you mean: 'celltype'", fixed = TRUE)
})

test_that("every metadata-column check names each missing column and suggests the closest", {
  skip_if_not_installed("Seurat"); skip_if_not_installed("patchwork")
  set.seed(1)
  m <- matrix(rpois(30 * 60, 3), 30, 60, dimnames = list(paste0("g", 1:30), paste0("c", 1:60)))
  o <- suppressWarnings(SeuratObject::CreateSeuratObject(m)); o$MicrogliaType2 <- rep(c("a", "b", "c"), 20)
  o[["umap"]] <- SeuratObject::CreateDimReducObject(
    matrix(rnorm(120), 60, 2, dimnames = list(colnames(o), c("UMAP_1", "UMAP_2"))), key = "UMAP_", assay = "RNA")
  msg <- tryCatch(PlotDimPlots(o, group.by = "MicrogliaTypes", split.by = "zzz", output_dir = NULL),
                  error = function(e) conditionMessage(e))
  expect_match(msg, "'MicrogliaTypes' (group.by)", fixed = TRUE)
  expect_match(msg, "Did you mean: 'MicrogliaType2'", fixed = TRUE)
  expect_match(msg, "'zzz' (split.by)", fixed = TRUE)               # both reported at once
  df <- data.frame(a = 1:3, b = 4:6)
  expect_error(scSidekick:::.nk_check_columns(c(x.by = "aa"), df), "Did you mean: 'a'")
  expect_silent(scSidekick:::.nk_check_columns(c(x.by = "a", y.by = NULL), df))
})

test_that("PDF embedding works in a UTF-8 session (binary header bytes no longer break it)", {
  skip_if_not_installed("pdftools")
  old <- Sys.getlocale("LC_CTYPE"); on.exit(Sys.setlocale("LC_CTYPE", old), add = TRUE)
  ok <- suppressWarnings(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"))
  skip_if(identical(ok, ""), "no UTF-8 locale available")
  f <- tempfile(fileext = ".pdf"); grDevices::pdf(f); graphics::plot(1); grDevices::dev.off()
  expect_no_warning(res <- scSidekick:::.nk_pdf_embed(f, subject = "s", legend = "caf\u00e9 legend"))
  expect_true(res)
  expect_equal(pdftools::pdf_info(f)$keys$scSidekickLegend, "caf\u00e9 legend")
})

test_that("auto legend layout wraps long legends instead of one tall column", {
  expect_lte(scSidekick:::.nk_auto_legend_rows(19, 2.8, "bottom", 4), 10L)        # 1-panel figure, long labels
  expect_gte(scSidekick:::.nk_auto_legend_rows(19, 2.8, "bottom", 4), 2L)
  expect_equal(scSidekick:::.nk_vertical_ncol(5), 1L)
  expect_equal(scSidekick:::.nk_vertical_ncol(25), 3L)
  d <- scSidekick:::.cat_legend_dims(25, rep("a long label here", 25), "vertical", "auto")
  expect_lt(d[["h"]], 6)
})

test_that("min.cutoff = 'auto' keeps 0 for expression and shows the full range for signed scores", {
  pick <- scSidekick:::.nk_pick_cutoff
  expect_equal(pick("auto", "g", 1, 1, c(0, 1, 2), "min")$value, 0)
  r <- pick("auto", "g", 1, 1, c(-1.234, 0, 2), "min")
  expect_equal(r$value, -1.24); expect_true(r$auto_signed)
  expect_equal(pick(0, "g", 1, 1, c(-1, 0, 2), "min")$value, 0)               # an explicit limit is kept
  expect_equal(pick("auto", "g", 1, 1, c(-1, 0, 2), "max")$value, 2)
})

test_that("dot plots accept numeric metadata columns as features", {
  skip_if_not_installed("Seurat")
  set.seed(1); N <- 200
  m <- matrix(rpois(5 * N, 3), 5, N, dimnames = list(paste0("G", 1:5), paste0("c", 1:N)))
  o <- suppressWarnings(SeuratObject::CreateSeuratObject(m)); o <- Seurat::NormalizeData(o, verbose = FALSE)
  o$ct <- sample(c("A", "B", "C"), N, TRUE); o$WP_FERROPTOSIS <- rnorm(N)
  expect_message(p <- suppressWarnings(FastDotPlot(o, features = c("G1", "WP_FERROPTOSIS"), group.by = "ct", output_dir = NULL)),
                 "numeric metadata column")
  expect_s3_class(p, "ggplot")
  expect_match(tryCatch(FastDotPlot(o, features = "nope", group.by = "ct", output_dir = NULL), error = conditionMessage),
               "numeric metadata column")
})

test_that("CellChat heatmaps are padded to the same cell types, with colors matched by name", {
  skip_if_not_installed("ComplexHeatmap")
  methods::setClass("FakeCC", slots = c(net = "list", netP = "list"))
  mk <- function(cells, pws) {
    n <- length(cells)
    pr <- array(runif(n * n * length(pws)), c(n, n, length(pws)), dimnames = list(cells, cells, pws))
    methods::new("FakeCC", net = list(prob = pr[, , 1, drop = FALSE]), netP = list(prob = pr))
  }
  a <- mk(c("A", "B", "C", "D"), c("P1", "P2")); b <- mk(c("A", "B", "D"), "P1")
  all_cells <- c("A", "B", "C", "D")
  pb <- scSidekick:::.cc_pad_netP(b, all_cells)
  expect_equal(dim(pb@netP$prob), c(4L, 4L, 1L))
  expect_true(all(pb@netP$prob["C", , ] == 0))                              # the missing cell type is blank
  cols <- c(A = "red", B = "blue", C = "green", D = "orange")
  hts <- lapply(list(a, b), function(o) suppressWarnings(
    scSidekick:::.cc_heatmap(scSidekick:::.cc_pad_netP(o, all_cells), signaling = "P2",
                             color.use = cols[rownames(o@net$prob)])))   # P2 absent in b; fewer colors than cells
  grDevices::pdf(NULL); on.exit(grDevices::dev.off(), add = TRUE)
  expect_no_error(suppressWarnings(ComplexHeatmap::draw(Reduce(`+`, hts))))
})

test_that("PlotRose and PlotAlluvial legend keys are fully opaque", {
  skip_if_not_installed("ggplot2")
  set.seed(1)
  d <- data.frame(ct = sample(c("a", "b", "c"), 200, TRUE), grp = sample(c("x", "y"), 200, TRUE))
  p <- suppressWarnings(suppressMessages(PlotRose(d, stat.by = "grp", group.by = "ct", output_dir = NULL)))
  g <- p$scales$get_scales("fill")$guide
  expect_equal(g$params$override.aes$alpha, 1)
})

# ---- PlotDimPlots point opacity ----------------------------------------------
.point_alphas <- function(p) {
  found <- numeric(0)
  walk <- function(x) {
    if (inherits(x, "ggplot")) {
      for (l in x$layers) if (inherits(l$geom, "GeomPoint")) found <<- c(found, l$aes_params$alpha %||% NA_real_)
      if (!is.null(x$patches)) for (q in x$patches$plots) walk(q)
    }
    if (is.list(x) && !inherits(x, "ggplot")) for (q in x) walk(q)
  }
  walk(p); found
}
test_that("PlotDimPlots draws opaque cells by default and honors point.alpha", {
  skip_if_not_installed("Seurat"); skip_if_not_installed("patchwork")
  set.seed(3)
  m <- matrix(rpois(30 * 90, 3), 30, 90, dimnames = list(paste0("g", 1:30), paste0("c", 1:90)))
  o <- suppressWarnings(SeuratObject::CreateSeuratObject(m)); o$ct <- rep(c("a", "b", "c"), 30)
  o <- suppressMessages(suppressWarnings(Seurat::NormalizeData(o))); o <- suppressMessages(suppressWarnings(Seurat::FindVariableFeatures(o)))
  o <- suppressMessages(suppressWarnings(Seurat::ScaleData(o))); o <- suppressMessages(suppressWarnings(Seurat::RunPCA(o, npcs = 5)))
  o <- suppressMessages(suppressWarnings(Seurat::RunUMAP(o, dims = 1:3)))
  a1 <- .point_alphas(suppressMessages(suppressWarnings(PlotDimPlots(o, group.by = "ct", output_dir = NULL))))
  expect_true(length(a1) > 0 && all(a1 == 1))
  a2 <- .point_alphas(suppressMessages(suppressWarnings(PlotDimPlots(o, group.by = "ct", output_dir = NULL, point.alpha = 0.7))))
  expect_true(length(a2) > 0 && all(a2 == 0.7))
  # drawing order is reproducible and does not disturb the user's RNG
  set.seed(99); r1 <- runif(1); set.seed(99)
  invisible(suppressMessages(suppressWarnings(PlotDimPlots(o, group.by = "ct", output_dir = NULL))))
  expect_equal(runif(1), r1)
})

# ---- vector_merge is opt-in and disclosed -------------------------------------
test_that("vector_merge is off by default and the legend discloses it when on", {
  skip_if_not_installed("Seurat"); skip_if_not_installed("patchwork")
  expect_false(isTRUE(formals(PlotDimPlots)$vector_merge) || identical(formals(PlotDimPlots)$vector_merge, "auto"))
  set.seed(3)
  m <- matrix(rpois(30 * 90, 3), 30, 90, dimnames = list(paste0("g", 1:30), paste0("c", 1:90)))
  o <- suppressWarnings(SeuratObject::CreateSeuratObject(m)); o$ct <- rep(c("a", "b", "c"), 30)
  o <- suppressMessages(suppressWarnings(Seurat::NormalizeData(o))); o <- suppressMessages(suppressWarnings(Seurat::FindVariableFeatures(o)))
  o <- suppressMessages(suppressWarnings(Seurat::ScaleData(o))); o <- suppressMessages(suppressWarnings(Seurat::RunPCA(o, npcs = 5)))
  o <- suppressMessages(suppressWarnings(Seurat::RunUMAP(o, dims = 1:3)))
  off <- suppressMessages(suppressWarnings(PlotDimPlots(o, group.by = "ct", output_dir = NULL)))
  expect_false(grepl("NOTE ON DRAWING", attr(off, "legend_text")))
  # many cells but no request: still individual cells (never automatic)
  auto_off <- suppressMessages(suppressWarnings(PlotDimPlots(o, group.by = "ct", output_dir = NULL, vector_merge_threshold = 10L)))
  expect_false(grepl("NOTE ON DRAWING", attr(auto_off, "legend_text")))
  on <- suppressMessages(suppressWarnings(PlotDimPlots(o, group.by = "ct", output_dir = NULL, vector_merge = TRUE)))
  expect_match(attr(on, "legend_text"), "NOTE ON DRAWING")
  expect_match(attr(on, "legend_text"), "more separated than the data are")
})

# ---- cull.hidden: disclosed, guarded, and recorded in the PDF ----------------
.big_umap <- function(n = 6000, buried = FALSE) {
  skip_if_not_installed("Seurat")
  set.seed(1)
  if (buried) {   # a small group sitting exactly under a huge one
    cl <- c(rep("big", 40000), rep("small", 200))
    emb <- rbind(cbind(rnorm(40000, 0, .15), rnorm(40000, 0, .15)), cbind(rnorm(200, 0, .005), rnorm(200, 0, .005)))
  } else {
    cl <- sample(c("a", "b", "c"), n, TRUE)
    emb <- cbind(rnorm(n, 0, 1), rnorm(n, 0, 1))
  }
  N <- length(cl); colnames(emb) <- c("UMAP_1", "UMAP_2"); rownames(emb) <- paste0("c", seq_len(N))
  o <- suppressWarnings(SeuratObject::CreateSeuratObject(matrix(1L, 2, N, dimnames = list(c("a", "b"), rownames(emb)))))
  o[["umap"]] <- SeuratObject::CreateDimReducObject(emb, key = "UMAP_", assay = "RNA"); o$cl <- factor(cl)
  o
}
.quiet <- function(x) suppressMessages(suppressWarnings(x))

test_that("cull.hidden is off by default, counts what it omits, and is ignored for transparent cells", {
  skip_if_not_installed("patchwork")
  o <- .big_umap()
  expect_false(isTRUE(formals(PlotDimPlots)$cull.hidden))
  p0 <- .quiet(PlotDimPlots(o, group.by = "cl", output_dir = NULL, pt.size = 1))
  expect_null(attr(p0, "nk_simplified"))
  p1 <- .quiet(PlotDimPlots(o, group.by = "cl", output_dir = NULL, pt.size = 1, cull.hidden = TRUE))
  s <- attr(p1, "nk_simplified")
  expect_false(is.null(s))
  expect_match(attr(p1, "legend_text"), "NOTE ON DRAWING \\(hidden-cell removal\\)")
  expect_match(attr(p1, "legend_text"), "Drawn/total per group: a ")
  expect_match(attr(p1, "legend_text"), "does NOT contain the omitted")
  # fewer cells drawn than exist
  m <- regmatches(s$legend, regexpr("so ([0-9,]+) of ([0-9,]+) cells", s$legend))
  nums <- as.numeric(gsub(",", "", regmatches(m, gregexpr("[0-9,]+", m))[[1]]))
  expect_lt(nums[1], nums[2]); expect_equal(nums[2], ncol(o))
  # transparent cells: ignored, nothing simplified
  p2 <- .quiet(PlotDimPlots(o, group.by = "cl", output_dir = NULL, pt.size = 1, cull.hidden = TRUE, point.alpha = 0.7))
  expect_null(attr(p2, "nk_simplified"))
})

test_that("cull.hidden with vector_merge keeps the cell painted on top and does not contradict itself", {
  skip_if_not_installed("Seurat"); skip_if_not_installed("patchwork")
  # one "a" and one "b" cell at each of 200 positions; "b" is painted later
  xy <- cbind(rep(1:20, each = 10), rep(1:10, 20))
  emb <- rbind(xy, xy); n <- nrow(xy)
  colnames(emb) <- c("UMAP_1", "UMAP_2"); rownames(emb) <- paste0("c", seq_len(2 * n))
  o <- suppressWarnings(SeuratObject::CreateSeuratObject(matrix(1L, 2, 2 * n, dimnames = list(c("a", "b"), rownames(emb)))))
  o[["umap"]] <- SeuratObject::CreateDimReducObject(emb, key = "UMAP_", assay = "RNA")
  o$cl <- factor(rep(c("a", "b"), each = n))
  txt <- function(...) attr(.quiet(PlotDimPlots(o, group.by = "cl", output_dir = NULL, pt.size = 1,
                                                cull.hidden = TRUE, vector_merge = TRUE, ...)), "legend_text")
  both <- txt()
  expect_match(both, "a 0/200 (0%); b 200/200 (100%)", fixed = TRUE)
  expect_false(grepl("random order", both))
  expect_false(grepl("are present in the file", both))
  expect_match(both, "does NOT contain the others")
  expect_match(both, "later groups on top")
  expect_equal(lengths(regmatches(both, gregexpr("NOTE ON DRAWING", both))), 1L)       # one combined note
  expect_match(txt(draw.order = "a"), "a 200/200 (100%); b 0/200 (0%)", fixed = TRUE)   # "a" on top
  expect_match(both, "shown below the panels|shown to the right of the panels")
})

test_that("the footnote is on by default, outside the plot, and can be turned off; the legend text stays", {
  skip_if_not_installed("patchwork")
  o <- .big_umap()
  h <- function(...) attr(.quiet(PlotDimPlots(o, group.by = "cl", output_dir = NULL, pt.size = 1, ...)), "nk_pdf_dims")[2]
  expect_gt(h(cull.hidden = TRUE), h())                                   # extra room for the footnote
  expect_equal(h(cull.hidden = TRUE, drawing.footnote = FALSE), h())      # footnote off: no extra room
  p <- .quiet(PlotDimPlots(o, group.by = "cl", output_dir = NULL, pt.size = 1, cull.hidden = TRUE, drawing.footnote = FALSE))
  expect_match(attr(p, "legend_text"), "NOTE ON DRAWING")                 # legend always keeps it
})

test_that("a group that is mostly hidden under another triggers a warning", {
  o <- .big_umap(buried = TRUE)
  expect_warning(suppressMessages(PlotDimPlots(o, group.by = "cl", output_dir = NULL, pt.size = 1, cull.hidden = TRUE)),
                 "much less of small is drawn")
})

test_that("PDF embedding round-trips, matches the .legend file, and follows embed.legend", {
  skip_if_not_installed("pdftools"); skip_if_not_installed("patchwork")
  o <- .big_umap(); d <- tempfile("emb"); dir.create(d)
  run <- function(nm, ...) .quiet(PlotDimPlots(o, group.by = "cl", output_dir = d, file_name = nm, pt.size = 1, ...))
  run("plain"); run("simp", cull.hidden = TRUE); run("forced", embed.legend = TRUE); run("never", cull.hidden = TRUE, embed.legend = FALSE)
  key <- function(nm) pdftools::pdf_info(file.path(d, paste0(nm, ".pdf")))$keys
  expect_equal(key("plain")$scSidekickLegend, paste(readLines(file.path(d, "plain.legend")), collapse = "\n"))  # default: embedded
  expect_equal(key("simp")$scSidekickLegend, paste(readLines(file.path(d, "simp.legend")), collapse = "\n"))
  expect_match(key("simp")$Subject, "Simplified drawing")
  expect_false(is.null(key("forced")$scSidekickLegend))                   # TRUE: always
  run("auto_plain", embed.legend = "auto")
  expect_null(key("auto_plain")$scSidekickLegend)                         # "auto": only when simplified
  expect_null(key("never")$scSidekickLegend)                              # FALSE: never
  expect_gte(pdftools::pdf_info(file.path(d, "simp.pdf"))$pages, 1L)
})

test_that("the legend is embedded in PDFs larger than a million bytes", {
  skip_if_not_installed("pdftools")
  f <- tempfile(fileext = ".pdf")
  set.seed(1); grDevices::pdf(f, compress = FALSE); graphics::plot(stats::runif(40000), stats::runif(40000)); grDevices::dev.off()
  expect_gt(file.size(f), 1e6)
  expect_true(scSidekick:::.nk_pdf_embed(f, subject = "x", legend = "a long figure legend"))
  expect_equal(pdftools::pdf_info(f)$keys$scSidekickLegend, "a long figure legend")
})

test_that("embedding leaves a file it cannot process exactly as it was", {
  f <- tempfile(fileext = ".pdf"); writeLines("this is not a pdf", f)
  before <- tools::md5sum(f)
  expect_false(scSidekick:::.nk_pdf_embed(f, subject = "x", legend = "y"))
  expect_equal(unname(tools::md5sum(f)), unname(before))
  expect_false(scSidekick:::.nk_pdf_embed(tempfile(), subject = "x"))     # missing file
  expect_error(scSidekick:::.nk_embed_wanted("sometimes", TRUE), "must be")
})


test_that("every plotting function embeds its legend by default; PrepObject and the option switch it off", {
  skip_if_not_installed("pdftools"); skip_if_not_installed("Seurat")
  set.seed(1); N <- 200
  m <- matrix(rpois(5 * N, 3), 5, N, dimnames = list(paste0("G", 1:5), paste0("c", 1:N)))
  o <- suppressWarnings(SeuratObject::CreateSeuratObject(m)); o <- Seurat::NormalizeData(o, verbose = FALSE)
  o$ct <- sample(c("A", "B", "C"), N, TRUE)
  run <- function(obj, nm) {
    d <- tempfile("hk"); dir.create(d)
    suppressMessages(suppressWarnings(FastDotPlot(obj, features = c("G1", "G2"), group.by = "ct",
                                                  output_dir = d, file_name = nm)))
    pdftools::pdf_info(file.path(d, paste0(nm, ".pdf")))$keys
  }
  k <- run(o, "a")
  expect_true(nzchar(k$scSidekickLegend)); expect_match(k$Creator, "scSidekick .* FastDotPlot")
  o2 <- suppressMessages(PrepObject(o, variables = "ct", embed.legend = FALSE))
  expect_null(run(o2, "b")$scSidekickLegend)                              # registered on the object
  old <- options(scSidekick.embed.legend = FALSE); on.exit(options(old), add = TRUE)
  expect_null(run(o, "c")$scSidekickLegend)                               # session option
  o3 <- suppressMessages(PrepObject(o, variables = "ct", embed.legend = TRUE))
  expect_true(nzchar(run(o3, "d")$scSidekickLegend))                      # the object beats the option
  expect_error(PrepObject(o, variables = "ct", embed.legend = "maybe"), "embed.legend")
})

test_that("an incomplete PDF (device still open) is never touched", {
  f <- tempfile(fileext = ".pdf"); grDevices::pdf(f); graphics::plot(1)
  before <- readBin(f, "raw", file.size(f))
  ok <- scSidekick:::.nk_pdf_embed(f, subject = "x", legend = "y")
  grDevices::dev.off()
  expect_false(ok)
  expect_gte(pdftools::pdf_info(f)$pages, 1L)                             # the finished file is intact
})

test_that("draw.order sets which group is on top, validates, and is stated in the legend", {
  skip_if_not_installed("patchwork")
  o <- .big_umap(buried = TRUE)                    # "small" (200) sits under "big" (40,000)
  first_data <- function(p) { out <- NULL; walk <- function(x) {
    if (inherits(x, "ggplot")) { if (is.null(out) && "Dim1" %in% names(x$data)) out <<- x$data
      if (!is.null(x$patches)) for (q in x$patches$plots) walk(q) }
    else if (is.list(x)) for (q in x) walk(q) }; walk(p); out }
  last_group <- function(p) as.character(tail(first_data(p)$Group, 1))
  rnd <- .quiet(PlotDimPlots(o, group.by = "cl", output_dir = NULL, pt.size = 1))
  expect_null(attr(rnd, "nk_draw"))                                          # default unchanged
  sz  <- .quiet(PlotDimPlots(o, group.by = "cl", output_dir = NULL, pt.size = 1, draw.order = "size"))
  expect_equal(last_group(sz), "small")                                      # smallest drawn last
  expect_equal(tail(as.character(first_data(sz)$Group), 200), rep("small", 200))
  big_top <- .quiet(PlotDimPlots(o, group.by = "cl", output_dir = NULL, pt.size = 1, draw.order = "big"))
  expect_equal(last_group(big_top), "big")                                   # a vector puts those groups on top
  expect_match(attr(big_top, "legend_text"), "drawn in a set order .*groups drawn last, with the last on top: big")
  expect_false(grepl("set order", attr(rnd, "legend_text")))
  mg <- .quiet(PlotDimPlots(o, group.by = "cl", output_dir = NULL, pt.size = 1, draw.order = "size", vector_merge = TRUE))
  expect_equal(levels(first_data(mg)$Group), c("big", "small"))              # merged groups painted big then small
  expect_match(attr(mg, "legend_text"), "merged vector shape.*set order")
  expect_error(PlotDimPlots(o, group.by = "cl", output_dir = NULL, draw.order = "bigg"), "not a level")
})

test_that("the harmless patchwork theme warning is muted without hiding other warnings", {
  expect_no_warning(scSidekick:::.nk_mute_theme_warning(warning("annotation$theme is not a valid theme.")))
  expect_warning(scSidekick:::.nk_mute_theme_warning(warning("something else")), "something else")
})

# ---- The session log records failed commands too ---------------------------
test_that("the session log records failed commands, and the summarizer lists them", {
  skip_on_cran()
  src <- testthat::test_path("..", "..", "R", "session_logger.R")
  skip_if_not(file.exists(src), "package source not available (installed-package check)")
  td <- tempfile("lg"); dir.create(td)
  script <- file.path(td, "in.R")
  writeLines(c(
    sprintf("source('%s')", src),
    sprintf("start_session_logger(log_root = '%s', quiet = TRUE)", td),
    "x <- 42L",
    "set.seed(123)",
    "stop('boom')",
    "nonexistent_fn(1)",
    "f <- function(z) g(z); g <- function(z) stop('deep')",
    "f(1)",
    "r <- tryCatch(stop('handled'), error = function(e) 'ok')",  # handled: not a failure
    "y <- x + 1"), script)
  rbin <- file.path(R.home("bin"), "R")
  suppressWarnings(system2(rbin, c("--no-save", "--no-restore", "--vanilla", "--interactive", "-q"),
                           stdin = script, stdout = FALSE, stderr = FALSE))
  lg <- list.files(td, "_session\\.log$", full.names = TRUE)
  expect_length(lg, 1L)
  lines <- readLines(lg)
  err <- grep("^CMD\t.*\tERR\t", lines, value = TRUE)
  expect_equal(length(err), 3L)                       # stop(), nonexistent_fn(), f(1)
  expect_true(any(grepl("stop\\('boom'\\)|stop\\(\"boom\"\\)", err)))
  expect_true(any(grepl("nonexistent_fn\\(1\\)", err)))
  expect_true(any(grepl("\tf\\(1\\)$", err)))         # the top-level call, not the inner stop()
  expect_true(any(grepl("^ERROR_MSG\t.*could not find function", lines)))
  expect_true(any(grepl("\tOK\t.*\tx <- 42L$", lines)))                  # successes still logged
  expect_true(any(grepl("\tOK\t.*tryCatch\\(stop\\(.handled.\\)", lines)))  # handled error is OK

  # the reconstructed script names the failures instead of replaying them
  res <- suppressMessages(summarize_r_session(log_file = lg, output_dir = td, open = FALSE))
  rs <- readLines(res$r)
  expect_true(any(grepl("^x <- 42L", rs)))
  expect_false(any(grepl("^nonexistent_fn", rs)))
  expect_true(any(grepl("^# \\[not replayed - errored in the original session\\].*nonexistent_fn", rs)))
  expect_true(any(grepl("3 command\\(s\\) that errored", rs)))
})

# ---- Legends do not depend on which graphics device happens to be open -----
test_that("legends are built on a PDF device and the user's device is left as it was", {
  skip_if_not_installed("ggpubr")
  df <- data.frame(x = 1:4, y = 1:4, g = c("alpha", "beta", "gamma", "a much longer label"))
  p  <- ggplot2::ggplot(df, ggplot2::aes(x, y, colour = g)) + ggplot2::geom_point() +
    ggplot2::theme(legend.position = "bottom")
  width_in <- function(lg) {            # always converted on the same device
    grDevices::pdf(NULL); on.exit(grDevices::dev.off())
    grid::convertWidth(sum(lg$widths), "in", valueOnly = TRUE)
  }
  n0 <- length(grDevices::dev.list())
  lg_none <- scSidekick:::.nk_get_legend(p)
  expect_equal(length(grDevices::dev.list()), n0)               # no device left behind

  tf <- tempfile(fileext = ".png"); grDevices::png(tf, type = "cairo")   # a different current device
  id <- grDevices::dev.cur()
  lg_png <- scSidekick:::.nk_get_legend(p)
  expect_identical(grDevices::dev.cur(), id)                    # restored
  grDevices::dev.off()
  w_none <- width_in(lg_none); w_png <- width_in(lg_png)
  expect_equal(w_png, w_none)                                   # same legend either way
})

# ---- The function classification table covers every export -----------------
test_that("every exported function is classified exactly once, and the stated aliases are aliases", {
  f <- testthat::test_path("..", "..", "inst", "supplementary", "function_classification",
                           "classification_curated.csv")
  skip_if_not(file.exists(f), "package source not available (installed-package check)")
  cur <- utils::read.csv(f, stringsAsFactors = FALSE)
  ex  <- getNamespaceExports("scSidekick")
  expect_setequal(cur$function., ex)
  expect_false(anyDuplicated(cur$function.) > 0)
  expect_true(all(cur$category %in% c("A", "B", "C")))
  # every function says what it does or adds
  expect_true(all(nzchar(cur$added_analysis_steps) | nzchar(cur$added_workflow_and_interface)))
  # every class-B entry names its engine or source and states both of scSidekick's contributions
  b <- cur[cur$category == "B", ]
  expect_true(all(nzchar(b$engine_or_source)))
  expect_true(all(nzchar(b$added_analysis_steps) & nzchar(b$added_workflow_and_interface)))
  # the notes call these identical aliases of other exports
  ns <- asNamespace("scSidekick")
  al <- c(GenerateFeatureMaps = "PlotFeaturePlots", GenerateMasterGeneMaps = "PlotMasterMaps",
          GenerateSpatialDimMaps = "PlotSpatialDimPlots", GenerateSpatialFeatureMaps = "PlotSpatialFeaturePlots")
  for (a in names(al)) expect_identical(get(a, ns), get(al[[a]], ns), info = a)
})

# ---- The elbow rule counts a DROP, as documented ---------------------------
test_that("the elbow rule ignores increases between neighboring dimensions", {
  skip_if_not_installed("Seurat")
  mk <- function(sdev) {
    emb <- matrix(rnorm(40 * length(sdev)), 40, length(sdev),
                  dimnames = list(paste0("c", 1:40), paste0("PC_", seq_along(sdev))))
    o <- SeuratObject::CreateSeuratObject(matrix(rpois(20 * 40, 3), 20, 40,
           dimnames = list(paste0("g", 1:20), paste0("c", 1:40))))
    o[["pca"]] <- SeuratObject::CreateDimReducObject(embeddings = emb, stdev = sdev, key = "PC_", assay = "RNA")
    o
  }
  # non-monotone spectrum: smooth decay with a rise at the last dimension (as can happen in a
  # Harmony embedding). abs(diff()) would call that rise "the curve is still falling" and return 50.
  sdev <- exp(-seq(0, 3, length.out = 50)); sdev[50] <- sdev[49] * 2.6
  r <- suppressMessages(Determine_nDims(mk(sdev), elbow_plot = FALSE))
  pv <- sdev^2 / sum(sdev^2) * 100
  expect_equal(r$elbow_thresh, sort(which(-diff(pv) > 0.1), decreasing = TRUE)[1] + 1L)
  expect_equal(r$elbow_thresh, 23L)
  expect_gt(abs(diff(pv))[49], 0.1)                          # the rise really is large enough to matter
  # a smoothly falling spectrum is unaffected
  s2 <- exp(-seq(0, 5, length.out = 50))
  expect_equal(suppressMessages(Determine_nDims(mk(s2), elbow_plot = FALSE))$elbow_thresh, 19L)
})

# ---- Fallback legends for external figures state no unrecorded method or rate ----
test_that("legend templates for external figures do not assert an unrecorded method or doublet rate", {
  tm <- scSidekick:::.pptx_legend_templates
  txt <- vapply(tm, function(x) x$legend, "")
  pat <- vapply(tm, function(x) x$pattern, "")
  # only templates keyed on a tool name in the FILENAME may name that tool; the loaders run scDblFinder
  generic <- txt[!pat %in% c("bcmvn", "doubletfinder", "scdblfinder")]
  expect_false(any(grepl("DoubletFinder", generic, fixed = TRUE)))
  expect_false(any(grepl("7.5%", txt, fixed = TRUE)))             # no hard-coded expected doublet rate
  gen <- scSidekick:::.generate_fallback_legend
  pr  <- list(n_samples = 4)
  # figures whose filename names the tool say so, and describe only what the filename supports
  bc <- gen("MYSC31 doubletfinder BCmvn distribution.pdf", pr)
  expect_match(bc, "BCmvn"); expect_match(bc, "pK"); expect_false(grepl("Bar plot", bc))
  df <- gen("MYSC31 doubletfinder Dimplot by Doublet Status.pdf", pr)
  expect_match(df, "DoubletFinder"); expect_match(df, "4 samples")
  sd <- gen("Sample scDblFinder Dimplot by Doublet Status.pdf", pr)
  expect_match(sd, "scDblFinder"); expect_false(grepl("DoubletFinder", sub("scDblFinder", "", sd, fixed = TRUE), fixed = TRUE))
  # the generic doublet template names no tool and no rate
  g <- gen("Doublets per sample.pdf", pr)
  expect_match(g, "predicted doublets and singlets")
  expect_false(grepl("DoubletFinder|scDblFinder", g))
  for (x in c(bc, df, sd, g)) expect_false(grepl("7.5%|expected doublet", x))
})

# ---- Doublet detection calls scDblFinder directly ---------------------------
test_that("doublet detection uses scDblFinder directly, is reproducible, and matches a direct call", {
  skip_if_not_installed("scDblFinder"); skip_if_not_installed("SingleCellExperiment")
  set.seed(5); ngene <- 600; n <- 300
  grp <- sample(1:3, n, TRUE); mu <- matrix(rgamma(ngene * 3, 1, 1), ngene, 3)
  cts <- matrix(rpois(ngene * n, mu[, grp]), ngene, n,
                dimnames = list(paste0("g", 1:ngene), paste0("c", 1:n)))
  obj <- SeuratObject::CreateSeuratObject(cts)
  a <- suppressMessages(scSidekick:::.nk_doublet_detect(obj, db_rate = 0.05))
  b <- suppressMessages(scSidekick:::.nk_doublet_detect(obj, db_rate = 0.05))
  expect_true(all(c("db.scDblFinder_score", "db.scDblFinder_class") %in% colnames(a@meta.data)))
  expect_true(all(a$db.scDblFinder_class %in% c("singlet", "doublet")))
  expect_identical(a$db.scDblFinder_class, b$db.scDblFinder_class)      # seeded: repeat runs agree
  expect_identical(a$db.scDblFinder_score, b$db.scDblFinder_score)
  expect_identical(names(a$db.scDblFinder_class), colnames(obj))        # cells matched by name
  n_rng <- length(.Random.seed); set.seed(11); r0 <- .Random.seed
  invisible(suppressMessages(scSidekick:::.nk_doublet_detect(obj, db_rate = 0.05)))
  expect_identical(.Random.seed, r0)                                    # the caller's RNG state is untouched

  # raw counts are required, with a clear message
  obj2 <- SeuratObject::CreateSeuratObject(cts + 0.5)
  expect_error(scSidekick:::.nk_doublet_detect(obj2, db_rate = 0.05), "raw integer counts")

  # the same calls as a direct scDblFinder run on the converted object, as a user would write it
  # (the SCP wrapper this replaces cannot run on SeuratObject 5, where it uses the defunct `slot=`)
  skip_if_not_installed("Seurat")
  direct <- function(dbr = NULL) {
    sce <- suppressWarnings(Seurat::as.SingleCellExperiment(obj))
    scSidekick:::.surv_with_seed(1L, scDblFinder::scDblFinder(sce, dbr = dbr, verbose = FALSE))
  }
  d1 <- suppressMessages(direct(0.05))
  expect_identical(as.character(a$db.scDblFinder_class), as.character(d1$scDblFinder.class))
  expect_equal(unname(a$db.scDblFinder_score), unname(d1$scDblFinder.score))
  # the default rate (1% per 1,000 cells) is scDblFinder's own default
  def <- suppressMessages(scSidekick:::.nk_doublet_detect(obj))
  d0 <- suppressMessages(direct(NULL))
  expect_identical(as.character(def$db.scDblFinder_class), as.character(d0$scDblFinder.class))
})

test_that("SCP is no longer a declared dependency", {
  f <- testthat::test_path("..", "..", "DESCRIPTION")
  skip_if_not(file.exists(f), "package source not available (installed-package check)")
  d <- readLines(f)
  expect_false(any(grepl("^\\s*SCP,?\\s*$|zhanghao-njmu/SCP", d)))
  src <- readLines(testthat::test_path("..", "..", "R", "load_samples.R"))
  expect_false(any(grepl("SCP::", src[!grepl("^\\s*#", src)], fixed = TRUE)))
})

test_that("LoadSamplesRNA completes doublet detection end to end and records the method and rate", {
  skip_on_cran(); skip_if_not_installed("Seurat")
  skip_if_not_installed("scDblFinder"); skip_if_not_installed("SingleCellExperiment")
  td <- tempfile("tenx"); d <- file.path(td, "S1"); dir.create(d, recursive = TRUE)
  set.seed(5); ng <- 600; nc <- 300
  grp <- sample(1:3, nc, TRUE); mu <- matrix(rgamma(ng * 3, 1, 1), ng, 3)
  cnt <- matrix(rpois(ng * nc, mu[, grp]), ng, nc)
  genes <- paste0("G", seq_len(ng)); bcs <- paste0("AAAC", seq_len(nc), "-1")
  mm <- tempfile(fileext = ".mtx"); Matrix::writeMM(Matrix::Matrix(cnt, sparse = TRUE), mm)
  gz <- function(from, to) { x <- readBin(from, "raw", file.size(from)); con <- gzfile(to, "wb"); writeBin(x, con); close(con) }
  gz(mm, file.path(d, "matrix.mtx.gz"))
  con <- gzfile(file.path(d, "barcodes.tsv.gz"), "w"); writeLines(bcs, con); close(con)
  con <- gzfile(file.path(d, "features.tsv.gz"), "w"); writeLines(paste(genes, genes, "Gene Expression", sep = "\t"), con); close(con)
  obj <- suppressWarnings(suppressMessages(LoadSamplesRNA(
    sample_ids = "S1", data_paths = d, input_type = "10x_dir", output_dir = file.path(td, "qc"),
    min.features = 5L, run_doublet = TRUE, run_miqc = FALSE)))
  led <- obj@misc$scSidekick_params$qc_steps
  expect_equal(led$status[led$step == "doublet detection"], "completed")   # not merely "recorded"
  expect_match(led$detail[led$step == "doublet detection"], "scDblFinder, expected doublet rate")
  expect_false(grepl("SCP", led$detail[led$step == "doublet detection"]))
  expect_true("DoubletStatus" %in% colnames(obj@meta.data))
  expect_true(all(obj$DoubletStatus %in% c("singlet", "doublet")))
})

# ---- RenameClusters can be assigned straight into a Seurat object -----------
test_that("RenameClusters keeps the cell names, so SeuratObj$Cluster <- RenameClusters(...) works", {
  skip_if_not_installed("Seurat")
  x <- factor(c("0", "2", "0", "1")); names(x) <- paste0("cell", 1:4)
  r <- RenameClusters(x)
  expect_identical(names(r), names(x))                         # cell barcodes, not cluster IDs
  expect_equal(as.character(r), c("C1", "C3", "C1", "C2"))
  expect_equal(levels(r), c("C1", "C2", "C3"))
  expect_equal(levels(RenameClusters(x, prefix = "K", start = 0L)), c("K0", "K1", "K2"))
  expect_null(names(RenameClusters(c(0, 1, 2))))                # an unnamed vector stays unnamed
  # the documented use, on a real object
  set.seed(1)
  cts <- matrix(rpois(30 * 12, 2), 30, 12, dimnames = list(paste0("g", 1:30), paste0("cell", 1:12)))
  obj <- SeuratObject::CreateSeuratObject(cts)
  obj$seurat_clusters <- factor(rep(c("0", "1", "2"), 4), levels = c("0", "1", "2"))
  obj$Cluster <- RenameClusters(obj$seurat_clusters)
  expect_equal(unname(as.character(obj$Cluster[1:3])), c("C1", "C2", "C3"))
  expect_identical(names(obj$Cluster), colnames(obj))
})

# ---- RunGSEA creates its output folder when timestamp = FALSE ---------------
test_that("RunGSEA(timestamp = FALSE) creates a missing output folder instead of failing", {
  skip_on_cran(); skip_if_not_installed("Seurat"); skip_if_not_installed("presto"); skip_if_not_installed("fgsea")
  set.seed(1); ng <- 300; nc <- 160
  grp <- rep(c("A", "B"), each = nc / 2)
  cts <- matrix(rpois(ng * nc, 1), ng, nc, dimnames = list(paste0("G", 1:ng), paste0("c", 1:nc)))
  cts[1:25, grp == "A"] <- cts[1:25, grp == "A"] + rpois(25 * (nc / 2), 4)      # A up in the first 25 genes
  obj <- SeuratObject::CreateSeuratObject(cts); obj$g <- grp
  obj <- Seurat::NormalizeData(obj, verbose = FALSE)
  sets <- list(setA = paste0("G", 1:20), setB = paste0("G", 101:120), setC = paste0("G", 201:220))
  od <- file.path(tempfile("gsea_out"), "nested", "run")                          # does not exist
  expect_false(dir.exists(od))
  res <- suppressWarnings(suppressMessages(RunGSEA(obj, group.by = "g", split.by = NULL, gene_sets = sets,
                                                   output_dir = od, timestamp = FALSE, top_n = 2)))
  expect_true(dir.exists(od))
  expect_true(file.exists(file.path(od, "analysis_params.json")))
  expect_true(length(list.files(od, pattern = "[.]csv$", recursive = TRUE)) > 0)
})

# ---- The start-to-finish tutorial only names functions that exist -----------
test_that("the start-to-finish tutorial parses and names only exported functions", {
  f <- testthat::test_path("..", "..", "vignettes", "00_start_to_finish.Rmd")
  skip_if_not(file.exists(f), "package source not available (installed-package check)")
  skip_if_not_installed("knitr")
  src <- tempfile(fileext = ".R")
  suppressWarnings(suppressMessages(knitr::purl(f, output = src, documentation = 0, quiet = TRUE)))
  expect_no_error(parse(src))                                          # the code is syntactically valid
  txt <- readLines(f)
  fns <- unique(unlist(regmatches(txt, gregexpr("`[A-Za-z_.0-9]+\\(\\)`", txt))))
  fns <- gsub("[`()]", "", fns)
  mine <- fns[fns %in% getNamespaceExports("scSidekick") | grepl("^(Plot|Run|Generate|Load|Prep|Assign|Rename|Determine|Fast|Split|Extract|Summarize|create_|log_|start_|summarize_)", fns)]
  expect_gt(length(mine), 15)
  expect_setequal(setdiff(mine, getNamespaceExports("scSidekick")), character(0))
  # the expected-value vectors line up
  expect_true(grepl("expected <- c\\(", paste(txt, collapse = "\n")))
})

# ---- Pseudobulk: names with underscores, covariates, single-level covariates, split.by -----
.pb_toy <- function(donor_prefix = "Donor_", ct_names = c("Cell_A", "Cell_B")) {
  set.seed(3); ng <- 400; donors <- paste0(donor_prefix, sprintf("%02d", 1:12))
  cond  <- rep(c("ctl", "dis"), each = 6)                       # 6 donors per condition
  smoke <- rep(c("never", "never", "ever"), 4)                  # donor-level covariate, two levels overall
  sex   <- rep(c("F", "M"), 6)
  mk <- function(ct, ds) { n <- 30L * length(ds); id <- rep(ds, each = 30L)
    m <- matrix(rpois(ng * n, 2), ng, n, dimnames = list(paste0("G", 1:ng), paste0(ct, "_c", seq_len(n))))
    up <- id %in% donors[cond == "dis"]; m[1:30, up] <- m[1:30, up] + rpois(30 * sum(up), 3)
    list(m = m, donor = id, ct = rep(ct, n)) }
  a <- mk(ct_names[1], donors)                                  # cell type A: every donor
  b <- mk(ct_names[2], donors[smoke == "never"])                # cell type B: only never-smokers -> one covariate level
  obj <- SeuratObject::CreateSeuratObject(cbind(a$m, b$m))
  obj$donor <- c(a$donor, b$donor); obj$celltype <- c(a$ct, b$ct)
  obj$condition <- cond[match(obj$donor, donors)]; obj$smoke <- smoke[match(obj$donor, donors)]
  obj$sex <- sex[match(obj$donor, donors)]
  list(obj = Seurat::NormalizeData(obj, verbose = FALSE), donors = donors, smoke = smoke)
}
.pb_sets <- list(setUp = paste0("G", 1:25), setB = paste0("G", 101:125), setC = paste0("G", 201:225))

test_that("RunGSEA_pseudobulk keeps covariates and min.cells when donor and cell-type names contain underscores", {
  skip_on_cran(); skip_if_not_installed("Seurat"); skip_if_not_installed("edgeR"); skip_if_not_installed("limma"); skip_if_not_installed("fgsea")
  toy <- .pb_toy(); od <- tempfile("pbus")
  res <- suppressWarnings(suppressMessages(RunGSEA_pseudobulk(
    seurat_object = toy$obj, group.by = "celltype", sample.by = "donor", contrast.by = "condition",
    covariates = "smoke", gene_sets = .pb_sets, species = "human", output_dir = od,
    run.ssgsea = FALSE, min.cells = 5L, min.samples.per.group = 3L, timestamp = FALSE)))
  sm <- res$samples
  expect_true(all(grepl("^Donor_", sm$sample)))                          # original labels, not Seurat's "Donor-01"
  expect_true(all(sm$cell_type %in% c("Cell_A", "Cell_B")))
  expect_false(anyNA(sm$n_cells))                                        # the n_cells lookup matched
  expect_equal(sort(levels(sm$smoke)), c("ever", "never"))               # the covariate join matched: real levels, not one "unknown"
  expect_false("unknown" %in% as.character(sm$smoke))
})

test_that("RunGSEA_pseudobulk leaves a covariate out only where it has one level, and records it", {
  skip_on_cran(); skip_if_not_installed("Seurat"); skip_if_not_installed("edgeR"); skip_if_not_installed("limma")
  skip_if_not_installed("fgsea"); skip_if_not_installed("GSVA")
  toy <- .pb_toy(); od <- tempfile("pbcov")
  res <- suppressWarnings(suppressMessages(RunGSEA_pseudobulk(
    seurat_object = toy$obj, group.by = "celltype", sample.by = "donor", contrast.by = "condition",
    covariates = "smoke", gene_sets = .pb_sets, species = "human", output_dir = od,
    run.ssgsea = TRUE, min.cells = 5L, min.samples.per.group = 3L, timestamp = FALSE)))
  csvs <- basename(list.files(od, pattern = "[.]csv$", recursive = TRUE))
  expect_true(any(grepl("Cell.A", csvs))); expect_true(any(grepl("Cell.B", csvs)))   # neither cell type was lost
  lo <- utils::read.csv(file.path(od, "covariates_left_out.csv"))
  expect_equal(lo$cell_type, "Cell_B"); expect_equal(lo$covariate, "smoke")          # only B, where it has one level
})

test_that("RunGSEA_pseudobulk with split.by runs and labels the contrasts by condition and split level", {
  skip_on_cran(); skip_if_not_installed("Seurat"); skip_if_not_installed("edgeR"); skip_if_not_installed("limma"); skip_if_not_installed("fgsea")
  toy <- .pb_toy(); od <- tempfile("pbsplit")
  res <- suppressWarnings(suppressMessages(RunGSEA_pseudobulk(
    seurat_object = toy$obj, group.by = "celltype", sample.by = "donor", contrast.by = "condition", split.by = "sex",
    gene_sets = .pb_sets, species = "human", output_dir = od, run.ssgsea = FALSE, min.cells = 5L,
    min.samples.per.group = 2L, timestamp = FALSE)))
  expect_true(length(list.files(od, pattern = "[.]csv$", recursive = TRUE)) > 0)
  expect_true(all(grepl("[.]", as.character(res$samples$group))))        # "ctl.F", "dis.M", ...
})

test_that("pseudobulk from a sketch assay counts only the sketched cells, and says so", {
  skip_on_cran(); skip_if_not_installed("Seurat"); skip_if_not_installed("edgeR"); skip_if_not_installed("limma"); skip_if_not_installed("fgsea")
  toy <- .pb_toy(); obj <- toy$obj
  counts <- SeuratObject::LayerData(obj, assay = "RNA", layer = "counts")
  who  <- paste(obj$donor, obj$celltype)
  keep <- unlist(lapply(split(colnames(obj), who), head, 15L))                      # half of each donor x cell type
  rare <- colnames(obj)[who == "Donor_01 Cell_A"]
  keep <- setdiff(keep, rare[4:30])                                                 # only 3 sketched cells here
  obj[["sketch"]] <- SeuratObject::CreateAssay5Object(counts = counts[, keep])
  obj <- Seurat::NormalizeData(obj, assay = "sketch", verbose = FALSE)
  SeuratObject::DefaultAssay(obj) <- "sketch"
  run <- function(od, ...) suppressMessages(RunGSEA_pseudobulk(
    seurat_object = obj, group.by = "celltype", sample.by = "donor", contrast.by = "condition",
    gene_sets = .pb_sets, species = "human", output_dir = od, run.ssgsea = FALSE, min.cells = 5L,
    min.samples.per.group = 3L, timestamp = FALSE, ...))
  od <- tempfile("pbsk"); w <- capture_warnings(res <- run(od))
  expect_true(any(grepl("assay 'sketch' holds only .* set assay = \"RNA\"", w)))
  n <- stats::setNames(res$samples$n_cells, paste(res$samples$sample, res$samples$cell_type))
  expect_equal(unname(n["Donor_01 Cell_A"]), 3L)                                    # not the 30 in the metadata
  expect_equal(unname(n["Donor_02 Cell_A"]), 15L)
  js <- jsonlite::fromJSON(file.path(od, "analysis_params.json"))
  expect_match(js$gsea_pb_methods_text, paste0("holds ", length(keep), " of the ", ncol(obj), " cells"))
  legends <- list.files(od, pattern = "[.]legend$", recursive = TRUE, full.names = TRUE)
  expect_true(length(legends) > 0)
  txt <- vapply(legends, function(f) paste(readLines(f), collapse = " "), "")
  expect_true(all(grepl(paste0("(of the ", ncol(obj), " in the object"), txt[grepl("Dataset:", txt)], fixed = TRUE)))
  # the full assay: no warning, every cell counted
  w2 <- capture_warnings(res2 <- run(tempfile("pbrna"), assay = "RNA"))
  expect_false(any(grepl("holds only", w2)))
  expect_equal(unique(res2$samples$n_cells), 30L)
  expect_warning(suppressMessages(ComputePseudobulk(obj, group.by = c("donor", "condition"), genes = "G1", assay = "sketch")),
                 "ComputePseudobulk: assay 'sketch' holds only")
})

test_that("the pseudobulk cache is tied to the assay and layer it was computed from", {
  skip_if_not_installed("Seurat"); skip_if_not_installed("patchwork")
  set.seed(3); m <- matrix(rpois(40 * 120, 3), 40, 120, dimnames = list(paste0("G", 1:40), paste0("c", 1:120)))
  obj <- suppressWarnings(SeuratObject::CreateSeuratObject(m))
  obj$donor <- rep(paste0("D", 1:6), each = 20); obj$ct <- rep(c("a", "b"), 60)
  alt <- m; alt[1, ] <- alt[1, ] * 5L                                          # G1 differs between the assays
  obj[["alt"]] <- suppressWarnings(SeuratObject::CreateAssay5Object(counts = alt))
  obj <- suppressMessages(Seurat::NormalizeData(Seurat::NormalizeData(obj, verbose = FALSE), assay = "alt", verbose = FALSE))
  key <- "ct+donor"
  obj <- ComputePseudobulk(obj, group.by = c("donor", "ct"), genes = "G1", assay = "RNA", verbose = FALSE)
  rna <- obj@misc$pseudobulk[[key]]
  expect_equal(attr(rna, "source"), list(assay = "RNA", layer = "data"))
  # same assay: genes are added to the cache, as before
  more <- ComputePseudobulk(obj, group.by = c("donor", "ct"), genes = c("G1", "G2"), assay = "RNA", verbose = FALSE)
  expect_true(all(c("G1", "G2") %in% names(more@misc$pseudobulk[[key]])))
  # another assay: the cache is replaced, not mixed
  expect_message(alt_obj <- ComputePseudobulk(obj, group.by = c("donor", "ct"), genes = "G1", assay = "alt"),
                 "replacing it with values from assay 'alt'")
  alt_cache <- alt_obj@misc$pseudobulk[[key]]
  expect_equal(attr(alt_cache, "source")$assay, "alt")
  expect_false(isTRUE(all.equal(alt_cache$G1, rna$G1)))
  # PlotPseudoBulk asked for the other assay does not read the RNA cache, and leaves it alone
  expect_message(p <- PlotPseudoBulk(obj, features = "G1", group.by = "ct", donor.by = "donor", assay = "alt"),
                 "was computed from assay 'RNA'")
  expect_equal(sort(p$data$Value), sort(alt_cache$G1), tolerance = 1e-8)
  expect_equal(attr(obj@misc$pseudobulk[[key]], "source")$assay, "RNA")
  # a cache from an earlier version has no record and is reused
  old <- obj; attr(old@misc$pseudobulk[[key]], "source") <- NULL
  reused <- suppressMessages(ComputePseudobulk(old, group.by = c("donor", "ct"), genes = "G1", assay = "alt", verbose = FALSE))
  expect_equal(reused@misc$pseudobulk[[key]]$G1, rna$G1)                       # still the RNA values
})

# ---- The large-data benchmark scripts parse and the results table is complete -
test_that("the large-data benchmark scripts parse and its results table has the stated columns", {
  d <- testthat::test_path("..", "..", "inst", "supplementary", "large_data_benchmark")
  skip_if_not(dir.exists(d), "package source not available (installed-package check)")
  for (f in list.files(d, pattern = "[.]R$", full.names = TRUE)) expect_no_error(parse(f))
  r <- utils::read.csv(file.path(d, "results", "hlca_benchmark_results.csv"))
  expect_equal(names(r), c("operation", "what_it_does", "function.", "seconds", "peak_memory_GB", "note", "memory_behavior"))
  expect_true(all(r$seconds > 0 & r$peak_memory_GB > 0))
  expect_true(all(c("wilcox", "wilcox_unblocked", "sketch", "gsea_pb", "inmem") %in% r$operation))
  # the statement made in the response: only the unblocked full-data Wilcoxon test materializes the matrix
  expect_equal(r$operation[grepl("MATERIALIZES", r$memory_behavior)], "wilcox_unblocked")
  expect_lt(r$peak_memory_GB[r$operation == "wilcox"], r$peak_memory_GB[r$operation == "wilcox_unblocked"])
})

# ---- RunWilcoxAUC reads an on-disk (BPCells) layer in gene blocks ---------------
.wil_bp <- function() {
  set.seed(3)
  m <- Matrix::rsparsematrix(300, 500, 0.2); m@x <- stats::rpois(length(m@x), 3) + 1
  m <- methods::as(m, "CsparseMatrix"); rownames(m) <- paste0("g", 1:300); colnames(m) <- paste0("c", 1:500)
  d <- tempfile("bp"); BPCells::write_matrix_dir(BPCells::convert_matrix_type(methods::as(m, "IterableMatrix"), "uint32_t"), d)
  o <- Seurat::CreateSeuratObject(BPCells::open_matrix_dir(d))
  o$grp <- sample(c("A", "B", "C"), 500, TRUE); o$ct <- sample(c("x", "y"), 500, TRUE)
  mem <- Seurat::CreateSeuratObject(m); mem$grp <- o$grp; mem$ct <- o$ct
  list(disk = o, mem = mem)
}

test_that("RunWilcoxAUC in gene blocks gives the same result as one pass (integer counts: exactly)", {
  skip_on_cran(); skip_if_not_installed("BPCells"); skip_if_not_installed("presto"); skip_if_not_installed("Seurat")
  o <- .wil_bp()
  one <- suppressMessages(RunWilcoxAUC(o$mem, group.by = "grp", layer = "counts"))
  for (b in c(Inf, 3000, 800)) {
    got <- suppressMessages(RunWilcoxAUC(o$disk, group.by = "grp", layer = "counts", block.nnz = b))
    expect_identical(got$feature, one$feature); expect_identical(got$group, one$group)
    expect_equal(got[, -(1:2)], one[, -(1:2)], tolerance = 1e-12)         # includes padj, recomputed over all genes
  }
  msg <- testthat::capture_messages(RunWilcoxAUC(o$disk, group.by = "grp", layer = "counts", block.nnz = 800))
  expect_true(any(grepl("in [0-9]+ blocks", msg)))
  msg0 <- testthat::capture_messages(RunWilcoxAUC(o$mem, group.by = "grp", layer = "counts", block.nnz = 800))
  expect_false(any(grepl("blocks", msg0)))                                # in-memory matrices are never blocked
})

test_that("RunWilcoxAUC blocks also work with split.by, groups_use and a normalized layer", {
  skip_on_cran(); skip_if_not_installed("BPCells"); skip_if_not_installed("presto"); skip_if_not_installed("Seurat")
  o <- .wil_bp()
  one <- suppressMessages(RunWilcoxAUC(o$disk, group.by = "grp", split.by = "ct", layer = "counts", block.nnz = Inf))
  blk <- suppressMessages(RunWilcoxAUC(o$disk, group.by = "grp", split.by = "ct", layer = "counts", block.nnz = 800))
  expect_identical(blk$ct, one$ct); expect_identical(blk$feature, one$feature); expect_equal(blk$padj, one$padj, tolerance = 1e-12)
  g1 <- suppressMessages(RunWilcoxAUC(o$disk, group.by = "grp", groups_use = c("A", "B"), layer = "counts", block.nnz = Inf))
  g2 <- suppressMessages(RunWilcoxAUC(o$disk, group.by = "grp", groups_use = c("A", "B"), layer = "counts", block.nnz = 800))
  expect_equal(g2$auc, g1$auc, tolerance = 1e-12); expect_setequal(unique(g2$group), c("A", "B"))
  # normalized on-disk layer: BPCells computes in float32, so allow rounding-level differences only
  o$disk <- Seurat::NormalizeData(o$disk, verbose = FALSE)
  n1 <- suppressMessages(RunWilcoxAUC(o$disk, group.by = "grp", block.nnz = Inf))
  n2 <- suppressMessages(RunWilcoxAUC(o$disk, group.by = "grp", block.nnz = 800))
  expect_identical(n2$feature, n1$feature); expect_lt(max(abs(n2$auc - n1$auc)), 1e-4)
  expect_equal(n2$pct_in, n1$pct_in)
})

# ---- Worked survival example: covariates, sample selection, FDR, Cox table ----
.surv_toy <- function(n = 160, dup = 0L, seed = 9) {
  set.seed(seed)
  g <- matrix(rnorm(12 * n), 12, n, dimnames = list(paste0("G", 1:12), paste0("S", 1:n)))
  g[1:4, ] <- g[1:4, ] + rep(rnorm(n), each = 4)                 # one shared axis
  risk <- colMeans(g[1:4, ])
  t0 <- rexp(n, 0.05 * exp(-0.6 * risk)); ce <- rexp(n, 0.02)
  meta <- data.frame(row.names = colnames(g), OS = pmin(t0, ce), status = as.numeric(t0 <= ce),
                     age_years = rnorm(n, 60, 10), gender = sample(c("f", "m"), n, TRUE),
                     stage_group = sample(c("I", "II", "III"), n, TRUE), patient = paste0("P", 1:n))
  if (dup > 0L) meta$patient[seq_len(dup)] <- meta$patient[dup + seq_len(dup)]
  list(expr = g, meta = meta, sigs = list(A = paste0("G", 1:4), B = paste0("G", 5:8), C = paste0("G", 9:12)))
}

test_that("standard covariates are derived from recount3 clinical columns", {
  clin <- data.frame(
    tcga.gdc_cases.submitter_id = c("tcga-aa-0001", "tcga-aa-0002", "tcga-aa-0003", "tcga-aa-0004", "tcga-aa-0005"),
    tcga.cgc_sample_sample_type = c("Primary Tumor", "Metastatic", "Metastatic", "Primary Tumor", "Metastatic"),
    tcga.gdc_cases.diagnoses.age_at_diagnosis = c(36525L, 18262L, NA, 25000L, 30000L),
    tcga.cgc_case_pathologic_stage = c("Stage IIC", "I/II NOS", "stage iv", "Stage 0", "Stage IIIB"),
    stringsAsFactors = FALSE)
  out <- scSidekick:::.surv_standard_covariates(clin)
  expect_equal(out$patient, c("TCGA-AA-0001", "TCGA-AA-0002", "TCGA-AA-0003", "TCGA-AA-0004", "TCGA-AA-0005"))
  expect_equal(out$age_years[1:2], c(100, 50), tolerance = 1e-3)             # days / 365.25
  expect_true(is.na(out$age_years[3]))
  expect_equal(out$stage_group, c("II", NA, "IV", "I", "III"))               # "I/II NOS" stays unknown
  expect_equal(out$sample_type[2], "Metastatic")
  # existing columns are never overwritten
  clin$stage_group <- "X"
  expect_equal(unique(scSidekick:::.surv_standard_covariates(clin)$stage_group), "X")
})

test_that("LoadTCGA sample selection keeps the chosen type and one sample per patient", {
  meta <- data.frame(row.names = paste0("s", 1:6),
    patient = c("P1", "P1", "P2", "P3", "P3", "P4"),
    sample_type = c("Metastatic", "Primary Tumor", "Metastatic", "Metastatic", "Additional Metastatic", "Solid Tissue Normal"),
    tcga.tcga_barcode = paste0("b", 1:6), stringsAsFactors = FALSE)
  res <- list(meta = meta, expr_mat = matrix(1, 2, 6, dimnames = list(c("a", "b"), rownames(meta))))
  sel <- suppressMessages(scSidekick:::.surv_select_samples(res, sample.type = "Metastatic"))
  expect_equal(rownames(sel$meta), c("s1", "s3", "s4")); expect_equal(colnames(sel$expr_mat), rownames(sel$meta))
  one <- suppressMessages(scSidekick:::.surv_select_samples(res, one.per.patient = TRUE))
  expect_equal(anyDuplicated(one$meta$patient), 0L)
  expect_equal(one$meta$sample_type[one$meta$patient == "P1"], "Primary Tumor")        # primary preferred
  expect_equal(one$meta$sample_type[one$meta$patient == "P3"], "Metastatic")
  both <- suppressMessages(scSidekick:::.surv_select_samples(res, "Metastatic", TRUE))
  expect_equal(rownames(both$meta), c("s1", "s3", "s4"))
  expect_error(scSidekick:::.surv_select_samples(res, sample.type = "Nope"), "Available")
  expect_error(scSidekick:::.surv_select_samples(list(meta = meta[, "patient", drop = FALSE], expr_mat = res$expr_mat), sample.type = "x"), "sample_type")
})

test_that("SurvPlot adjusts across signatures and returns a tidy Cox table", {
  skip_if_not_installed("survminer"); skip_if_not_installed("maxstat")
  d <- .surv_toy()
  run <- function(...) suppressWarnings(suppressMessages(SurvPlot(
    expr_mat = d$expr, meta = d$meta, gene_lists = d$sigs, time_col = "OS", status_col = "status",
    multivariate_covariates = c("age_years", "gender", "stage_group"), output_file = NULL, ...)))
  r <- run(split_method = "median")
  expect_equal(r$sidecar$pval_fdr, stats::p.adjust(r$sidecar$pval, "BH"))
  expect_equal(r$sidecar$pval_primary, r$sidecar$pval)
  cx <- r$cox
  expect_true(all(c("feature", "term", "is_feature", "HR", "HR_lower", "HR_upper", "p", "p_fdr", "n", "events") %in% names(cx)))
  f <- cx[cx$is_feature, ]
  expect_equal(sort(f$feature), c("A", "B", "C"))
  expect_equal(f$p_fdr, stats::p.adjust(f$p, "BH"))
  expect_true(all(is.na(cx$p_fdr[!cx$is_feature])))
  expect_true(all(f$HR_lower < f$HR & f$HR < f$HR_upper))
  # the model really contains the covariates: stage dummies and sex appear as terms
  expect_true(all(c("age_years", "genderm", "stage_groupII", "stage_groupIII") %in% cx$term[cx$feature == "A"]))
  expect_equal(unique(cx$n), nrow(d$meta))
  # independent check of one hazard ratio against survival::coxph
  dat <- cbind(d$meta, A = colMeans(d$expr[d$sigs$A, ]))
  fit <- survival::coxph(survival::Surv(OS, status) ~ A + age_years + gender + stage_group, data = dat)
  expect_equal(f$HR[f$feature == "A"], unname(summary(fit)$conf.int["A", "exp(coef)"]), tolerance = 1e-8)
  # no adjustment on request; the optimal cutpoint adjusts the corrected p
  rn <- run(split_method = "median", p.adjust.method = "none")
  expect_equal(rn$sidecar$pval_fdr, rn$sidecar$pval)
  ro <- run(split_method = "optimal")
  expect_equal(ro$sidecar$pval_primary, ro$sidecar$pval_adj)
  expect_equal(ro$sidecar$pval_fdr, stats::p.adjust(ro$sidecar$pval_adj, "BH"))
  # without covariates there is no Cox table
  r0 <- suppressWarnings(suppressMessages(SurvPlot(expr_mat = d$expr, meta = d$meta, gene_lists = d$sigs,
          time_col = "OS", status_col = "status", output_file = NULL)))
  expect_null(r0$cox)
})

test_that("SurvPlot warns when a patient appears in more than one sample", {
  skip_if_not_installed("survminer")
  d <- .surv_toy(dup = 10L)
  expect_warning(suppressMessages(SurvPlot(expr_mat = d$expr, meta = d$meta, genes = "G1", time_col = "OS",
                                           status_col = "status", output_file = NULL)), "repeat a patient")
  d1 <- .surv_toy()
  expect_no_warning(suppressMessages(SurvPlot(expr_mat = d1$expr, meta = d1$meta, genes = "G1", time_col = "OS",
                                              status_col = "status", output_file = NULL)))
})

test_that("SurvPlot PDFs: one forest page per feature, sensible page width, valid theme", {
  skip_if_not_installed("survminer")
  th <- scSidekick:::.surv_theme()
  chk <- if (exists("is_theme", asNamespace("ggplot2"), inherits = FALSE)) ggplot2::is_theme else ggplot2::is.theme
  expect_true(chk(th))
  d <- .surv_toy(); f <- tempfile(fileext = ".pdf")
  suppressWarnings(suppressMessages(SurvPlot(expr_mat = d$expr, meta = d$meta, gene_lists = d$sigs,
    time_col = "OS", status_col = "status", multivariate_covariates = c("age_years", "gender"), output_file = f)))
  pdf_text_raw <- function(p) { b <- readBin(p, "raw", file.size(p)); b[b == as.raw(0)] <- as.raw(32); rawToChar(b) }
  npages <- function(p) { b <- pdf_text_raw(p); lengths(regmatches(b, gregexpr("/Type /Page[^s]", b, useBytes = TRUE))) }
  expect_equal(npages(f), 3L)                                              # KM: one page per signature
  expect_equal(npages(sub("\\.pdf$", "_cox.pdf", f)), 3L)                  # forest: no blank first page
  bx <- pdf_text_raw(f)
  w <- as.numeric(strsplit(sub(".*/MediaBox \\[([0-9. ]+)\\].*", "\\1", bx, useBytes = TRUE), " ")[[1]])[3]
  expect_lt(w, 600)                                                        # not 4.5 inches per feature
})

# ---- QuickProcess: counts to clusters and UMAP in one call ------------------
.qp_toy <- function(n = 300, g = 500) {
  set.seed(11)
  grp   <- rep(c("a", "b", "c"), length.out = n)
  batch <- rep(c("x", "y"), each = n / 2)
  lam <- matrix(1, g, n)
  for (i in 1:3) lam[((i - 1) * 50 + 1):(i * 50), grp == letters[i]] <- 6
  lam[400:500, batch == "y"] <- 2.5
  counts <- matrix(rpois(g * n, lam), g, n,
                   dimnames = list(paste0("G", 1:g), paste0("c", 1:n)))
  o <- SeuratObject::CreateSeuratObject(methods::as(counts, "CsparseMatrix"))
  o$grp <- grp; o$batch <- batch
  o
}

test_that("QuickProcess runs the whole workflow and names the neighbor object and graphs apart", {
  skip_if_not_installed("Seurat")
  o <- suppressMessages(QuickProcess(.qp_toy(), n.pcs = 15))
  expect_true(all(c("pca", "umap") %in% names(o@reductions)))
  expect_identical(names(o@neighbors), "RNA_NN")
  expect_setequal(names(o@graphs), c("RNA_nn", "RNA_snn"))
  expect_true("seurat_clusters" %in% colnames(o[[]]))
  # three planted groups are recovered
  tab <- table(o$seurat_clusters, o$grp)
  expect_true(all(apply(tab, 1, function(r) sum(r > 0) == 1)))
  rec <- o@misc$nk_quick_process
  expect_identical(rec$reduction, "pca")
  expect_identical(rec$neighbor, "RNA_NN")
  expect_true(length(rec$dims) >= 2L)
  # the UMAP keeps a model, so query mapping stays possible
  expect_false(is.null(o[["umap"]]@misc$model))
  # the stored Seurat command is short (the object is not copied into it)
  expect_lt(as.numeric(utils::object.size(o@commands)), 5e5)
})

test_that("QuickProcess takes dims, Harmony, cluster.name and per-step argument lists", {
  skip_if_not_installed("Seurat")
  skip_if_not_installed("harmony")
  o <- suppressMessages(QuickProcess(.qp_toy(), harmony.by = "batch", n.pcs = 15, dims = 6,
                                     cluster.name = "qp.cluster", resolution = 0.3,
                                     find.neighbors.args = list(k.param = 12),
                                     run.umap.args = list(min.dist = 0.2),
                                     find.clusters.args = list(resolution = 0.2)))
  expect_true(all(c("pca", "harmony", "umap") %in% names(o@reductions)))
  expect_true("qp.cluster" %in% colnames(o[[]]))
  rec <- o@misc$nk_quick_process
  expect_identical(rec$reduction, "harmony")
  expect_identical(rec$dims, 1:6)
  expect_identical(rec$extra.args$find.neighbors.args$k.param, 12)
  # the list wins over the shortcut argument: a resolution of 0.2 is in the command
  expect_equal(o@commands[["FindClusters"]]@params$resolution, 0.2)
  expect_equal(o@commands[["FindNeighbors.RNA.harmony"]]@params$k.param, 12)
})

test_that("QuickProcess refuses arguments that tie the steps together and unknown columns", {
  skip_if_not_installed("Seurat")
  o <- .qp_toy()
  expect_error(QuickProcess(o, find.neighbors.args = list(graph.name = "x")), "cannot set")
  expect_error(QuickProcess(o, run.umap.args = list(nn.name = "x")), "cannot set")
  expect_error(QuickProcess(o, find.neighbors.args = list(5)), "named list")
  skip_if_not_installed("harmony")
  expect_error(QuickProcess(o, harmony.by = "nope"), "not found")
  expect_error(QuickProcess(1), "Seurat object")
})


# ---- RunCellChat on a sketched object -------------------------------------
.cc_sketch_toy <- function() {
  set.seed(5)
  n <- 120; g <- 40
  counts <- matrix(rpois(g * n, 2), g, n, dimnames = list(paste0("G", 1:g), paste0("c", 1:n)))
  o <- SeuratObject::CreateSeuratObject(methods::as(counts, "CsparseMatrix"))
  o$ct <- rep(c("A", "B", "C"), length.out = n)
  o$ct[1:5] <- NA
  sk <- paste0("c", 1:60)
  o[["sketch"]] <- SeuratObject::CreateAssay5Object(counts = methods::as(counts[, sk], "CsparseMatrix"))
  o
}

test_that("RunCellChat picks the sketch assay and only the cells it holds, and says so", {
  skip_if_not_installed("Seurat")
  o <- .cc_sketch_toy()
  # an object whose default assay is the sketch uses it
  SeuratObject::DefaultAssay(o) <- "sketch"
  expect_message(r <- scSidekick:::.nk_cc_resolve_cells(o, assay = NULL, cell.by = "ct"), "60 of the object's 120")
  expect_identical(r$assay, "sketch")
  expect_true(all(r$cells %in% paste0("c", 1:60)))
  expect_false(any(paste0("c", 1:5) %in% r$cells))          # unlabeled cells are left out
  # the default assay is RNA: the previous behavior, every labeled cell
  SeuratObject::DefaultAssay(o) <- "RNA"
  r2 <- suppressMessages(scSidekick:::.nk_cc_resolve_cells(o, assay = NULL, cell.by = "ct"))
  expect_identical(r2$assay, "RNA")
  expect_length(r2$cells, 115L)
  # naming an assay overrides the choice; a missing assay is an error
  r3 <- suppressMessages(scSidekick:::.nk_cc_resolve_cells(o, assay = "sketch", cell.by = "ct"))
  expect_identical(r3$assay, "sketch")
  expect_error(scSidekick:::.nk_cc_resolve_cells(o, assay = "nope", cell.by = "ct"), "not found")
  o$ct <- NA_character_
  expect_error(suppressMessages(scSidekick:::.nk_cc_resolve_cells(o, assay = NULL, cell.by = "ct")), "No cells have both")
})

# ---- Dot plots after clustering a sketch (NA identities) --------------------
test_that("the dot plot functions work when identities contain NA, as after clustering a sketch", {
  skip_if_not_installed("Seurat")
  set.seed(9)
  n <- 150; g <- 30
  counts <- matrix(rpois(g * n, 2), g, n, dimnames = list(paste0("G", 1:g), paste0("c", 1:n)))
  o <- SeuratObject::CreateSeuratObject(methods::as(counts, "CsparseMatrix"))
  o <- Seurat::NormalizeData(o, verbose = FALSE)
  o$ct <- rep(c("A", "B", "C"), length.out = n)
  # identities as clustering a sketch leaves them: NA on every cell outside the sketch
  id <- rep(NA_character_, n); id[1:40] <- "0"
  Seurat::Idents(o) <- factor(id, levels = "0")
  feats <- paste0("G", 1:5)
  expect_error(print(Seurat::DotPlot(o, features = feats, group.by = "ct")), "row.names")   # Seurat's own
  pdf(NULL); on.exit(dev.off(), add = TRUE)
  expect_no_error(p <- suppressMessages(FastDotPlot(o, features = feats, group.by = "ct", output_dir = NULL)))
  # cells with no group are left out, with a message
  o$ct[1:10] <- NA
  expect_message(FastDotPlot(o, features = feats, group.by = "ct", output_dir = NULL), "10 of 150 cells")
})

# ---- Legends state the cells drawn, not the metadata rows (sketched objects) --
test_that("UMAP and feature-plot legends count the cells drawn when a reduction holds only the sketch", {
  skip_if_not_installed("Seurat")
  o <- .cc_sketch_toy()
  SeuratObject::DefaultAssay(o) <- "sketch"
  o <- Seurat::NormalizeData(o, verbose = FALSE)
  sk <- paste0("c", 1:60)
  emb <- matrix(rnorm(120), 60, 2, dimnames = list(sk, c("umap_1", "umap_2")))
  o[["umap"]] <- SeuratObject::CreateDimReducObject(embeddings = emb, key = "umap_", assay = "sketch")
  ctx <- scSidekick:::.nk_legend_context(o, cells = scSidekick:::.nk_reduction_cells(o, "UMAP"),
                                         cells.from = "those with umap coordinates")
  expect_identical(ctx$n_obs, "60")
  expect_identical(ctx$n_total, "120")
  expect_match(scSidekick:::.nk_obs_sentence(ctx, reduction = "umap"),
               "60 cells \\(of the 120 in the object; those with umap coordinates\\)")
  # an object where every cell is drawn keeps the earlier wording
  ctx2 <- scSidekick:::.nk_legend_context(o)
  expect_null(ctx2$n_total)
  expect_identical(ctx2$n_obs, "120")
  pdf(NULL); on.exit(dev.off(), add = TRUE)
  o$ct2 <- ifelse(is.na(o$ct), "A", o$ct)
  p <- suppressMessages(suppressWarnings(PlotDimPlots(o, group.by = "ct2", reduction = "umap", split.by = NULL, output_dir = NULL)))
  expect_match(attr(p, "legend_text"), "60 cells \\(of the 120")
  # PlotFeature plots only the cells in the sketch assay and its legend says so
  td <- tempfile(); dir.create(td)
  suppressMessages(suppressWarnings(PlotFeature(o, features = "G1", group.by = "ct2", output_dir = td, file_name = "pf")))
  leg <- readLines(list.files(td, pattern = "[.]legend$", full.names = TRUE)[1])
  expect_match(paste(leg, collapse = " "), "across 60 cells \\(of the 120 in the object; the cells in the sketch assay\\)")
  # the other functions that plot values from an assay or a reduction
  leg_of <- function(expr) {
    d <- tempfile(); dir.create(d)
    eval(substitute(expr), list(d = d))
    paste(readLines(list.files(d, pattern = "[.]legend$", full.names = TRUE, recursive = TRUE)[1]), collapse = " ")
  }
  o$sp <- rep(c("x", "y"), 60)
  expect_match(leg_of(suppressMessages(suppressWarnings(
    PlotFeatureDistribution(o, feature = "G1", group.by = "ct2", output_dir = d)))), "60 cells \\(of the 120")
  expect_match(leg_of(suppressMessages(suppressWarnings(
    FastDotPlot(o, features = paste0("G", 1:3), group.by = "ct2", output_dir = d)))), "60 cells \\(of the 120")
  expect_match(leg_of(suppressMessages(suppressWarnings(
    StackedVlnPlot(o, features = paste0("G", 1:2), group.by = "ct2", output_dir = d)))), "60 cells \\(of the 120")
  # PlotPieUMAP failed on such an object ("replacement has 120 rows, data has 60")
  expect_match(leg_of(suppressMessages(suppressWarnings(
    PlotPieUMAP(o, group.by = "ct2", split.by = "sp", reduction = "umap", output_dir = d)))), "60 cells \\(of the 120")
  # a metadata summary still counts every cell
  expect_match(leg_of(suppressMessages(suppressWarnings(
    PlotComposition(o, group.by = "ct2", split.by = "sp", output_dir = d)))), "120 cells")
})

# ---- CheckSex reads the genes directly and checks missing / undetected markers --
.sex_toy <- function(xist = TRUE, ygenes = TRUE, drop = character(0)) {
  set.seed(11)
  sex_g <- c("XIST", "TSIX", "DDX3X", "KDM6A", "KDM5C", "DDX3Y", "UTY", "KDM5D", "RPS4Y1")
  g <- c(sex_g, paste0("G", 1:20)); n <- 160
  counts <- matrix(rpois(length(g) * n, 1), length(g), n, dimnames = list(g, paste0("c", 1:n)))
  smp <- rep(paste0("S", 1:4), each = 40); fem <- smp %in% c("S1", "S2")
  counts[c("DDX3Y", "UTY", "KDM5D", "RPS4Y1"), fem] <- 0          # females: no Y genes
  counts[c("XIST", "TSIX"), !fem] <- 0                            # males: no XIST
  counts[c("XIST"), fem] <- rpois(sum(fem), 6)
  if (!xist)   counts[c("XIST", "TSIX"), ] <- 0                   # XIST filtered / not captured
  if (!ygenes) counts[c("DDX3Y", "UTY", "KDM5D", "RPS4Y1"), ] <- 0
  counts <- counts[setdiff(rownames(counts), drop), ]
  o <- SeuratObject::CreateSeuratObject(methods::as(counts, "CsparseMatrix"))
  o <- Seurat::NormalizeData(o, verbose = FALSE)
  o$Sample <- smp; o$sex <- ifelse(fem, "F", "M")
  o
}

test_that("CheckSex gives the same calls and scores as before on an ordinary object", {
  skip_if_not_installed("Seurat")
  o <- .sex_toy()
  r <- suppressMessages(CheckSex(o, species = "human", plot = FALSE))
  expr <- Seurat::FetchData(o, vars = c("XIST", "TSIX", "DDX3Y", "UTY", "KDM5D", "RPS4Y1"), layer = "data")
  expect_equal(r$sex_score_f, round(rowMeans(expr[, c("XIST", "TSIX")]), 4), ignore_attr = TRUE)
  expect_equal(r$sex_score_m, round(rowMeans(expr[, c("DDX3Y", "UTY", "KDM5D", "RPS4Y1")]), 4), ignore_attr = TRUE)
  expect_true(all(r$sex_mismatch == FALSE))
  expect_identical(as.vector(tapply(r$predicted_sex, r$Sample, unique)), c("Female", "Female", "Male", "Male"))
})

test_that("CheckSex reports missing marker genes and uses the rest", {
  skip_if_not_installed("Seurat")
  o <- .sex_toy(drop = c("UTY", "KDM5D"))
  expect_message(r <- CheckSex(o, species = "human", plot = FALSE), "male gene\\(s\\) not in assay 'RNA': UTY, KDM5D")
  expect_identical(as.vector(tapply(r$predicted_sex, r$Sample, unique)), c("Female", "Female", "Male", "Male"))
})

test_that("CheckSex switches to X-paralogs when XIST is present but never detected and females are annotated", {
  skip_if_not_installed("Seurat")
  o <- .sex_toy(xist = FALSE)
  expect_message(r <- CheckSex(o, species = "human", plot = FALSE), "Switching to X-paralog female scoring")
  # in a cohort annotated all male, undetected XIST is expected and nothing switches
  m <- subset(o, cells = colnames(o)[o$sex == "M"])
  msgs <- testthat::capture_messages(CheckSex(m, species = "human", plot = FALSE))
  expect_false(any(grepl("Switching to X-paralog", msgs)))
})

test_that("CheckSex warns when no male marker is detected although samples are annotated male", {
  skip_if_not_installed("Seurat")
  o <- .sex_toy(ygenes = FALSE)
  expect_warning(suppressMessages(CheckSex(o, species = "human", plot = FALSE)), "male signal cannot be measured")
})

test_that("CheckSex reads the genes of the assay it is given and works on a sketch", {
  skip_if_not_installed("Seurat")
  o <- .sex_toy()
  sk <- colnames(o)[c(1:20, 41:60, 81:100)]                       # S4 has no cells in the sketch
  o[["sketch"]] <- SeuratObject::CreateAssay5Object(counts = SeuratObject::LayerData(o, layer = "counts")[, sk])
  o <- Seurat::NormalizeData(o, assay = "sketch", verbose = FALSE)
  td <- tempfile(); dir.create(td)
  expect_message(r <- CheckSex(o, species = "human", assay = "sketch", plot = FALSE, output_dir = td),
                 "holds 60 of the object's 160 cells")
  expect_true(all(is.na(r$sex_score_f[!colnames(r) %in% sk])))
  tb <- read.csv(file.path(td, "sex_check_summary.csv"))
  expect_identical(tb$N_Cells[match(paste0("S", 1:4), tb$Sample)], c(20L, 20L, 20L, 0L))
  expect_match(tb$Flag[tb$Sample == "S4"], "No cells of this sample in assay 'sketch'")
  expect_false(any(tb$Mismatch))
  # the panel is the assay's: a gene only in the sketch assay is found there
  expect_error(CheckSex(o, species = "human", assay = "nope", plot = FALSE), "not found")
})

# ---- Trajectory plots on a sketched object ----------------------------------
test_that("PlotTrajectory, PlotPseudotime and PlotFeatureTrend work on a sketched object and count the cells drawn", {
  skip_if_not_installed("Seurat")
  skip_if_not_installed("slingshot")
  o <- .cc_sketch_toy()
  SeuratObject::DefaultAssay(o) <- "sketch"
  o <- Seurat::NormalizeData(o, verbose = FALSE)
  o <- Seurat::ScaleData(o, features = rownames(o), verbose = FALSE)
  o <- suppressWarnings(Seurat::RunPCA(o, features = rownames(o), npcs = 5, verbose = FALSE))
  sk <- paste0("c", 1:60)
  emb <- matrix(rnorm(120), 60, 2, dimnames = list(sk, c("umap_1", "umap_2")))
  o[["umap"]] <- SeuratObject::CreateDimReducObject(embeddings = emb, key = "umap_", assay = "sketch")
  o$grp <- rep(c("A", "B", "C"), length.out = ncol(o))
  o <- suppressMessages(RunSlingshot(o, cluster.by = "grp", reduction = "pca", dims = 1:3,
                                     start.clus = "A", progress = FALSE))
  pt <- o$Slingshot_Pseudotime_1
  expect_true(all(is.na(pt[setdiff(colnames(o), sk)])))      # cells outside the sketch get no pseudotime
  n_pt <- sum(!is.na(pt))
  leg_of <- function(expr) {
    d <- tempfile(); dir.create(d)
    suppressMessages(suppressWarnings(eval(substitute(expr), list(d = d))))
    paste(readLines(list.files(d, pattern = "[.]legend$", full.names = TRUE, recursive = TRUE)[1]), collapse = " ")
  }
  pdf(NULL); on.exit(grDevices::dev.off(), add = TRUE)
  # the embedding holds 60 of the 120 cells: this used to fail with "differing number of rows"
  expect_match(leg_of(PlotTrajectory(o, reduction = "umap", group.by = "grp", output_dir = d)),
               "60 cells \\(of the 120 in the object; those with umap coordinates\\)")
  expect_match(leg_of(PlotTrajectory(o, reduction = "umap", group.by = "grp", split.by = "ct", output_dir = d)),
               "60 cells \\(of the 120 in the object; those with umap coordinates\\)")
  expect_match(leg_of(PlotPseudotime(o, pseudotime.by = "Slingshot_Pseudotime_1", group.by = "grp", output_dir = d)),
               paste0(n_pt, " cells \\(of the 120 in the object; those with a Slingshot_Pseudotime_1 value\\)"))
  # the sketch assay holds 60 of the 120 cells: this used to fail with "differing number of rows"
  expect_match(leg_of(PlotFeatureTrend(o, pseudotime.by = "Slingshot_Pseudotime_1", features = "G1",
                                       group.by = "grp", output_dir = d)),
               paste0(n_pt, " cells \\(of the 120 in the object; those with a Slingshot_Pseudotime_1 value\\)"))
})

test_that("CompareCellChat puts every object in one shared order, with p-values reordered alongside", {
  methods::setClass("FakeCCorder", slots = c(meta = "data.frame", idents = "factor", net = "list"))
  cells <- c("B", "A", "C")                                     # this object's own order
  pr <- array(1:18, c(3, 3, 2), dimnames = list(cells, cells, c("L1", "L2")))
  pv <- array(0.5, c(3, 3, 2), dimnames = dimnames(pr)); pv["A", "C", "L1"] <- 0.01
  grp <- factor(c("B", "B", "A", "C", "C", "C"), levels = cells)
  cc <- methods::new("FakeCCorder", meta = data.frame(group = grp), idents = grp, net = list(prob = pr, pval = pv))
  out <- scSidekick:::.cc_apply_order(cc, c("A", "B", "C", "D"))  # "D" is absent from this object
  expect_equal(levels(out@idents), c("A", "B", "C"))
  expect_equal(dimnames(out@net$prob)[1:2], list(c("A", "B", "C"), c("A", "B", "C")))
  expect_identical(dimnames(out@net$pval), dimnames(out@net$prob))
  expect_equal(length(table(out@idents)), nrow(out@net$prob))     # node sizes line up with rows
  kept <- out@net$prob; kept[out@net$pval > 0.05] <- 0            # the masking done when drawing
  expect_equal(which(kept != 0, arr.ind = TRUE)[, 1:2, drop = FALSE],
               matrix(c(1L, 3L), 1, dimnames = list("A", c("dim1", "dim2"))))
  expect_equal(kept["A", "C", "L1"], pr["A", "C", "L1"])
})

test_that("miQC runs through flexmix directly: reproducible, separates damaged cells, keeps the caller's RNG", {
  skip_if_not_installed("flexmix"); skip_if_not_installed("SeuratObject")
  set.seed(42)
  obj <- SeuratObject::pbmc_small
  n <- ncol(obj)
  damaged <- runif(n) < 0.15
  obj$percent.mt <- ifelse(damaged, rnorm(n, 25, 5), rnorm(n, 4, 1.5)) + 0.002 * obj$nFeature_RNA
  a <- .nk_run_miqc(obj, seed = 1L)
  b <- .nk_run_miqc(obj, seed = 1L)
  expect_identical(a$miQC.keep, b$miQC.keep)
  expect_true(all(c("miQC.probability", "miQC.keep") %in% colnames(a@meta.data)))
  expect_true(inherits(a@misc$flexmix_model, "flexmix"))
  # the discarded cells are the high-mitochondrial ones
  expect_gt(mean(a$percent.mt[a$miQC.keep == "discard"]), mean(a$percent.mt[a$miQC.keep == "keep"]))
  # one population only: falls back to the 99th percentile with a warning
  obj$percent.mt <- 5
  expect_warning(f <- .nk_run_miqc(obj, seed = 1L), "percentile")
  expect_true(all(f$miQC.keep == "keep"))
  # caller's random-number stream is untouched
  set.seed(99); r1 <- runif(1)
  set.seed(99); invisible(suppressWarnings(.nk_run_miqc(obj, seed = 5L))); r2 <- runif(1)
  expect_identical(r1, r2)
})

test_that("GitHub-only packages are not declared, and a missing one stops with its install command", {
  desc <- read.dcf(system.file("DESCRIPTION", package = "scSidekick"))
  deps <- paste(desc[, intersect(c("Imports", "Suggests", "Depends"), colnames(desc))], collapse = ",")
  for (pkg in c("CellChat", "copykat", "rcellmarker"))
    expect_false(grepl(paste0("\\b", pkg, "\\b"), deps))
  expect_false("Remotes" %in% colnames(desc))
  local_mocked_bindings(.nk_has_ext = function(pkg) FALSE)
  expect_error(.nk_need_ext("CellChat", "RunCellChat()"),
               'RunCellChat\\(\\) needs the .CellChat. package.*remotes::install_github\\("jinworks/CellChat"\\)')
  expect_error(.nk_need_ext("copykat", "RunCopyKAT()"), 'install_github\\("navinlabcode/copykat"\\)')
})

test_that("ExtractMethods describes a UMAP built from a stored neighbor object", {
  skip_if_not_installed("Seurat")
  obj <- suppressWarnings(QuickProcess(SeuratObject::pbmc_small, n.features = 100,
                                       n.pcs = 10, dims = 1:8))
  txt <- ExtractMethods(obj)$methods_text
  expect_match(txt, "UMAP was computed on the first 8 pca components (n.neighbors = 20",
               fixed = TRUE)
})

# -- Merged / split layers and BPCells ----------------------------------------

split_fixture <- function(bpcells = FALSE) {
  set.seed(5)
  m <- methods::as(matrix(rpois(100 * 40, 1), 100,
                          dimnames = list(paste0("G", 1:100), paste0("c", 1:40))), "CsparseMatrix")
  a <- m[1:90, seq(1, 39, 2)]; b <- m[11:100, seq(2, 40, 2)]   # each sample lacks 10 genes
  if (bpcells) {
    on_disk <- function(x) {
      d <- tempfile("bp"); BPCells::write_matrix_dir(methods::as(x, "IterableMatrix"), d)
      BPCells::open_matrix_dir(d)
    }
    a <- on_disk(a); b <- on_disk(b)
  }
  o <- merge(SeuratObject::CreateSeuratObject(a), SeuratObject::CreateSeuratObject(b))
  o$ct <- rep(c("x", "y"), 20); o$donor <- rep(c("d1", "d2", "d3", "d4"), 10)
  suppressWarnings(Seurat::NormalizeData(o, verbose = FALSE))
}

test_that("expression from unjoined layers matches JoinLayers(): all cells, all genes, object order", {
  skip_if_not_installed("Seurat")
  kinds <- c(FALSE, if (requireNamespace("BPCells", quietly = TRUE)) TRUE)
  for (bp in kinds) {
    o <- suppressMessages(suppressWarnings(split_fixture(bp)))
    joined <- SeuratObject::JoinLayers(o)
    ref <- as.matrix(methods::as(SeuratObject::LayerData(joined, layer = "data"), "dgCMatrix"))
    got <- as.matrix(.get_layer_data(o, layer = "data"))
    expect_identical(colnames(got), colnames(o))
    expect_setequal(rownames(got), rownames(ref))
    expect_equal(got[rownames(ref), colnames(ref)], ref, tolerance = 1e-6)

    genes <- c("G1", "G50", "G100")          # G1 and G100 exist in one sample only
    expect_equal(FilterGenesByPct(o, genes, group_by = "ct")$pct_table,
                 FilterGenesByPct(joined, genes, group_by = "ct")$pct_table, tolerance = 1e-6)
    pb <- function(x) suppressMessages(
      ComputePseudobulk(x, group.by = "donor", genes = genes))@misc$pseudobulk[[1]]
    expect_equal(pb(o), pb(joined), tolerance = 1e-6)
  }
})

test_that("inherited analysis_params.json comes from at most two folders up", {
  root <- tempfile("params"); deep <- file.path(root, "a", "b", "c")
  dir.create(deep, recursive = TRUE)
  json <- file.path(root, "analysis_params.json")
  writeLines("{}", json)
  expect_null(.find_params_json(deep))                          # three levels up
  expect_equal(normalizePath(.find_params_json(dirname(deep))), normalizePath(json))
  expect_null(.find_params_json(root, include.self = FALSE))
})

test_that("a heatmap with no signal or a single value can still be drawn", {
  skip_if_not_installed("ComplexHeatmap")
  cells <- c("A", "B")
  fake <- function(v) {
    p <- array(0, c(2, 2, 1), dimnames = list(cells, cells, "P1")); p[1, 2, 1] <- v
    methods::setClass("nkFakeCC", methods::representation(netP = "list", net = "list"),
                      where = environment())
    methods::new("nkFakeCC", netP = list(prob = p), net = list(prob = p))
  }
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  for (v in c(0, 0.4))
    expect_no_error(ComplexHeatmap::draw(.cc_heatmap(fake(v), signaling = "P1")))
})

test_that("RunCellChat counts the analyzed cells and survives conditions with no usable cells", {
  skip_if_not_installed("CellChat"); skip_if_not_installed("presto"); skip_on_cran()
  set.seed(11)
  genes <- unique(c("TGFB1", "TGFBR1", "TGFBR2", "CXCL12", "CXCR4", "MIF", "CD74", "CD44"))
  n <- c(full = 90L, tiny = 14L)
  meta <- data.frame(grp = rep(names(n), n),
                     ct = c(rep(c("A", "B", "C"), each = 30), rep(c("A", "B"), each = 7)),
                     row.names = paste0("c", seq_len(sum(n))))
  genes <- c(genes, paste0("F", 1:40))
  mu <- matrix(1, length(genes), nrow(meta), dimnames = list(genes, rownames(meta)))
  mu[c("TGFB1", "CXCL12", "MIF"), meta$ct == "A"] <- 12          # ligands from A
  mu[c("TGFBR1", "TGFBR2", "CXCR4", "CD74", "CD44"), meta$ct == "B"] <- 12
  mat <- matrix(rpois(length(mu), mu), length(genes), dimnames = dimnames(mu))
  o <- suppressWarnings(SeuratObject::CreateSeuratObject(
    methods::as(mat, "CsparseMatrix"), meta.data = meta))
  o <- Seurat::NormalizeData(o, verbose = FALSE)
  out <- tempfile("cc")
  expect_identical(formals(RunCellChat)$min.cells, 10L)
  res <- NULL
  utils::capture.output(res <- suppressWarnings(suppressMessages(RunCellChat(
    o, cell.by = "ct", group.by = "grp", output_dir = out, run.patterns = FALSE))))
  expect_setequal(names(res), c("full", "tiny"))
  expect_equal(sum(res$tiny@net$count), 0)                       # 7 cells per type
  js <- jsonlite::read_json(file.path(out, "analysis_params.json"), simplifyVector = TRUE)
  expect_equal(js$n_cells_final, 104)
  expect_equal(js$cellchat_cells_per_group$tiny, 14)
  expect_equal(js$cellchat_assay, "RNA")
  expect_match(js$cellchat_methods_text, "used 104 cells")
  expect_match(js$cellchat_methods_text, "'RNA' assay")
  legend <- list.files(file.path(out, "full"), "Number of Interactions.*legend", full.names = TRUE)
  expect_match(paste(readLines(legend[1]), collapse = " "), "\\(90 cells")
  rank <- tempfile("rank")
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  expect_no_error(utils::capture.output(suppressMessages(
    RankCellChatPathways(res, output_dir = rank))))
  expect_no_error(utils::capture.output(suppressMessages(
    RankCellChatPathways(res["full"], output_dir = rank))))
})

test_that("RunGSEA_pseudobulk accepts the list returned by an earlier call as pseudobulk =", {
  skip_on_cran(); skip_if_not_installed("Seurat"); skip_if_not_installed("edgeR"); skip_if_not_installed("limma"); skip_if_not_installed("fgsea")
  toy <- .pb_toy(); od1 <- tempfile("pbfirst"); od2 <- tempfile("pbagain")
  args <- list(group.by = "celltype", sample.by = "donor", contrast.by = "condition", gene_sets = .pb_sets,
               species = "human", run.ssgsea = FALSE, min.cells = 5L, min.samples.per.group = 3L, timestamp = FALSE)
  first  <- suppressWarnings(suppressMessages(do.call(RunGSEA_pseudobulk, c(list(seurat_object = toy$obj, output_dir = od1), args))))
  expect_message(
    second <- suppressWarnings(do.call(RunGSEA_pseudobulk, c(list(seurat_object = NULL, pseudobulk = first, output_dir = od2), args))),
    "Reusing precomputed pseudobulk")
  key <- function(g) sort(paste(g$cell_type, g$contrast, g$pathway))
  expect_equal(key(second$gsea), key(first$gsea))                          # same cell types, contrasts and pathways
  expect_gt(stats::cor(second$gsea$NES[order(paste(second$gsea$cell_type, second$gsea$contrast, second$gsea$pathway))],
                       first$gsea$NES[order(paste(first$gsea$cell_type, first$gsea$contrast, first$gsea$pathway))]), 0.95)  # fgsea permutes, so NES is close, not identical
  expect_equal(as.matrix(second$pseudobulk), as.matrix(first$pseudobulk))
})

test_that("every named argument in a vignette call is a real argument of that function", {
  skip_on_cran()
  vdir <- file.path(testthat::test_path("..", ".."), "vignettes")
  if (!dir.exists(vdir)) vdir <- system.file("doc", package = "scSidekick")      # installed copy, when there is one
  files <- list.files(vdir, "[.]Rmd$", full.names = TRUE)
  skip_if(length(files) == 0, "vignette sources are not available")
  ex <- getNamespaceExports("scSidekick"); ns <- asNamespace("scSidekick"); bad <- character(0)
  walk <- function(cl, where) {
    if (!is.call(cl)) return(invisible())
    fn <- cl[[1]]
    if (is.symbol(fn) && as.character(fn) %in% ex) {
      fm <- names(formals(get(as.character(fn), ns))); nm <- names(cl)[-1]; nm <- nm[!is.na(nm) & nzchar(nm)]
      if (!"..." %in% fm) {
        unknown <- nm[!vapply(nm, function(a) any(startsWith(fm, a)), TRUE)]
        if (length(unknown)) bad <<- c(bad, sprintf("%s: %s() has no argument %s", where, as.character(fn), paste(unknown, collapse = ", ")))
      }
    }
    for (i in seq_along(cl)) if (is.call(cl[[i]])) walk(cl[[i]], where)
  }
  for (f in files) {
    L <- readLines(f, warn = FALSE); st <- grep("^```\\{r", L); en <- grep("^```\\s*$", L)
    for (s in st) {
      e <- en[en > s][1]; if (is.na(e) || e == s + 1) next
      for (cl in parse(text = L[(s + 1):(e - 1)], keep.source = FALSE)) walk(cl, basename(f))
    }
  }
  expect_equal(bad, character(0))
})

# ---- RunGSEA: cut-off result files and unmatched gene identifiers ------------
.gsea_toy <- function() {
  set.seed(1); ng <- 300; nc <- 160
  grp <- rep(c("A", "B"), each = nc / 2)
  cts <- matrix(rpois(ng * nc, 1), ng, nc, dimnames = list(paste0("G", 1:ng), paste0("c", 1:nc)))
  cts[1:25, grp == "A"] <- cts[1:25, grp == "A"] + rpois(25 * (nc / 2), 4)
  obj <- SeuratObject::CreateSeuratObject(cts); obj$g <- grp
  Seurat::NormalizeData(obj, verbose = FALSE)
}

test_that("RunGSEA(resume = TRUE) recomputes a result CSV that was cut off, and reuses a complete one", {
  skip_on_cran(); skip_if_not_installed("Seurat"); skip_if_not_installed("presto"); skip_if_not_installed("fgsea")
  obj <- .gsea_toy()
  sets <- list(setA = paste0("G", 1:20), setB = paste0("G", 101:120), setC = paste0("G", 201:220))
  od <- tempfile("gsea_resume")
  run <- function(resume) {
    msg <- character()
    res <- withCallingHandlers(
      suppressWarnings(RunGSEA(obj, group.by = "g", split.by = NULL, gene_sets = sets, output_dir = od,
                               top_n = 2, resume = resume, autosave = FALSE)),
      message = function(m) { msg <<- c(msg, conditionMessage(m)); invokeRestart("muffleMessage") })
    list(res = res, msg = msg)
  }
  run(FALSE)
  csv <- list.files(od, pattern = " A All All[.]csv$", recursive = TRUE, full.names = TRUE)
  expect_length(csv, 1L)
  full <- utils::read.csv(csv, row.names = 1)
  expect_equal(nrow(full), 3L)
  writeLines(readLines(csv)[1:2], csv)                       # header and one row: a write that was cut off
  unlink(list.files(od, pattern = "Heatmap[.]pdf$", recursive = TRUE, full.names = TRUE))
  again <- run("last")
  expect_true(any(grepl("Cluster A: saved CSV is incomplete \\(1 of 3 gene sets\\)", again$msg)))
  expect_true(any(grepl("Cluster B: CSV cached", again$msg)))
  expect_equal(nrow(utils::read.csv(csv, row.names = 1)), 3L)
})

test_that("RunGSEA stops when no gene set gene is in the data, and warns when few are", {
  skip_on_cran(); skip_if_not_installed("Seurat"); skip_if_not_installed("presto"); skip_if_not_installed("fgsea")
  obj <- .gsea_toy()
  run <- function(sets) suppressMessages(RunGSEA(obj, group.by = "g", split.by = NULL, gene_sets = sets,
                                                 output_dir = NULL, top_n = 2, autosave = FALSE))
  expect_error(run(list(x = paste0("ENSG", 1:20))), "None of the 20 genes in the gene sets are in your data")
  w <- testthat::capture_warnings(run(list(x = c(paste0("G", 1:12), paste0("Other", 1:28)))))
  expect_true(any(grepl("Only 12 of 40 genes", w)))
  w <- testthat::capture_warnings(run(list(x = paste0("G", 1:20))))
  expect_false(any(grepl("genes in the gene sets", w)))
})

# ---- SummarizePathways: cell types with spaces, and split.by levels -----------
test_that("SummarizePathways reads whole cell type names and keeps split levels apart", {
  res <- data.frame(pathway = c("GOBP_A", "GOBP_B"), pval = c(0.001, 0.002), padj = c(0.01, 0.02),
                    NES = c(2.1, -1.8), size = c(20L, 30L), leadingEdge = c("g1", "g2"))
  cells <- c("EC arterial", "EC venous", "Smooth muscle FAM83D+")
  for (with_cache in c(TRUE, FALSE)) {
    root <- tempfile("sp_"); lab <- file.path(root, "RunGSEA_20260101-000000", "All")
    dir.create(file.path(lab, "GOBP"), recursive = TRUE)
    splits <- if (with_cache) c("AD", "Not AD") else c("Female", "Male")   # one-word levels without a cache
    for (sp in splits) {
      if (with_cache) saveRDS(1, file.path(lab, paste0("de_cache_", sp, "_All.rds")))
      for (ct in cells) {
        res$NES <- res$NES + runif(1, 0, 0.1)                              # no two files identical
        utils::write.csv(res, file.path(lab, "GOBP", paste("GOBP", ct, sp, "All.csv")))
      }
    }
    out <- suppressMessages(suppressWarnings(SummarizePathways(file.path(root, "RunGSEA_20260101-000000"))))
    expect_setequal(out$inventory$cell_type, cells)
    expect_setequal(out$inventory$contrast, splits)
  }
})

# ---- ExtractMethods reports the QC that ran --------------------------------
test_that("ExtractMethods reports QC steps and whether flagged cells remain", {
  skip_if_not_installed("Seurat")
  obj <- SeuratObject::pbmc_small
  obj$Sample <- "S1"
  obj$DoubletStatus <- rep(c("doublet", "singlet"), c(3, ncol(obj) - 3))
  obj@misc$scSidekick_params <- list(
    qc_steps = data.frame(sample = "S1", step = c("doublet detection", "miQC"),
                          status = c("completed", "skipped"),
                          detail = c("scDblFinder, expected doublet rate 0.027", "package 'flexmix' is not installed")),
    qc_params = list(min.features = 200L, miqc_posterior = 0.95, doublet_rate = NULL))

  txt <- ExtractMethods(obj)$methods_text
  expect_match(txt, "Cells with fewer than 200 detected genes were excluded")
  expect_match(txt, "Doublets were identified with scDblFinder \\(expected doublet rate 1% per 1,000 cells\\) in each sample")
  expect_match(txt, "Low-quality cell detection with miQC was not performed \\(package 'flexmix' is not installed\\)")
  expect_match(txt, "Cells flagged by this step remain in the analyzed data \\(doublets: 3\\)")

  kept <- subset(obj, cells = colnames(obj)[obj$DoubletStatus == "singlet"])
  expect_match(ExtractMethods(kept)$methods_text, "No cells flagged by this step remain")
})

test_that("a miQC percentile fallback is not described as a mixture model", {
  skip_if_not_installed("Seurat"); skip_if_not_installed("flexmix")
  obj <- SeuratObject::pbmc_small
  obj$percent.mt <- 0
  out <- suppressWarnings(suppressMessages(scSidekick:::.nk_run_miqc(obj)))
  expect_equal(out@misc$nk_miqc_method, "percentile")

  obj$Sample <- "S1"
  obj@misc$scSidekick_params <- list(
    qc_steps = data.frame(sample = "S1", step = "miQC", status = "completed",
                          detail = "99th percentile of percent.mt (mixture model not fitted), 13 mito genes"),
    qc_params = list(miqc_posterior = 0.95))
  expect_match(ExtractMethods(obj)$methods_text, "the miQC mixture model could not be fitted")
})

test_that("a resumed load keeps the QC record", {
  skip_on_cran(); skip_if_not_installed("Seurat")
  td <- tempfile("tenx"); d <- file.path(td, "S1"); dir.create(d, recursive = TRUE)
  set.seed(5); ng <- 100; nc <- 60
  cnt <- matrix(rpois(ng * nc, 2), ng, nc)
  genes <- paste0("G", seq_len(ng))
  mm <- tempfile(fileext = ".mtx"); Matrix::writeMM(Matrix::Matrix(cnt, sparse = TRUE), mm)
  gz <- function(from, to) { x <- readBin(from, "raw", file.size(from)); con <- gzfile(to, "wb"); writeBin(x, con); close(con) }
  gz(mm, file.path(d, "matrix.mtx.gz"))
  con <- gzfile(file.path(d, "barcodes.tsv.gz"), "w"); writeLines(paste0("AAAC", seq_len(nc), "-1"), con); close(con)
  con <- gzfile(file.path(d, "features.tsv.gz"), "w"); writeLines(paste(genes, genes, "Gene Expression", sep = "\t"), con); close(con)
  load_once <- function() suppressWarnings(suppressMessages(LoadSamplesRNA(
    sample_ids = "S1", data_paths = d, input_type = "10x_dir", output_dir = file.path(td, "qc"),
    robj_dir = file.path(td, "robj"), resume = TRUE, save_individual = TRUE,
    min.features = 5L, run_doublet = FALSE, run_miqc = TRUE, mt_pattern = "^NOMITO-")))
  first  <- load_once()@misc$scSidekick_params$qc_steps
  second <- load_once()@misc$scSidekick_params$qc_steps
  expect_equal(nrow(first), 1L)
  expect_equal(second, first)
})

# ---- UMAP legend wording ----------------------------------------------------
test_that("the UMAP legend says where the cluster numbers are shown", {
  skip_if_not_installed("Seurat")
  obj <- SeuratObject::pbmc_small
  p <- PlotDimPlots(obj, group.by = "RNA_snn_res.1", reduction = "tsne", number_labels = TRUE)
  expect_match(attr(p, "legend_text"), "the groups are numbered in the legend", fixed = TRUE)
  expect_false(grepl("show_labels", attr(p, "legend_text")))
})

test_that("PrepObject keeps every cell and applies new colors or order", {
  obj <- suppressWarnings(SeuratObject::pbmc_small)
  quiet <- function(x) suppressMessages(x)

  one <- quiet(PrepObject(obj, variables = "groups", var_levels = list(groups = "g2")))
  expect_false(anyNA(one$groups))
  expect_identical(levels(one$groups), c("g2", "g1"))

  part <- quiet(PrepObject(obj, variables = "groups", custom_colors = list(groups = c(g1 = "red"))))
  expect_identical(unname(GetColors(part, "groups")["g1"]), "red")

  first <- quiet(PrepObject(obj, variables = "groups"))
  again <- quiet(PrepObject(first, variables = "groups",
                            custom_colors = list(groups = c(g1 = "red", g2 = "blue"))))
  expect_identical(unname(GetColors(again, "groups")), c("red", "blue"))

  flipped <- quiet(PrepObject(again, variables = "groups", var_levels = list(groups = c("g2", "g1"))))
  expect_identical(unname(GetColors(flipped, "groups")), c("blue", "red"))
})

test_that("summarize_r_session creates a missing output folder", {
  history_file <- tempfile(fileext = ".Rhistory")
  writeLines(c("x <- 1", "x + 1"), history_file)
  out <- file.path(tempfile(), "session_report")
  res <- suppressMessages(summarize_r_session(rhistory = history_file, output_dir = out, open = FALSE))
  expect_true(file.exists(res$md))
  expect_true(file.exists(res$r))
})

test_that("PlotMetaSummary plots numeric variables from a donor data frame", {
  donors <- data.frame(donor = paste0("D", 1:6), group = rep(c("a", "b"), each = 3),
                       age = c(61, 70, 75, 58, 66, 72))
  cells <- donors[rep(1:6, c(5, 1, 1, 1, 1, 1)), ]
  plot_of <- function(d) suppressMessages(PlotMetaSummary(
    d, id_column = "donor", variables = "age", fill_variable = "group",
    return_flextable = FALSE))
  expect_no_warning(p <- plot_of(donors))
  expect_false(is.null(p))
  # repeated rows count once: each donor gives one value
  expect_equal(nrow(plot_of(cells)$data), 6)
})

test_that("plots and logs create an output folder that does not exist yet", {
  o <- SeuratObject::pbmc_small
  o[["umap"]] <- SeuratObject::CreateDimReducObject(
    SeuratObject::Embeddings(o, "tsne"), key = "UMAP_", assay = "RNA")
  sets <- list(a = c("CD3E", "CD3D"), b = c("MS4A1", "CD79A"),
               c = c("LYZ", "CD14"), d = c("NKG7", "GNLY"))
  new_folder <- function() file.path(tempfile(), "figures")
  quietly <- function(x) suppressWarnings(suppressMessages(x))

  d <- new_folder()
  quietly(PlotFeaturePlots(o, features = "CD3E", output_dir = d))
  expect_gt(length(list.files(d, "[.]pdf$")), 0)

  d <- new_folder()
  quietly(PlotPathwayButterfly(o, gene_sets = sets, quadrant_order = names(sets),
                               group.by = "RNA_snn_res.1", output_dir = d))
  expect_gt(length(list.files(d, "[.]pdf$", recursive = TRUE)), 0)

  d <- new_folder()
  quietly(log_analysis_params(o, output_dir = d))
  expect_true(file.exists(file.path(d, "analysis_params.json")))
})
