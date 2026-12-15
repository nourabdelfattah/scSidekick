# =============================================================================
# .nk_vignette_require_data()
# Vignette-build-only helper (called as scSidekick:::.nk_vignette_require_data
# from a chunk near the top of any vignette that loads a SeuratData demo
# dataset). A missing SeuratData / dataset package used to hard-crash the
# whole `R CMD INSTALL --build-vignettes` with an opaque knitr error; this
# turns it into a clean skip instead:
#   - sets the document's default chunk eval to FALSE so the rest of that
#     vignette is skipped rather than erroring on an undefined object, and
#   - prints (via cat(), so call this from a results='asis' chunk) a visible
#     note explaining which dataset is missing and how to install it.
# Returns TRUE/FALSE (invisibly) so a vignette with an explicit eval = TRUE
# override on one chunk (opts_chunk$set() alone won't touch that) can pass
# eval = <the returned value> there instead.
# =============================================================================
.nk_vignette_require_data <- function(dataset) {
  # system.file() checks installation without loading the package, so
  # SeuratData does not have to be a declared dependency of scSidekick.
  ok <- nzchar(system.file(package = "SeuratData")) &&
    nzchar(system.file(package = paste0(dataset, ".SeuratData")))
  if (!ok) {
    if (requireNamespace("knitr", quietly = TRUE))
      knitr::opts_chunk$set(eval = FALSE)
    cat(sprintf(paste0(
      "\n> **Skipped: this vignette needs the `%s` SeuratData demo dataset, ",
      "which is not installed here.** Install it and re-render:\n>\n",
      "> ```r\n",
      "> if (!requireNamespace(\"remotes\", quietly = TRUE)) install.packages(\"remotes\")\n",
      "> remotes::install_github(\"satijalab/seurat-data\")\n",
      "> SeuratData::InstallData(\"%s\")\n",
      "> ```\n\n"),
      dataset, dataset))
  }
  invisible(ok)
}


# Methods sentences for what LoadSamplesRNA() recorded about loading and QC:
# the steps that ran, were skipped or failed, and whether any flagged cells are
# still in the object. It does not guess how or when cells were removed.
.nk_qc_sentences <- function(seurat_object, unit_label = "cells") {
  rec    <- tryCatch(seurat_object@misc$scSidekick_params, error = function(e) NULL)
  steps  <- rec$qc_steps
  params <- rec$qc_params
  out    <- character(0)

  min_feat <- params$min.features
  if (!is.null(min_feat) && min_feat > 0)
    out <- sprintf("%s%s with fewer than %s detected genes were excluded when the counts were loaded.",
                   toupper(substring(unit_label, 1, 1)), substring(unit_label, 2),
                   format(min_feat, big.mark = ","))
  if (is.null(steps) || !nrow(steps)) return(out)

  meta    <- seurat_object@meta.data
  present <- unique(as.character(meta$Sample))
  if (any(steps$sample %in% present)) {
    steps <- steps[steps$sample %in% present, , drop = FALSE]
  } else {
    present <- unique(steps$sample)
  }
  n_samples <- length(present)
  samples   <- function(k) paste(k, if (k == 1L) "sample" else "samples")

  describe <- function(step, verb, noun, detail) {
    x <- steps[steps$step == step, , drop = FALSE]
    if (!nrow(x)) return(character(0))
    done    <- x[x$status == "completed", , drop = FALSE]
    skipped <- x[x$status == "skipped", , drop = FALSE]
    failed  <- x[x$status == "failed", , drop = FALSE]
    if (nrow(skipped) == n_samples)
      return(sprintf("%s was not performed (%s).", noun,
                     paste(unique(skipped$detail), collapse = "; ")))
    s <- character(0)
    if (nrow(done))
      s <- sprintf("%s %s %s.", verb, detail(done),
                   if (nrow(done) == n_samples) "in each sample"
                   else sprintf("in %d of %s", nrow(done), samples(n_samples)))
    if (nrow(skipped))
      s <- c(s, sprintf("%s was skipped for %s (%s).", noun, samples(nrow(skipped)),
                        paste(unique(skipped$detail), collapse = "; ")))
    if (nrow(failed))
      s <- c(s, sprintf("%s failed for %s.", noun, samples(nrow(failed))))
    s
  }

  rate <- if (is.null(params$doublet_rate)) "1% per 1,000 cells"
          else sprintf("%.3g", params$doublet_rate)
  out <- c(out, describe(
    "doublet detection", "Doublets were identified with", "Doublet detection",
    function(done) sprintf("scDblFinder (expected doublet rate %s)", rate)))
  out <- c(out, describe(
    "miQC", "Low-quality cells were identified with", "Low-quality cell detection with miQC",
    function(done) {
      fallback <- grepl("percentile", done$detail)
      mixture  <- sprintf("miQC (posterior cutoff %.3g)", params$miqc_posterior %||% 0.95)
      cutoff   <- "a 99th percentile cutoff on the mitochondrial percentage, because the miQC mixture model could not be fitted"
      if (!any(fallback)) mixture
      else if (all(fallback)) cutoff
      else sprintf("%s, or for %s %s,", mixture, samples(sum(fallback)), cutoff)
    }))

  # Are any of the flagged cells still in the object being described?
  ran  <- function(step) any(steps$step == step & steps$status == "completed")
  left <- c(
    doublets      = if (ran("doublet detection") && "DoubletStatus" %in% names(meta))
                      sum(meta$DoubletStatus == "doublet", na.rm = TRUE),
    "low quality" = if (ran("miQC") && "miQC.keep" %in% names(meta))
                      sum(meta$miQC.keep == "discard", na.rm = TRUE))
  if (length(left)) {
    by <- if (length(left) > 1L) "these steps" else "this step"
    out <- c(out, if (sum(left) == 0)
      sprintf("No %s flagged by %s remain in the analyzed data.", unit_label, by)
    else
      sprintf("%s%s flagged by %s remain in the analyzed data (%s).",
              toupper(substring(unit_label, 1, 1)), substring(unit_label, 2), by,
              paste0(names(left), ": ", format(left, big.mark = ",", trim = TRUE),
                     collapse = "; ")))
  }
  out
}


# =============================================================================
# scSidekick utility functions
#
# Includes the package-wide null-coalescing operator %||% used throughout.
#
# ExtractMethods - reads seurat_object@commands to auto-generate a methods paragraph
#                  summarizing preprocessing, integration, clustering, and
#                  dimensionality reduction steps.
#
# InspectPlot    - inspects a ggplot2 object and returns a plain-text
#                  description of what was plotted (geom types, aesthetic
#                  mappings, faceting, scales). For scSidekick functions the
#                  description is attached as attr(plot, "legend_text").
# =============================================================================

# Package-wide null-coalescing operator (not exported - internal only)
# Usage: a %||% b  ->  returns a if non-NULL, else b
`%||%` <- function(a, b) if (!is.null(a)) a else b


# =============================================================================
# Legend-context helpers
#
# These three helpers cooperate to build the standardized opening sentence
# in every .write_legend_sidecar() call:
#
#   .nk_unit_label()     -- "cells" / "nuclei" / "spots" / "bins" from assay_type
#   .nk_warn_donor()     -- one-time message when donor.by is not set in PrepObject
#   .nk_legend_context() -- bundles count + donor info into a list
#   .nk_obs_sentence()   -- assembles the human-readable preamble string
# =============================================================================

# Map the assay_type vocabulary (same as log_analysis_params) to a unit label.
.nk_unit_label <- function(seurat_object) {
  at <- .nk_setting(seurat_object, "assay_type") %||%
        tryCatch(seurat_object@misc$scSidekick_params$assay_type,
                 error = function(e) NULL)
  switch(at %||% "",
    "snRNAseq"   = ,
    "snRNA-seq"  = "nuclei",
    "VisiumHD"   = "bins",
    "Visium"     = ,
    "Spatial"    = "spots",
    "cells"   # default: scRNAseq, Xenium, ATAC, multiome, unrecognized
  )
}

# Emit a once-per-session warning when donor.by is not configured.
.nk_warn_donor <- function(seurat_object) {
  if (!is.null(.nk_setting(seurat_object, "donor.by"))) return(invisible(NULL))
  if (isTRUE(.nk_session_state$donor_warned))           return(invisible(NULL))
  message("scSidekick: Set `donor.by` in PrepObject() to include sample counts ",
          "in figure legends and methods text.")
  .nk_session_state$donor_warned <- TRUE
  invisible(NULL)
}

# Seurat::VlnPlot fails with "'S4SXP': should not happen" when an older Seurat
# (5.2.x and earlier) meets ggplot2 >= 4. Re-raise that one error with what to do
# about it; every other error passes through untouched.
.nk_vln_stop <- function(e) {
  msg <- conditionMessage(e)
  if (grepl("S4SXP", msg, fixed = TRUE)) {
    v <- function(pkg) tryCatch(as.character(utils::packageVersion(pkg)),
                                error = function(err) "?")
    stop("Seurat::VlnPlot failed (", msg, ").\n",
         "This is a known incompatibility between older Seurat releases and ggplot2 4.x ",
         "(installed: Seurat ", v("Seurat"), ", ggplot2 ", v("ggplot2"), ").\n",
         "Please update Seurat: install.packages(\"Seurat\") (Seurat 5.5.1 works with ",
         "ggplot2 4.x), or install ggplot2 3.5.x.", call. = FALSE)
  }
  stop(e)
}

# Append the number of cells per level to legend labels: "Microglia (12,345)".
# `labels` is a named character vector (names = levels); `x` holds the group of
# every plotted cell, so the counts follow whatever subset is on the plot.
.nk_count_labels <- function(labels, x, big.mark = ",") {
  n <- table(factor(as.character(x), levels = names(labels)))
  n <- format(as.integer(n[names(labels)]), big.mark = big.mark, trim = TRUE)
  stats::setNames(paste0(labels, " (", n, ")"), names(labels))
}

# Build the context list used by .nk_obs_sentence().
# Counts donors at plot time (not PrepObject time) so subsetting is reflected.
.nk_legend_context <- function(seurat_object, cells = NULL, cells.from = NULL) {
  # `cells`: the cells a figure actually draws, when that can be fewer than the
  # object holds. After SketchData() the metadata keeps every cell but the
  # sketch assay and its reductions hold only the sketched ones, so counting
  # ncol(seurat_object) would state the wrong number in the legend.
  unit     <- .nk_unit_label(seurat_object)
  n_all    <- ncol(seurat_object)
  cells    <- if (is.null(cells)) NULL else intersect(cells, colnames(seurat_object))
  n_used   <- if (is.null(cells)) n_all else length(cells)
  n_obs    <- format(n_used, big.mark = ",")
  obj_name <- .nk_setting(seurat_object, "object_name") %||% ""
  don_col  <- .nk_setting(seurat_object, "donor.by")
  n_donors <- if (!is.null(don_col) &&
                  don_col %in% colnames(seurat_object@meta.data)) {
    dv <- seurat_object@meta.data[[don_col]]
    if (!is.null(cells)) dv <- dv[match(cells, colnames(seurat_object))]
    length(unique(dv))
  } else NULL
  list(unit       = unit,
       n_obs      = n_obs,
       n_total    = if (n_used < n_all) format(n_all, big.mark = ",") else NULL,
       cells.from = cells.from,
       obj_name   = obj_name,
       don_col    = don_col,
       n_donors   = n_donors)
}

# Cells that hold the values a figure plots, from feature sources such as
# "assay:sketch" or "metadata" (the src_map / source entries the plotting
# functions keep). Returns list(cells, from); cells is NULL when no feature
# comes from an assay (metadata covers every cell).
.nk_source_cells <- function(seurat_object, sources) {
  a <- unique(sub("^assay:", "", sources[startsWith(as.character(sources), "assay:")]))
  a <- a[a %in% SeuratObject::Assays(seurat_object)]
  if (!length(a)) return(list(cells = NULL, from = NULL))
  cells <- Reduce(intersect, lapply(a, function(x) colnames(seurat_object[[x]])))
  list(cells = cells,
       from  = paste0("the cells in the ", paste(a, collapse = " and "), " assay"))
}

# Same, for one assay (NULL = the default assay).
.nk_assay_cells <- function(seurat_object, assay = NULL)
  .nk_source_cells(seurat_object,
                   paste0("assay:", assay %||% SeuratObject::DefaultAssay(seurat_object)))

# Legend context for figures that plot values from an assay.
.nk_assay_context <- function(seurat_object, assay = NULL, sources = NULL) {
  sc <- if (!is.null(sources)) .nk_source_cells(seurat_object, sources)
        else .nk_assay_cells(seurat_object, assay)
  .nk_legend_context(seurat_object, cells = sc$cells, cells.from = sc$from)
}

# " (of the N in the object; <which cells>)" when a figure uses fewer cells
# than the object holds, else "".
.nk_subset_note <- function(ctx)
  if (is.null(ctx$n_total)) "" else
    paste0(" (of the ", ctx$n_total, " in the object; ",
           ctx$cells.from %||% "the cells used here", ")")

# Cells that have coordinates in a reduction (case-insensitive name), or NULL
# when the reduction is not found. Used to count the cells a 2-D plot draws.
.nk_reduction_cells <- function(seurat_object, reduction) {
  if (is.null(reduction)) return(NULL)
  avail <- SeuratObject::Reductions(seurat_object)
  hit   <- avail[tolower(avail) == tolower(reduction)]
  if (length(hit) == 0L) return(NULL)
  rownames(SeuratObject::Embeddings(seurat_object, hit[1]))
}

# Build the opening preamble sentence from a context list.
# Returns a character string ending without a period (caller adds punctuation).
#
# Example output:
#   "UMAP projections of 8,691 cells from 36 samples [MouseBrain],
#    color-coded by seurat_clusters, split by Group"
.nk_obs_sentence <- function(ctx,
                              reduction = NULL,
                              group.by  = NULL,
                              split.by  = NULL,
                              row.by    = NULL) {
  red_part <- if (!is.null(reduction) && nzchar(reduction))
    paste0(toupper(reduction), " projections of ")
  else
    "Visualization of "

  donor_part <- if (!is.null(ctx$n_donors))
    paste0(" from ", format(ctx$n_donors, big.mark = ","), " samples")
  else ""

  name_part <- if (nchar(ctx$obj_name) > 0)
    paste0(" [", ctx$obj_name, "]")
  else ""

  subset_part <- .nk_subset_note(ctx)

  base <- paste0(red_part, ctx$n_obs, " ", ctx$unit, subset_part, donor_part, name_part)

  if (!is.null(group.by) && length(group.by) > 0)
    base <- paste0(base, ", color-coded by ",
                   paste(group.by, collapse = " and "))

  if (!is.null(split.by) && !is.null(row.by))
    base <- paste0(base, ", split by ", split.by, " (columns) and ",
                   row.by, " (rows)")
  else if (!is.null(split.by))
    base <- paste0(base, ", split by ", split.by)
  else if (!is.null(row.by))
    base <- paste0(base, ", with rows grouped by ", row.by)

  base
}


# -- Sleep prevention helpers --------------------------------------------------
# .nk_caffeinate() / .nk_decaffeinate() keep the machine awake during long
# computations (CellChat, GSEA, annotation, etc.).
#
# macOS:   spawns `caffeinate -i -w <R PID>` (built-in since 10.8). The -w
#            flag auto-exits caffeinate when this R process exits, so cleanup
#            is guaranteed even if on.exit() is skipped due to a crash.
# Windows: uses processx (widely available; dep of devtools/pkgdown/usethis)
#            to run a hidden PowerShell loop calling SetThreadExecutionState
#            every 30 s. Falls back silently if processx is absent.
# Linux:   no-op (servers don't sleep; desktop users can set a global
#            inhibitor via systemd-inhibit externally if needed).
#
# All failure paths return NULL. .nk_decaffeinate(NULL) is always a no-op,
# so these helpers can never break the calling function.

.nk_caffeinate <- function() {
  os <- Sys.info()[["sysname"]]

  if (os == "Darwin") {
    # system2(..., wait=FALSE) forks without creating a pipe, so there is no COW memory lock
    # that would starve subsequent large allocations (e.g. ULM matrix operations).
    # -w <pid>: caffeinate auto-exits when this R process exits, so no PID needed.
    ok <- tryCatch({
      system2("caffeinate", args = c("-i", "-w", as.character(Sys.getpid())),
              wait = FALSE, stdout = FALSE, stderr = FALSE)
      TRUE
    }, error = function(e) FALSE, warning = function(w) FALSE)
    if (ok) {
      message("scSidekick: caffeinate active; the machine will stay awake.")
      return(list(os = "Darwin", pid = NA_integer_))
    }

  } else if (os == "Windows") {
    if (!requireNamespace("processx", quietly = TRUE)) return(NULL)
    ps1 <- tempfile(fileext = ".ps1")
    writeLines(c(
      'Add-Type -MemberDefinition \'[DllImport("kernel32.dll")] public static extern uint SetThreadExecutionState(uint esFlags);\' -Name SleepHelper -Namespace Win32 -ErrorAction SilentlyContinue',
      'while ($true) {',
      '  [Win32.SleepHelper]::SetThreadExecutionState(0x80000003)',
      '  Start-Sleep -Seconds 30',
      '}'
    ), ps1)
    proc <- try(
      processx::process$new(
        "powershell",
        c("-ExecutionPolicy", "Bypass", "-NonInteractive", "-File", ps1),
        windows_verbatim_args = FALSE,
        stdout = NULL, stderr = NULL
      ),
      silent = TRUE
    )
    if (!inherits(proc, "try-error") && proc$is_alive()) {
      message("scSidekick: Windows sleep prevention active.")
      return(list(os = "Windows", proc = proc, ps1 = ps1))
    }
    try(unlink(ps1), silent = TRUE)
  }

  NULL  # Linux or any failure: silent no-op
}

.nk_decaffeinate <- function(handle) {
  if (is.null(handle)) return(invisible(NULL))

  if (handle$os == "Darwin") {
    try(tools::pskill(handle$pid), silent = TRUE)

  } else if (handle$os == "Windows") {
    try(handle$proc$kill(), silent = TRUE)
    # Reset ES so Windows can sleep again
    ps_reset <- paste0(
      'Add-Type -MemberDefinition \'[DllImport("kernel32.dll")] public static extern uint SetThreadExecutionState(uint esFlags);\' ',
      '-Name SleepHelper -Namespace Win32 -ErrorAction SilentlyContinue; ',
      '[Win32.SleepHelper]::SetThreadExecutionState(0x80000000)'
    )
    try(system(
      paste("powershell -NonInteractive -ExecutionPolicy Bypass -Command",
            shQuote(ps_reset)),
      ignore.stdout = TRUE, ignore.stderr = TRUE
    ), silent = TRUE)
    try(unlink(handle$ps1), silent = TRUE)
  }

  invisible(NULL)
}


#' Extract analysis parameters and generate a methods text from a Seurat object
#'
#' Reads the command history stored in `seurat_object@commands` to reconstruct the
#' parameters used for normalization, variable feature selection, scaling,
#' PCA, integration (Harmony / FastMNN / Seurat CCA), UMAP, and clustering.
#' For objects made with \code{LoadSamplesRNA()} or
#' \code{LoadSamplesMultimodal()}, the paragraph also reports the QC steps that
#' ran, were skipped or failed, and whether flagged cells remain in the object.
#' Returns both a structured summary list and a ready-to-paste methods
#' paragraph.
#'
#' @param seurat_object A Seurat object with commands recorded (i.e., the standard
#'   Seurat workflow functions were called directly on the object, not via
#'   custom wrappers that bypass command logging).
#' @param cite_seurat Logical. Append a Seurat citation reminder at the end
#'   of the methods paragraph. Default `TRUE`.
#' @param modality Character or `NULL`. Override the sequencing modality label
#'   used in the methods text. Typical values: `"scRNA-seq"`, `"snRNA-seq"`.
#'   `NULL` (default) auto-detects from `seurat_object@misc$scSidekick_params`
#'   or the `"modality"` metadata column.
#'
#' @return A named list with two elements:
#' \describe{
#'   \item{`summary`}{Named list of extracted parameter values.}
#'   \item{`methods_text`}{Character string - a draft methods paragraph
#'     ready to paste into a manuscript.}
#' }
#' @export
#'
#' @examplesIf requireNamespace("Seurat", quietly = TRUE)
#' pbmc <- QuickProcess(SeuratObject::pbmc_small, n.features = 100, n.pcs = 10,
#'                      dims = 1:8)
#' methods <- ExtractMethods(pbmc)
#' cat(methods$methods_text)
ExtractMethods <- function(seurat_object, cite_seurat = TRUE, modality = NULL) {

  cmds  <- names(seurat_object@commands)
  # Seurat records commands with assay/reduction suffixes, e.g. "RunPCA.RNA",
  # "RunUMAP.RNA.harmony". Try exact match first, then longest prefix match so
  # "RunPCA" finds "RunPCA.RNA", "FindNeighbors" finds "FindNeighbors.RNA.harmony", etc.
  get_p <- function(cmd, param) {
    hit <- if (cmd %in% cmds) cmd else {
      m <- grep(paste0("^", cmd, "(\\.|$)"), cmds, perl = TRUE, value = TRUE)
      # with several assays (e.g. RNA and ADT), take the default assay's record
      own <- m[startsWith(paste0(m, "."),
                          paste0(cmd, ".", Seurat::DefaultAssay(seurat_object), "."))]
      if (length(own)) own[1L] else if (length(m)) m[1L] else NULL
    }
    if (!is.null(hit)) seurat_object@commands[[hit]]@params[[param]] else NULL
  }

  # ---- Modality (sc vs sn vs spatial) ----
  # Priority: explicit argument > @misc$nk_settings$assay_type (set by PrepObject)
  #           > @misc$scSidekick_params$modality / assay_type (set by log_analysis_params)
  #           > modality metadata column > default "scRNA-seq"
  modality <- modality %||%
    tryCatch(seurat_object@misc$nk_settings$assay_type,    error = function(e) NULL) %||%
    tryCatch(seurat_object@misc$scSidekick_params$modality, error = function(e) NULL) %||%
    tryCatch(seurat_object@misc$scSidekick_params$assay_type, error = function(e) NULL) %||%
    if ("modality" %in% colnames(seurat_object@meta.data))
      unique(seurat_object@meta.data$modality)[1]
    else "scRNA-seq"

  at_lc <- tolower(modality %||% "")
  is_sn        <- grepl("^sn",      at_lc) && !grepl("spatial", at_lc)
  is_visiumhd  <- grepl("visiumhd|visium.?hd", at_lc)
  is_visium    <- grepl("^visium$|^spatial$",  at_lc)
  is_xenium    <- grepl("xenium",  at_lc)

  unit_label  <- if (is_sn)         "nuclei"
                 else if (is_visiumhd) "bins"
                 else if (is_visium)   "spots"
                 else                  "cells"

  method_term <- if (is_sn)            "Single-nucleus RNA-seq (snRNA-seq)"
                 else if (is_visiumhd)  "Visium HD spatial transcriptomics"
                 else if (is_visium)    "Visium spatial transcriptomics"
                 else if (is_xenium)    "Xenium in situ transcriptomics"
                 else                   "Single-cell RNA-seq (scRNA-seq)"

  # ---- Basic counts ----
  n_cells <- ncol(seurat_object)
  n_genes <- nrow(seurat_object)
  assay   <- Seurat::DefaultAssay(seurat_object)

  # ---- Normalization ----
  norm_method  <- get_p("NormalizeData", "normalization.method") %||% "LogNormalize"
  scale_factor <- get_p("NormalizeData", "scale.factor")         %||% 10000

  # ---- Variable features ----
  n_var_feat   <- get_p("FindVariableFeatures", "nfeatures")     %||% 2000
  var_method   <- get_p("FindVariableFeatures", "selection.method") %||% "vst"

  # ---- Scaling / regression ----
  regress_vars <- get_p("ScaleData", "vars.to.regress")

  # ---- PCA ----
  n_pcs_computed <- get_p("RunPCA", "npcs") %||%
    if ("pca" %in% names(seurat_object@reductions)) ncol(seurat_object@reductions$pca) else NA

  # ---- Integration ----
  # Harmony can be recorded as "RunHarmony", "RunHarmony.RNA", or
  # "Seurat..ProjectDim.RNA.harmony" depending on Seurat/harmony version.
  # Detect by (1) explicit RunHarmony command prefix, (2) any command containing
  # "harmony", or (3) presence of a "harmony" reduction.
  integration_method <- NULL
  integration_params <- list()
  harm_cmds <- grep("RunHarmony|harmony", cmds, ignore.case = TRUE, value = TRUE)
  has_harmony <- length(harm_cmds) > 0 ||
                 "harmony" %in% names(seurat_object@reductions)
  if (has_harmony) {
    integration_method <- "Harmony"
    # Try each harmony-related command for the group variable
    harm_grp <- NULL
    for (hc in harm_cmds) {
      harm_grp <- seurat_object@commands[[hc]]@params[["group.by.vars"]] %||%
                  seurat_object@commands[[hc]]@params[["group.by"]]
      if (!is.null(harm_grp)) break
    }
    # Number of harmony PCs used: prefer FindNeighbors dims, fall back to UMAP dims
    fn_dims_h   <- get_p("FindNeighbors", "dims")
    umap_dims_h <- get_p("RunUMAP", "dims")
    harm_n_pcs  <- if (!is.null(fn_dims_h))   max(fn_dims_h) else
                   if (!is.null(umap_dims_h)) max(umap_dims_h) else NULL
    integration_params <- list(
      group_by = harm_grp,
      n_pcs    = harm_n_pcs,
      theta    = if (length(harm_cmds)) seurat_object@commands[[harm_cmds[1]]]@params[["theta"]] else NULL
    )
  } else if ("IntegrateLayers" %in% cmds) {
    integration_method  <- "Seurat v5 IntegrateLayers"
    integration_params  <- list(method = get_p("IntegrateLayers", "method"))
  } else if ("RunFastMNN" %in% cmds) {
    integration_method  <- "FastMNN"
  }

  # ---- UMAP ----
  umap_dims     <- get_p("RunUMAP", "dims")
  umap_nn       <- get_p("RunUMAP", "n.neighbors") %||% 30
  umap_dist     <- get_p("RunUMAP", "min.dist")    %||% 0.3
  umap_red_used <- get_p("RunUMAP", "reduction")   %||% "pca"
  # UMAP built from a stored neighbor object (RunUMAP(nn.name = ...), as in
  # QuickProcess()): the dimensions and the number of neighbors come from the
  # FindNeighbors() call that made that object.
  if (is.null(umap_dims) && !is.null(get_p("RunUMAP", "nn.name"))) {
    umap_dims     <- get_p("FindNeighbors", "dims")
    umap_nn       <- get_p("FindNeighbors", "k.param") %||% 20
    umap_red_used <- get_p("FindNeighbors", "reduction") %||% umap_red_used
  }

  n_dims <- if (!is.null(umap_dims)) max(umap_dims) else NA

  # ---- Clustering ----
  clust_res  <- get_p("FindClusters", "resolution")
  clust_alg  <- switch(as.character(get_p("FindClusters", "algorithm") %||% 1),
                       "1" = "Louvain",
                       "2" = "Louvain with multilevel refinement",
                       "3" = "SLM",
                       "4" = "Leiden",
                       "Louvain")
  n_clusters <- if ("seurat_clusters" %in% colnames(seurat_object@meta.data))
    length(unique(seurat_object@meta.data$seurat_clusters)) else NA

  # ---- Available reductions ----
  reductions <- names(seurat_object@reductions)

  # ---- Assemble structured summary ----
  summary_list <- list(
    modality           = modality,
    n_cells            = n_cells,
    n_genes            = n_genes,
    assay              = assay,
    normalization      = list(method = norm_method, scale_factor = scale_factor),
    variable_features  = list(n = n_var_feat, method = var_method),
    regression_vars    = regress_vars,
    pca_npcs           = n_pcs_computed,
    integration        = list(method = integration_method,
                              params = integration_params),
    umap               = list(dims       = n_dims,
                              reduction  = umap_red_used,
                              n.neighbors = umap_nn,
                              min.dist   = umap_dist),
    clustering         = list(algorithm  = clust_alg,
                              resolution = clust_res,
                              n_clusters = n_clusters),
    reductions_present = reductions
  )

  # ---- Build methods paragraph ----
  lines <- character(0)

  lines <- c(lines, sprintf(
    "%s data (%s %s, %s genes; assay: %s) were analyzed using Seurat; this methods summary was generated using %s.",
    method_term,
    format(n_cells, big.mark = ","),
    unit_label,
    format(n_genes, big.mark = ","),
    assay,
    .nk_rrid_cite("ExtractMethods")
  ))

  lines <- c(lines, .nk_qc_sentences(seurat_object, unit_label))

  lines <- c(lines, sprintf(
    "Gene expression counts were normalized using %s (scale factor %s) and %s highly variable genes were identified using the %s method.",
    norm_method, format(scale_factor, big.mark = ","),
    format(n_var_feat, big.mark = ","), var_method
  ))

  if (!is.null(regress_vars) && length(regress_vars) > 0) {
    lines <- c(lines, sprintf(
      "Data were scaled with regression of: %s.",
      paste(regress_vars, collapse = ", ")
    ))
  }

  if (!is.na(n_pcs_computed))
    lines <- c(lines, sprintf("PCA was performed (%d PCs computed).", n_pcs_computed))

  if (!is.null(integration_method)) {
    int_detail <- switch(integration_method,
      "Harmony" = {
        n_pcs_h <- integration_params$n_pcs
        pc_str  <- if (!is.null(n_pcs_h)) sprintf(" on the first %d PC%s", n_pcs_h, if (n_pcs_h == 1) "" else "s") else ""
        sprintf(
          "Batch correction was performed using Harmony%s (group.by.vars = '%s'%s).",
          pc_str,
          paste(integration_params$group_by, collapse = ", "),
          if (!is.null(integration_params$theta))
            paste0(", theta = ", integration_params$theta) else ""
        )
      },
      sprintf("Data integration was performed using %s.", integration_method)
    )
    lines <- c(lines, int_detail)
  }

  if (!is.na(n_dims))
    lines <- c(lines, sprintf(
      "UMAP was computed on the first %d %s components (n.neighbors = %s, min.dist = %s).",
      n_dims, umap_red_used, umap_nn, umap_dist
    ))

  if (!is.null(clust_res) && !is.na(n_clusters)) {
    obs_word <- if (is_sn)         "Nuclei"
                else if (is_visiumhd) "Bins"
                else if (is_visium)   "Spots"
                else                  "Cells"
    lines <- c(lines, sprintf(
      "%s were clustered using the %s algorithm at resolution %.2f, yielding %d clusters.",
      obs_word, clust_alg, clust_res, n_clusters
    ))
  }

  # Which assay the cell-type annotation steps read (recorded by
  # CellTypeAssignmentHelper, with the reason when it differs from the default).
  ah_sentence <- .nk_annotation_assay_sentence(
    tryCatch(seurat_object@misc$annotation_helper, error = function(e) NULL))
  if (!is.null(ah_sentence)) lines <- c(lines, ah_sentence)

  if (cite_seurat)
    lines <- c(lines,
               "(Cite: Hao et al., Cell 2021 / Hao et al., Nature Methods 2024 as appropriate.)")

  methods_text <- paste(lines, collapse = " ")

  list(summary = summary_list, methods_text = methods_text)
}


# =============================================================================
# RenameClusters - rename numeric cluster IDs to prefixed, zero-padded labels
# =============================================================================

#' Rename numeric cluster IDs to prefixed labels
#'
#' Converts 0-based or 1-based integer cluster IDs (as produced by Seurat's
#' \code{FindClusters}) into zero-padded labels with a custom prefix, e.g.
#' cluster 0 -> \code{"C01"}, cluster 1 -> \code{"C02"}.
#'
#' @param x A vector of numeric or character cluster IDs (e.g. \code{0, 1, 2, ...}).
#' @param prefix Character prefix to prepend. Default \code{"C"}.
#' @param start Integer. The output number assigned to the lowest cluster.
#'   \code{start = 1} (default) maps cluster 0 -> \code{"C01"}.
#'   \code{start = 0} maps cluster 0 -> \code{"C00"}.
#'
#' @return A factor with levels in cluster order.
#' @export
#'
#' @examples
#' clusters <- factor(c(0, 1, 2, 10, 1))
#' RenameClusters(clusters)
#' RenameClusters(clusters, prefix = "Cluster", start = 0)
RenameClusters <- function(x, prefix = "C", start = 1L) {
  x_num <- suppressWarnings(as.integer(as.character(x)))
  if (anyNA(x_num))
    stop("'x' must contain numeric cluster IDs. Non-numeric values found: ",
         paste(unique(as.character(x)[is.na(x_num)]), collapse = ", "))

  sorted_ids  <- sort(unique(x_num))
  n_clusters  <- length(sorted_ids)
  max_out_num <- start + n_clusters - 1L
  pad_width   <- nchar(as.character(max_out_num))

  out_labels  <- paste0(prefix,
                         sprintf(paste0("%0", pad_width, "d"),
                                 seq(start, start + n_clusters - 1L)))
  names(out_labels) <- as.character(sorted_ids)

  # unname() first: indexing out_labels by cluster ID leaves the IDs as names, and a
  # factor named "0", "2", ... cannot be assigned into a Seurat object
  # (SeuratObj$Cluster <- RenameClusters(...) failed with "No cell overlap").
  # The names of x (the cell barcodes, for obj$seurat_clusters) are kept.
  res <- factor(unname(out_labels[as.character(x_num)]), levels = unname(out_labels))
  names(res) <- names(x)
  res
}


# =============================================================================
# NumberLabels - prepend/append sequential numbers to factor levels
#               or create group x id interaction labels
# =============================================================================

#' Prepend or append sequential numbers to factor levels
#'
#' Two modes:
#' \describe{
#'   \item{Mode 1 (no \code{id_by})}{Numbers the levels sequentially:
#'     \code{"01.B cell"}, \code{"02.CD4 T"}, ...  Useful for shortening long
#'     names on UMAP centroid labels while keeping the full name in the legend.}
#'   \item{Mode 2 (with \code{id_by})}{Creates a \emph{group x id} interaction
#'     label.  Each unique value of \code{id_by} within a group gets its own
#'     sequential number: \code{"Male_1"}, \code{"Male_2"}, \code{"Female_1"}, ...}
#' }
#'
#' If \code{x} is not already a factor it is converted automatically (with a
#' message).  Run \code{SetLevels()} first if you need a specific level order.
#'
#' @param x A vector (factor, character, or numeric).
#' @param id_by Optional vector of the same length as \code{x}.  When supplied,
#'   enables Mode 2: one sequential number per unique \code{id_by} value within
#'   each level of \code{x}.
#' @param position \code{"before"} (default) places the number before the label;
#'   \code{"after"} places it after.
#' @param sep Separator between the number and the label.  Default \code{"."}.
#' @param pad_width Integer.  Width for zero-padding.  \code{NULL} (default)
#'   auto-detects based on the maximum number.
#'
#' @return A factor with relabeled levels.
#' @export
#'
#' @examples
#' cell_types <- c("B cell", "CD4 T cell", "B cell", "NK cell")
#' NumberLabels(cell_types)
#' NumberLabels(cell_types, position = "after", sep = " - ")
#'
#' # One number per patient within each sex
#' sex <- c("Female", "Female", "Male", "Male", "Female")
#' patient <- c("P1", "P2", "P3", "P4", "P1")
#' NumberLabels(sex, id_by = patient)
NumberLabels <- function(x,
                          id_by     = NULL,
                          position  = c("before", "after"),
                          sep       = ".",
                          pad_width = NULL) {
  position <- match.arg(position)

  if (!is.factor(x)) {
    x <- factor(x)
    message("scSidekick: Variable was converted to a factor. ",
            "Run SetLevels() first if you need a specific level order.")
  }

  lvls <- levels(x)

  if (is.null(id_by)) {
    # -- Mode 1: sequential numbering of levels -------------------------------
    n     <- length(lvls)
    width <- pad_width %||% nchar(as.character(n))
    nums  <- sprintf(paste0("%0", width, "d"), seq_len(n))

    new_lvls  <- if (position == "before") paste0(nums, sep, lvls)
                 else                       paste0(lvls, sep, nums)
    label_map <- stats::setNames(new_lvls, lvls)
    return(factor(as.character(label_map[as.character(x)]), levels = new_lvls))
  }

  # -- Mode 2: group x id interaction ---------------------------------------
  if (length(id_by) != length(x))
    stop("'id_by' must be the same length as 'x'.")

  grp_char   <- as.character(x)
  id_char    <- as.character(id_by)
  labels_out <- character(length(x))
  all_new_lvls <- character(0)

  for (grp in lvls) {
    in_grp     <- grp_char == grp
    unique_ids <- unique(id_char[in_grp])
    n_ids      <- length(unique_ids)
    width      <- pad_width %||% max(1L, nchar(as.character(n_ids)))
    nums       <- stats::setNames(
      sprintf(paste0("%0", width, "d"), seq_len(n_ids)),
      unique_ids
    )

    num_mapped          <- nums[id_char[in_grp]]
    labels_out[in_grp]  <- if (position == "before") paste0(num_mapped, sep, grp)
                            else                       paste0(grp, sep, num_mapped)

    grp_lvls     <- if (position == "before") paste0(nums, sep, grp)
                    else                       paste0(grp, sep, nums)
    all_new_lvls <- c(all_new_lvls, sort(grp_lvls))
  }

  factor(labels_out, levels = all_new_lvls)
}


#' Round a number up to the next "nice" value
#'
#' Given a positive number `x`, returns the smallest element of
#' `10^floor(log10(x)) * nice` that is \eqn{\geq x}.  Useful for setting
#' clean axis limits or bin widths.
#'
#' @param x A single positive numeric value.
#' @param nice Numeric vector of multipliers to cycle through within each
#'   power-of-ten decade.  Default `1:10`.
#'
#' @return A single numeric value rounded up to the next nice number.
#' @export
#'
#' @examples
#' roundUpNice(123)
#' roundUpNice(0.042)
roundUpNice <- function(x, nice = c(1, 2, 3, 4, 5, 6, 7, 8, 9, 10)) {
  if (length(x) != 1) stop("'x' must be of length 1")
  10^floor(log10(x)) * nice[[which(x <= 10^floor(log10(x)) * nice)[[1]]]]
}


# =============================================================================
# SetLevels - relevel a factor (or any vector) without repeating its name
# =============================================================================

#' Relevel a factor or vector concisely
#'
#' A drop-in replacement for the verbose
#' \code{factor(x, levels = c(...))} pattern.  Converts non-factors
#' automatically (with a message), places any listed levels first in the
#' specified order, and appends all remaining levels at the end - so you only
#' need to list the levels you care about.
#'
#' Designed for pipe- and assignment-friendly use:
#' \preformatted{
#' SeuratObj$Group <- SetLevels(SeuratObj$Group, c("Control", "Treated"))
#' }
#'
#' @param x A vector (factor, character, or numeric).
#' @param levels Character vector of desired levels, in order.  Levels present
#'   in \code{x} but not listed here are appended at the end unchanged.
#' @param append_rest Logical.  If \code{TRUE} (default), unlisted levels are
#'   appended after the specified ones.  If \code{FALSE}, unlisted levels are
#'   dropped (values become \code{NA}).
#'
#' @return A factor with the requested level ordering.
#' @export
#'
#' @examples
#' group <- c("Treated", "Control", "Sham", "Control")
#' SetLevels(group, c("Control", "Treated"))
#'
#' # Drop the levels that are not listed
#' SetLevels(group, c("Control", "Treated"), append_rest = FALSE)
SetLevels <- function(x, levels, append_rest = TRUE) {

  if (!is.factor(x)) {
    x <- factor(x)
    message("scSidekick: Variable was converted to a factor. ",
            "If you need a different order, use `levels = c(\"level1\", \"level2\", ...)`.")
  }

  existing <- base::levels(x)

  # Warn about any requested level not actually in the data
  phantom <- setdiff(levels, existing)
  if (length(phantom))
    warning("scSidekick: The following levels are not present in x and will be ignored: ",
            paste(phantom, collapse = ", "))

  levels <- intersect(levels, existing)   # keep only real ones, in requested order

  final_levels <- if (append_rest) {
    c(levels, setdiff(existing, levels))  # listed first, rest appended
  } else {
    levels                                # strict - unlisted become NA
  }

  factor(x, levels = final_levels)
}


#' Inspect a ggplot2 object and describe what it shows
#'
#' Extracts metadata from a ggplot2 object - geom types, key aesthetic
#' mappings, axis labels, faceting, and color/fill scale names - and returns
#' a plain-text description suitable for use as a figure legend draft.
#'
#' For plots created by scSidekick functions, a pre-formatted legend is stored
#' as `attr(plot, "legend_text")` and is returned directly when present.
#'
#' @param p A ggplot2 object.
#' @param title Character or `NULL`. Optional figure panel title to include
#'   in the legend text (e.g., `"Figure 2A"`).
#'
#' @return A character string - a draft legend sentence.
#' @export
#'
#' @examples
#' library(ggplot2)
#' p <- ggplot(mtcars, aes(wt, mpg, color = factor(cyl))) + geom_point()
#' InspectPlot(p, title = "Weight and mileage")
InspectPlot <- function(p, title = NULL) {

  # ---- scSidekick composite objects (ggarrange / gtable) ----
  # PlotFeaturePlots, PlotGridUMAP etc. return assembled grids that are
  # not pure ggplot objects. Check for the attached legend_text first.
  stored <- attr(p, "legend_text")
  if (!is.null(stored)) {
    out <- if (!is.null(title)) paste0(title, ". ", stored) else stored
    message(out)
    return(invisible(out))
  }

  if (!inherits(p, "gg"))
    stop("'p' is not a ggplot2 object and has no 'legend_text' attribute.\n",
         "scSidekick composite plots (ggarrange grids) carry their description in ",
         "attr(p, 'legend_text') - make sure the function returned the plot ",
         "object (out_dir = NULL) and that the legend_text attribute was set.")

  # ---- Geom types ----
  # Seurat uses GeomDrawGrob / GeomScattermore internally - these are opaque
  # renderers and not informative on their own. Map them to a readable label.
  .OPAQUE_GEOMS <- c("DrawGrob", "Scattermore", "CustomAnn",
                     "SpatialImage", "Blank")

  geom_raw <- vapply(p$layers, function(l) {
    sub("^Geom", "", class(l$geom)[1])
  }, character(1))

  is_opaque <- all(geom_raw %in% .OPAQUE_GEOMS) || length(geom_raw) == 0
  geom_str  <- if (is_opaque) NULL else paste(unique(geom_raw), collapse = " + ")

  # ---- Labels (always reliable, even for Seurat plots) ----
  lbs       <- p$labels
  x_lab     <- lbs$x     %||% ""
  y_lab     <- lbs$y     %||% ""
  col_lab   <- lbs$color %||% lbs$color %||% lbs$fill %||% ""
  plot_title <- lbs$title   %||% lbs$subtitle %||% ""

  # ---- Detect reduction type from axis labels ----
  reduction <- dplyr::case_when(
    grepl("UMAP",        x_lab, ignore.case = TRUE) ~ "UMAP",
    grepl("tSNE|TSNE",  x_lab, ignore.case = TRUE) ~ "tSNE",
    grepl("^PC[_\\s]?1", x_lab, ignore.case = TRUE) ~ "PCA",
    grepl("Harmony",    x_lab, ignore.case = TRUE) ~ "Harmony",
    TRUE ~ ""
  )

  # ---- Detect plot type from labels when geom is opaque ----
  # A FeaturePlot colors by a continuous gene/score; a DimPlot by a discrete
  # identity. Seurat puts the feature name in p$labels$color for FeaturePlot
  # and "Identity" / the group.by column for DimPlot.
  color_scale_type <- tryCatch({
    sc <- Filter(function(s) any(s$aesthetics %in% c("color","color","fill")),
                 p$scales$scales)
    if (length(sc) == 0) "unknown"
    else if (inherits(sc[[1]], "ScaleContinuous")) "continuous"
    else "discrete"
  }, error = function(e) "unknown")

  seurat_plot_type <-
    if (nchar(reduction) > 0 && color_scale_type == "continuous")
      "feature plot"
    else if (nchar(reduction) > 0 && color_scale_type == "discrete")
      "cell identity plot"
    else if (nchar(reduction) > 0)
      "embedding plot"
    else NULL

  # ---- Color / fill scale limits ----
  scale_detail <- tryCatch({
    sc <- Filter(function(s) any(s$aesthetics %in% c("color","color","fill")),
                 p$scales$scales)
    # NB: do NOT use return() here - this block is evaluated in InspectPlot's
    # own frame, so return() would exit InspectPlot itself (with a visible
    # NULL) for every non-continuous-color plot.
    if (length(sc) == 0 || color_scale_type != "continuous") {
      NULL
    } else {
      lims <- sc[[1]]$limits
      if (!is.null(lims) && !any(is.na(lims)))
        sprintf("color range %.2g - %.2g", lims[1], lims[2])
      else NULL
    }
  }, error = function(e) NULL)

  # ---- Faceting ----
  facet_class <- class(p$facet)[1]
  facet_str   <- switch(facet_class,
    FacetGrid = {
      rows <- names(p$facet$params$rows)
      cols <- names(p$facet$params$cols)
      parts <- c(
        if (length(rows)) paste("rows:", paste(rows, collapse = ", ")),
        if (length(cols)) paste("cols:",  paste(cols, collapse = ", "))
      )
      if (length(parts)) paste("split by facet_grid(", paste(parts, collapse = "; "), ")")
      else ""
    },
    FacetWrap = {
      fvars <- names(p$facet$params$facets)
      if (length(fvars))
        paste("split by", paste(fvars, collapse = " \u00d7 "))
      else ""
    },
    ""
  )

  # ---- Assemble the description ----
  # Priority: use Seurat-aware phrasing when possible; fall back to raw geom info.
  if (!is.null(seurat_plot_type)) {
    # e.g. "UMAP feature plot of APOE, colored by value (range 0-3.2)"
    feature_part <- if (nchar(col_lab) > 0 && col_lab != "value")
      paste0("of ", col_lab) else ""
    panel_part   <- if (nchar(plot_title) > 0 && plot_title != col_lab)
      paste0(" [panel: ", plot_title, "]") else ""
    color_part  <- if (color_scale_type == "continuous")
      paste0("colored by value",
             if (!is.null(scale_detail)) paste0(" (", scale_detail, ")") else "")
    else if (nchar(col_lab) > 0)
      paste0("colored by ", col_lab)
    else ""

    bits <- Filter(nzchar, c(
      if (!is.null(title))       title,
      paste(reduction, seurat_plot_type, feature_part),
      panel_part,
      color_part,
      facet_str
    ))
    out <- paste(bits, collapse = ". ")

  } else {
    # Generic non-Seurat path
    aes_map <- p$mapping
    aes_str <- if (length(aes_map)) {
      paste(vapply(names(aes_map), function(nm) {
        val <- tryCatch(rlang::as_label(aes_map[[nm]]),
                        error = function(e) "?")
        paste0(nm, " = ", val)
      }, character(1)), collapse = ", ")
    } else ""

    plot_type <- if (!is.null(geom_str)) paste(geom_str, "plot") else "plot"

    bits <- Filter(nzchar, c(
      if (!is.null(title))           title,
      plot_type,
      if (nchar(plot_title) > 0)     paste("-", plot_title),
      if (nchar(aes_str) > 0)        paste("showing", aes_str),
      if (nchar(x_lab) > 0 && x_lab != "x")   paste("x:", x_lab),
      if (nchar(y_lab) > 0 && y_lab != "y")   paste("y:", y_lab),
      if (nchar(col_lab) > 0)        paste("colored by", col_lab),
      if (!is.null(scale_detail))    scale_detail,
      facet_str
    ))
    out <- paste(bits, collapse = ". ")
  }

  if (!nzchar(trimws(out))) out <- "Plot (no descriptive metadata found)"
  out <- sub("\\.*$", ".", out)   # ensure single trailing full stop

  message(out)
  invisible(out)
}


# =============================================================================
# =============================================================================
# .nk_rrid_cite()
# The standard "scSidekick::FunctionName() (RRID:SCR_028835)" citation clause
# every generated methods_text paragraph opens with, so a reader (or a
# journal's methods-reporting checklist) can trace exactly which tool ran the
# analysis via its Research Resource Identifier, not just the underlying
# algorithm packages (fgsea, presto, CellChat, ...) already cited alongside
# it. One shared helper keeps the exact wording identical everywhere it's
# used instead of having each function re-type a slightly different phrasing.
# =============================================================================
.nk_rrid_cite <- function(fn_name = NULL) {
  if (is.null(fn_name)) "scSidekick (RRID:SCR_028835)"
  else paste0("scSidekick::", fn_name, "() (RRID:SCR_028835)")
}

# .write_subdir_params()
# Internal helper used by RunGSEA and RunCellChat to write an
# analysis_params.json into their own output directory.
#
# Strategy:
#   1. Walk up the directory tree from output_dir to find the main
#      analysis_params.json (the one written by log_analysis_params()).
#   2. Load it as the base (contains n_cells, resolution, dataset name, ...).
#   3. Merge with method-specific fields (passed as extra_params).
#      Method-specific keys take precedence; shared keys such as n_cells are
#      kept from the parent so they appear in the PPTX methods slide.
#   4. Write the merged JSON to file.path(output_dir, "analysis_params.json").
#
# When create_analysis_pptx() is later called on this sub-directory, the
# walk-up finds the LOCAL file first and gets all fields (base + method).
# =============================================================================
.write_subdir_params <- function(output_dir, extra_params) {
  if (!requireNamespace("jsonlite", quietly = TRUE)) {
    message("jsonlite not available - skipping analysis_params.json write.")
    return(invisible(NULL))
  }
  # A run that does not make a timestamped subfolder (timestamp = FALSE) uses
  # output_dir as given, and it may not exist yet: create it rather than fail
  # with "cannot open the connection".
  if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  # Base is whichever analysis_params.json is found first:
  #  1. One already sitting in output_dir itself - written by an earlier
  #     call into this SAME folder (e.g. two different Run*() functions
  #     sharing one output_dir). This is what makes repeated writes an
  #     AMEND rather than an overwrite: without this check, a second call
  #     would walk up from the PARENT, never see the sibling's file, and
  #     replace it outright, silently dropping every field it had added.
  #  2. Otherwise, one in a folder up to two levels above (the
  #     shared base written by log_analysis_params()) - the normal case for
  #     the first method to write into a fresh sub-folder. By the time a
  #     second call reaches step 1 above, the local file already contains
  #     everything the parent had (merged in on that first write), so
  #     preferring local over re-walking the parent is also correct, not
  #     just sufficient.
  local_json  <- file.path(output_dir, "analysis_params.json")
  base_params <- if (file.exists(local_json)) {
    tryCatch(jsonlite::read_json(local_json, simplifyVector = TRUE),
             error = function(e) list())
  } else {
    parent_json <- .find_params_json(output_dir, include.self = FALSE)
    if (!is.null(parent_json) && file.exists(parent_json)) {
      message("scSidekick: analysis settings carried over from ", parent_json)
      jsonlite::read_json(parent_json, simplifyVector = TRUE)
    } else {
      list()
    }
  }

  # Merge: start from base, then let extra_params add or override.
  # Exception: methods_text from the base (written by log_analysis_params) is
  # never overwritten. If extra_params contains methods_text AND the base
  # already has one, the incoming value is stored as sub_methods_text so both
  # are preserved in the JSON and available to create_analysis_pptx().
  merged <- base_params
  for (nm in names(extra_params)) {
    if (nm == "methods_text" && !is.null(merged[["methods_text"]]) &&
        nchar(merged[["methods_text"]] %||% "") > 0) {
      merged[["sub_methods_text"]] <- extra_params[[nm]]
    } else {
      merged[[nm]] <- extra_params[[nm]]
    }
  }

  out_path <- file.path(output_dir, "analysis_params.json")
  jsonlite::write_json(merged, out_path, auto_unbox = TRUE, pretty = TRUE)
  message("Method params written to: ", out_path)
  invisible(out_path)
}


# =============================================================================
# .get_layer_data()
# Version-agnostic Seurat expression data extractor.
#
# Handles three common failure modes transparently:
#   * Seurat v5  - uses SeuratObject::LayerData() with layer= parameter
#   * Seurat v3  - falls back to Seurat::GetAssayData() with slot= parameter
#   * BPCells / lazy matrices (e.g. "RenameDims") - subsets requested rows
#     BEFORE materialising so memory stays manageable, then coerces result to
#     a proper dgCMatrix (or dense matrix as last resort)
#
# Arguments:
#   seurat_object       Seurat object
#   assay     Assay name; NULL = DefaultAssay(seurat_object)
#   layer     Layer / slot name (default "data" = log-normalized counts)
#   features  Optional character vector of gene names to extract.
#             When supplied the BPCells matrix is subsetted BEFORE coercion,
#             which avoids materialising the full expression matrix.
#             NULL = return all genes.
#   lazy      TRUE = return an on-disk BPCells matrix as is (still lazy), so the
#             caller can read it in blocks. Default FALSE (materialize).
#
# Returns a dgCMatrix (sparse) or matrix.  Row order matches 'features' when
# supplied and present in the object.
# =============================================================================
.get_layer_data <- function(seurat_object, assay = NULL, layer = "data",
                             features = NULL, lazy = FALSE) {
  if (is.null(assay)) assay <- SeuratObject::DefaultAssay(seurat_object)

  # A merged v5 object keeps one layer per sample ("data.1", "data.2", ...) until
  # JoinLayers() is run, and LayerData(layer = "data") then returns only the FIRST
  # of them, so every other sample's cells would silently come back without
  # values. Join this one layer on a copy of the assay instead: JoinLayers() keeps
  # the union of genes (zeros where a sample lacks one) and works on BPCells.
  lyr <- tryCatch(SeuratObject::Layers(seurat_object[[assay]]),
                  error = function(e) character(0))
  pieces <- grep(paste0("^", gsub(".", "[.]", layer, fixed = TRUE), "[.]"), lyr, value = TRUE)
  if (length(pieces) && !layer %in% lyr) {
    joined <- SeuratObject::JoinLayers(seurat_object[[assay]], layers = layer, new = layer)
    mat <- SeuratObject::LayerData(joined, layer = layer)
    if (!is.null(features) && length(features) > 0L) {
      avail <- intersect(features, rownames(mat))
      if (length(avail)) mat <- mat[avail, , drop = FALSE]
    }
  } else {
    # Attempt extraction: v5 LayerData -> v5 GetAssayData(layer=) -> v3 GetAssayData(slot=)
    mat <- tryCatch(
      SeuratObject::LayerData(seurat_object, assay = assay, layer = layer),
      error = function(e1) tryCatch(
        Seurat::GetAssayData(seurat_object, assay = assay, layer = layer),
        error = function(e2) tryCatch(
          Seurat::GetAssayData(seurat_object, assay = assay, slot = layer),
          error = function(e3)
            stop("Cannot extract '", layer, "' from assay '", assay,
                 "': ", conditionMessage(e3))
        )
      )
    )

    if (identical(layer, "data") && (nrow(mat) == 0L || ncol(mat) == 0L))
      stop("Assay '", assay, "' has no 'data' layer yet. Normalize it first: ",
           "NormalizeData(object, assay = \"", assay, "\").", call. = FALSE)

    # Subset rows before materialising (efficient for BPCells: only reads requested genes)
    if (!is.null(features) && length(features) > 0) {
      avail <- intersect(features, rownames(mat))
      if (length(avail) > 0) mat <- mat[avail, , drop = FALSE]
    }
  }

  # Columns are returned in the object's cell order. Callers pair them with the
  # metadata by position, and combined per-sample layers come back sample by
  # sample, which is a different order whenever samples are interleaved.
  cells <- colnames(seurat_object)
  cells <- cells[cells %in% colnames(mat)]
  if (length(cells) == ncol(mat) && !identical(cells, colnames(mat)))
    mat <- mat[, cells, drop = FALSE]

  # lazy = TRUE keeps a BPCells (on-disk) matrix lazy so the caller can stream it
  if (isTRUE(lazy) && inherits(mat, "IterableMatrix")) return(mat)

  .nk_materialize(mat)
}

# Load any lazy / BPCells class (e.g. RenameDims) into memory as a sparse matrix.
.nk_materialize <- function(mat) {
  if (!is.matrix(mat) &&
      !inherits(mat, c("dgCMatrix", "dgRMatrix", "dgTMatrix",
                       "dsCMatrix", "CsparseMatrix"))) {
    mat <- tryCatch(
      methods::as(mat, "dgCMatrix"),
      error = function(e) as.matrix(mat)
    )
  }
  mat
}


# =============================================================================
# .get_embedding()
# Harmony/batch-correction-aware reduced-dimension extractor.
#
# Resolves which @reductions slot to pull from when the caller doesn't name
# one explicitly: prefers an integration-corrected embedding (harmony, or any
# other reduction whose name matches a known integration method) over a plain
# "pca", so trajectory methods are batch-aware by default without the caller
# having to remember to ask for it.
#
# Always returns a plain numeric matrix (cells x dims) via
# SeuratObject::Embeddings(), which is dense regardless of assay backend (v5,
# sketch, BPCells) - there is no version-specific extraction to handle here,
# unlike .get_layer_data().
#
# Arguments:
#   seurat_object  Seurat object
#   reduction      Reduction name (case-insensitive), or NULL to auto-detect
#   dims           Integer vector of dims to keep, or NULL = all available
#
# Returns a numeric matrix, cells x length(dims), with the resolved reduction
# name stored in attr(, "reduction").
# =============================================================================
.get_embedding <- function(seurat_object, reduction = NULL, dims = NULL) {
  avail <- SeuratObject::Reductions(seurat_object)
  if (length(avail) == 0)
    stop("No dimensional reductions found on this object. Run RunPCA() / ",
         "RunUMAP() (and RunHarmony() first if integrating) before calling ",
         "trajectory functions.")

  if (is.null(reduction)) {
    integrated_pattern <- "^harmony$|integrated|^scvi$|^mnn$|^scanorama$"
    hit <- avail[grepl(integrated_pattern, avail, ignore.case = TRUE)]
    reduction <- if (length(hit) > 0) hit[1] else {
      pca_hit <- avail[tolower(avail) == "pca"]
      if (length(pca_hit) > 0) pca_hit[1] else avail[1]
    }
    message("scSidekick: reduction not specified - using '", reduction,
            "' (available: ", paste(avail, collapse = ", "), ").")
  } else {
    hit <- avail[tolower(avail) == tolower(reduction)]
    if (length(hit) == 0)
      stop("Reduction '", reduction, "' not found. Available: ",
           paste(avail, collapse = ", "))
    reduction <- hit[1]
  }

  emb <- SeuratObject::Embeddings(seurat_object, reduction)

  if (!is.null(dims)) {
    if (max(dims) > ncol(emb))
      stop("Requested dims up to ", max(dims), " but reduction '", reduction,
           "' only has ", ncol(emb), " components.")
    emb <- emb[, dims, drop = FALSE]
  }

  attr(emb, "reduction") <- reduction
  emb
}


# =============================================================================
# .nk_feature_matrix()
#
# Resolve a set of "features" to a features x cells numeric matrix, pulling each
# feature from (in this order):
#   1. the requested assay (default: the object's default assay),
#   2. a numeric meta.data column (cNMF usages, module scores, QC metrics, ...),
#   3. any OTHER assay in the object (e.g. RNA when the default is ADT).
# Step 3 exists for multimodal objects (CITE-seq, multiome, spatial + RNA): a
# feature missing from the default assay used to be reported as "not found"
# even though it sat in another assay. It is now found, used, and FLAGGED with a
# message so the assay switch is never silent.
#
# Returns list(mat = features x cells matrix of the found features in the
# requested order, found = character, missing = character,
# source = named character: feature -> "assay:<name>" | "metadata"). mat is NULL
# when nothing is found. scan_assays = FALSE restores the old two-source lookup.
# =============================================================================
.nk_feature_matrix <- function(seurat_object, features, assay = NULL,
                               layer = "data", scan_assays = TRUE,
                               quiet = FALSE) {
  default_assay <- tryCatch(SeuratObject::DefaultAssay(seurat_object),
                            error = function(e) NULL)
  assay    <- assay %||% default_assay
  features <- unique(as.character(features))
  meta     <- seurat_object@meta.data

  assay_feats <- function(a)
    tryCatch(rownames(seurat_object[[a]]), error = function(e) character(0))

  avail_genes <- assay_feats(assay)
  is_meta_num <- function(f) f %in% colnames(meta) && is.numeric(meta[[f]])

  gene_feats <- features[features %in% avail_genes]
  meta_feats <- features[!(features %in% avail_genes) &
                           vapply(features, is_meta_num, logical(1))]

  # ---- step 3: other assays, for anything still unresolved ----
  other_feats <- list()   # assay name -> features found there
  rest <- setdiff(features, c(gene_feats, meta_feats))
  if (scan_assays && length(rest) > 0L) {
    other_assays <- setdiff(
      tryCatch(SeuratObject::Assays(seurat_object), error = function(e) character(0)),
      assay)
    # prefer RNA when several assays could supply a feature
    other_assays <- c(intersect("RNA", other_assays), setdiff(other_assays, "RNA"))
    for (a in other_assays) {
      hits <- intersect(rest, assay_feats(a))
      if (length(hits)) {
        other_feats[[a]] <- hits
        rest <- setdiff(rest, hits)
      }
      if (!length(rest)) break
    }
  }

  found   <- features[features %in% c(gene_feats, meta_feats, unlist(other_feats))]
  missing <- setdiff(features, found)
  src <- stats::setNames(rep(NA_character_, length(found)), found)
  src[intersect(gene_feats, found)] <- paste0("assay:", assay)
  src[intersect(meta_feats, found)] <- "metadata"
  for (a in names(other_feats)) src[other_feats[[a]]] <- paste0("assay:", a)

  if (length(found) == 0L)
    return(list(mat = NULL, found = character(0), missing = missing,
                source = src))

  parts <- list()
  if (length(gene_feats) > 0L) {
    gm <- .get_layer_data(seurat_object, assay = assay, layer = layer,
                          features = gene_feats)
    parts$genes <- as.matrix(gm[gene_feats, , drop = FALSE])
  }
  if (length(meta_feats) > 0L) {
    mm <- t(as.matrix(meta[, meta_feats, drop = FALSE]))
    rownames(mm) <- meta_feats
    colnames(mm) <- rownames(meta)
    parts$meta <- mm
  }
  for (a in names(other_feats)) {
    hits <- other_feats[[a]]
    gm <- tryCatch(
      .get_layer_data(seurat_object, assay = a, layer = layer, features = hits),
      error = function(e) NULL)
    if (is.null(gm) || !all(hits %in% rownames(gm))) {
      # found by name but the requested layer is unavailable in that assay
      found   <- setdiff(found, hits)
      missing <- union(missing, hits)
      src     <- src[setdiff(names(src), hits)]
      other_feats[[a]] <- NULL
      if (!quiet)
        message("scSidekick: ", paste(hits, collapse = ", "),
                " exist in assay '", a, "' but its '", layer,
                "' layer could not be read; skipped.")
      next
    }
    parts[[paste0("assay_", a)]] <- as.matrix(gm[hits, , drop = FALSE])
  }
  if (length(found) == 0L)
    return(list(mat = NULL, found = character(0), missing = missing,
                source = src))

  if (!quiet && length(other_feats)) {
    for (a in names(other_feats))
      message("scSidekick: ", paste(other_feats[[a]], collapse = ", "),
              if (length(other_feats[[a]]) == 1L) " was" else " were",
              " not found in assay '", assay, "'",
              if (identical(assay, default_assay)) " (the default)" else "",
              " or the metadata; using assay '", a, "' instead. ",
              "Pass assay = \"", a, "\" to choose it explicitly.")
  }

  common <- Reduce(intersect, lapply(parts, colnames))
  mat <- do.call(rbind, unname(lapply(parts, function(m) m[, common, drop = FALSE])))
  mat <- mat[found, , drop = FALSE]
  list(mat = mat, found = found, missing = missing, source = src[found])
}

# Single-feature convenience: named numeric vector (named by cell).
.nk_feature_values <- function(seurat_object, feature, assay = NULL,
                               layer = "data", quiet = FALSE) {
  fm <- .nk_feature_matrix(seurat_object, feature, assay = assay, layer = layer,
                           quiet = quiet)
  if (is.null(fm$mat))
    stop("Feature '", feature, "' not found in assay '",
         assay %||% SeuratObject::DefaultAssay(seurat_object),
         "', in any other assay (",
         paste(SeuratObject::Assays(seurat_object), collapse = ", "),
         "), or as a numeric meta.data column.", call. = FALSE)
  out <- stats::setNames(as.numeric(fm$mat[1, ]), colnames(fm$mat))
  attr(out, "source") <- unname(fm$source[[1]])   # "assay:<name>" | "metadata"
  out
}

# Short description of what plotted values ARE, for axis / legend text. Numeric
# metadata (scores, QC metrics) carries no normalization claim (NULL); assay
# features are described by layer and assay.
.nk_value_descriptor <- function(source, layer = "data") {
  if (is.null(source) || is.na(source) || identical(source, "metadata")) return(NULL)
  a <- sub("^assay:", "", source)
  if (identical(layer, "counts"))      return("counts")
  if (identical(layer, "scale.data"))  return("scaled")
  if (a %in% c("RNA", "SCT", "integrated", "sketch") || grepl("^Spatial", a)) "log-normalized"
  else paste0(a, " data")
}

# Build a y-axis label. y.label = NULL -> "<feature>\n(<descriptor>)" (just the
# feature name for metadata). A user-supplied y.label is used as given, with the
# token {feature} replaced by the feature name.
.nk_y_label <- function(feature, source, layer = "data", y.label = NULL) {
  if (!is.null(y.label)) return(gsub("{feature}", feature, y.label, fixed = TRUE))
  d <- .nk_value_descriptor(source, layer)
  if (is.null(d)) feature else paste0(feature, "\n(", d, ")")
}


# First assay other than `exclude` (RNA preferred) whose features include
# `feature`, or NULL. Used by functions that read one assay per feature.
.nk_find_in_other_assays <- function(seurat_object, feature, exclude = NULL) {
  cand <- setdiff(tryCatch(SeuratObject::Assays(seurat_object),
                           error = function(e) character(0)), exclude)
  cand <- c(intersect("RNA", cand), setdiff(cand, "RNA"))
  for (a in cand)
    if (feature %in% tryCatch(rownames(seurat_object[[a]]),
                              error = function(e) character(0))) return(a)
  NULL
}


# =============================================================================
# .nk_resolve_assay_for_genes()
#
# For functions that draw from ONE assay per call (dot plots): choose the assay
# that actually holds the requested genes, and say so. An explicit `assay` is
# always respected (with a note when the genes live elsewhere); otherwise the
# default assay is used when it holds at least half of the genes, else the assay
# with the most hits (ties: default, then RNA). Returns list(assay, found, missing).
# =============================================================================
.nk_resolve_assay_for_genes <- function(seurat_object, genes, assay = NULL,
                                        quiet = FALSE, prefer = NULL,
                                        min_frac = 0.5) {
  genes <- unique(as.character(genes))
  obj_default   <- SeuratObject::DefaultAssay(seurat_object)
  # `prefer` = the assay to try first when none was requested (a function's own
  # documented default, e.g. "RNA"); it falls back to the object's default assay.
  default_assay <- if (!is.null(prefer) &&
                       prefer %in% SeuratObject::Assays(seurat_object)) prefer
                   else obj_default
  tag <- function(a) if (identical(a, obj_default)) " (the default)" else ""
  all_assays <- SeuratObject::Assays(seurat_object)
  hits <- lapply(stats::setNames(all_assays, all_assays), function(a)
    intersect(genes, tryCatch(rownames(seurat_object[[a]]),
                              error = function(e) character(0))))
  n_hit <- vapply(hits, length, integer(1))

  if (!is.null(assay)) {
    if (!assay %in% all_assays)
      stop("assay '", assay, "' not found in the object (available: ",
           paste(all_assays, collapse = ", "), ").", call. = FALSE)
    chosen <- assay
    if (!quiet && n_hit[[chosen]] < length(genes)) {
      elsewhere <- setdiff(names(n_hit)[n_hit > 0], chosen)
      if (length(elsewhere))
        message("scSidekick: only ", n_hit[[chosen]], " of ", length(genes),
                " genes are in assay '", chosen, "'; other assays hold some of ",
                "the rest (", paste0(elsewhere, ": ", n_hit[elsewhere], collapse = ", "),
                ").")
    }
  } else {
    chosen <- default_assay
    # The default assay is kept whenever it holds at least `min_frac` of the
    # genes (or as many as any assay); only an assay that clearly lacks them
    # (ADT for RNA markers, ...) is passed over.
    if (n_hit[[default_assay]] < max(n_hit) &&
        n_hit[[default_assay]] < min_frac * length(genes)) {
      best <- names(n_hit)[n_hit == max(n_hit)]
      chosen <- if (default_assay %in% best) default_assay
                else if ("RNA" %in% best) "RNA" else best[1]
      if (!quiet && chosen != default_assay)
        message("scSidekick: only ", n_hit[[default_assay]], " of ", length(genes),
                " genes are in assay '", default_assay, "'", tag(default_assay),
                "; using assay '", chosen, "' (", n_hit[[chosen]], " found). ",
                "Pass assay = \"", chosen, "\" to choose it explicitly.")
    }
  }
  found   <- hits[[chosen]]
  missing <- setdiff(genes, found)
  if (!quiet && length(missing) && length(missing) < length(genes))
    message("scSidekick: ", length(missing), " gene(s) not found in assay '",
            chosen, "' and skipped: ",
            paste(utils::head(missing, 8), collapse = ", "),
            if (length(missing) > 8) ", ..." else "")
  list(assay = chosen, found = found, missing = missing,
       default = default_assay, n_total = length(genes), n_hit = n_hit)
}


# =============================================================================
# .nk_confirm_assay_switch()
#
# A multi-step function (e.g. CellTypeAssignmentHelper) that finds its default
# assay unsuitable must not quietly run on a different one. This asks first,
# naming every step that will use the other assay. Non-interactive sessions
# (Rscript, servers) cannot answer, so they proceed with the same notice as a
# plain message; set options(scSidekick.confirm_assay = FALSE) to skip the
# question interactively too. Declining stops the call.
# =============================================================================
.nk_confirm_assay_switch <- function(from, to, n_from, n_to, n_total, funcs,
                                     caller = "this function") {
  pct <- function(n) sprintf("%d of %d (%.0f%%)", n, n_total, 100 * n / max(n_total, 1))
  body <- paste0(
    "scSidekick: ", caller, " checked the assay it would use.\n",
    "  The default assay '", from, "' holds only ", pct(n_from),
    " of the genes in `markers`; assay '", to, "' holds ", pct(n_to), ".\n",
    "  Using '", to, "' would apply to: ", paste(funcs, collapse = "; "), ".")
  ask <- isTRUE(getOption("scSidekick.confirm_assay", interactive()))
  if (!ask) {
    message(body, "\n  Proceeding with '", to, "' (non-interactive, or ",
            "scSidekick.confirm_assay = FALSE). Pass assay = \"", from,
            "\" to force the default assay.")
    return(invisible("applied automatically without a prompt (non-interactive session)"))
  }
  ans <- utils::askYesNo(
    paste0(body, "\n  Proceed with assay '", to, "'?"), default = TRUE,
    prompts = c("Yes", "No", "Cancel"))
  if (!isTRUE(ans))
    stop("Cancelled. Re-run with assay = \"", from, "\" (or any assay you ",
         "choose) to control which assay ", caller, " uses.", call. = FALSE)
  invisible("confirmed by the user")
}

# One sentence stating which assay the annotation steps used and, when it is not
# the object's default assay, why - for figure legends and methods text.
.nk_annotation_assay_sentence <- function(ah) {
  if (is.null(ah) || is.null(ah$assay)) return(NULL)
  steps <- paste(ah$steps %||% c("scType", "SingleR", "marker dot plots"), collapse = ", ")
  base <- paste0("Expression-based annotation steps (", steps,
                 ") used the '", ah$assay, "' assay")
  if (isTRUE(ah$switched))
    paste0(base, "; the object's default assay ('", ah$default_assay,
           "') was not used because ", ah$reason, " (", ah$decision, ").")
  else
    paste0(base, ".")
}


# =============================================================================
# .msigdbr_get()
#
# Version-agnostic wrapper around msigdbr::msigdbr().  msigdbr 10.0.0 renamed
# the arguments  category -> collection  and  subcategory -> subcollection,
# and split some MSigDB subcollections (notably KEGG: the old "CP:KEGG" became
# "CP:KEGG_LEGACY" / "CP:KEGG_MEDICUS").  This helper lets the rest of the
# package keep using the historical category / subcategory vocabulary and the
# old "CP:KEGG" code, and translates to whatever the installed msigdbr expects.
#
#   category    : top-level collection code, e.g. "H", "C2", "C5"
#   subcategory : subcollection code, e.g. "CP:KEGG", "CP:REACTOME" (or NULL)
#   species     : e.g. "Homo sapiens", "Mus musculus"
#
# Returns the msigdbr data frame.  The output always carries gs_name and
# gene_symbol columns, which is all downstream fgsea code relies on.
# =============================================================================
.msigdbr_get <- function(species, category, subcategory = NULL) {
  new_api <- "collection" %in% names(formals(msigdbr::msigdbr))

  # Try a list of candidate subcategory codes in order; first that returns rows
  # (without erroring) wins.  Covers the KEGG split in MSigDB 2023+.
  sub_candidates <- if (is.null(subcategory)) {
    list(NULL)
  } else if (identical(subcategory, "CP:KEGG")) {
    # Old objects: try legacy KEGG first, then MEDICUS, then the original code.
    list("CP:KEGG_LEGACY", "CP:KEGG_MEDICUS", "CP:KEGG")
  } else {
    list(subcategory)
  }

  # Build the argument list dynamically, omitting NULL collection/subcollection
  # (NULL category = "all collections"), and using the right arg names per API.
  call_msigdbr <- function(sub) {
    args <- list(species = species)
    if (new_api) {
      if (!is.null(category)) args$collection    <- category
      if (!is.null(sub))      args$subcollection <- sub
    } else {
      if (!is.null(category)) args$category    <- category
      if (!is.null(sub))      args$subcategory <- sub
    }
    do.call(msigdbr::msigdbr, args)
  }

  last_err <- NULL
  for (sub in sub_candidates) {
    res <- tryCatch(call_msigdbr(sub), error = function(e) { last_err <<- e; NULL })
    if (!is.null(res) && nrow(res) > 0) return(res)
  }

  stop("msigdbr returned no gene sets for collection '", category, "'",
       if (!is.null(subcategory)) paste0(" / subcollection '", subcategory, "'"),
       ". ", if (!is.null(last_err)) conditionMessage(last_err) else "",
       call. = FALSE)
}


# =============================================================================
# .as_inches()
# Coerce a size argument to inches.  Accepts a grid::unit (converted) OR a bare
# numeric (interpreted as inches).  Falls back to `default_in` when conversion
# fails - this fixes the bug where passing width = 10 (a number, not a unit)
# silently reverted the saved PDF to the hard-coded default size.
# =============================================================================
.as_inches <- function(x, default_in) {
  if (inherits(x, "unit")) {
    out <- tryCatch(as.numeric(grid::convertUnit(x, "in")),
                    error = function(e) NA_real_)
    if (is.na(out)) default_in else out
  } else if (is.numeric(x) && length(x) == 1L && is.finite(x)) {
    x
  } else {
    default_in
  }
}


# =============================================================================
# .heatmap_pdf_dims()
#
# Compute PDF width/height (inches) for a ComplexHeatmap so that long row and
# column names are never clipped.  Sizes the device as:
#
#   body  +  row-name label space (one side)  +  legend  +  margins
#   body  +  column-name label space (top/bottom)  +  title  +  annotations
#
# Character width is estimated as 0.6 * fontsize(pt) / 72 inches per character.
# Column-name space depends on rotation: vertical (90 deg) consumes height equal
# to the label length; horizontal (0 deg) consumes none vertically; 45 deg
# splits the difference via sin/cos.
#
#   body_w_in, body_h_in : heatmap BODY size in inches
#   row_names, col_names : the actual label vectors (for max nchar)
#   row_fontsize, col_fontsize : label font sizes in pt
#   row_names_side  : "left" | "right"   (which side carries row labels)
#   column_names_side : "top" | "bottom"
#   column_names_rot  : label rotation in degrees (0, 45, 90 typical)
#   legend_in    : horizontal allowance for the heatmap legend
#   extra_right_in : extra right allowance (e.g. a dot-size legend)
#   title_in     : vertical allowance for the column title
#   n_top_anno   : number of top annotation bars (each ~0.25 in)
#   margin_in    : base margin on every side
#   max_in       : hard cap per dimension (device sanity limit)
#
# Returns list(width, height) in inches.
# =============================================================================
.heatmap_pdf_dims <- function(body_w_in, body_h_in,
                              row_names, col_names,
                              row_fontsize     = 8,
                              col_fontsize     = 10,
                              row_names_side   = "right",
                              column_names_side = "bottom",
                              column_names_rot = 90,
                              legend_in        = 1.5,
                              legend_side      = "right",
                              extra_right_in   = 0,
                              extra_left_in    = 0,
                              title_in         = 0.4,
                              n_top_anno       = 0,
                              n_col_split      = 0,
                              margin_in        = 0.4,
                              max_in           = 200) {

  row_char_w <- 0.6 * row_fontsize / 72   # inches per character (row labels)
  col_char_w <- 0.6 * col_fontsize / 72   # inches per character (column labels)

  max_rn <- if (length(row_names)) max(nchar(as.character(row_names)), na.rm = TRUE) else 0
  max_cn <- if (length(col_names)) max(nchar(as.character(col_names)), na.rm = TRUE) else 0
  if (!is.finite(max_rn)) max_rn <- 0
  if (!is.finite(max_cn)) max_cn <- 0

  # Row-name label space (horizontal text on one side)
  rn_space <- max_rn * row_char_w + 0.1

  # Column-name space: how much VERTICAL room the (possibly rotated) labels need,
  # plus a small HORIZONTAL overhang for the outermost label.
  rot          <- column_names_rot %% 180
  vert_frac    <- if (rot >= 80 && rot <= 100) 1 else if (rot == 0) 0 else sin(rot * pi / 180)
  horiz_frac   <- if (rot == 0) 1 else cos(rot * pi / 180)
  cn_space_v   <- max_cn * col_char_w * vert_frac + 0.1
  cn_overhang  <- max_cn * col_char_w * horiz_frac * 0.5

  # Column-split gap: ComplexHeatmap inserts ~5mm between each split panel
  col_split_gap_in <- max(0L, n_col_split - 1L) * 0.2

  # Legend allowance goes on the side the legend is actually drawn (left/right
  # consume horizontal space, top/bottom consume vertical). Reserving it on the
  # correct side is what keeps row names from ever overlapping the legend.
  leg_left  <- if (identical(legend_side, "left"))       legend_in else 0
  leg_right <- if (identical(legend_side, "right"))      legend_in else 0
  leg_vert  <- if (legend_side %in% c("top", "bottom"))  legend_in else 0

  # Width
  left_in  <- margin_in + extra_left_in + leg_left +
              (if (identical(row_names_side, "left"))  rn_space else 0)
  right_in <- margin_in + leg_right + extra_right_in +
              (if (identical(row_names_side, "right")) rn_space else 0)
  width_in <- body_w_in + left_in + right_in + cn_overhang + col_split_gap_in

  # Height: column-split titles add ~0.3 in each on top
  col_split_title_in <- if (n_col_split > 0) 0.3 else 0
  top_in    <- margin_in + title_in + col_split_title_in + n_top_anno * 0.25 +
               (if (identical(column_names_side, "top"))    cn_space_v else 0)
  bottom_in <- margin_in +
               (if (identical(column_names_side, "bottom")) cn_space_v else 0)
  height_in <- body_h_in + top_in + bottom_in + leg_vert

  list(width  = min(max_in, max(3, width_in)),
       height = min(max_in, max(3, height_in)))
}


# =============================================================================
# Timestamped run directories + parameter-matched resume
#
# Shared by RunGSEA / RunGSEA_pseudobulk / RunSCssGSEA so that repeated calls
# into the same `output_dir` (e.g. once without covariate correction, once
# with) never collide: by default every call gets its OWN subfolder
#   output_dir/<tag>[_<run_label>]_<YYYYMMDD-HHMMSS>/
# and a small `run_fingerprint.json` recording the call-time arguments that
# affect the actual computation (group.by, covariates, species, ... - NOT
# cosmetic plotting params like heatmap_colors). This is deliberately a
# separate, minimal file from the human-readable analysis_params.json (which
# mixes in values only resolved partway through each function and is not a
# safe/stable basis for an early resume decision).
#
# `resume` semantics:
#   FALSE (default)     - always create a new timestamped folder
#   TRUE                - scan for previous folders under `output_dir` whose
#                         fingerprint matches the CURRENT call; 0 -> fall back
#                         to a fresh folder; 1 -> reuse it; 2+ -> ask via
#                         utils::menu() when interactive(), else stop() with
#                         instructions (resume = "last", or resume_folder=).
#   "last"              - same scan, but silently picks the most recent match
#                         instead of asking.
# `resume_folder`       - explicit override: reuse exactly this folder (a
#                         bare name under output_dir, or a full path),
#                         skipping all scanning/matching.
# `timestamp = FALSE`   - legacy flat behavior: output_dir is used AS the run
#                         directory, unchanged from the original behavior.
# =============================================================================

.nk_run_timestamp <- function() format(Sys.time(), "%Y%m%d-%H%M%S")

# Regex matching this tag's timestamped folder names, with the timestamp
# captured in group 1 so candidates can be sorted most-recent-first.
.nk_run_dir_regex <- function(tag) {
  paste0("^", tag, ".*_(\\d{8}-\\d{6})$")
}

.nk_new_run_dir <- function(output_dir, tag, run_label = NULL) {
  lbl <- if (!is.null(run_label) && nzchar(run_label))
    paste0("_", gsub("[^A-Za-z0-9._-]", "_", run_label)) else ""
  dir_name <- paste0(tag, lbl, "_", .nk_run_timestamp())
  run_dir  <- file.path(output_dir, dir_name)
  dir.create(run_dir, recursive = TRUE, showWarnings = FALSE)
  run_dir
}

# List existing <tag>_* folders under output_dir, most recent first.
.nk_scan_run_dirs <- function(output_dir, tag) {
  if (!dir.exists(output_dir)) return(character(0))
  all_dirs <- list.dirs(output_dir, full.names = FALSE, recursive = FALSE)
  rx       <- .nk_run_dir_regex(tag)
  hits     <- all_dirs[grepl(rx, all_dirs, perl = TRUE)]
  if (length(hits) == 0L) return(character(0))
  ts <- sub(rx, "\\1", hits, perl = TRUE)
  file.path(output_dir, hits[order(ts, decreasing = TRUE)])
}

# MD5 of any R object (serialized), without needing the 'digest' package.
.nk_md5 <- function(x) {
  f <- tempfile(); on.exit(unlink(f), add = TRUE)
  saveRDS(x, f, version = 2, compress = FALSE)   # version 2: no R-version header
  unname(tools::md5sum(f))
}

# A compact identity of the DATA a cached result was computed from: object
# size, the cell names, and the values of the metadata columns that define the
# analysis groups. Stored in run fingerprints so that resume = TRUE only reuses
# a previous run when it was computed on the same cells and the same group
# labels - a re-annotated `group.by` column or a different subset no longer
# matches an old run just because the parameter NAMES are unchanged.
.nk_data_signature <- function(seurat_object, cols = character(0)) {
  cols <- intersect(unique(cols), colnames(seurat_object@meta.data))
  list(
    n_cells    = ncol(seurat_object),
    n_features = nrow(seurat_object),
    cells_md5  = .nk_md5(sort(colnames(seurat_object))),
    meta_md5   = stats::setNames(
      vapply(cols, function(cn)
        .nk_md5(as.character(seurat_object@meta.data[[cn]])), character(1)),
      cols)
  )
}

.nk_write_run_fingerprint <- function(run_dir, params) {
  if (!requireNamespace("jsonlite", quietly = TRUE)) return(invisible(NULL))
  tryCatch(
    jsonlite::write_json(params, file.path(run_dir, "run_fingerprint.json"),
                         auto_unbox = TRUE, null = "null"),
    error = function(e) NULL
  )
  invisible(NULL)
}

.nk_read_run_fingerprint <- function(run_dir) {
  fp <- file.path(run_dir, "run_fingerprint.json")
  if (!file.exists(fp) || !requireNamespace("jsonlite", quietly = TRUE)) return(NULL)
  tryCatch(jsonlite::read_json(fp, simplifyVector = TRUE), error = function(e) NULL)
}

# Canonical-string comparison so nested lists/vectors/NULLs compare sensibly
# regardless of round-tripping through JSON.
.nk_fingerprints_match <- function(a, b) {
  if (!requireNamespace("jsonlite", quietly = TRUE)) return(FALSE)
  canon <- function(x) {
    if (is.list(x) && !is.null(names(x))) x <- x[sort(names(x))]
    tryCatch(jsonlite::toJSON(x, auto_unbox = TRUE, null = "null"),
             error = function(e) NA_character_)
  }
  identical(as.character(canon(a)), as.character(canon(b)))
}

# Main orchestrator. Returns a list(dir = <path>, resumed = <logical>,
# fingerprint = <params actually in effect>). `tag` identifies the calling
# function (e.g. "RunGSEA_pseudobulk"); `current_params` is a named list of
# the call's computation-affecting arguments (raw, as passed by the user -
# built the SAME way on every call so fingerprints compare like for like).
.nk_resolve_run_dir <- function(output_dir, tag, run_label = NULL,
                                timestamp = TRUE, resume = FALSE,
                                resume_folder = NULL, current_params = list()) {
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  if (!isTRUE(timestamp) && is.null(resume_folder) && identical(resume, FALSE)) {
    # Legacy flat mode: output_dir IS the run directory.
    .nk_write_run_fingerprint(output_dir, current_params)
    return(list(dir = output_dir, resumed = FALSE, fingerprint = current_params))
  }

  # Explicit override - skip all scanning/matching.
  if (!is.null(resume_folder)) {
    run_dir <- if (dir.exists(resume_folder)) resume_folder
               else file.path(output_dir, resume_folder)
    if (!dir.exists(run_dir))
      stop("resume_folder '", resume_folder, "' does not exist (looked for it ",
           "directly and under '", output_dir, "').")
    message("scSidekick: Resuming explicitly requested folder: ", run_dir)
    return(list(dir = run_dir, resumed = TRUE,
               fingerprint = .nk_read_run_fingerprint(run_dir) %||% current_params))
  }

  if (isTRUE(resume) || identical(resume, "last")) {
    candidates <- .nk_scan_run_dirs(output_dir, tag)
    matches <- Filter(function(d) {
      fp <- .nk_read_run_fingerprint(d)
      !is.null(fp) && .nk_fingerprints_match(fp, current_params)
    }, candidates)

    if (length(matches) == 0L) {
      message("scSidekick: resume requested but no previous '", tag,
              "' run with matching parameters was found under '", output_dir,
              "' - starting a fresh timestamped run.")
    } else if (length(matches) == 1L) {
      message("scSidekick: Resuming matching previous run: ", matches[[1]])
      return(list(dir = matches[[1]], resumed = TRUE,
                 fingerprint = .nk_read_run_fingerprint(matches[[1]])))
    } else if (identical(resume, "last")) {
      message("scSidekick: ", length(matches), " previous runs match these ",
              "parameters; resume = \"last\" -> using the most recent: ",
              matches[[1]])
      return(list(dir = matches[[1]], resumed = TRUE,
                 fingerprint = .nk_read_run_fingerprint(matches[[1]])))
    } else if (interactive()) {
      ts <- sub(".*_(\\d{8}-\\d{6})$", "\\1", basename(matches))
      choice <- utils::menu(
        choices = c(paste0(ts, "  (", basename(matches), ")"), "Start a new run instead"),
        title = paste0("We found ", length(matches), " folders for ", tag,
                       " timestamped ", paste(ts, collapse = ", "),
                       " with matching parameters - which one to resume?")
      )
      if (choice >= 1L && choice <= length(matches)) {
        message("scSidekick: Resuming: ", matches[[choice]])
        return(list(dir = matches[[choice]], resumed = TRUE,
                   fingerprint = .nk_read_run_fingerprint(matches[[choice]])))
      }
      message("scSidekick: Starting a fresh timestamped run instead.")
    } else {
      stop(
        "resume = TRUE matched ", length(matches), " previous '", tag, "' runs ",
        "with the same parameters, and this session is not interactive so ",
        "scSidekick cannot ask which one to use:\n  ",
        paste(matches, collapse = "\n  "),
        "\nRe-run with resume = \"last\" to use the most recent automatically, ",
        "or resume_folder = \"<one of the paths above>\" to pick one explicitly."
      )
    }
  }

  # Fresh run (default path, and the fallback from every branch above).
  run_dir <- .nk_new_run_dir(output_dir, tag, run_label)
  .nk_write_run_fingerprint(run_dir, current_params)
  list(dir = run_dir, resumed = FALSE, fingerprint = current_params)
}


# =============================================================================
# .nk_call_text()
# Captures the exact call a pathway-analysis function was invoked with (as the
# user literally typed it - unevaluated argument expressions, not the objects
# they refer to) and deparses it to a single-line string for the methods JSON,
# e.g. "RunGSEA_pseudobulk(seurat_object = obj, contrast.by = \"groups\", ...)".
# Because match.call() captures the CALL EXPRESSION rather than evaluating
# arguments, a large object passed by variable name (seurat_object = MyObj)
# appears only as its symbol "MyObj" - never serialized into the JSON.
# `mc` must be match.call() captured in the caller's own frame (calling it
# from inside this helper would capture the wrong call).
# =============================================================================
.nk_call_text <- function(mc, fn_name) {
  tryCatch({
    mc[[1]] <- as.name(fn_name)
    txt <- paste(deparse(mc, width.cutoff = 500L), collapse = " ")
    gsub("[ \t]+", " ", txt)
  }, error = function(e) NULL)
}


# =============================================================================
# .nk_resolve_pdf_name()
#
# Single, shared place for "what filename does this saved PDF get" - so
# file_name / timestamp / auto-naming that includes split.by, row.by, etc.
# behaves IDENTICALLY across every plotting function instead of each one
# re-implementing slightly different paste()+gsub() logic inline.
#
#   file_name  - the user's explicit override (NULL/"" means auto-deduce)
#   auto_parts - character vector of name components to auto-deduce from, IN
#                ORDER (e.g. c(object_name, subset_name, group.by, split.by,
#                row.by, "SlingshotTrajectory", style)). NULL/NA/"" elements
#                are dropped automatically, so callers can pass e.g.
#                split.by even when it's NULL without an if/else at the call
#                site. Callers are responsible for including whichever of
#                their own arguments (split.by, row.by, group.by, ...) should
#                actually be reflected in the auto name - this helper doesn't
#                know which arguments a given function has.
#   timestamp  - append "_YYYYMMDD-HHMMSS" when TRUE, so repeated runs are
#                versioned instead of silently overwriting the previous PDF.
#
# Returns the sanitized file-name STEM (no directory, no ".pdf" extension) -
# callers still do their own file.path(output_dir, paste0(stem, ".pdf")).
# =============================================================================
.nk_resolve_pdf_name <- function(file_name, auto_parts, timestamp = FALSE) {
  base <- if (!is.null(file_name) && nzchar(file_name)) {
    file_name
  } else {
    parts <- auto_parts[!is.na(auto_parts) & nzchar(auto_parts)]
    paste(parts, collapse = "_")
  }
  fname <- gsub("[^A-Za-z0-9._-]", "_", base)
  if (isTRUE(timestamp))
    fname <- paste0(fname, "_", format(Sys.time(), "%Y%m%d-%H%M%S"))
  fname
}

# patchwork's plot_annotation(theme = ) with ggplot2 >= 4 gives a harmless warning,
# "annotation$theme is not a valid theme", although the layout is correct. This
# runs `expr` and drops only that warning (every other warning still shows).
.nk_mute_theme_warning <- function(expr) {
  withCallingHandlers(expr, warning = function(w) {
    if (grepl("annotation$theme is not a valid theme", conditionMessage(w), fixed = TRUE))
      invokeRestart("muffleWarning")
  })
}

# Legends are measured with the metrics of whichever graphics device is current
# when ggplot2 builds them. With no device open, an interactive macOS session
# opens the quartz screen device and a script opens the PDF device, so the same
# code gave a differently sized legend depending on how R was started. The
# figures are saved as PDF, so the legend is always built on a throwaway PDF
# device. The user's current device is restored afterwards.
.nk_get_legend <- function(...) {
  old <- grDevices::dev.cur()
  grDevices::pdf(NULL)
  on.exit({
    grDevices::dev.off()
    if (old > 1L) try(grDevices::dev.set(old), silent = TRUE)
  }, add = TRUE)
  ggpubr::get_legend(...)
}
