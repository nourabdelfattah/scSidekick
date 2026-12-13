# =============================================================================
# summarize_pathways.R
#
# SummarizePathways(): walk a sprawling GSEA/fgsea output tree (many contrasts,
# each with per-database subfolders, often several re-run versions) and
# collapse it into a small set of biology-first summary tables.
#
# Pairs with SummarizeMethods() - that one consolidates the methods PROSE,
# this one consolidates the RESULTS.
# =============================================================================

# ---------------------------------------------------------------------------
# .nk_gsea_method_of()
# Classify a result file by analysis method from its path. Folder names are
# the reliable signal (a run's analysis_params.json can be overwritten by a
# later run into the same tree).
# ---------------------------------------------------------------------------
.nk_gsea_method_of <- function(rel_path) {
  d <- tolower(gsub("\\\\", "/", rel_path))
  # ssGSEA / GSVA output often lives in an ssGSEA/ sub-folder INSIDE a
  # RunGSEA_pseudobulk_* tree - check it before the pseudobulk root name.
  if (grepl("ssgsea|gsva", d))                              return("ssgsea")
  if (grepl("rungsea_pseudobulk|pseudobulk", d))            return("pseudobulk")
  if (grepl("(^|/)rungsea([_-]?[0-9]+)?(/|$)|rungsea", d))  return("gsea")
  "gsea"   # default: a bare NES table with no method hint
}

# ---------------------------------------------------------------------------
# .nk_gsea_run_of()
# Which analysis run a file belongs to: the deepest RunGSEA* ancestor dir if
# there is one, else the top-level folder under the scanned root. Distinct
# top-level folders are treated as distinct runs and never pooled.
# ---------------------------------------------------------------------------
.nk_gsea_run_of <- function(rel_path) {
  parts <- utils::head(strsplit(gsub("\\\\", "/", rel_path), "/", fixed = TRUE)[[1]], -1L)
  if (!length(parts)) return("<root>")
  hit <- grep("^rungsea", tolower(parts))
  if (length(hit)) return(paste(parts[seq_len(max(hit))], collapse = "/"))
  parts[1]
}

# ---------------------------------------------------------------------------
# .nk_gsea_read_one()
# Read one result CSV and normalize to the canonical long schema:
#   pathway, pval, padj, NES, size, leadingEdge, cell_type, contrast, db
# Returns NULL if the file is not a recognizable fgsea NES table.
#
# Two on-disk layouts are handled:
#   * pseudobulk  - cell_type / contrast / db are columns (trusted)
#   * group-level - fgsea's raw columns; cell_type / contrast / db are parsed
#                   from the path ( <root>/<contrast>/<db>/<db> <ct> ... .csv )
# ---------------------------------------------------------------------------
.nk_gsea_read_one <- function(path, root) {
  df <- tryCatch(
    utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE),
    error = function(e) NULL
  )
  if (is.null(df) || !nrow(df)) return(NULL)
  cols <- colnames(df)
  # drop the unnamed row-number column write.csv(row.names=TRUE) leaves behind
  if (cols[1] %in% c("", "X", "X.1")) { df <- df[, -1, drop = FALSE]; cols <- colnames(df) }
  if (!all(c("pathway", "NES", "padj") %in% cols)) return(NULL)

  rel  <- .nk_rel(path, root)
  segs <- strsplit(gsub("\\\\", "/", rel), "/", fixed = TRUE)[[1]]

  has_meta <- all(c("cell_type", "contrast", "db") %in% cols)
  if (has_meta) {
    out <- data.frame(
      pathway   = as.character(df$pathway),
      pval      = suppressWarnings(as.numeric(df$pval  %||% NA)),
      padj      = suppressWarnings(as.numeric(df$padj)),
      NES       = suppressWarnings(as.numeric(df$NES)),
      size      = suppressWarnings(as.numeric(df$size  %||% NA)),
      leadingEdge = if ("leadingEdge" %in% cols) as.character(df$leadingEdge) else NA_character_,
      cell_type = as.character(df$cell_type),
      contrast  = as.character(df$contrast),
      db        = as.character(df$db),
      stringsAsFactors = FALSE
    )
    meta_conf <- "columns"
  } else {
    # group-level: db = parent dir; contrast = grandparent dir (if any), with
    # the split.by level added when the run was split; cell_type from the file
    # name (see .nk_gsea_parse_name()).
    db_guess  <- if (length(segs) >= 2) segs[length(segs) - 1] else NA_character_
    ctr_guess <- if (length(segs) >= 3) segs[length(segs) - 2] else NA_character_
    parsed    <- .nk_gsea_parse_name(path, db_guess)
    ct_guess  <- parsed$cell_type
    if (!is.na(parsed$split) && parsed$split != "All")
      ctr_guess <- if (is.na(ctr_guess) || ctr_guess == "All") parsed$split
                   else paste(ctr_guess, parsed$split, sep = " / ")
    out <- data.frame(
      pathway   = as.character(df$pathway),
      pval      = suppressWarnings(as.numeric(df$pval %||% NA)),
      padj      = suppressWarnings(as.numeric(df$padj)),
      NES       = suppressWarnings(as.numeric(df$NES)),
      size      = suppressWarnings(as.numeric(df$size %||% NA)),
      leadingEdge = if ("leadingEdge" %in% cols) as.character(df$leadingEdge) else NA_character_,
      cell_type = ct_guess,
      contrast  = ctr_guess,
      db        = db_guess,
      stringsAsFactors = FALSE
    )
    meta_conf <- "path"
  }
  out <- out[!is.na(out$NES) & nzchar(out$pathway), , drop = FALSE]
  if (!nrow(out)) return(NULL)
  attr(out, "meta_conf") <- meta_conf
  out
}

# ---------------------------------------------------------------------------
# .nk_gsea_parse_name()
# RunGSEA() names a result "<db> <cell type> <split> <label>.csv" and keeps it in
# <label>/<db>/. Cell types and split levels can contain spaces, so the name is
# not split on spaces: the label is the folder name, and the split levels are
# read from the DE cache files (de_cache_<split>_<label>.rds) in <label>/.
# Without those files the split level is taken to be a single word.
# ---------------------------------------------------------------------------
.nk_gsea_parse_name <- function(path, db) {
  none <- list(cell_type = NA_character_, split = NA_character_)
  stem <- tools::file_path_sans_ext(basename(path))
  if (is.na(db) || !startsWith(stem, paste0(db, " "))) return(none)
  rest <- substring(stem, nchar(db) + 2L)

  lab_dir <- dirname(dirname(path))
  lab     <- basename(lab_dir)
  cut_end <- function(x, end) substring(x, 1L, nchar(x) - nchar(end))

  caches <- list.files(lab_dir, pattern = "^de_cache_.*[.]rds$")
  ending <- paste0("_", lab, ".rds")
  caches <- caches[endsWith(caches, ending)]
  splits <- substring(cut_end(caches, ending), nchar("de_cache_") + 1L)
  for (sp in splits[order(-nchar(splits))]) {          # longest first: "Not AD" before "AD"
    end <- paste0(" ", sp, " ", lab)
    if (endsWith(rest, end) && nchar(rest) > nchar(end))
      return(list(cell_type = cut_end(rest, end), split = sp))
  }

  end <- paste0(" ", lab)
  if (endsWith(rest, end)) {
    rest <- cut_end(rest, end)
    last <- sub("^.* ", "", rest)
    if (grepl(" ", rest, fixed = TRUE))
      return(list(cell_type = cut_end(rest, paste0(" ", last)), split = last))
  }
  list(cell_type = rest, split = NA_character_)
}

# small path helper (vectorized; avoids regex-escaping the root)
.nk_rel <- function(path, root) {
  p <- gsub("\\\\", "/", path)
  r <- sub("/$", "", gsub("\\\\", "/", root))
  pre <- paste0(r, "/")
  ifelse(startsWith(p, pre), substring(p, nchar(pre) + 1L), p)
}

# ---------------------------------------------------------------------------
# .nk_theme_label()
# Name a pathway cluster from the most frequent informative token across its
# member gene-set names (aPEAR-style).
# ---------------------------------------------------------------------------
.nk_theme_label <- function(pathways) {
  drop_tok <- c("HALLMARK", "REACTOME", "GOBP", "GOMF", "GOCC", "KEGG", "MEDICUS",
                "WP", "PID", "BIOCARTA", "HP", "OF", "THE", "TO", "IN", "AND",
                "BY", "A", "AN", "VIA", "FOR", "WITH", "ON", "AT", "OR", "FROM",
                "PATHWAY", "PATHWAYS", "SIGNALING", "PROCESS", "RESPONSE",
                "REGULATION", "POSITIVE", "NEGATIVE", "ACTIVITY", "SYSTEM")
  toks <- unlist(strsplit(toupper(pathways), "[_ ]+"))
  toks <- toks[nchar(toks) > 2 & !toks %in% drop_tok & !grepl("^[0-9]+$", toks)]
  if (!length(toks)) return("Mixed / unlabeled")
  tab <- sort(table(toks), decreasing = TRUE)
  key <- utils::head(names(tab), if (length(tab) >= 2 && tab[2] >= 2) 2L else 1L)
  paste(vapply(key, function(w) paste0(substring(w, 1, 1),
                                       tolower(substring(w, 2))), character(1)),
        collapse = " ")
}

# ---------------------------------------------------------------------------
# .nk_assign_pathway_themes()
# Adds set_class + theme + theme_method to a long GSEA frame.
#  * theme_map (data.frame: pathway, theme)  -> authoritative join
#  * method = "keyword" (default)            -> name-based rule vocabulary
#  * method = "cluster"                      -> leading-edge overlap clustering
#    (kept for completeness; too sparse to group a large mixed result well)
#  * anything left unthemed keeps its set_class.
# ---------------------------------------------------------------------------
.nk_assign_pathway_themes <- function(g, theme_map = NULL, method = "keyword",
                                      rules = NULL, min_overlap = 0.10) {
  g$set_class <- .nk_msigdb_set_class(g$pathway)

  if (!is.null(theme_map)) {
    tm <- theme_map[, intersect(c("pathway", "theme"), colnames(theme_map)), drop = FALSE]
    tm <- tm[!duplicated(tm$pathway), , drop = FALSE]
    g$theme <- tm$theme[match(g$pathway, tm$pathway)]
    g$theme_method <- ifelse(is.na(g$theme), "set_class", "theme_map")
    g$theme[is.na(g$theme)] <- g$set_class[is.na(g$theme)]
    return(g)
  }

  if (method == "keyword") {
    g$theme <- NA_character_
    g$theme_method <- NA_character_
    # 1. curated MSigDB -> theme table (Hallmark / Reactome / GO:BP / ...)
    tbl <- .nk_pathway_theme_table()
    if (!is.null(tbl) && is.null(rules)) {
      mi <- match(g$pathway, tbl$pathway)
      g$theme[!is.na(mi)]        <- tbl$theme[mi[!is.na(mi)]]
      g$theme_method[!is.na(mi)] <- "curated"
    }
    # 2. name-based keyword rules for the remainder
    need <- which(is.na(g$theme))
    if (length(need)) {
      kw <- .nk_pathway_theme_of(g$pathway[need], rules)
      g$theme[need]        <- kw
      g$theme_method[need][!is.na(kw)] <- "keyword"
    }
    # 3. coarse class for anything still unthemed
    unthemed <- is.na(g$theme)
    g$theme[unthemed]        <- g$set_class[unthemed]
    g$theme_method[unthemed] <- "set_class"
    return(g)
  }

  g$theme <- NA_character_
  g$theme_method <- "set_class"

  themeable <- g$set_class %in% .nk_themeable_classes
  paths <- unique(g$pathway[themeable])
  # leading-edge gene set per pathway = union across all rows
  le_by_path <- lapply(paths, function(p) {
    raw <- unique(g$leadingEdge[g$pathway == p & !is.na(g$leadingEdge)])
    unique(unlist(lapply(raw, .parse_leading_edge)))
  })
  names(le_by_path) <- paths
  n_le <- vapply(le_by_path, length, integer(1))
  clusterable <- paths[n_le >= 3]

  if (length(clusterable) >= 3) {
    sets <- le_by_path[clusterable]
    m <- length(sets)
    jac <- matrix(0, m, m, dimnames = list(clusterable, clusterable))
    for (i in seq_len(m - 1)) for (j in (i + 1):m) {
      a <- sets[[i]]; b <- sets[[j]]
      u <- length(union(a, b))
      v <- if (u == 0) 0 else length(intersect(a, b)) / u
      jac[i, j] <- jac[j, i] <- v
    }
    hc  <- stats::hclust(stats::as.dist(1 - jac), method = "average")
    cl  <- stats::cutree(hc, h = 1 - min_overlap)
    for (k in unique(cl)) {
      members <- clusterable[cl == k]
      lab <- .nk_theme_label(members)
      g$theme[g$pathway %in% members]        <- lab
      g$theme_method[g$pathway %in% members] <- "leadingEdge_cluster"
    }
  }
  # everything still unthemed -> set_class
  g$theme[is.na(g$theme)] <- g$set_class[is.na(g$theme)]
  g
}


#' Consolidate a sprawling GSEA output tree into biology-first summary tables
#'
#' @description
#' Walks an \code{output_dir} produced by \code{\link{RunGSEA}} /
#' \code{\link{RunGSEA_pseudobulk}} - typically many contrast folders, each
#' with per-database sub-folders and often several re-run versions - and
#' collapses it into a handful of tables organized around biological themes
#' rather than folders.
#'
#' Steps: discover every fgsea result CSV; classify each by method
#' (\code{pseudobulk} / \code{gsea}) and run; pool within method only; drop
#' byte-identical re-runs and keep the newest of timestamp-versioned
#' duplicates; assign each gene set a coarse class (\code{\link{MsigdbSetClass}})
#' and a biological theme; then emit per-theme and top-hit tables plus a
#' readable digest.
#'
#' Theme assignment: if \code{theme_map} is supplied it is used verbatim.
#' Otherwise the pathway-like sets (Hallmark, canonical pathways, GO:BP) are
#' clustered by \emph{leading-edge gene overlap}, pooled across every contrast
#' so the theme labels are stable across the whole tree; sets without a usable
#' leading edge fall back to their class.
#'
#' @param output_dir Directory to scan. The top level of a GSEA analysis tree.
#' @param padj Significance cutoff for the "n significant" counts, the
#'   \code{pathways} / \code{top_hits} tables and the digest. Default
#'   \code{0.05}. (Named \code{padj} for back-compat; the column it is applied
#'   to is set by \code{sig_by}.)
#' @param sig_by Which column the \code{padj} cutoff filters on:
#'   \code{"padj"} (default, BH-adjusted) or \code{"pval"} (raw). Use
#'   \code{"pval"} when a run produced few or no sets past FDR and you want the
#'   nominal hits.
#' @param recursive Recurse into sub-folders. Default \code{TRUE}.
#' @param methods Which methods to include. Default
#'   \code{c("pseudobulk", "gsea")}. \code{"ssgsea"} files are inventoried but
#'   not themed.
#' @param theme_map Optional data frame with columns \code{pathway} and
#'   \code{theme} - a curated map that overrides \code{theme}.
#' @param theme How to assign themes when \code{theme_map} is not given:
#'   \code{"keyword"} (default) uses \code{\link{PathwayTheme}}'s name-based
#'   rule vocabulary; \code{"cluster"} groups by leading-edge gene overlap
#'   (kept for completeness - too sparse to group a large mixed result well).
#' @param theme_rules Optional named list of \code{theme = c(keyword, ...)}
#'   rules to override the built-in vocabulary (\code{theme = "keyword"} only).
#' @param n_hits How many pathways per contrast x cell type to keep in the
#'   \code{top_hits} convenience table (ranked by \code{|NES|}). The full,
#'   untruncated set of significant pathways is always in \code{$pathways}.
#'   Default \code{25}.
#' @param out_file Path for the written summary. \code{NULL} (default) writes
#'   \code{Pathways_Summary.csv} and \code{Pathways_Summary.txt} into
#'   \code{output_dir}; \code{NA} disables writing.
#'
#' @return Invisibly, a list with \code{by_theme}, \code{pathways} (every
#'   significant gene set with its theme, class, NES, padj and source file -
#'   nothing truncated), \code{top_hits} (the per-group \code{n_hits} view),
#'   \code{inventory}, \code{themes} data frames and the digest \code{text}.
#' @export
#'
#' @examplesIf requireNamespace("Seurat", quietly = TRUE) && requireNamespace("presto", quietly = TRUE) && requireNamespace("fgsea", quietly = TRUE)
#' pbmc <- SeuratObject::pbmc_small
#' gene_sets <- list(
#'   T_cell  = c("CD3D", "CD3E", "CD2", "IL7R", "LCK", "CD7", "CCR7", "MAL",
#'               "LDHB", "CD247", "IL32", "GZMK", "PTPN22", "SATB1", "TCF7"),
#'   B_cell  = c("MS4A1", "CD79A", "CD79B", "CD19", "TCL1A", "BANK1", "FCER2",
#'               "CD180", "HVCN1", "FCRLA", "CD200", "IGLL5", "EAF2"),
#'   Myeloid = c("LYZ", "S100A8", "S100A9", "CD14", "FCN1", "TYROBP", "CST3",
#'               "CTSS", "FCGR3A", "MS4A7", "AIF1", "LST1", "CD68", "FCER1G"),
#'   NK      = c("GNLY", "NKG7", "GZMB", "GZMA", "PRF1", "CST7", "CTSW", "KLRD1",
#'               "FGFBP2", "GZMH", "CCL4", "SPON2", "CLIC3", "IL2RB", "XCL2")
#' )
#' \donttest{
#' gsea_dir <- file.path(tempdir(), "gsea_example")
#' RunGSEA(pbmc, group.by = "RNA_snn_res.1", split.by = NULL,
#'         gene_sets = gene_sets, min_cells = 5, output_dir = gsea_dir,
#'         timestamp = FALSE)
#' summary <- SummarizePathways(gsea_dir)
#' head(summary$pathways)
#' PlotPathwaySummary(summary, drop_fallback = FALSE, output_dir = tempdir())
#' }
SummarizePathways <- function(output_dir,
                              padj      = 0.05,
                              sig_by    = c("padj", "pval"),
                              recursive = TRUE,
                              methods   = c("pseudobulk", "gsea"),
                              theme_map = NULL,
                              theme     = c("keyword", "cluster"),
                              theme_rules = NULL,
                              n_hits    = 25,
                              out_file  = NULL) {
  theme  <- match.arg(theme)
  sig_by <- match.arg(sig_by)

  output_dir <- normalizePath(path.expand(output_dir), mustWork = FALSE)
  if (!dir.exists(output_dir))
    stop("output_dir does not exist: ", output_dir)
  methods <- match.arg(methods, c("pseudobulk", "gsea", "ssgsea"), several.ok = TRUE)

  all_csv <- list.files(output_dir, pattern = "\\.csv$", full.names = TRUE,
                        recursive = recursive)
  # obvious non-result tables (incl. this function's own written output)
  all_csv <- all_csv[!grepl("(^|/)(DE |leading_edge_genes|top_degs|analysis_params|Pathways_Summary)",
                            basename(all_csv), ignore.case = TRUE)]
  if (!length(all_csv))
    stop("No .csv files found under ", output_dir)

  # Classify on the path INCLUDING the scan-root name, so a scan rooted at a
  # RunGSEA_pseudobulk_* folder is still recognized as pseudobulk. When the
  # root itself is a run folder the whole tree is one run.
  root_base   <- basename(output_dir)
  root_is_run <- grepl("^rungsea", tolower(root_base))
  path_for_class <- file.path(root_base, .nk_rel(all_csv, output_dir))

  inv <- data.frame(
    file = .nk_rel(all_csv, output_dir), abs = all_csv, stringsAsFactors = FALSE
  )
  inv$method <- vapply(path_for_class, .nk_gsea_method_of, character(1))
  inv$run    <- if (root_is_run) rep("<root>", length(all_csv)) else
    vapply(path_for_class, .nk_gsea_run_of, character(1))
  inv$md5    <- unname(tools::md5sum(all_csv))
  inv$mtime  <- file.info(all_csv)$mtime
  inv$stem   <- gsub("_?[0-9]{8}-[0-9]{6}", "", basename(inv$file))
  inv$status <- NA_character_
  inv$n_rows <- NA_integer_
  inv$n_sig  <- NA_integer_
  inv$has_leadingEdge <- FALSE
  inv$cell_type <- NA_character_
  inv$contrast  <- NA_character_
  inv$db        <- NA_character_

  keep_methods <- inv$method %in% methods
  inv$status[!keep_methods] <- "skipped:method"

  # byte-identical dedup, scoped to a single folder: a re-saved copy of the
  # same result. Identical bytes in DIFFERENT folders (e.g. two contrasts) are
  # left alone - they are distinct results that happen to match.
  inv$dir <- dirname(inv$file)
  for (dk in unique(inv$dir[keep_methods])) {
    idx <- which(keep_methods & inv$dir == dk & is.na(inv$status))
    dup <- idx[duplicated(inv$md5[idx])]
    inv$status[dup] <- "dropped:identical"
  }
  # timestamp-version dedup: newest mtime wins within run+stem
  live <- which(is.na(inv$status))
  grp  <- paste(inv$run[live], inv$stem[live], sep = "\r")
  for (gk in unique(grp)) {
    gi <- live[grp == gk]
    if (length(gi) > 1) {
      keep <- gi[which.max(inv$mtime[gi])]
      inv$status[setdiff(gi, keep)] <- "dropped:superseded"
    }
  }

  # ---- load survivors ----
  frames <- list()
  for (i in which(is.na(inv$status))) {
    if (inv$method[i] == "ssgsea") { inv$status[i] <- "inventoried:ssgsea"; next }
    d <- .nk_gsea_read_one(inv$abs[i], output_dir)
    if (is.null(d)) { inv$status[i] <- "skipped:schema"; next }
    d$method      <- inv$method[i]
    d$run         <- inv$run[i]
    d$source_file <- inv$file[i]
    inv$status[i]         <- "loaded"
    inv$n_rows[i]         <- nrow(d)
    inv$n_sig[i]          <- sum(d[[sig_by]] < padj, na.rm = TRUE)
    inv$has_leadingEdge[i] <- any(!is.na(d$leadingEdge) & nzchar(d$leadingEdge))
    inv$cell_type[i]     <- d$cell_type[1]
    inv$contrast[i]      <- d$contrast[1]
    inv$db[i]            <- d$db[1]
    frames[[length(frames) + 1]] <- d
  }
  if (!length(frames))
    stop("Found ", length(all_csv), " CSV(s) but none were readable fgsea tables.")

  g <- do.call(rbind, frames)
  g <- .nk_assign_pathway_themes(g, theme_map = theme_map, method = theme,
                                 rules = theme_rules)

  sig <- g[!is.na(g[[sig_by]]) & g[[sig_by]] < padj, , drop = FALSE]

  # ---- by_theme ----
  key <- interaction(sig$contrast, sig$cell_type, sig$theme, drop = TRUE, sep = "\r")
  by_theme <- do.call(rbind, lapply(split(sig, key), function(s) {
    top <- s$pathway[which.max(abs(s$NES))]
    data.frame(
      contrast      = s$contrast[1],
      cell_type     = s$cell_type[1],
      theme         = s$theme[1],
      n_sig         = nrow(s),
      n_up          = sum(s$NES > 0),
      n_down        = sum(s$NES < 0),
      median_NES    = round(stats::median(s$NES), 2),
      top_pathway   = top,
      top_NES       = round(s$NES[s$pathway == top][1], 2),
      theme_method  = s$theme_method[1],
      stringsAsFactors = FALSE
    )
  }))
  if (!is.null(by_theme))
    by_theme <- by_theme[order(by_theme$contrast, by_theme$cell_type,
                               -abs(by_theme$median_NES)), ]

  # ---- pathways: every significant gene set, nothing truncated ----
  pcols <- c("contrast", "cell_type", "db", "method", "pathway", "theme",
             "set_class", "theme_method", "NES", "pval", "padj", "size",
             "leadingEdge", "source_file")
  pathways <- sig[, intersect(pcols, colnames(sig)), drop = FALSE]
  pathways <- pathways[order(pathways$contrast, pathways$cell_type,
                             -abs(pathways$NES)), ]
  rownames(pathways) <- NULL

  # ---- top_hits: per contrast x cell_type, top n_hits by |NES| ----
  key2 <- interaction(sig$contrast, sig$cell_type, drop = TRUE, sep = "\r")
  top_hits <- do.call(rbind, lapply(split(sig, key2), function(s) {
    s <- s[order(-abs(s$NES)), ]
    utils::head(s[, c("contrast", "cell_type", "db", "pathway", "theme",
                      "set_class", "NES", "padj")], n_hits)
  }))

  # ---- themes rollup ----
  themes <- do.call(rbind, lapply(split(g, g$theme), function(s) {
    data.frame(
      theme         = s$theme[1],
      set_class     = paste(sort(unique(s$set_class)), collapse = "; "),
      n_pathways    = length(unique(s$pathway)),
      n_contrasts   = length(unique(stats::na.omit(s$contrast))),
      n_sig_total   = sum(s[[sig_by]] < padj, na.rm = TRUE),
      theme_method  = s$theme_method[1],
      stringsAsFactors = FALSE
    )
  }))
  themes <- themes[order(-themes$n_sig_total), ]

  # ---- digest text ----
  n_loaded  <- sum(inv$status == "loaded")
  n_dropped <- sum(grepl("^dropped", inv$status))
  lines <- c(
    paste0("Pathway-enrichment results in this analysis were summarized using ",
           .nk_rrid_cite("SummarizePathways"), "."),
    "",
    sprintf("Scanned %s: %d result file(s), %d loaded, %d redundant re-run(s) dropped, %d method(s) [%s].",
            output_dir, length(all_csv), n_loaded, n_dropped,
            length(unique(inv$method[inv$status == "loaded"])),
            paste(sort(unique(inv$method[inv$status == "loaded"])), collapse = ", ")),
    sprintf("%d significant gene set(s) at %s < %s, across %d contrast(s) and %d theme(s).",
            nrow(sig), sig_by, format(padj),
            length(unique(stats::na.omit(sig$contrast))),
            length(unique(sig$theme))),
    if (any(inv$status == "inventoried:ssgsea"))
      sprintf("Note: %d ssGSEA/GSVA file(s) were found but are not themed here (different statistic).",
              sum(inv$status == "inventoried:ssgsea"))
    else NULL,
    if (any(inv$status == "skipped:schema"))
      sprintf("Note: %d file(s) had an unrecognized schema and were skipped (see $inventory).",
              sum(inv$status == "skipped:schema"))
    else NULL,
    ""
  )
  for (ct in sort(unique(stats::na.omit(by_theme$contrast)))) {
    sub <- by_theme[by_theme$contrast == ct, ]
    lines <- c(lines, paste0("## ", ct))
    for (r in seq_len(nrow(sub))) {
      lines <- c(lines, sprintf(
        "  - %s%s: %d sig (%du/%dd), median NES %.2f; top: %s (NES %.2f)",
        sub$theme[r],
        if (!is.na(sub$cell_type[r])) paste0(" [", sub$cell_type[r], "]") else "",
        sub$n_sig[r], sub$n_up[r], sub$n_down[r], sub$median_NES[r],
        sub$top_pathway[r], sub$top_NES[r]))
    }
    lines <- c(lines, "")
  }
  n_fallback <- length(unique(g$pathway[g$theme_method == "set_class"]))
  meth_mix <- sort(table(g$theme_method[!duplicated(g$pathway)]), decreasing = TRUE)
  lines <- c(lines,
    "---",
    paste0("Theme labels via ",
           if (!is.null(theme_map)) "the supplied theme_map"
           else if (theme == "keyword")
             paste0("the curated table + PathwayTheme() rules (",
                    paste(sprintf("%s %d", names(meth_mix), meth_mix), collapse = ", "), ")")
           else "leading-edge overlap clustering (data-derived; review before quoting)",
           sprintf("; %d gene set(s) matched nothing and are grouped by class.", n_fallback)),
    "Distinct top-level folders are treated as separate analyses and never pooled.")
  text <- paste(lines, collapse = "\n")

  # ---- write ----
  if (is.null(out_file)) {
    csv_out <- file.path(output_dir, "Pathways_Summary.csv")
    txt_out <- file.path(output_dir, "Pathways_Summary.txt")
  } else if (!is.na(out_file)) {
    csv_out <- sub("\\.txt$", ".csv", out_file)
    txt_out <- sub("\\.csv$", ".txt", out_file)
  } else {
    csv_out <- txt_out <- NA
  }
  if (!is.na(csv_out)) {
    all_out <- sub("\\.csv$", "_all_significant.csv", csv_out)
    utils::write.csv(by_theme, csv_out, row.names = FALSE)
    utils::write.csv(pathways[, setdiff(colnames(pathways), "leadingEdge")],
                     all_out, row.names = FALSE)
    writeLines(text, txt_out)
    message("scSidekick: wrote ", .nk_rel(csv_out, output_dir), ", ",
            .nk_rel(all_out, output_dir), " and ", .nk_rel(txt_out, output_dir))
  }

  cat(text, "\n")
  invisible(list(by_theme = by_theme, pathways = pathways, top_hits = top_hits,
                 inventory = inv, themes = themes, text = text,
                 output_dir = output_dir))
}


#' Collapse re-rendered figure files in an analysis tree
#'
#' @description
#' Scans \code{output_dir} for figure files (\code{.pdf}, \code{.png},
#' \code{.svg}) and groups those that are re-renders of the same plot -
#' identical base name once a \code{_YYYYMMDD-HHMMSS} stamp is stripped, within
#' the same run folder. For each group it reports how many copies exist, how
#' many are byte-for-byte identical, and which file is newest.
#'
#' Report only - nothing is deleted. The \code{redundant} column lists the
#' older copies so you can remove them yourself once you have looked.
#'
#' @param output_dir Directory to scan.
#' @param recursive Recurse into sub-folders. Default \code{TRUE}.
#' @param min_copies Only report groups with at least this many files. Default
#'   \code{2}.
#'
#' @return Invisibly, a data frame with one row per figure group: \code{run},
#'   \code{stem}, \code{n_copies}, \code{n_byte_identical}, \code{keep} (newest),
#'   \code{redundant} (\code{;}-joined older paths).
#' @export
#'
#' @examplesIf requireNamespace("Seurat", quietly = TRUE) && requireNamespace("presto", quietly = TRUE) && requireNamespace("fgsea", quietly = TRUE)
#' pbmc <- SeuratObject::pbmc_small
#' gene_sets <- list(
#'   T_cell  = c("CD3D", "CD3E", "CD2", "IL7R", "LCK", "CD7", "CCR7", "MAL",
#'               "LDHB", "CD247", "IL32", "GZMK", "PTPN22", "SATB1", "TCF7"),
#'   B_cell  = c("MS4A1", "CD79A", "CD79B", "CD19", "TCL1A", "BANK1", "FCER2",
#'               "CD180", "HVCN1", "FCRLA", "CD200", "IGLL5", "EAF2"),
#'   Myeloid = c("LYZ", "S100A8", "S100A9", "CD14", "FCN1", "TYROBP", "CST3",
#'               "CTSS", "FCGR3A", "MS4A7", "AIF1", "LST1", "CD68", "FCER1G"),
#'   NK      = c("GNLY", "NKG7", "GZMB", "GZMA", "PRF1", "CST7", "CTSW", "KLRD1",
#'               "FGFBP2", "GZMH", "CCL4", "SPON2", "CLIC3", "IL2RB", "XCL2")
#' )
#' \donttest{
#' gsea_dir <- file.path(tempdir(), "gsea_example")
#' RunGSEA(pbmc, group.by = "RNA_snn_res.1", split.by = NULL,
#'         gene_sets = gene_sets, min_cells = 5, output_dir = gsea_dir,
#'         timestamp = FALSE)
#' TriagePathwayFigures(gsea_dir)
#' }
TriagePathwayFigures <- function(output_dir, recursive = TRUE, min_copies = 2L) {

  output_dir <- normalizePath(path.expand(output_dir), mustWork = FALSE)
  if (!dir.exists(output_dir))
    stop("output_dir does not exist: ", output_dir)

  files <- list.files(output_dir, pattern = "\\.(pdf|png|svg)$",
                      full.names = TRUE, recursive = recursive, ignore.case = TRUE)
  if (!length(files)) {
    message("scSidekick: no figure files under ", output_dir)
    return(invisible(data.frame()))
  }

  rel   <- .nk_rel(files, output_dir)
  run   <- if (grepl("^rungsea", tolower(basename(output_dir)))) rep("<root>", length(files)) else
    vapply(rel, .nk_gsea_run_of, character(1))
  stem  <- gsub("_?[0-9]{8}-[0-9]{6}", "", basename(rel))
  mtime <- file.info(files)$mtime
  md5   <- unname(tools::md5sum(files))

  key <- paste(run, stem, sep = "\r")
  rows <- lapply(split(seq_along(files), key), function(ix) {
    if (length(ix) < min_copies) return(NULL)
    newest <- ix[which.max(mtime[ix])]
    data.frame(
      run              = run[ix][1],
      stem             = stem[ix][1],
      n_copies         = length(ix),
      n_byte_identical = length(ix) - length(unique(md5[ix])),
      keep             = rel[newest],
      redundant        = paste(rel[setdiff(ix, newest)], collapse = "; "),
      stringsAsFactors  = FALSE
    )
  })
  out <- do.call(rbind, rows)
  if (is.null(out) || !nrow(out)) {
    message(sprintf("scSidekick: scanned %d figure file(s) in %d group(s); no repeated renders.",
                    length(files), length(unique(key))))
    return(invisible(data.frame()))
  }
  out <- out[order(-out$n_copies), ]
  rownames(out) <- NULL

  tot_redundant <- sum(out$n_copies - 1L)
  message(sprintf("scSidekick: %d figure group(s) with repeats; %d redundant file(s) (%d byte-identical).",
                  nrow(out), tot_redundant, sum(out$n_byte_identical)))
  print(out[, c("run", "stem", "n_copies", "n_byte_identical")], row.names = FALSE)
  invisible(out)
}


# ---------------------------------------------------------------------------
# .nk_class_labels : the coarse "kind" labels .nk_msigdb_set_class() can emit.
# When a theme equals one of these it is a fallback bucket, not real biology.
# ---------------------------------------------------------------------------
.nk_class_labels <- c(
  "Hallmark", "Canonical Pathway", "GO Biological Process",
  "GO Molecular Function", "GO Cellular Component", "Gene Ontology",
  "Human Phenotype", "Immune", "Cell Types", "Chromosomal Location",
  "Transcription Factor Targets", "microRNA Targets", "Oncogenic Signatures",
  "Cancer Modules", "Perturbation Signatures", "Other / unclassified"
)


#' Bubble-heatmap summary of a SummarizePathways() result
#'
#' @description
#' Draws the standard cross-contrast GSEA overview: biological themes down the
#' y-axis, contrasts across the x-axis, one bubble per theme x contrast sized
#' by the number of significant gene sets and colored by the median NES
#' (diverging - blue down, red up). Themes are ordered by similarity of their
#' NES profile across contrasts so related programs sit together.
#'
#' @param x A list returned by \code{\link{SummarizePathways}}, its
#'   \code{by_theme} data frame, or a path to a written
#'   \code{Pathways_Summary.csv}.
#' @param x.by Which axis goes across the x: \code{"contrast"} (default) or
#'   \code{"cell_type"}. If the chosen one has fewer than 2 levels and the
#'   other has 2 or more, the two are swapped automatically (so group-level
#'   \code{RunGSEA} output, where the clusters live in \code{cell_type} and
#'   \code{contrast} is a single "All", plots clusters as columns).
#' @param facet.by The other axis becomes the facet when it has 2 or more
#'   levels; otherwise panels are pooled. Set the value of this argument only
#'   to disable faceting (pass \code{NULL}).
#' @param value Which quantity the bubble color encodes: \code{"median_NES"}
#'   (default) or \code{"net"} (\code{n_up - n_down}).
#' @param top_n Keep only the \code{top_n} themes with the most significant
#'   sets overall. Default \code{30}.
#' @param min_sig Drop theme x contrast cells with fewer than this many
#'   significant sets (they draw no bubble). Default \code{1}.
#' @param drop_fallback Hide the coarse fallback buckets ("Canonical Pathway",
#'   "Hallmark", ...) that stand in for sets with no theme rule. Default
#'   \code{TRUE}.
#' @param cluster_rows,cluster_cols Order themes / contrasts by hierarchical
#'   clustering of the NES matrix. \code{cluster_cols} defaults to \code{FALSE}
#'   so a meaningful contrast order is preserved.
#' @param colors Colors for the fill scale. \code{NULL} (default) uses
#'   scSidekick's 5-stop blue-white-red diverging palette (the same one
#'   \code{RunGSEA()} heatmaps use), auto-scaled to the data and, for NES,
#'   capped at +/-4. Supply a length-3 (low / mid / high) or length-5 vector
#'   to override.
#' @param title Plot title. \code{NULL} auto-generates one.
#' @param file_name,width,height,timestamp Standard scSidekick PDF-saving
#'   controls.
#' @param output_dir Where to write the PDF. Omit it and, when \code{x} is a
#'   \code{\link{SummarizePathways}} result, the figure auto-saves into that
#'   summary's own \code{output_dir} (the scSidekick autosave convention);
#'   pass \code{NA} or \code{NULL} to suppress, or a path to redirect. A
#'   \code{.legend} sidecar is written beside the PDF.
#'
#' @return A \code{ggplot2} object (invisibly when saved). The drafted legend
#'   is attached as \code{attr(p, "legend_text")}.
#' @export
#'
#' @examplesIf requireNamespace("Seurat", quietly = TRUE) && requireNamespace("presto", quietly = TRUE) && requireNamespace("fgsea", quietly = TRUE)
#' pbmc <- SeuratObject::pbmc_small
#' gene_sets <- list(
#'   T_cell  = c("CD3D", "CD3E", "CD2", "IL7R", "LCK", "CD7", "CCR7", "MAL",
#'               "LDHB", "CD247", "IL32", "GZMK", "PTPN22", "SATB1", "TCF7"),
#'   B_cell  = c("MS4A1", "CD79A", "CD79B", "CD19", "TCL1A", "BANK1", "FCER2",
#'               "CD180", "HVCN1", "FCRLA", "CD200", "IGLL5", "EAF2"),
#'   Myeloid = c("LYZ", "S100A8", "S100A9", "CD14", "FCN1", "TYROBP", "CST3",
#'               "CTSS", "FCGR3A", "MS4A7", "AIF1", "LST1", "CD68", "FCER1G"),
#'   NK      = c("GNLY", "NKG7", "GZMB", "GZMA", "PRF1", "CST7", "CTSW", "KLRD1",
#'               "FGFBP2", "GZMH", "CCL4", "SPON2", "CLIC3", "IL2RB", "XCL2")
#' )
#' \donttest{
#' gsea_dir <- file.path(tempdir(), "gsea_example")
#' RunGSEA(pbmc, group.by = "RNA_snn_res.1", split.by = NULL,
#'         gene_sets = gene_sets, min_cells = 5, output_dir = gsea_dir,
#'         timestamp = FALSE)
#' summary <- SummarizePathways(gsea_dir)
#' # drop_fallback = FALSE keeps gene sets that do not match a known theme
#' PlotPathwaySummary(summary, drop_fallback = FALSE, output_dir = tempdir())
#' }
PlotPathwaySummary <- function(x,
                               x.by          = "contrast",
                               facet.by      = "cell_type",
                               value         = c("median_NES", "net"),
                               top_n         = 30,
                               min_sig       = 1,
                               drop_fallback = TRUE,
                               cluster_rows  = TRUE,
                               cluster_cols  = FALSE,
                               colors        = NULL,
                               title         = NULL,
                               file_name     = NULL,
                               width         = NULL,
                               height        = NULL,
                               timestamp     = FALSE,
                               output_dir) {

  value <- match.arg(value)
  x.by  <- match.arg(x.by, c("contrast", "cell_type"))

  # scSidekick autosave convention: no output_dir given -> fall back to the
  # summary result's own output_dir; NA / NULL suppresses.
  x_is_summary <- is.list(x) && !is.data.frame(x)
  if (missing(output_dir)) {
    output_dir <- if (x_is_summary) x$output_dir else NULL
    if (!is.null(output_dir))
      message("PlotPathwaySummary: auto-saving into ", output_dir,
              " (pass output_dir = NA to suppress)")
  }

  d <- if (is.list(x) && !is.data.frame(x)) x$by_theme
       else if (is.character(x)) utils::read.csv(x, stringsAsFactors = FALSE)
       else x
  if (is.null(d) || !nrow(d))
    stop("No by_theme rows to plot.")
  need <- c("contrast", "theme", "n_sig", "n_up", "n_down", "median_NES")
  if (!all(need %in% colnames(d)))
    stop("Input is missing columns: ", paste(setdiff(need, colnames(d)), collapse = ", "))
  if (!"cell_type" %in% colnames(d)) d$cell_type <- NA_character_

  if (isTRUE(drop_fallback))
    d <- d[!d$theme %in% .nk_class_labels, , drop = FALSE]
  d <- d[d$n_sig >= min_sig, , drop = FALSE]
  if (!nrow(d)) stop("Nothing left to plot after filtering.")

  # Auto-swap the x and facet axes when the chosen x has nothing to show
  # (e.g. group-level RunGSEA output where every file is contrast "All" but
  # the clusters live in cell_type).
  other <- setdiff(c("contrast", "cell_type"), x.by)
  nlv <- function(v) length(unique(stats::na.omit(d[[v]])))
  if (nlv(x.by) <= 1 && nlv(other) >= 2) {
    message("PlotPathwaySummary: '", x.by, "' has <2 levels; using '", other,
            "' as the x-axis.")
    tmp <- x.by; x.by <- other; other <- tmp
  }
  facet.by <- if (!is.null(facet.by) && nlv(other) >= 2) other else NULL

  d$net   <- d$n_up - d$n_down
  d$value <- if (value == "net") d$net else d$median_NES
  d$xval  <- d[[x.by]]

  # keep the busiest themes
  theme_tot <- tapply(d$n_sig, d$theme, sum)
  keep_theme <- names(sort(theme_tot, decreasing = TRUE))
  if (length(keep_theme) > top_n) keep_theme <- keep_theme[seq_len(top_n)]
  d <- d[d$theme %in% keep_theme, , drop = FALSE]

  # ---- order rows / cols ----
  .order_by_clust <- function(df, row, col, val) {
    m <- tapply(df[[val]], list(df[[row]], df[[col]]), function(z) z[1])
    if (is.null(dim(m)) || nrow(m) < 3 || ncol(m) < 2) return(rownames(m))
    m[is.na(m)] <- 0
    rownames(m)[stats::hclust(stats::dist(m), "average")$order]
  }
  row_lv <- if (isTRUE(cluster_rows)) .order_by_clust(d, "theme", "xval", "value")
            else names(sort(theme_tot[keep_theme]))
  col_lv <- if (isTRUE(cluster_cols)) .order_by_clust(d, "xval", "theme", "value")
            else unique(d$xval)
  d$theme <- factor(d$theme, levels = row_lv)
  d$xval  <- factor(d$xval,  levels = col_lv)

  # scSidekick house diverging palette (matches RunGSEA() heatmaps): 5-stop
  # blue-white-red, symmetric around 0, NES capped at +/-4.
  ramp <- if (is.null(colors)) c("#007dd1", "#b3d9f5", "white", "#f5c08a", "#ab3000")
          else if (length(colors) == 3) c(colors[1], colors[1], colors[2],
                                          colors[3], colors[3])
          else colors
  lim <- if (value == "net") max(abs(d$value), na.rm = TRUE)
         else min(max(abs(d$value), na.rm = TRUE), 4)
  if (!is.finite(lim) || lim == 0) lim <- 1
  lab_fill <- if (value == "net") "n up - n down" else "median NES"

  p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$xval, y = .data$theme)) +
    ggplot2::geom_point(ggplot2::aes(size = .data$n_sig, fill = .data$value),
                        shape = 21, color = "grey30", stroke = 0.3) +
    ggplot2::scale_fill_gradientn(
      colours = ramp, limits = c(-lim, lim),
      oob = scales::squish, name = lab_fill) +
    ggplot2::scale_size_area(max_size = 9, name = "n significant") +
    ggplot2::labs(
      x = NULL, y = NULL,
      title = title %||% paste0("Pathway themes across ",
                                if (x.by == "cell_type") "cell types" else "contrasts")
    ) +
    theme_NourMin(base_size = 11) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
      legend.position = "right"
    )

  do_facet <- !is.null(facet.by)
  if (do_facet)
    p <- p + ggplot2::facet_wrap(stats::as.formula(paste0("~ `", facet.by, "`")))

  n_row <- length(row_lv); n_col <- length(col_lv)
  pdf_w <- width  %||% (2.6 + n_col * 0.55 + (if (do_facet) n_col * 0.4 else 0))
  pdf_h <- height %||% (1.6 + n_row * 0.32)

  leg_txt <- paste0(
    "Bubble heatmap of pathway-enrichment themes (", n_row, " shown) across ",
    n_col, " ", x.by, "(s)", if (do_facet) paste0(", faceted by ", facet.by) else "",
    ". Bubble size is the number of significant gene sets in that theme; ",
    "fill is the ", lab_fill,
    " (blue = down, red = up, capped at +/-", round(lim, 1),
    "). Themes are ordered by ",
    if (isTRUE(cluster_rows)) paste0("similarity of their NES profile across ", x.by, "s")
    else "total number of significant sets",
    ". Coarse fallback buckets are ",
    if (isTRUE(drop_fallback)) "hidden" else "included", "."
  )
  attr(p, "legend_text") <- leg_txt

  if (!is.null(output_dir) && !is.na(output_dir)) {
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    fname <- .nk_resolve_pdf_name(
      file_name, c("PathwaySummary", value, x.by, if (do_facet) facet.by), timestamp)
    fpath <- file.path(output_dir, paste0(fname, ".pdf"))
    ggplot2::ggsave(fpath, p, width = pdf_w, height = pdf_h, limitsize = FALSE)
    .write_legend_sidecar(fpath, leg_txt)
    message("scSidekick: Saved to ", fpath,
            " (", round(pdf_w, 1), " x ", round(pdf_h, 1), " in)")
    return(invisible(p))
  }
  p
}
