# =============================================================================
# pathway_network.R
#
# PlotPathwayNetwork(): an enrichment-map (emapplot) view of the pseudobulk DE
# tables written by RunGSEA_pseudobulk() - one node per over-represented
# pathway, edges by shared genes, nodes colored by which contrast x direction
# group they enrich in, clusters auto-labeled by frequent words.
#
# This is the per-contrast drill-down that pairs with SummarizePathways() /
# PlotPathwaySummary() (the cross-contrast, curated-theme overview). It works
# where overlap clustering of pooled multi-database GSEA hits does not: a
# scoped ORA over one database gives a dense, well-connected graph.
#
# Deps (Suggests): clusterProfiler, enrichplot, AnnotationDbi, an org.*.eg.db,
# and - per db - ReactomePA (Reactome) or msigdbr (Hallmark / WikiPathways).
# =============================================================================

.nk_orgdb <- function(species) {
  s <- tolower(species)
  if (s %in% c("human", "hs", "hsa", "homo sapiens")) "org.Hs.eg.db"
  else if (s %in% c("mouse", "mm", "mmu", "mus musculus")) "org.Mm.eg.db"
  else stop("species must be 'human' or 'mouse'")
}
.nk_kegg_org <- function(species)
  if (grepl("^h", tolower(species))) "hsa" else "mmu"

# locate + read the DE tables RunGSEA_pseudobulk() writes ("DE All <contrast>.csv")
.nk_find_de_tables <- function(root, contrasts = NULL) {
  root <- normalizePath(path.expand(root), mustWork = FALSE)
  f <- list.files(root, pattern = "^DE .*\\.csv$", full.names = TRUE,
                  recursive = TRUE)
  if (!length(f)) stop("No 'DE <...>.csv' tables found under ", root,
                       " - run RunGSEA_pseudobulk() (it writes one per contrast).")
  nm <- sub("\\.csv$", "", basename(f))
  nm <- sub("^DE (All )?", "", nm)              # "DE All X.csv" / "DE X.csv" -> "X"
  names(f) <- nm
  if (!is.null(contrasts)) {
    miss <- setdiff(contrasts, nm)
    if (length(miss)) stop("contrast(s) not found: ", paste(miss, collapse = ", "),
                           "\navailable: ", paste(nm, collapse = ", "))
    f <- f[contrasts]
  }
  f
}

# Direction group labels. Compact and always distinct across contrasts
# (a clever "<numerator> high" / "<denominator> high" split collides when two
# contrasts share a numerator, e.g. DemAD_vs_Control_M and _F).
.nk_dir_labels <- function(contrast) {
  c(up = paste0(contrast, ": up"), down = paste0(contrast, ": down"))
}


#' Enrichment-map (network) view of pseudobulk DE pathways
#'
#' @description
#' For each contrast written by \code{\link{RunGSEA_pseudobulk}}, reads the
#' donor-level DE table (\code{DE <contrast>.csv}), splits the significant
#' genes by direction, runs over-representation analysis against one pathway
#' database, and draws an \pkg{enrichplot} enrichment map: nodes are
#' over-represented pathways, edges join pathways with shared genes, node fill
#' shows which contrast x direction group is enriched, and clusters are
#' labeled with their most frequent words.
#'
#' Unlike \code{\link{SummarizePathways}} (which pools existing GSEA results
#' across every contrast and database into a curated-theme table), this runs a
#' fresh, scoped ORA so the similarity graph is dense enough to cluster
#' cleanly - the same recipe as a hand-built \code{compareCluster()} +
#' \code{emapplot()}.
#'
#' @param x A \code{\link{SummarizePathways}} result, a path to a
#'   \code{RunGSEA_pseudobulk_*} output directory, a named list of DE data
#'   frames, or a single DE data frame (then set \code{contrasts} to its
#'   name). DE frames need row names = gene symbols and columns
#'   \code{logFC} and \code{P.Value} / \code{adj.P.Val}.
#' @param contrasts Which contrast(s) to include. \code{NULL} (default) uses
#'   every DE table found.
#' @param db Pathway database for the ORA: \code{"KEGG"} (default),
#'   \code{"GO"} (BP), \code{"Reactome"}, \code{"Hallmark"} or
#'   \code{"WikiPathways"}.
#' @param species \code{"human"} (default) or \code{"mouse"}.
#' @param sig_by,sig_cutoff Column and threshold for calling a gene
#'   significant before the ORA: \code{"pval"} (default, \code{P.Value}) or
#'   \code{"padj"} (\code{adj.P.Val}), cutoff \code{0.05}.
#' @param split_by \code{"direction"} (default - one group per contrast per
#'   up/down side), \code{"contrast"} (one group per contrast), or
#'   \code{"none"}.
#' @param ora_cutoff Adjusted p-value cutoff passed to the ORA. Default
#'   \code{0.05}.
#' @param min_genes Skip a group with fewer than this many mapped genes.
#'   Default \code{10}.
#' @param n_words,cex_category,cex_label Passed through to
#'   \code{enrichplot::emapplot} (\code{nWords}, \code{cex_category},
#'   \code{cex_label_category}).
#' @param group_label Label clusters (\code{node_label = "group"}) rather than
#'   individual pathways. Default \code{TRUE}.
#' @param colors Named vector of fill colors for the groups. \code{NULL} uses
#'   \code{Nour_pal("spectrum")}.
#' @param title Plot title. \code{NULL} joins the contrast name(s).
#' @param file_name,width,height,timestamp Standard PDF-saving controls.
#' @param output_dir Where to write the PDF. Omit it and, when \code{x} is a
#'   \code{SummarizePathways} result, it auto-saves into that summary's
#'   \code{output_dir}; \code{NA} suppresses.
#'
#' @return A \code{ggplot} object (invisibly when saved), with the drafted
#'   legend in \code{attr(p, "legend_text")} and the
#'   \code{compareClusterResult} in \code{attr(p, "compareCluster")}.
#' @export
#'
#' @examples
#' # Not run: downloads pathway gene sets and needs DE tables from RunGSEA_pseudobulk().
#' \dontrun{
#' RunGSEA_pseudobulk(obj, group.by = "CellType", sample.by = "Donor",
#'                    contrast.by = "Condition", output_dir = "Pseudobulk_GSEA")
#' summary <- SummarizePathways("Pseudobulk_GSEA")
#' PlotPathwayNetwork(summary, db = "Hallmark", output_dir = "Pseudobulk_GSEA")
#' }
PlotPathwayNetwork <- function(x,
                               contrasts    = NULL,
                               db           = c("KEGG", "GO", "Reactome",
                                                "Hallmark", "WikiPathways"),
                               species      = "human",
                               sig_by       = c("pval", "padj"),
                               sig_cutoff   = 0.05,
                               split_by     = c("direction", "contrast", "none"),
                               ora_cutoff   = 0.05,
                               min_genes    = 10,
                               n_words      = 6,
                               cex_category = 2,
                               cex_label    = 0.8,
                               group_label  = TRUE,
                               colors       = NULL,
                               title        = NULL,
                               file_name    = NULL,
                               width        = NULL,
                               height       = NULL,
                               timestamp    = FALSE,
                               output_dir) {

  db       <- match.arg(db)
  sig_by   <- match.arg(sig_by)
  split_by <- match.arg(split_by)
  need <- c("clusterProfiler", "enrichplot", "AnnotationDbi", .nk_orgdb(species))
  if (db == "Reactome")                       need <- c(need, "ReactomePA")
  if (db %in% c("Hallmark", "WikiPathways"))  need <- c(need, "msigdbr")
  miss <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
  if (length(miss))
    stop("PlotPathwayNetwork needs package(s): ", paste(miss, collapse = ", "))

  x_is_summary <- is.list(x) && !is.data.frame(x) && !is.null(x$by_theme)
  if (missing(output_dir)) {
    output_dir <- if (x_is_summary) x$output_dir else NULL
    if (!is.null(output_dir))
      message("PlotPathwayNetwork: auto-saving into ", output_dir,
              " (pass output_dir = NA to suppress)")
  }

  # ---- gather DE tables ----
  de_list <- if (is.data.frame(x)) {
    stats::setNames(list(x), contrasts %||% "contrast")
  } else if (is.list(x) && !is.null(x$by_theme)) {
    lapply(.nk_find_de_tables(x$output_dir, contrasts),
           utils::read.csv, row.names = 1)
  } else if (is.list(x)) {
    if (!is.null(contrasts)) x[contrasts] else x
  } else if (is.character(x)) {
    lapply(.nk_find_de_tables(x, contrasts), utils::read.csv, row.names = 1)
  } else stop("unsupported 'x'")

  orgdb  <- getExportedValue(.nk_orgdb(species), .nk_orgdb(species))
  pcol   <- if (sig_by == "padj") "adj.P.Val" else "P.Value"

  # ---- build the compareCluster gene groups ----
  groups <- list()
  for (cn in names(de_list)) {
    d <- de_list[[cn]]
    if (!all(c("logFC", pcol) %in% colnames(d)))
      stop("DE table for '", cn, "' lacks column(s): ",
           paste(setdiff(c("logFC", pcol), colnames(d)), collapse = ", "))
    d <- d[!is.na(d[[pcol]]) & d[[pcol]] <= sig_cutoff, , drop = FALSE]
    if (!nrow(d)) { message("  ", cn, ": no genes past ", sig_by, " <= ",
                            sig_cutoff); next }
    eid <- suppressWarnings(AnnotationDbi::mapIds(
      orgdb, keys = rownames(d), column = "ENTREZID",
      keytype = "SYMBOL", multiVals = "first"))
    d$EID <- unname(eid)
    d <- d[!is.na(d$EID), , drop = FALSE]
    lab <- .nk_dir_labels(cn)
    if (split_by == "direction") {
      groups[[lab["up"]]]   <- c(groups[[lab["up"]]],   d$EID[d$logFC > 0])
      groups[[lab["down"]]] <- c(groups[[lab["down"]]], d$EID[d$logFC < 0])
    } else if (split_by == "contrast") {
      groups[[cn]] <- c(groups[[cn]], d$EID)
    } else {
      groups[["all"]] <- c(groups[["all"]], d$EID)
    }
  }
  groups <- lapply(groups, unique)
  groups <- groups[vapply(groups, length, integer(1)) >= min_genes]
  if (length(groups) < 1) stop("No gene group met min_genes = ", min_genes, ".")

  # ---- ORA via compareCluster ----
  cc_args <- list(geneClusters = groups, pvalueCutoff = ora_cutoff)
  if (db == "KEGG") {
    cc_args$fun <- "enrichKEGG"; cc_args$organism <- .nk_kegg_org(species)
  } else if (db == "GO") {
    cc_args$fun <- "enrichGO"; cc_args$OrgDb <- orgdb
    cc_args$ont <- "BP"; cc_args$readable <- TRUE
  } else if (db == "Reactome") {
    cc_args$fun <- ReactomePA::enrichPathway
    cc_args$organism <- if (grepl("^h", tolower(species))) "human" else "mouse"
    cc_args$readable <- TRUE
  } else {
    sub <- if (db == "Hallmark") "H" else "C2"
    mm  <- if (db == "Hallmark")
      msigdbr::msigdbr(species = species, collection = "H")
    else
      msigdbr::msigdbr(species = species, collection = "C2",
                       subcollection = "CP:WIKIPATHWAYS")
    cc_args$fun <- "enricher"
    cc_args$TERM2GENE <- unique(as.data.frame(mm)[, c("gs_name", "ncbi_gene")])
  }
  cc <- do.call(clusterProfiler::compareCluster, cc_args)
  if (is.null(cc) || nrow(as.data.frame(cc)) == 0)
    stop("No pathways were enriched (db = ", db, ", ora_cutoff = ", ora_cutoff, ").")
  cc <- enrichplot::pairwise_termsim(cc)

  # ---- emapplot ----
  p <- suppressWarnings(enrichplot::emapplot(
    cc, cex_category = cex_category, cex_label_category = cex_label,
    cex_label_group = 1.1, nWords = n_words, label_format = 100, repel = TRUE,
    legend_n = 3, group_legend = FALSE,
    group_category = isTRUE(group_label),
    node_label = if (isTRUE(group_label)) "group" else "category"))

  grp_names <- names(groups)
  cols <- colors %||% stats::setNames(
    Nour_pal("spectrum")(length(grp_names)), grp_names)
  p <- suppressMessages(p + ggplot2::scale_fill_manual(values = cols, name = NULL))
  # drop the redundant cluster-hull color legend (clusters are labeled on-plot)
  p <- tryCatch(p + ggplot2::guides(fill_new = "none"), error = function(e) p)
  # black node outline (enrichplot draws nodes in layer 2)
  p <- tryCatch({
    p$layers[[2]]$aes_params$colour <- "black"; p
  }, error = function(e) p)

  ttl <- title %||% paste(names(de_list), collapse = " / ")
  p <- p + ggplot2::ggtitle(ttl) +
    ggplot2::theme(plot.title = ggplot2::element_text(hjust = 0.5, face = "bold"))

  n_path <- length(unique(as.data.frame(cc)$ID))
  leg_txt <- paste0(
    "Enrichment map of ", n_path, " ", db,
    " pathways over-represented (adjusted p < ", ora_cutoff, ") among genes ",
    "differentially expressed at ", sig_by, " <= ", sig_cutoff, " in ",
    paste(names(de_list), collapse = ", "),
    ". Nodes are pathways, edges join pathways sharing genes, node fill marks ",
    "the ", if (split_by == "direction") "contrast and direction"
            else if (split_by == "contrast") "contrast" else "gene set",
    " it enriches in; clusters are labeled by their most frequent words.")
  attr(p, "legend_text")    <- leg_txt
  attr(p, "compareCluster") <- cc

  if (!is.null(output_dir) && !is.na(output_dir)) {
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    fname <- .nk_resolve_pdf_name(
      file_name,
      c("PathwayNetwork", db, gsub("[^A-Za-z0-9]+", "-", ttl)), timestamp)
    fpath <- file.path(output_dir, paste0(fname, ".pdf"))
    pw <- width  %||% 11
    ph <- height %||% 9
    ggplot2::ggsave(fpath, p, width = pw, height = ph, limitsize = FALSE)
    .write_legend_sidecar(fpath, leg_txt)
    message("scSidekick: Saved to ", fpath, " (", pw, " x ", ph, " in)")
    return(invisible(p))
  }
  p
}
