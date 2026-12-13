# =============================================================================
# scSidekick - QuickProcess  (quick_process.R)
#
# Exported:
#   QuickProcess()  - normalize, variable features, scale, PCA, optional
#                     Harmony, number of dimensions, neighbors, clusters, UMAP
#                     in one call, with every step editable
# =============================================================================

#' Process a Seurat object from counts to clusters and UMAP in one call
#'
#' A shortcut for the standard workflow: `NormalizeData()`,
#' `FindVariableFeatures()`, `ScaleData()`, `RunPCA()`, optionally
#' `harmony::RunHarmony()`, the number of dimensions from [Determine_nDims()],
#' two `FindNeighbors()` calls, `FindClusters()` and `RunUMAP()`.
#'
#' The neighbors follow one recipe so that the UMAP and the clusters come from
#' the same nearest neighbors. `FindNeighbors()` is called twice with the same
#' dimensions and settings: the first call stores a Neighbor object
#' (`<assay>_NN`) that `RunUMAP()` reads through `nn.name` (this keeps
#' `return.model = TRUE`, so queries can be mapped later), and the second call
#' stores the nearest-neighbor and shared-nearest-neighbor graphs
#' (`<assay>_nn`, `<assay>_snn`) that `FindClusters()` reads. A single
#' `FindNeighbors()` call can store only one of the two. The Neighbor object
#' and the graphs get different names on purpose, because `RunUMAP()` stops
#' when a graph has the same name as the Neighbor object.
#'
#' Every step takes a list of extra arguments (`find.neighbors.args = list(k.param = 30)`,
#' `run.umap.args = list(min.dist = 0.2)`, and so on). The list is passed to
#' the function of that step and **wins over** the shortcut argument of the
#' same name (a `resolution` inside `find.clusters.args` overrides
#' `resolution`). Only the arguments that tie the steps together cannot be
#' changed: `object`, `graph.name`, `return.neighbor` and `nn.name`.
#'
#' Harmony is run on one joined layer. For a Seurat v5 object with split
#' layers, join them first (`JoinLayers()`) or integrate with
#' `IntegrateLayers()` instead.
#'
#' What was done is stored in `object@misc$nk_quick_process` (assay, reduction,
#' dimensions used, object and graph names, extra arguments, package versions).
#'
#' @param object A Seurat object with raw counts.
#' @param assay Character. Assay to process. Default `NULL` uses the default
#'   assay.
#' @param harmony.by Character vector of metadata columns to correct with
#'   Harmony (for example `c("library_prep", "method")`). Default `NULL` skips
#'   Harmony. Needs the harmony package.
#' @param n.features Integer. Number of variable features. Default `2000`.
#' @param n.pcs Integer. Number of principal components to compute. Default
#'   `50`.
#' @param dims `NULL` (default) chooses the number of dimensions with
#'   [Determine_nDims()] on the reduction used for the neighbors (`"harmony"`
#'   when `harmony.by` is set, otherwise `"pca"`). A single number `n` means
#'   `1:n`; a vector is used as given.
#' @param resolution Numeric. Clustering resolution. Default `0.5`.
#' @param algorithm Integer. Clustering algorithm for `FindClusters()`; `2` is
#'   Louvain with multilevel refinement and needs no extra software. Default
#'   `2`.
#' @param cluster.name Character. Name of the metadata column for the
#'   clusters. Default `NULL` keeps the Seurat naming (`seurat_clusters` and
#'   `<graph>_res.<resolution>`).
#' @param run.umap Logical. Run UMAP? Default `TRUE`.
#' @param umap.name Character. Name of the UMAP reduction. Default `"umap"`.
#' @param seed Integer. Random seed for PCA, Harmony, clustering and UMAP.
#'   Default `1`.
#' @param normalize.data.args,find.variable.features.args,scale.data.args,run.pca.args,run.harmony.args,find.neighbors.args,find.clusters.args,run.umap.args
#'   Named lists of extra arguments for `NormalizeData()`,
#'   `FindVariableFeatures()`, `ScaleData()`, `RunPCA()`,
#'   `harmony::RunHarmony()`, `FindNeighbors()` (both calls), `FindClusters()`
#'   and `RunUMAP()`. Default `list()`.
#' @param verbose Logical. Show the messages of each Seurat step? Default
#'   `FALSE`; the number of dimensions chosen and a one-line summary are always
#'   printed.
#'
#' @return The Seurat object with the normalized data, variable features,
#'   scaled data, `pca` (and `harmony`), the Neighbor object and graphs, the
#'   cluster column, the UMAP and the record in `@misc$nk_quick_process`.
#'
#' @seealso [Determine_nDims()] to look at the elbow plot behind the choice of
#'   dimensions.
#'
#' @export
#'
#' @examplesIf requireNamespace("Seurat", quietly = TRUE)
#' pbmc <- SeuratObject::pbmc_small
#' pbmc <- QuickProcess(pbmc, n.features = 100, n.pcs = 10, dims = 1:8)
#' pbmc
QuickProcess <- function(object,
                         assay                       = NULL,
                         harmony.by                  = NULL,
                         n.features                  = 2000,
                         n.pcs                       = 50,
                         dims                        = NULL,
                         resolution                  = 0.5,
                         algorithm                   = 2,
                         cluster.name                = NULL,
                         run.umap                    = TRUE,
                         umap.name                   = "umap",
                         seed                        = 1,
                         normalize.data.args         = list(),
                         find.variable.features.args = list(),
                         scale.data.args             = list(),
                         run.pca.args                = list(),
                         run.harmony.args            = list(),
                         find.neighbors.args         = list(),
                         find.clusters.args          = list(),
                         run.umap.args               = list(),
                         verbose                     = FALSE) {

  if (!requireNamespace("Seurat", quietly = TRUE))
    stop("QuickProcess() needs the Seurat package.", call. = FALSE)
  if (!inherits(object, "Seurat"))
    stop("'object' must be a Seurat object.", call. = FALSE)
  if (!is.null(harmony.by)) {
    if (!requireNamespace("harmony", quietly = TRUE))
      stop("'harmony.by' needs the harmony package: install.packages(\"harmony\").",
           call. = FALSE)
    miss <- setdiff(harmony.by, colnames(object[[]]))
    if (length(miss))
      stop("'harmony.by' columns not found in the metadata: ",
           paste(miss, collapse = ", "), call. = FALSE)
  }
  arg_lists <- list(normalize.data.args = normalize.data.args,
                    find.variable.features.args = find.variable.features.args,
                    scale.data.args = scale.data.args, run.pca.args = run.pca.args,
                    run.harmony.args = run.harmony.args,
                    find.neighbors.args = find.neighbors.args,
                    find.clusters.args = find.clusters.args, run.umap.args = run.umap.args)
  for (nm in names(arg_lists)) {
    a <- arg_lists[[nm]]
    if (!is.list(a) || (length(a) && (is.null(names(a)) || any(!nzchar(names(a))))))
      stop("'", nm, "' must be a named list.", call. = FALSE)
  }
  locked <- list(find.neighbors.args = c("object", "graph.name", "return.neighbor"),
                 find.clusters.args  = c("object", "graph.name"),
                 run.umap.args       = c("object", "nn.name"))
  for (nm in names(locked)) {
    bad <- intersect(names(arg_lists[[nm]]), locked[[nm]])
    if (length(bad))
      stop("'", nm, "' cannot set ", paste0("'", bad, "'", collapse = ", "),
           ": QuickProcess() sets it to connect the steps.", call. = FALSE)
  }

  # The seed is set for PCA, Harmony and clustering; put the user's random-number
  # stream back afterwards so the call does not change what comes next.
  if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
    saved_seed <- get(".Random.seed", envir = globalenv())
    on.exit(assign(".Random.seed", saved_seed, envir = globalenv()), add = TRUE)
  } else {
    on.exit(if (exists(".Random.seed", envir = globalenv(), inherits = FALSE))
      rm(".Random.seed", envir = globalenv()), add = TRUE)
  }

  if (is.null(assay)) assay <- SeuratObject::DefaultAssay(object)
  SeuratObject::DefaultAssay(object) <- assay
  quiet <- !isTRUE(verbose)

  # Run one Seurat function with the shortcut arguments, then the user's list on top.
  # The call is built with the package-qualified name and the symbol `object`, so the
  # command stored by Seurat stays short (it would hold the whole object otherwise).
  run <- function(pkg, fun, base, extra) {
    args <- utils::modifyList(base, extra)
    cl <- as.call(c(list(call("::", as.name(pkg), as.name(fun))),
                    list(object = quote(object)), args))
    env <- list2env(list(object = object), parent = baseenv())
    if (quiet) suppressMessages(eval(cl, env)) else eval(cl, env)
  }

  object <- run("Seurat", "NormalizeData",
                list(assay = assay, verbose = !quiet), normalize.data.args)
  object <- run("Seurat", "FindVariableFeatures",
                list(assay = assay, nfeatures = n.features, verbose = !quiet),
                find.variable.features.args)
  object <- run("Seurat", "ScaleData",
                list(assay = assay, verbose = !quiet), scale.data.args)
  set.seed(seed)
  object <- run("Seurat", "RunPCA",
                list(assay = assay, npcs = n.pcs, seed.use = seed, verbose = !quiet),
                run.pca.args)
  reduction <- "pca"

  if (!is.null(harmony.by)) {
    set.seed(seed)
    object <- run("harmony", "RunHarmony",
                  list(group.by.vars = harmony.by, assay.use = assay,
                       reduction.save = "harmony", verbose = !quiet),
                  run.harmony.args)
    reduction <- if (!is.null(run.harmony.args$reduction.save)) run.harmony.args$reduction.save else "harmony"
  }

  # number of dimensions
  if (is.null(dims)) {
    n_dims <- suppressMessages(
      Determine_nDims(object, reduction = reduction, elbow_plot = FALSE)$n_dims)
    dims_used <- seq_len(n_dims)
    message("QuickProcess: using ", n_dims, " dimensions of '", reduction,
            "' (Determine_nDims).")
  } else if (length(dims) == 1L) {
    dims_used <- seq_len(dims)
    message("QuickProcess: using ", dims, " dimensions of '", reduction, "'.")
  } else {
    dims_used <- dims
    message("QuickProcess: using ", length(dims), " dimensions of '", reduction, "'.")
  }

  neighbor_name <- paste0(assay, "_NN")
  graph_names   <- paste0(assay, c("_nn", "_snn"))
  nb_base <- list(dims = dims_used, reduction = reduction, verbose = !quiet)
  object <- run("Seurat", "FindNeighbors",
                c(nb_base, list(graph.name = neighbor_name, return.neighbor = TRUE)),
                find.neighbors.args)
  object <- run("Seurat", "FindNeighbors",
                c(nb_base, list(graph.name = graph_names)), find.neighbors.args)

  cl_base <- list(graph.name = graph_names[2], resolution = resolution,
                  algorithm = algorithm, random.seed = seed, verbose = !quiet)
  if (!is.null(cluster.name)) cl_base$cluster.name <- cluster.name
  object <- run("Seurat", "FindClusters", cl_base, find.clusters.args)

  if (isTRUE(run.umap)) {
    object <- run("Seurat", "RunUMAP",
                  list(reduction = reduction, reduction.name = umap.name,
                       nn.name = neighbor_name, return.model = TRUE,
                       seed.use = seed, verbose = !quiet),
                  run.umap.args)
  }

  object@misc$nk_quick_process <- list(
    assay = assay, reduction = reduction, dims = dims_used,
    harmony.by = harmony.by, n.features = n.features, n.pcs = n.pcs,
    resolution = resolution, algorithm = algorithm,
    neighbor = neighbor_name, graphs = graph_names,
    cluster.name = cluster.name, umap = if (isTRUE(run.umap)) umap.name else NULL,
    seed = seed, extra.args = arg_lists[vapply(arg_lists, length, 1L) > 0L],
    versions = c(Seurat = as.character(utils::packageVersion("Seurat")),
                 scSidekick = as.character(utils::packageVersion("scSidekick")),
                 harmony = if (!is.null(harmony.by))
                   as.character(utils::packageVersion("harmony")) else NA_character_),
    date = format(Sys.time(), "%Y-%m-%d %H:%M"))

  ncl <- length(unique(if (!is.null(cluster.name)) object[[cluster.name, drop = TRUE]]
                       else object$seurat_clusters))
  message("QuickProcess: ", ncl, " clusters at resolution ", resolution,
          if (isTRUE(run.umap)) paste0("; UMAP '", umap.name, "'") else "", ".")
  object
}
