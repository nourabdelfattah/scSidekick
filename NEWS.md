# scSidekick 1.3.0

## New features

- `QuickProcess()` takes a Seurat object and runs the standard Seurat
  processing steps in one call: normalization, selection of variable genes,
  scaling, PCA, the choice of how many dimensions to use, clustering and UMAP.
  See `?QuickProcess` and the "Start to finish" vignette.
- `LoadSamplesMultimodal()` loads data that has more than RNA in it, such as
  CITE-seq (surface proteins), multiome (chromatin accessibility) and Visium
  (tissue images), and runs the same quality control as `LoadSamplesRNA()`.
  See the "Getting started" vignette.
- `LoadSamplesVisiumHD()` loads Visium HD spatial data at one or more bin
  sizes, and `FindPooledSVFs()` finds genes with a spatial pattern across
  several slides. See the "Getting started" vignette.
- `SummarizePathways()` reads a folder of GSEA results (many comparisons,
  databases or re-runs) and groups the significant pathways into biological
  themes, with summary tables and figures from `PlotPathwaySummary()` and
  `PlotPathwayNetwork()`. See `?SummarizePathways`.
- Each PDF figure saved by scSidekick now has its figure legend stored inside
  the file (shown under Document Properties in Acrobat or Illustrator), so the
  legend stays with the figure when it is shared. See `?PrepObject`
  (`embed.legend`) to turn this off.
- Large datasets: functions now work on Seurat v5 sketched objects and on data
  kept on disk with BPCells, including the dot plots, `PlotPieUMAP()`,
  `PlotTrajectory()`, `RunCellChat()` and `CheckSex()`. Finding marker genes
  with `RunWilcoxAUC()` on on-disk data uses about a third of the memory, with
  the same results. See the "Large datasets" vignette.
- `PlotDimPlots()` can show the number of cells in each group in the legend
  (`show_counts`), choose which groups are drawn on top (`draw.order`), and
  make much smaller PDFs for very large datasets (`cull.hidden`). See
  `?PlotDimPlots`.
- Feature plots and dot plots can show any feature in the object, including
  surface proteins from CITE-seq and scores stored in the metadata, such as
  pathway scores.
- `SurvPlot()` returns the survival model results as a table and can correct
  p-values when several genes or signatures are tested (`p.adjust.method`).
  `LoadTCGA()` can keep one sample per patient (`one.per.patient`). See the
  "Survival analysis" vignette.
- Settings registered once with `PrepObject()` (the grouping columns and the
  output folder) are now used by all functions, and error messages show the
  exact line of code that fixes the problem. See the "Grammar and workflow"
  vignette.
- New tutorials: "Start to finish" (a complete analysis of public data, from
  download to figures), "Grammar and workflow", and "From a single-cell
  signature to a survival result".

## Changes that may affect your results or figures

- `Determine_nDims()` now calculates the variance explained by each dimension
  from the squared standard deviations, the standard definition (earlier
  versions used the standard deviations). The recommended number of dimensions
  might change from previous analyses. New `select` lets you choose which rule
  sets the recommendation. See the "Dimensionality reduction" vignette.
- `SurvPlot(split_method = "optimal")`: when the high/low cutoff is chosen to
  best separate the survival curves, the p-value now accounts for that search,
  so it is usually larger than before. The previous p-value is still available
  with `pval_type = "naive"`.
- `PlotPathwayButterfly()` now scores normalized values (`layer = "data"`)
  instead of raw counts, whose scores mostly follow sequencing depth. Cell
  positions differ from earlier versions; use `layer = "counts"` to reproduce
  them.
- `PlotDimPlots()` draws cells fully opaque by default, so their colors match
  the legend. Use `point.alpha = 0.7` for the previous look.
- Feature plots no longer cut off negative values: for scores that can be
  negative, such as pathway scores, the color scale now covers the full range.
  Gene expression plots look the same.
- Feature plots and `CellTypeAssignmentHelper()` now use the object's default
  assay instead of always using `"RNA"`. Use `assay = "RNA"` to keep the
  previous behavior. `sctype_assay` is replaced by `assay`.
- `split.by = NULL` now means no split, even when a split column is
  registered with `PrepObject()`.
- `StackedVlnPlot()` now saves a PDF and a legend, like the other plotting
  functions, when an output folder is registered.
- Doublet detection and miQC now use a fixed random seed, so running them
  again gives the same calls.
- `RunCellChat()`: `min.cells` now defaults to 10, as in CellChat itself (it
  was 0), so cell types with 10 or fewer cells in a condition are left out of
  its interactions. Use `min.cells = 0` for the previous behavior.

## Bug fixes

- `RunGSEA_pseudobulk(resume = TRUE)` on a finished run replaced the saved
  results with an empty table; finished cell types are now read back.
- `RunGSEA_pseudobulk()` now returns `contrasts`, and no longer stops when a
  `split.by` level has "/" in its name.
- `RunEnrichment()` replaced each "s" in group and database names with "_" in
  its CSV file names.
- `ExtractMethods()` on an object with several assays could report another
  assay's settings, for example CLR normalization (from ADT) for CITE-seq RNA
  counts. It now reads the default assay's record. Check methods text generated
  from multi-assay objects with earlier versions.
- `create_analysis_pptx()` put `PlotDimPlots()` figures in "Other" or "Cluster
  Markers" instead of "Dimensionality Reduction".
- `ShowColors()` labels overlapped. It now lists each variable's levels in a
  column.
- `theme_NourMin()` cut off the first character of y-axis numbers.
- `RunCellChat()` stopped when a cell type name contained "/", as in
  "Mono/DC". The "/" is now written as "." in the bubble plot file name.
- `CompareCellChat()`: chord diagram titles were cut off, hiding the condition
  name. They now show the condition and pathway only.
- `PlotGSEAEnrichment()` split leading edge genes at each "s" when they were
  saved as a comma-separated list, as by `RunGSEA_pseudobulk()`, so genes such
  as mouse "Cst3" were missed on the curves.
- `PlotGSEAEnrichment()` reading a `RunGSEA()` folder: groups with "/" in their
  name were left out, and panels were not labeled with their group.
- `PlotMasterMaps()` with several images: groups that were absent from the first
  image had no color key in the shared legend.
- `PrepObject()`: giving `custom_colors` for only some levels stopped with
  "object 'greys' not found". The other levels are now drawn in gray.
- `PrepObject()`: listing only some levels in `var_levels` set the other cells
  to `NA`. Unlisted levels are now placed after the listed ones.
- `PrepObject()`: `custom_colors` and `var_levels` were ignored for variables
  that already had colors, unless `force = TRUE`. They are now applied.
- `summarize_r_session()` stopped when `output_dir` did not exist yet. The
  folder is now created.
- `PlotMetaSummary()` given a data frame and `id_column` did not draw the plot
  for numeric variables. It now plots one value per donor.
- `PlotFeaturePlots()`, `PlotSpatialDimPlots()`, `PlotSpatialFeaturePlots()`,
  `PlotMasterMaps()`, `PlotPathwayButterfly()` and `log_analysis_params()`
  stopped when `output_dir` did not exist yet. The folder is now created.
- `ExtractMethods()` left the quality control done by `LoadSamplesRNA()` out of
  the methods text. It now reports the steps that ran, were skipped or failed,
  and whether flagged cells remain in the object.
- A sample reloaded with `resume = TRUE` lost its record of the QC steps. The
  record is now saved with each cached sample.
- When miQC could not fit its mixture model and used a percentile cutoff
  instead, the QC record still named the mixture model.
- The `PlotDimPlots()` figure legend was garbled when clusters were numbered in
  the legend only.
- `SummarizePathways()` reads whole cell type names from `RunGSEA()` result
  files. Names with spaces were cut at the first space, which merged cell types
  (for example "EC arterial" and "EC venous" both became "EC"), and `split.by`
  levels were pooled together.

- `RunGSEA(resume = TRUE)` recomputes a result CSV that was cut off while being
  written, instead of reading it and reporting the missing gene sets as zero.
- `RunGSEA()` stops when none of the genes in the gene sets are in the data
  (for example Ensembl IDs, or the wrong `species`), and asks before continuing
  (warns in a non-interactive session) when fewer than half of them are.

- `RunGSEA()`: the automatically written methods text listed `logfc_thresh` as
  a filter applied to the gene list before the analysis, but it was not
  applied. The methods text now lists the steps that were run, and you can
  choose to apply a cutoff. Previous results do not change unless you set a
  cutoff.
- `RunGSEA_pseudobulk()`: when sample, cell-type or comparison names contained
  an underscore (for example `Donor_05`), the covariates and the minimum-cell
  filter were not applied. Results for such runs may change.
- `RunGSEA_pseudobulk()` on a sketch assay: the minimum-cell filter counted all
  of a sample's cells instead of the sketched cells being summed, and legends
  gave the object's cell number. Both now use the cells in the assay, with a
  warning. Results for such runs may change.
- `ComputePseudobulk()` and `PlotPseudoBulk()`: the saved pseudobulk values were
  matched on the grouping columns only, so values computed from one assay or
  layer were reused when another was requested. The cache now records its
  assay and layer: `ComputePseudobulk()` replaces it, and `PlotPseudoBulk()`
  computes the values again and leaves the cache as it is.
- Doublet detection in `LoadSamplesRNA()` did not run with SeuratObject 5 and
  was skipped; it now runs.
- Merged or split Seurat v5 objects that were not joined with `JoinLayers()`
  showed or used only the first sample, or failed, in several functions
  (feature and pseudobulk plots, `RunURA()`, `CorrelateGene()`,
  `SplitByGene()` and others). They now use all cells.
- `RunCellChat()`: figure legends and the methods text now give the number of
  cells analyzed in each condition and name the assay used.
- Methods files could copy settings from an unrelated `analysis_params.json`
  higher up on the computer. Only a file at most two folders up is used now.
- `RunCellChat()`, `CompareCellChat()` and `RankCellChatPathways()` no longer
  fail, or drop heatmaps, when a condition has few or no cells of some type.
- `RunInferCNV()` and `RunCopyKAT()` failed on Seurat v5 assays; they now run.
- `CompareCellChat()`: all objects are now drawn with the same cell-type order
  and colors. When `groups.show` was set, the interactions shown could be
  filtered with the wrong p-values; the plotted interactions may change.
- Figure legends for sketched objects gave the number of cells in the whole
  object instead of the number plotted.
- Resuming a GSEA run now checks that the data and settings are the same
  before reusing saved results.
- `summarize_r_session()` left out some commands, such as assignments and
  `set.seed()`, so the recovered script could fail when re-run. The session
  logger now also records commands that gave an error.
- These used to fail and now work: dot plots when some cells have no cluster
  identity; `RenameClusters()` assigned back into a Seurat object; `RunGSEA()`
  with `timestamp = FALSE` and a new output folder; `EnrichTCGAMeta()` on
  cohorts that list a patient twice; `SurvPlot()` with ggplot2 4.x;
  `PlotTrajectory()` legend position with `split.by`;
  `GroupHeatmap(add_bg = FALSE)`.
- `RunGSEA_pseudobulk(pseudobulk = )` did not accept the list that an earlier
  `RunGSEA_pseudobulk()` call returns, although the help page said it would
  (it looked for `$counts`, and the result stores the matrix as `$pseudobulk`).
  Both forms now work.
- Vignettes: each page now begins with the installation steps and the data it needs,
  and the library and data-loading chunks are shown. Examples that called
  functions with arguments that do not exist (`LoadSamplesRNA()`,
  `PlotQCMetrics()`, `create_analysis_pptx()`, `summarize_r_session()`) were
  corrected, and a test now fails if a vignette uses an argument a function does
  not have. The pages were also shortened to the steps and options a reader
  needs, and each opens with a short "Before you start" section.
- `AddClinicalMeta()`: a cell whose ID is missing from the table no longer takes
  the values of another ID that starts with the same characters (cells of donor
  `P1` took the row of `P10`). Such cells are now `NA`.
- `PlotPseudoBulk()`: the `n=` labels are drawn inside each panel and no longer
  overlap the x-axis labels.
- `SurvPlot()`: an `output_file` ending in `.pdf` now creates its folder instead
  of stopping.
- `LoadTCGA()` and `SurvPlot()`: `data_type = "microarray"` now stops with a
  message, because GDC retired the legacy archive that held those data.
- Survival help pages: subtype columns are named without the `paper_` prefix
  (for example `IDH.status`), and `split_value = 0` is no longer suggested for
  gene-set scores, which are never negative on log2(TPM + 1) data.
- `RunInferCNV()`: with the default `HMM = FALSE` it added no `CNV_score` or
  `CNV_Prediction` and drew no figures, and it returned only the downsampled
  cells. It now scores the cells it runs on and returns the whole object, with
  `NA` for the cells left out. With `HMM = TRUE` the heatmap now draws, and the
  score is no longer replaced by a fallback that called almost no cell malignant.
- `RunCopyKAT()` stopped with an error instead of returning its results; it now
  adds `copykat_prediction` and `copykat_score`.
- `RunCNMF()` with `batch.by` could wait on a cNMF plot window until it was
  closed; the unused plots are now turned off.
- Rerunning `RunCNMF()` under the same `name` kept a cached outlier filter from
  the earlier run, so `GetCNMFPrograms()` used the old filter or stopped with an
  error. The cache is now cleared.
- `RunURA()` reused pseudobulk saved by an earlier `ComputePseudobulk()` call as
  it was, so it could score only the variable genes and ignore `group.levels`,
  `min_cells` and `layer`. It now reuses a saved result only when it holds all
  the genes from the same assay and layer, and applies `group.levels` and
  `min_cells` to it. Rerun `RunURA()` results made that way.
- `PlotFeatureTrend()` with `split.by` or `row.by` showed nothing unless the plot
  was also saved.

## Installation

- `presto` 1.1.0 is now on CRAN and fixes the error that `presto::wilcoxauc()`
  gave on Seurat v5 objects in 1.0.0 (the reason `RunWilcoxAUC()` was first
  written). `RunWilcoxAUC()` is still needed for BPCells-backed objects: it
  reads the matrix from disk in blocks of genes, which keeps memory bounded on
  large data, and `presto` does not do that. It runs on both `presto` versions
  and gives the same markers (tested on bmcite: in memory, identical `auc` and
  `logFC` and p-values within 1e-10; BPCells-backed, p-values within 1e-4; the
  same 56,093 rows with `padj` < 0.05 in both). One difference to know about:
  `presto` 1.1.0 stops with an error if the matrix contains `NA`.
- `SeuratWrappers`, `SeuratData`, `miQC` and `SCP` are no longer needed, and
  `presto` now installs from CRAN with `install.packages("presto")`.
- `CellChat`, `copykat` and `rcellmarker` are available only on GitHub and are
  no longer installed with scSidekick. Install them when you need them (see the
  README); a function that needs one of them stops with the install command.

# scSidekick 1.2.0

## AI assistant

- New `AskSidekick()` - a documentation-grounded help assistant for
  scSidekick itself ("which function do I need", "which column is Age?",
  "how do I recreate this figure?"). Reads a screenshot or saved PDF, matches
  the file's own path against each function's characteristic output naming
  (deterministic, not a style guess), and checks any gene/column names it
  proposes against the actual object afterward - a `same_dataset` argument
  controls how strict that check is. Backend is Google Gemini's free tier via
  `ellmer` (`Suggests` only); its documentation context is built from your
  installed copy on first use and cached by version, so it never quotes a
  stale signature and needs no bundled asset or manual release-day rebuild.
- New `RebuildSidekickContext()` forces that cache to rebuild - rarely
  needed outside active scSidekick development.

## Reporting and reproducibility

- A worked example of replaying a logged session is installed with the package
  (`system.file("examples/session_replay", package = "scSidekick")`). It records
  a short session, rebuilds the script, runs it in a fresh R process and compares
  the outputs of the two runs.

- Every `Run*()` function's saved `analysis_params.json` methods text now
  opens with an explicit `scSidekick::FunctionName() (RRID:SCR_028835)`
  citation, so a manuscript's methods section can cite the exact tool used,
  not just the underlying algorithm packages (fgsea, CellChat, ...).
- `.write_subdir_params()` now amends rather than overwrites: two different
  `Run*()` calls writing into the same `output_dir` both keep their saved
  fields, instead of the second call silently replacing the first's.
- New `SummarizeMethods()` - recursively collects every saved methods
  paragraph under a folder into one titled, ready-to-quote text file
  (opening with the package's RRID citation), deduplicating text inherited
  across parent/sub-folder files. Falls back to `ExtractMethods()` on a
  supplied Seurat object when the base preprocessing paragraph was never
  saved. Section titles are derived from each field's name, with a
  content-based fallback for files whose field predates a later naming
  convention.
- `AskSidekick()` is methods-aware: asked what to write in a methods
  section, it quotes a real, previously-saved paragraph for that function
  verbatim when the object's own `output_dir` has one, and otherwise falls
  back to a genuine, documentation-grounded description (the same fallback
  `ExtractMethods()`/`SummarizeMethods()` use) rather than declining the
  question.

## Visualization

- Consistent `split.by`/`row.by` faceting, `file_name`/`width`/`height`/
  `timestamp` PDF-saving controls, and auto-generated-filename correctness
  (every grouping/splitting variable in the call is now reflected in the
  default file name) across `PlotTrajectory()`, `PlotDimPlots()`,
  `PlotFeaturePlots()`, `PlotSpatialFeaturePlots()`, `PlotSpatialDimPlots()`,
  `PlotMasterMaps()`, `PlotComposition()`, `PlotPieUMAP()`, `PlotVolcano()`,
  `PlotGSEAEnrichment()`, `PlotEnrichment()`, `PlotMultiFeature()`,
  `PlotPathwayButterfly()`, `PlotFeature()`, `PlotMetaSummary()`,
  `PlotCorrelation()`, `RunGSEA()`, and `RunGSEA_pseudobulk()` - previously
  present on some of these and missing from others.
- `PlotTrajectory()` gains `split.by`/`row.by` (previously the only plotting
  function without them) and `number_labels`, matching `PlotDimPlots()`.
- `PlotPseudotime()` redesigned: `plot.type = c("density", "ridge")` replaces
  the old behavior where `split.by` silently did nothing to the density
  panel and instead bolted on an unrelated second ridge plot. `split.by`/
  `row.by` now facet either style into real column/row panels, the same way
  as every other scSidekick plotting function.
- `PlotFeatureTrend()` gains `split.by`/`row.by`, and `group.by` now colors
  the trend by default (falling back only when `color.by` is set), matching
  every other scSidekick function's convention - `groups` still restricts
  which cells are plotted regardless of which variable ends up coloring the
  plot.

## Bug fixes

- `PlotDimPlots()`: centroid labels were always numeric regardless of
  `number_labels`, even when `number_labels = FALSE`.
- `PlotMetaSummary()`: `row_variable` was missing from the auto-generated
  file name, so a row-stratified run could silently overwrite an
  unstratified one in the same `output_dir`.
- `PlotFeatureTrend()`'s own documentation contradicted itself - the
  description implied `group.by` colored the trend, while its `@param` entry
  said it only restricted cells - and the donor-level aggregation step only
  checked for a literal `color.by`, which would have silently dropped the
  color grouping once `group.by` became a valid coloring fallback.

## Documentation

- New vignette: *AskSidekick - AI Documentation Assistant*.
- `example_workflow.Rmd` is now a real package vignette (it was missing
  `VignetteIndexEntry`/`VignetteEngine`/`VignetteEncoding` and used
  `html_notebook` instead of `rmarkdown::html_vignette`, so it never built
  or appeared in `browseVignettes()` despite showing up on the pkgdown site).


# scSidekick 1.1.0

## Pathway analysis

- `RunGSEA()` NES heatmaps now show significance stars (`*`/`**`/`***` by
  `padj`), previously computed but never drawn.
- `RunGSEA()`, `RunGSEA_pseudobulk()`, and `RunSCssGSEA()` now write every
  run into its own timestamped subfolder under `output_dir` by default
  (`timestamp = TRUE`), with a `resume` / `resume_folder` system that scans
  for a previous run with matching parameters and reuses it - `resume = TRUE`
  prompts when several match, `resume = "last"` picks the most recent
  automatically. The literal function call (as typed, with argument values)
  is also now recorded in each run's methods JSON.
- `RunGSEA_pseudobulk()` gains `use.padj` to choose raw p vs. BH-adjusted p
  as both the significance-star basis and the heatmap-selection cutoff for
  its main NES heatmaps (the ssGSEA sub-step already had this); legend text
  now correctly reflects whichever basis was actually used instead of always
  saying "BH-adjusted."
- `RunGSEA_pseudobulk()` adds a design-rank diagnostic
  (`stats::alias()`-based) that explains *why* a given `covariates` +
  `contrast.by`/`group.by` combination produces "coefficients not
  estimable" - typically a confound between a covariate and the contrast,
  not a bug.
- `RunSCssGSEA()`:
  - `search_terms` no longer gets silently bypassed when `gene_sets` is
    supplied manually - it now filters custom gene set names too, matching
    `RunGSEA()` / `RunGSEA_pseudobulk()` behavior.
  - New `pathway_sets` argument fetches and pools **multiple** MSigDB
    collections in one run (the same named-list format `RunGSEA()` uses),
    instead of being limited to a single `gene_set_library` /
    `gene_set_subcategory` pair.
  - New `assay` argument (default `"RNA"`) makes the function actually
    BPCells/sketch-aware as documented - previously hardcoded to `"RNA"`
    with no way to score a Seurat v5 sketch-subsampled assay.
  - New `use.padj` toggle and `pathways` argument (manual pathway override,
    with UCell `"_UCell"`-suffix-tolerant matching) for the significance
    heatmap.
  - Corrected boxplot legend text: pairwise p-value brackets are raw
    (unadjusted) t-test p-values via `ggpubr`, not BH-corrected as previously
    (incorrectly) stated.

## Cell-cell communication

- `RunCellChat()`'s per-pathway multi-panel PDF gains a gene-level
  ligand-receptor chord diagram (`CellChat::netVisual_chord_gene()`) showing
  individual ligand/receptor genes by sender/receiver cell type, alongside
  the existing pathway-aggregate chord diagram.

## Visualization

- `PlotMetaSummary()` Table 1 output now includes a table-specific legend
  (in-table footnote + `.legend` sidecar) stating exactly which statistical
  test was used per variable type, instead of an unexplained bare p-value
  column. New `numeric_stat`, `cat_display`, and `separate_tables` arguments.
- `GroupHeatmap()` gains a `timestamp` argument to version repeated PDF saves
  instead of overwriting; `legend_side` now moves both the color legend and
  annotation legends together.
- `PlotFeatureTrend()` gains `donor.by` (collapse to one point per donor
  before fitting - the honest way to relate a donor-level variable to a
  per-cell value), `add_cor` / `cor_method` (correlation coefficient and
  p-value annotation via `ggpubr::stat_cor()`), and `show_points` /
  `point_size` / `point_alpha` (overlay raw observations and train the
  y-axis on the full data range).

## Bug fixes

- Fixed a docs/export regression in `R/pseudobulk.R` where a private helper
  had absorbed `PlotPseudoBulk()`'s roxygen block, causing `PlotPseudoBulk()`
  to silently lose its `@export` and documentation.
- `PlotFeaturePlots()`, `PlotMasterMaps()`, `PlotSpatialDimPlots()`, and
  `PlotSpatialFeaturePlots()` are the primary documented names again (`?`
  now resolves directly for each), with `GenerateFeatureMaps()`,
  `GenerateMasterGeneMaps()`, `GenerateSpatialDimMaps()`, and
  `GenerateSpatialFeatureMaps()` kept as long-form aliases - matching how
  they're actually referenced everywhere else in the package (README,
  vignettes). Previously the doc pages were filed under the long-form
  names, and a stray `man/.gitignore` had excluded 3 of the 4 doc pages
  from git entirely.


# scSidekick 1.0.0

Initial release.

## Project setup

- `PrepObject()` stores project-level settings (output directory, object name,
  assay type, donor column, colors) directly on the Seurat object so every
  downstream function can resolve them automatically.
- `GenerateDirectories()` creates a standard analysis folder tree.
- `LoadSamplesRNA()` + `PlotQCMetrics()` load and QC-plot one or more 10x
  libraries, with doublet detection (scDblFinder) and ambient RNA filtering
  (miQC).

## Dimensionality reduction and UMAP

- `Determine_nDims()` selects the number of PCs via elbow or JackStraw.
- `PlotDimPlots()` batch-generates labeled and split UMAP PDFs.
- `PlotGridUMAP()` arranges multiple feature UMAPs in a grid.

## Visualization

- `FastDotPlot()` / `FastDotPlot2()` — dot plots with flexible grouping and
  split panels.
- `SplitDotPlot()` / `SplitDotPlot2()` — side-by-side dot plots across
  conditions.
- `StackedVlnPlot()` — compact stacked violin plot.
- `GroupHeatmap()` — pseudobulk mean-expression heatmap by group.
- `GenerateFeatureMaps()` / `GenerateMasterGeneMaps()` / `PlotMultiFeature()`
  — batch feature expression maps.
- `PlotVolcano()` — styled volcano plot for differential expression results.

## Spatial transcriptomics

- `GenerateSpatialDimMaps()` and `GenerateSpatialFeatureMaps()` produce
  publication-ready spatial plots for Visium and VisiumHD data with correct
  spot/bin terminology.

## Composition and metadata

- `PlotComposition()` — stacked bar charts of cell type composition.
- `PlotPieUMAP()` — pie-chart overlays on UMAP embeddings.
- `PlotAlluvial()` — alluvial / Sankey diagrams across conditions.
- `PlotRose()` — rose (polar bar) charts.
- `PlotChord()` — chord diagrams via circlize.
- `PlotTrendAndUMAP()` / `PlotTrendLabeled()` — composition trend plots.
- `PlotAtlasWheel()` — circular dataset overview wheel.
- `SummarizeMetadata()` / `ChartBuilder()` — flexible metadata summary charts.

## Cell annotation

- `CellTypeAssignmentHelper()` — supervised annotation with SingleR + manual
  override, writes labeled UMAP PDFs.
- `AnnotateFeatures()` — marker-gene-based annotation overlay.
- `CheckSex()` — infers biological sex from XIST / Y-chromosome expression.

## Pathway analysis

- `RunGSEA()` — GSEA on cluster markers using fgsea; supports msigdbr and
  enrichR databases; writes lollipop and NES heatmap PDFs.
- `RunGSEA_pseudobulk()` — pseudobulk GSEA with edgeR DE; lollipop, NES
  heatmap, and ssGSEA scoring outputs.
- `RunSCssGSEA()` — single-cell ssGSEA scoring with heatmap and box plot.
- `VisualizeLeadingEdge()` — heatmap of leading-edge genes for selected
  pathways.
- `PlotPathwayButterfly()` — two-axis cell state hierarchy scatter plot
  (adapted from Suva Lab scrabble scorer).
- `RunEnrichment()` / `PlotEnrichment()` — over-representation analysis.
- `PlotGSEAEnrichment()` — enrichment curve plots for individual pathways.

## CellChat

- `RunCellChat()` — end-to-end CellChat pipeline with circle plots, bubble
  plots, and communication pattern outputs.
- `CompareCellChat()` — differential interaction comparison across conditions.
- `RankCellChatPathways()` — pathway-level signaling strength ranking.
- `RenameCellTypeInCC()` — rename a cell type across a CellChat list.
- `PlotPctHeatmap()` — percent-expressing heatmap for receptor/ligand genes.

## Copy number variation

- `RunCopyKAT()` — CopyKAT CNV inference with result integration onto the
  Seurat object.
- `RunInferCNV()` — inferCNV pipeline wrapper.

## Coexpression

- `CorrelateGene()` + `PlotCorrelation()` — gene-gene and gene-metadata
  correlation analysis.

## Consensus NMF

- `RunCNMF()` — cNMF factorization over a K range via reticulate; writes
  k-selection diagnostic PNG.
- `GetCNMFPrograms()` — consensus solution for a chosen K; stores usage matrix
  as a DimReduc and gene spectra in `@misc$cnmf`.
- `GetCNMFTopGenes()` — extract top genes per cNMF program.

## Upstream regulator analysis

- `RunURA()` — upstream regulator analysis on DE gene lists.

## Survival analysis

- `SurvPlot()` — Kaplan-Meier survival analysis for bulk RNA-seq or TCGA data;
  supports gene-level and gene-set-signature stratification, median/quartile/
  optimal splitting, row x column faceting by clinical metadata, and
  multivariate Cox regression.
- `LoadTCGA()` / `EnrichTCGAMeta()` — download and annotate TCGA cohorts via
  recount3 or TCGAbiolinks.
- `SurvMetaSummary()` — tabular summary of clinical metadata for a cohort.

## Reporting and reproducibility

- `ExtractMethods()` — auto-generates a Methods paragraph from settings stored
  on the Seurat object via `log_analysis_params()`.
- `log_analysis_params()` / `log_figure_legend()` — write analysis parameters
  and figure legends to JSON/text files alongside output PDFs.
- `create_analysis_pptx()` — assembles a PowerPoint summary deck from a folder
  of PDFs; supports section filtering and aspect-ratio-preserving layout.
- `start_session_logger()` / `summarize_r_session()` — passive session logging
  and post-hoc markdown + R-script summarizer.
- Every plotting function writes a `.txt` legend sidecar alongside each output
  PDF containing a full figure legend with observation counts (cells, nuclei,
  spots, or bins), donor/sample counts, and dataset context.

## Colors and theme

- `Nour_pal()`, `scale_color_Nour()`, `scale_fill_Nour()` — custom color
  palettes (`Nour18`, `Nour20`) with ggplot2 scale functions.
- `theme_NourMin()` — minimalist ggplot2 theme.
- `ShowColors()` / `GetColors()` — inspect and retrieve per-object color
  assignments.
