<img src="man/figures/logo.png" align="right" height="140" alt="scSidekick logo" />

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.21285417.svg)](https://doi.org/10.5281/zenodo.21285417)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

**scSidekick** adds comparison plots, downstream analyses and automatic figure
legends to [Seurat](https://satijalab.org/seurat/), for single-cell and spatial
transcriptomics.

## Installation

```r
# install.packages("devtools")
devtools::install_github("nourabdelfattah/scSidekick")
install.packages("Seurat")   # Seurat >= 5 is required 
```

New to scSidekick? Follow
[Start to finish](https://nourabdelfattah.github.io/scSidekick/articles/00_start_to_finish.html),
a complete analysis of public data.

Other packages are optional. A function that needs one tells you what to install.

<details>
<summary><b>Optional packages, by workflow</b></summary>

To install them all at once:

```r
BiocManager::install(c("fgsea", "GSVA", "UCell", "ComplexHeatmap", "SingleR",
  "celldex", "slingshot", "SingleCellExperiment", "infercnv", "edgeR", "limma",
  "scDblFinder", "Signac", "TCGAbiolinks", "recount3"))
devtools::install_github("nourabdelfattah/scSidekick", dependencies = TRUE)
```

Three optional packages come only from GitHub:

```r
install.packages("remotes")
remotes::install_github("jinworks/CellChat")      # RunCellChat(), CompareCellChat(), RankCellChatPathways()
remotes::install_github("navinlabcode/copykat")   # RunCopyKAT()
remotes::install_github("guokai8/rcellmarker")    # rcellmarker step of CellTypeAssignmentHelper()
```

| Workflow | Functions | Packages |
|----------|-----------|----------|
| Loading + QC | `LoadSamplesRNA()`, `PlotQCMetrics()` | core; doublets: `scDblFinder` (Bioconductor, with `SingleCellExperiment`); miQC: `flexmix` |
| Multimodal / spatial loading | `LoadSamplesMultimodal()`, `LoadSamplesVisiumHD()`, `FindPooledSVFs()` | `Signac`, `GenomeInfoDb` (ATAC); `png` (Visium images); `arrow` (Visium HD parquet positions); `Rfast2` (Moran's I) |
| Cell-type annotation | `CellTypeAssignmentHelper()` | built-in marker panel needs nothing extra; optionally `SingleR` + `celldex`, `rcellmarker` (GitHub `guokai8/rcellmarker`) |
| Enrichment | `RunGSEA()`, `RunGSEA_pseudobulk()`, `RunSCssGSEA()`, `RunEnrichment()` | `presto`, `fgsea`, `msigdbr`, `ComplexHeatmap`, `circlize`; `GSVA`/`UCell` (ssGSEA); `enrichR` (`RunEnrichment()`); `clusterProfiler`, `enrichplot` (`PlotPathwayNetwork()`) |
| Cell-cell communication | `RunCellChat()` and friends | `CellChat` (GitHub `jinworks/CellChat`) |
| Copy number / regulators | `RunInferCNV()`, `RunCopyKAT()`, `RunURA()` | `infercnv`; `copykat` (GitHub `navinlabcode/copykat`); `decoupleR` |
| Trajectory / programs | `RunSlingshot()`, `RunCNMF()` | `slingshot`, `SingleCellExperiment`; cNMF needs Python `cnmf` + `reticulate` |
| Survival | `SurvPlot()`, `LoadTCGA()` | `survival`, `survminer` (installs `maxstat`), `recount3` or `TCGAbiolinks` |
| Reporting | `create_analysis_pptx()`, `ExtractMethods()` | `officer`, `flextable`, `jsonlite` |
| AI assistant | `AskSidekick()` | `ellmer` and a free `GEMINI_API_KEY` |

</details>

---

## ✨ Examples

The examples use public data.

### 1 · One color scale for split feature plots

Seurat's split feature plot has no color legend. `PlotFeaturePlots()` uses one
labeled color scale for all panels.

<table>
<tr>
<td width="50%" align="center"><b>Seurat FeaturePlot</b></td>
<td width="50%" align="center"><b>PlotFeaturePlots</b></td>
</tr>
<tr>
<td><img src="man/figures/pain_feature_before.png" width="100%"></td>
<td><img src="man/figures/pain_feature_after.png" width="100%"></td>
</tr>
</table>

```r
# Panel A: split by donor, one shared color bar
PlotFeaturePlots(bmcite, features = "LYZ", split.by = "donor")
```

Add `row.by` to split by two variables:

```r
# Panel B: lane on columns, donor on rows, positionally aligned
PlotFeaturePlots(bmcite, features = "LYZ",
                 split.by = "lane", row.by = "donor",
                 layout_method = "metadata")
```

<p align="center">
  <img src="man/figures/pain_feature_panel_b.png" width="90%">
</p>

---

### 2 · Dot plots

Seurat's split dot plot colors dots by the split group, so expression is hard to
compare. `SplitDotPlot()` keeps color for expression and groups genes into
cell-type blocks.

<table>
<tr>
<td width="50%" align="center"><b>Seurat DotPlot</b></td>
<td width="50%" align="center"><b>SplitDotPlot</b></td>
</tr>
<tr>
<td><img src="man/figures/pain_splitdot_before.png" width="100%"></td>
<td><img src="man/figures/pain_splitdot_after.png" width="100%"></td>
</tr>
</table>

```r
SplitDotPlot(bmcite, markers_df = markers_df,
             group.by = "celltype.l1", split.by = "donor")
```

`FastDotPlot()` picks genes by pattern and groups them into co-expression
programs:

```r
# All CD1x/CD2x genes, automatically split into 3 co-expression patterns
FastDotPlot(bmcite,
            pattern  = "^CD[1-2]",
            group.by = "celltype.l1",
            k_genes  = 3)
```

<p align="center">
  <img src="man/figures/pain_fastdotplot.png" width="85%">
</p>

`FastDotPlot2()` adds an EnrichR label above each program:

```r
FastDotPlot2(bmcite, pattern = "^CD[1-2]", group.by = "celltype.l1",
             k_genes = 3, EnrichR_DB = "CellMarker_2024")
```

---

### 3 · Compare cell-cell communication across cohorts

`CompareCellChat()` draws the cohorts with the same layout and colors. A cohort
without the pathway gets an empty panel.

<p align="center">
  <b>CellChat: cohorts without the pathway get no panel</b><br>
  <img src="man/figures/pain_cellchat_before.png" width="100%">
</p>

<p align="center">
  <b>CompareCellChat</b><br>
  <img src="man/figures/pain_cellchat_after.png" width="100%">
</p>

```r
CompareCellChat(
  list(SGm = "SGmCellChat.rds",  SGf = "SGfCellChat.rds",
       YSGm = "YSGmCellChat.rds", YSGf = "YSGfCellChat.rds"),
  output_dir = "./Figures/CellChat")
```

---

### 4 · Summarize metadata

`PlotMetaSummary()` plots composition as counts and percentages:

<p align="center">
  <img src="man/figures/pain_meta_everyday.png" width="85%">
</p>

```r
PlotMetaSummary(obj, variables = c("celltype.l1", "celltype.l2"),
                fill_variable = "donor", count_unit = "cells") +
PlotMetaSummary(obj, variables = c("celltype.l1", "celltype.l2"),
                fill_variable = "donor", count_unit = "cells", percent = TRUE)
```

With `id_column`, it counts donors instead of cells:

<table>
<tr>
<td width="42%" align="center"><b>153 metadata columns</b></td>
<td width="58%" align="center"><b>83 donors summarized</b></td>
</tr>
<tr>
<td><img src="man/figures/pain_meta_before.png" width="100%"></td>
<td><img src="man/figures/pain_meta_after.png" width="100%"></td>
</tr>
</table>

```r
PlotMetaSummary(md, id_column = "Donor.ID",
                variables = c("Braak", "APOE.Genotype", "CERAD.score"),
                fill_variable = "Cognitive.Status", row_variable = "Sex")
```

---

### 5 · Figure legends and methods text

Figures are saved with their legend, in a `.legend` file and inside the PDF.
`ExtractMethods()` drafts a methods paragraph from your object.

```r
# Written next to the figure, e.g. "LYZ_donor featuremap bmcite.legend":
#   UMAP feature plot showing expression of LYZ in bmcite, split by donor.
#   Color scale: low (dark blue) to high (dark red), capped at the per-gene
#   maximum (6.46). Each panel represents one donor level; legend shows the
#   shared color bar.

ExtractMethods(obj)$methods_text
#> Single-cell RNA-seq (scRNA-seq) data (30,672 cells, 17,009 genes; assay: RNA)
#> were analyzed using Seurat. Gene expression counts were normalized using
#> LogNormalize (scale factor 10,000) and 2,000 highly variable genes were
#> identified using the vst method. PCA was performed (30 PCs computed). ...
```

---

### 6 · Slides

`create_analysis_pptx()` turns a figures folder into a PowerPoint:

```r
create_analysis_pptx(output_dir = "./Figures")
```

---

### 7 · Gene-set enrichment

`RunGSEA()` ranks genes, runs GSEA and draws the plots:

```r
RunGSEA(obj, group.by = "seurat_clusters", output_dir = "./Figures/Pathways")
```

Add `split.by` to run it within each lineage:

```r
RunGSEA(obj,
        group.by   = "celltype.l2",   # subtypes compared
        split.by   = "celltype.l1",   # nested: one run per lineage
        output_dir = "./Figures/Pathways")
```

Find pathways by keyword, then see which genes drive them:

```r
runFolder <- max(Sys.glob("./Figures/Pathways/RunGSEA_*"))   # the latest run

PlotGSEAEnrichment(gsea_dir     = runFolder,
                   search_terms = list(c("interferon", "response"), "apoptosis"),
                   output_dir   = "./Figures/Curves")

VisualizeLeadingEdge(obj, gsea_files = "path/to/GSEA_results.csv",   # from RunGSEA()
                     search_terms = "interferon", group.by = "celltype.l1",
                     output_dir = "./Figures/LeadingEdge")
```

For large objects, use `RunGSEA_pseudobulk()`. `RunSCssGSEA()` loads the cells it
scores into memory, so give it a sketch assay or set `downsample`.

`PlotPathwayButterfly()` places cells on a map of four pathways:

```r
PlotPathwayButterfly(obj, group.by = "celltype.l1",
  quadrant_order = c("HALLMARK_HYPOXIA", "HALLMARK_G2M_CHECKPOINT",
                     "HALLMARK_INTERFERON_GAMMA_RESPONSE",
                     "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION"),
  output_dir = "./Figures/Pathways")
```

---

### 8 · Gene co-expression

[`CorrelateGene()`](https://nourabdelfattah.github.io/scSidekick/reference/CorrelateGene.html)
correlates one gene with all others within each cell type, using cells, donors
(pseudobulk) or group means. Add `compare.by` to compare conditions.

```r
# Pseudobulk-level Spearman correlation for SPP1 across microglia subtypes
cor <- CorrelateGene(obj,
                     gene      = "SPP1",
                     group.by  = "CellType",
                     level     = "pseudobulk",
                     sample.by = "Donor.ID")

# Side-by-side comparison across a condition
cor <- CorrelateGene(obj, gene = "SPP1", group.by = "CellType",
                     level = "pseudobulk", sample.by = "Donor.ID",
                     compare.by = "Diagnosis")

PlotCorrelation(cor)
```

---

### 9 · Survival analysis

[`SurvPlot()`](https://nourabdelfattah.github.io/scSidekick/reference/SurvPlot.html)
draws Kaplan-Meier curves for a gene or signature in a TCGA or TARGET cohort, or
in your own data.
[`LoadTCGA()`](https://nourabdelfattah.github.io/scSidekick/reference/LoadTCGA.html)
downloads a cohort so you can look at its clinical columns.

```r
# Survival stratified by SPP1 expression
SurvPlot(tcga_project = "TCGA-GBM",
         genes        = "SPP1",
         output_file  = "SPP1_survival.pdf")

# Explore the clinical columns
tcga <- LoadTCGA("TCGA-GBM")
SurvMetaSummary(tcga$meta)
```

---

### 10 · Copy number variation

`RunInferCNV()` and `RunCopyKAT()` run inferCNV or CopyKAT and add the results to
your object.

```r
obj <- RunInferCNV(obj,
                   cell_type_col    = "Assignment",
                   ref_group_names  = c("T cells", "B cells", "Macrophages"),
                   output_dir       = "./Figures/CNV")

obj <- RunCopyKAT(obj, output_dir = "./Figures/CNV")
```

---

### 11 · Gene expression programs

[`RunCNMF()`](https://nourabdelfattah.github.io/scSidekick/reference/RunCNMF.html)
runs consensus NMF (Kotliar et al. 2019) through Python. Choose K from the plot,
then extract the programs.

```r
# Stage 1: run and inspect k-selection plot
obj <- RunCNMF(obj, output_dir = "./CNMF", k_range = 2:10)

# Stage 2: extract programs at the chosen K
obj <- GetCNMFPrograms(obj, k = 7, output_dir = "./CNMF")
top <- GetCNMFTopGenes(obj, n = 30)
```

---

### 12 · Transcription factor activity

[`RunURA()`](https://nourabdelfattah.github.io/scSidekick/reference/RunURA.html)
estimates transcription factor activity with decoupleR and CollecTRI, and tests
it between conditions.

```r
RunURA(obj,
       group.by    = "CellType",
       donor.by    = "Donor.ID",
       contrast.by = "Diagnosis",
       output_dir  = "./Figures/URA")
```

---

## Three arguments to learn

Most plotting and analysis functions use these:

- **`group.by`**: what defines a group (color, x-axis, the comparison)
- **`split.by`**: one panel or one run per level
- **`row.by`**: panels along a second dimension

```r
PlotDimPlots(obj,        group.by = "CellType", split.by = "Sample")
PlotFeaturePlots(obj,    features = "CD3E",     split.by = "Condition")
SplitDotPlot(obj,        markers_df = m, group.by = "CellType", split.by = "Condition")
PlotMetaSummary(obj,     variables = "CellType", fill_variable = "Group", row_variable = "Sex")
RunGSEA(obj,             group.by = "celltype.l2", split.by = "celltype.l1")
```

## Large datasets

scSidekick works with [BPCells](https://bnprks.github.io/BPCells/)-backed and
sketched assays. See
[Large datasets](https://nourabdelfattah.github.io/scSidekick/articles/14_large_data.html)
for time and memory on a 584,944-cell atlas.

---

## Quick start

```r
library(scSidekick)
library(Seurat)

# Register colors, levels, and defaults once:
obj <- PrepObject(obj,
  variables   = c("Sample", "Group", "seurat_clusters"),
  group.by    = "seurat_clusters",
  split.by    = "Sample",
  output_dir  = "./Figures",
  object_name = "MyProject")

# Downstream functions read those defaults automatically:
PlotDimPlots(obj)                                   # UMAP split by Sample
PlotMetaSummary(obj, variables = "seurat_clusters", # composition at a glance
                fill_variable = "Group", count_unit = "cells")
PlotFeaturePlots(obj, features = c("CD3E", "CD79A", "LYZ"))
GroupHeatmap(obj, features = marker_genes)
RunGSEA(obj, group.by = "seurat_clusters")
create_analysis_pptx(output_dir = "./Figures")
```

---

## Documentation

Tutorials and function reference:
**[nourabdelfattah.github.io/scSidekick](https://nourabdelfattah.github.io/scSidekick/)**

<details>
<summary><b>All tutorials</b></summary>

| Tutorial | Topic |
|---|---|
| [Start to finish](https://nourabdelfattah.github.io/scSidekick/articles/00_start_to_finish.html) | **Begin here.** A complete analysis of public data |
| [01](https://nourabdelfattah.github.io/scSidekick/articles/01_getting_started.html) | Getting started: `PrepObject`, colors, metadata |
| [02](https://nourabdelfattah.github.io/scSidekick/articles/02_dim_reduction.html) | Dimensionality reduction |
| [03](https://nourabdelfattah.github.io/scSidekick/articles/03_umap_visualization.html) | UMAP visualization |
| [04](https://nourabdelfattah.github.io/scSidekick/articles/04_feature_expression.html) | Feature expression |
| [05](https://nourabdelfattah.github.io/scSidekick/articles/05_heatmaps_dotplots.html) | Heatmaps & dot plots |
| [06](https://nourabdelfattah.github.io/scSidekick/articles/06_cell_annotation.html) | Cell annotation |
| [07](https://nourabdelfattah.github.io/scSidekick/articles/07_spatial.html) | Spatial transcriptomics |
| [08](https://nourabdelfattah.github.io/scSidekick/articles/08_pathway_gsea.html) | Pathway: RunGSEA |
| [09](https://nourabdelfattah.github.io/scSidekick/articles/09_pathway_pseudobulk.html) | Pathway: pseudobulk GSEA |
| [10](https://nourabdelfattah.github.io/scSidekick/articles/10_pathway_enrichment.html) | Pathway: single-cell & enrichment |
| [11](https://nourabdelfattah.github.io/scSidekick/articles/11_cellchat.html) | Cell-cell communication |
| [12](https://nourabdelfattah.github.io/scSidekick/articles/12_reporting_utilities.html) | Reporting & utilities |
| [13](https://nourabdelfattah.github.io/scSidekick/articles/13_metadata_composition.html) | Metadata & composition |
| [14](https://nourabdelfattah.github.io/scSidekick/articles/14_large_data.html) | Large datasets (BPCells / Sketch) |
| [15](https://nourabdelfattah.github.io/scSidekick/articles/15_survival.html) | Survival analysis (TCGA / TARGET) |
| [16](https://nourabdelfattah.github.io/scSidekick/articles/16_coexpression.html) | Co-expression analysis |
| [17](https://nourabdelfattah.github.io/scSidekick/articles/17_cnv.html) | Copy number variation (inferCNV / CopyKAT) |
| [18](https://nourabdelfattah.github.io/scSidekick/articles/18_cnmf.html) | Gene expression programs (cNMF) |
| [19](https://nourabdelfattah.github.io/scSidekick/articles/19_ura.html) | Upstream regulator analysis (URA) |
| [20](https://nourabdelfattah.github.io/scSidekick/articles/20_pseudotime.html) | Pseudotime & trajectory analysis (Slingshot) |
| [21](https://nourabdelfattah.github.io/scSidekick/articles/21_ask_sidekick.html) | `AskSidekick()`: AI documentation assistant |
| [Signature to survival](https://nourabdelfattah.github.io/scSidekick/articles/23_signature_to_survival.html) | From a single-cell signature to a survival result |
| [Multi-sample example](https://nourabdelfattah.github.io/scSidekick/articles/example_workflow.html) | A multi-sample project (public data, GEO GSE223112; shown but not run) |

</details>

<details>
<summary><b>All functions, by category</b></summary>

| Category | Key functions |
|---|---|
| **Setup & Colors** | `GenerateDirectories()`, `PrepObject()`, `ShowColors()`, `GetColors()`, `SelectColors()`, `SetLevels()`, `RenameClusters()`, `NumberLabels()`, `Nour_pal()`, `scale_color_Nour()`, `scale_fill_Nour()` |
| **Metadata** | `SummarizeMetadata()`, `PlotMetaSummary()` |
| **Dim. reduction** | `Determine_nDims()` |
| **UMAP & composition** | `PlotDimPlots()`, `PlotTrendAndUMAP()`, `PlotComposition()`, `PlotPieUMAP()`, `PlotTrendLabeled()` |
| **Composition charts** | `PlotAlluvial()`, `PlotRose()`, `PlotChord()`, `PlotAtlasWheel()` |
| **Feature expression** | `PlotFeaturePlots()`, `PlotFeature()`, `PlotMultiFeature()`, `GenerateFeatureMaps()` |
| **Heatmaps & dot plots** | `GroupHeatmap()`, `SplitDotPlot()`, `SplitDotPlot2()`, `FastDotPlot()`, `FastDotPlot2()`, `StackedVlnPlot()` |
| **[Co-expression](https://nourabdelfattah.github.io/scSidekick/articles/16_coexpression.html)** | `CorrelateGene()`, `PlotCorrelation()`, `SplitByGene()` |
| **Marker discovery** | `RunWilcoxAUC()` |
| **Differential expression** | `PlotVolcano()`, `PlotEnrichment()`, `PlotGSEAEnrichment()`, `VisualizeLeadingEdge()` |
| **Pseudobulk (large data)** | `ComputePseudobulk()`, `PlotPseudoBulk()` |
| **[Pathway analysis](https://nourabdelfattah.github.io/scSidekick/articles/08_pathway_gsea.html)** | `RunGSEA()`, `RunGSEA_pseudobulk()`, `RunSCssGSEA()`, `RunEnrichment()`, `PlotPathwayButterfly()`, `SummarizePathways()`, `PlotPathwaySummary()`, `PlotPathwayNetwork()`, `TriagePathwayFigures()`, `MsigdbSetClass()`, `PathwayTheme()` |
| **[Survival analysis](https://nourabdelfattah.github.io/scSidekick/articles/15_survival.html)** | `LoadTCGA()`, `EnrichTCGAMeta()`, `SurvMetaSummary()`, `SurvPlot()` |
| **[Copy number variation](https://nourabdelfattah.github.io/scSidekick/articles/17_cnv.html)** | `RunInferCNV()`, `RunCopyKAT()` |
| **[Gene programs (cNMF)](https://nourabdelfattah.github.io/scSidekick/articles/18_cnmf.html)** | `RunCNMF()`, `GetCNMFPrograms()`, `GetCNMFTopGenes()` |
| **[Upstream regulators (URA)](https://nourabdelfattah.github.io/scSidekick/articles/19_ura.html)** | `RunURA()` |
| **[Pseudotime & trajectory](https://nourabdelfattah.github.io/scSidekick/articles/20_pseudotime.html)** | `RunSlingshot()`, `SlingshotLineages()`, `PlotTrajectory()`, `PlotPseudotime()`, `PlotFeatureTrend()`, `PlotFeatureDistribution()` |
| **Cell-cell communication** | `RunCellChat()`, `CompareCellChat()`, `RankCellChatPathways()`, `RenameCellTypeInCC()` |
| **Cell annotation** | `AssignCellTypes()`, `CellTypeAssignmentHelper()` |
| **Feature annotation** | `AnnotateFeatures()`, `GetFeatures()`, `GetGeneOrder()` |
| **Spatial** | `PlotSpatialDimPlots()`, `PlotSpatialFeaturePlots()`, `PlotMasterMaps()` |
| **QC & loading** | `PlotQCMetrics()`, `LoadSamplesRNA()`, `LoadSamplesMultimodal()`, `LoadSamplesVisiumHD()`, `CheckSex()`, `FilterGenesByPct()`, `PlotPctHeatmap()` |
| **Reporting & logging** | `create_analysis_pptx()`, `ExtractMethods()`, `SummarizeMethods()`, `ChartBuilder()`, `log_figure_legend()`, `start_session_logger()`, `summarize_r_session()`, `theme_NourMin()` |

</details>
