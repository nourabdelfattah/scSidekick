# Data for Supplementary Figure 2 G-H: runtime and memory on 584,944 real cells

A measurement of scSidekick on the **Human Lung Cell Atlas (core)** (Sikkema et al., *Nature Medicine*
2023, <https://doi.org/10.1038/s41591-023-02327-2>, distributed by CZ CELLxGENE Discover): 584,944 cells,
27,402 genes, 107 donors, 166 samples, 14 datasets, about 1.14 billion non-zero counts.

**Hardware and software.** Apple M4 Max, 16 cores (12 performance, 4 efficiency), 128 GB memory; R 4.3.1,
Seurat 5.5.1.9005, BPCells 0.3.1, scSidekick 1.3.0. Input file md5 `3d9352bec0733c42ef0ad53b125faba8`.

## Results

`results/hlca_benchmark_results.csv` has the full table. Each operation ran in its own R process.
"Seconds" is the time of the operation itself (loading the saved object is excluded, except for `build`,
which is the whole process, and `inmem`, which includes loading the counts). "Peak memory" is the
maximum resident set size of the whole process, which includes about 1.4 GB for R and the loaded object.

| Operation | Function | Seconds | Peak memory (GB) | Memory behavior |
|---|---|---:|---:|---|
| Convert counts to on-disk BPCells, build object |  | 54.2 | 2.1 | stays on disk (2.1 GB on disk) |
| Log-normalize | `NormalizeData` | 6.9 | 1.6 | stays on disk |
| 2,000 variable features | `FindVariableFeatures` | 8.0 | 1.6 | stays on disk |
| Dot plot, 20 genes x 25 types | `FastDotPlot` | 5.8 | 3.8 | stays on disk |
| UMAP, every cell drawn | `PlotDimPlots` | 8.3 | 2.4 | stays on disk (PDF 34.1 MB) |
| UMAP, `cull.hidden` | `PlotDimPlots` | 3.1 | 1.9 | stays on disk (PDF 8.0 MB) |
| UMAP, `vector_merge` | `PlotDimPlots` | 25.6 | 8.7 | moderate (PDF 22.0 MB) |
| UMAP, both options | `PlotDimPlots` | 12.6 | 9.1 | moderate (PDF 5.2 MB) |
| Pseudobulk by donor x cell type | `ComputePseudobulk` | 29.7 | 1.5 | stays on disk |
| Sketch to 50,000 cells, then markers | `SketchData`, `RunWilcoxAUC` | 142.7 | 10.3 | moderate |
| Markers, all cells, 61 cell types (default, gene blocks) | `RunWilcoxAUC` | 161.7 | 17.9 | streams in blocks (footprint 6.0 GB) |
| Same, `block.nnz = Inf` (earlier behavior) | `RunWilcoxAUC` | 125.1 | **52.6** | **materializes the normalized matrix** |
| Reference: everything in memory | `dgCMatrix` route | 163.9 | 80.3 | in memory throughout |
| Donor-level pathway analysis, covariates, ssGSEA | `RunGSEA_pseudobulk` | 149.7 | 7.5 | aggregates, then small |

**What this shows.** With the counts on disk, normalization, variable-feature selection, dot plots, UMAP
plots, pseudobulk aggregation, donor-level pathway analysis and the all-cell marker test run in about 3 minutes
or less and under about 18 GB. The marker test, `RunWilcoxAUC`, first read the whole normalized matrix into
memory (a 13.7 GB sparse matrix, 52.6 GB at its peak). It now reads the genes from disk in blocks (default
`block.nnz = 5e7`, 21 blocks here): 161.7 s and 17.9 GB peak resident memory (6.0 GB peak memory footprint).
The test runs gene by gene, so the blocks give the same result as one pass: over all 1,671,522 gene x group
rows the largest difference is 1e-6 in AUC and 3e-5 in adjusted p-value (float32 rounding in BPCells'
normalization), percentages are identical, and the top 20 markers are identical in all 61 cell types
(`results/wilcox_block_size.csv` lists the block sizes tried: smaller blocks lower the memory and lengthen the
run, from 52.3 GB at 129 s without blocks to 11.7 GB at 219 s with blocks of 2e7 non-zero values). Running the
test on a 50,000-cell sketch needs 10.3 GB and agrees with the full-data result (median AUC correlation 0.968
across the 61 cell types, median 18 of the top 20 markers shared; the weakest agreement is for the rarest types,
for example a 28-cell type that kept 3 cells in the sketch; see `results/sketch_vs_full.csv`).

**What this does not show.** The largest object measured has 585,000 cells; nothing here supports a claim
about multimillion-cell data. One machine, one dataset, one run of each operation. Timings were taken on an otherwise idle machine; peak memory varies by a few percent between runs (the in-memory reference peaked at 74.5 GB in one run and 80.3 GB in another; the unblocked marker test at 52.3 and 52.6 GB). `results/raw_results_first_run_busy_machine.csv` keeps an earlier run made while a parallel job was competing for the CPU: times were 10 to 30% longer, memory about the same.

## Reproduce

```sh
# 1. download the .h5ad (5.9 GB) and check its md5
# 2. build the on-disk object (about 70 s); use a folder that is not cloud-synced
Rscript 01_build_hlca_bpcells.R /path/to/688185ad-11c2-4172-a53a-f4f1f4076860.h5ad /path/to/work
# 3. run every measured operation (about 25 minutes; macOS /usr/bin/time -l)
./03_run_benchmark.sh /path/to/work
# 4. compare the sketch markers with the full-data markers
HLCA_WORKDIR=/path/to/work Rscript 04_compare_sketch.R
```

Needs Seurat, BPCells, rhdf5, and scSidekick; `RunGSEA_pseudobulk` also needs edgeR, limma, fgsea and GSVA.
