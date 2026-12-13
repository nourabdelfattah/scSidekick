# Supplementary Table S2: native methodology versus wrappers

Every exported function is placed in one of three classes:

- **A** newly implemented procedure (no external tool performs the analysis);
- **B** built on an external method (a named external tool, or code or a published procedure adapted from one, does the core computation). scSidekick's own contribution is listed in two columns: *added analysis steps* (computation beyond the engine) and *added workflow and interface* (looping, caching, compatibility fixes, outputs, recording);
- **C** plotting, data-handling or reporting utility.

`classification_curated.csv` holds the judgement (class, engine or source, added
analysis steps, added workflow and interface, note) and is the file to edit. `build_function_table.R` joins it to the
documentation title and source file of each export and writes
`function_classification.csv`. It stops if an exported function has no entry,
so the table cannot drift from the package; a test checks the same.

```sh
Rscript inst/supplementary/function_classification/build_function_table.R
```

Four exports are identical aliases of other functions and two are thin wrappers
of `PlotDimPlots()`; their notes say so.
