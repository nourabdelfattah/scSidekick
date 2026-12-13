# Replaying a logged session

This example shows that a session recorded with `start_session_logger()` can be
turned into a script with `summarize_r_session()`, that the script reproduces
the original outputs in a fresh R process, and how that is checked.

Run it from R (about a minute, no downloads; needs scSidekick, Seurat,
SeuratObject and digest):

```r
source(system.file("examples/session_replay/run_replay_example.R",
                   package = "scSidekick"))
```

The outputs are written to `replay_example_output/` in your working directory.
The folder is deleted first if it already exists.

| File | Role |
|---|---|
| `session_commands.R` | The commands the analyst types (one deliberate typo included) |
| `run_replay_example.R` | Runs the original session, builds the clean script, replays it, compares |

Inside `replay_example_output/`:

- `original/` and `replay/`: outputs of the two runs (tables, a Seurat object, a figure, `sessionInfo.txt`)
- `session_record/`: the session log, the console output and the reconstructed script (`session_*_clean.R`)
- `negative_control/`: a replay of an edited script, to show that the comparison can fail
- `verification_report.md` and `verification_table.csv`: the checks, with full checksums

**Input.** `SeuratObject::pbmc_small` (80 cells, 230 genes). Its content hash is
recorded in the report.

**What is compared.** Tables by file checksum; the Seurat object by the content
of its matrices, embeddings and cluster labels (the object stores a timestamp
per command, so its bytes differ by design); the figure by file checksum after
removing the PDF creation dates, plus the legend text embedded in the PDF; and
the software environment from `sessionInfo()`. Namespaces loaded in only one
run (for example by the logger's plot autosave) are listed but are not failures.

**Scope.** The replay reproduces the commands, not the machine. Both runs use
one machine and one library; to compare machines, compare the two
`sessionInfo.txt` files.
