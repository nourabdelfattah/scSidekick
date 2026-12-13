# =============================================================================
# Session replay example: replaying a logged session, with environment and
# output verification.
#
# What this does
#   1. INPUT      SeuratObject::pbmc_small (80 cells, 230 genes; ships with the
#                 SeuratObject package, so nothing is downloaded). Its content
#                 hash is recorded.
#   2. ORIGINAL   Runs session_commands.R in a fresh interactive R process as if
#                 typed at the console, with the session logger started the way
#                 a user would start it from ~/.Rprofile. The session contains
#                 one deliberate failure (a typo in group.by).
#   3. SUMMARIZE  summarize_r_session() turns the log into a clean script.
#   4. REPLAY     Runs that clean script in a second fresh R process
#                 (R --vanilla) that shares nothing with the first.
#   5. VERIFY     Compares the outputs of the two runs (checksums for files,
#                 content comparison for objects and figures) and the two
#                 software environments (sessionInfo()). Writes
#                 verification_table.csv and verification_report.md, and exits
#                 with status 1 if any check fails.
#
# Usage (from a shell, with scSidekick installed):
#   Rscript run_replay_example.R [output_dir]
# or from R:
#   source(system.file("examples/session_replay/run_replay_example.R",
#                      package = "scSidekick"))
#
# Run time: well under a minute. Requires: scSidekick, Seurat, SeuratObject,
# digest. pdftools is used (when installed) to compare the legend embedded in
# the figure.
# =============================================================================

from_shell <- sys.nframe() == 0L
local({
  `%||%` <- function(a, b) if (is.null(a)) b else a
  args <- if (from_shell) commandArgs(trailingOnly = TRUE) else character()
  out_root <- normalizePath(if (length(args)) args[[1L]] else "replay_example_output",
                            mustWork = FALSE)

  for (p in c("scSidekick", "Seurat", "SeuratObject", "digest"))
    if (!requireNamespace(p, quietly = TRUE)) stop("Package '", p, "' is required.")

  # where this script lives, to find session_commands.R
  here <- tryCatch({
    f <- grep("^--file=", commandArgs(FALSE), value = TRUE)
    if (length(f)) dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", f[[1L]]), fixed = TRUE))) else NA_character_
  }, error = function(e) NA_character_)
  commands <- if (!is.na(here) && file.exists(file.path(here, "session_commands.R")))
    file.path(here, "session_commands.R") else
    system.file("examples/session_replay/session_commands.R", package = "scSidekick")
  if (!nzchar(commands) || !file.exists(commands)) stop("session_commands.R not found.")

  unlink(out_root, recursive = TRUE)
  d <- list(orig = file.path(out_root, "original"), repl = file.path(out_root, "replay"),
            work = file.path(out_root, "session_record"))
  for (x in d) dir.create(x, recursive = TRUE, showWarnings = FALSE)
  rbin <- file.path(R.home("bin"), "R")
  empty <- file.path(d$work, "empty"); file.create(empty)

  # ---- 1. input ------------------------------------------------------------
  input_hash <- digest::digest(SeuratObject::pbmc_small@assays$RNA, algo = "sha256")
  message("[1/5] Input: SeuratObject::pbmc_small (", ncol(SeuratObject::pbmc_small),
          " cells, ", nrow(SeuratObject::pbmc_small), " genes)")

  # ---- 2. original, logged session ------------------------------------------
  # A profile that starts the logger, as a user would from ~/.Rprofile. The
  # user's own profile and Renviron are not read, so the run is not affected by
  # personal settings.
  prof <- file.path(d$work, "Rprofile.R")
  writeLines(sprintf("scSidekick::start_session_logger(log_root = '%s', quiet = TRUE)",
                     file.path(d$work, "log")), prof)
  message("[2/5] Original run: ", basename(commands), " typed into a fresh interactive R")
  st <- suppressWarnings(system2(
    rbin, c("--no-save", "--no-restore", "--no-site-file", "--interactive", "-q"),
    stdin = commands, stdout = file.path(d$work, "original_console.txt"),
    stderr = file.path(d$work, "original_console.txt"),
    env = c(paste0("R_PROFILE_USER=", shQuote(prof)), paste0("R_ENVIRON_USER=", shQuote(empty)),
            paste0("REPLAY_OUT=", shQuote(d$orig)))))
  log_file <- list.files(file.path(d$work, "log"), "_session\\.log$", full.names = TRUE)
  if (length(log_file) != 1L) stop("The session log was not written; see original_console.txt")

  # ---- 3. summarize ---------------------------------------------------------
  message("[3/5] Summarizing the log into a clean script")
  res <- suppressMessages(scSidekick::summarize_r_session(
    log_file = log_file, output_dir = d$work, open = FALSE))
  clean <- res$r

  # ---- 4. replay in a clean process ------------------------------------------
  message("[4/5] Replay: the clean script in a second fresh R (R --vanilla)")
  rs <- suppressWarnings(system2(
    file.path(R.home("bin"), "Rscript"), c("--vanilla", shQuote(clean)),
    stdout = file.path(d$work, "replay_console.txt"),
    stderr = file.path(d$work, "replay_console.txt"),
    env = paste0("REPLAY_OUT=", shQuote(d$repl))))

  # ---- 5. verify ---------------------------------------------------------------
  message("[5/5] Verifying outputs and environment")
  sha <- function(f) digest::digest(f, algo = "sha256", file = TRUE)
  compare_runs <- function(da, db) {
  rows <- list()
  add <- function(item, method, a, b, ok = identical(a, b))
    rows[[length(rows) + 1L]] <<- data.frame(
      item = item, method = method, original = a, replay = b,
      match = ifelse(is.na(ok), "info", ifelse(ok, "yes", "NO")),
      stringsAsFactors = FALSE)

  # (a) files that must be byte-identical
  for (f in c("markers.csv", "cluster_sizes.csv", "umap_embedding.csv")) {
    a <- file.path(da, f); b <- file.path(db, f)
    add(f, "SHA-256 of file",
        if (file.exists(a)) sha(a) else "(missing)", if (file.exists(b)) sha(b) else "(missing)")
  }

  # (b) the Seurat object: compared by content, because the object stores
  #     a timestamp for each command it ran, so the .rds files differ by design
  ao <- file.path(da, "object.rds"); bo <- file.path(db, "object.rds")
  if (file.exists(ao) && file.exists(bo)) {
    A <- readRDS(ao); B <- readRDS(bo)
    parts <- function(o) list(
      counts   = SeuratObject::GetAssayData(o, layer = "counts"),
      data     = SeuratObject::GetAssayData(o, layer = "data"),
      scaled   = SeuratObject::GetAssayData(o, layer = "scale.data"),
      variable = SeuratObject::VariableFeatures(o),
      pca      = SeuratObject::Embeddings(o, "pca"),
      umap     = SeuratObject::Embeddings(o, "umap"),
      clusters = as.character(o$seurat_clusters))
    pa <- parts(A); pb <- parts(B)
    for (k in names(pa))
      add(paste0("object: ", k), "SHA-256 of content",
          digest::digest(pa[[k]], algo = "sha256"), digest::digest(pb[[k]], algo = "sha256"))
    mx <- max(abs(pa$pca - pb$pca), abs(pa$umap - pb$umap))
    add("object: max |difference| in PCA and UMAP coordinates", "numeric", format(mx), format(0), mx == 0)
  } else add("object.rds", "present", as.character(file.exists(ao)), as.character(file.exists(bo)))

  # (c) the figure: PDF bytes minus the two creation timestamps; plus the
  #     legend text that is embedded inside the PDF
  strip_pdf <- function(f) {
    r <- readBin(f, "raw", file.size(f)); s <- rawToChar(replace(r, r == as.raw(0), as.raw(63)))
    s <- gsub("/(CreationDate|ModDate) \\(D:[^)]*\\)", "/\\1 ()", s, useBytes = TRUE)
    digest::digest(s, algo = "sha256")
  }
  fa <- file.path(da, "umap_clusters.pdf"); fb <- file.path(db, "umap_clusters.pdf")
  if (file.exists(fa) && file.exists(fb)) {
    add("umap_clusters.pdf", "SHA-256 of file, creation dates removed", strip_pdf(fa), strip_pdf(fb))
    if (requireNamespace("pdftools", quietly = TRUE)) {
      la <- pdftools::pdf_info(fa)$keys$scSidekickLegend; lb <- pdftools::pdf_info(fb)$keys$scSidekickLegend
      add("umap_clusters.pdf: legend embedded in the file", "SHA-256 of text",
          digest::digest(la %||% "", algo = "sha256"), digest::digest(lb %||% "", algo = "sha256"),
          ok = !is.null(la) && identical(la, lb))
    }
  } else add("umap_clusters.pdf", "present", as.character(file.exists(fa)), as.character(file.exists(fb)))

  # (d) the software environment
  sa <- file.path(da, "sessionInfo.txt"); sb <- file.path(db, "sessionInfo.txt")
  if (file.exists(sa) && file.exists(sb)) {
    split_si <- function(f) {
      x <- readLines(f); i <- grep("^loaded via a namespace", x)
      ns <- if (length(i)) unlist(strsplit(trimws(x[(i + 1L):length(x)]), "\\s+")) else character()
      list(head = x[seq_len(if (length(i)) i - 1L else length(x))], ns = ns[grepl("_[0-9]", ns)])
    }
    A <- split_si(sa); B <- split_si(sb)
    add("sessionInfo: R version, platform, BLAS/LAPACK, locale, time zone, attached packages",
        "SHA-256 of text", digest::digest(A$head, algo = "sha256"), digest::digest(B$head, algo = "sha256"))
    nm <- function(v) sub("_.*$", "", v)
    both <- intersect(nm(A$ns), nm(B$ns))
    add(paste0("sessionInfo: versions of the ", length(both), " namespaces loaded in both runs"),
        "SHA-256 of text",
        digest::digest(sort(A$ns[nm(A$ns) %in% both]), algo = "sha256"),
        digest::digest(sort(B$ns[nm(B$ns) %in% both]), algo = "sha256"))
    only_a <- setdiff(nm(A$ns), nm(B$ns)); only_b <- setdiff(nm(B$ns), nm(A$ns))
    if (length(c(only_a, only_b)))
      add("sessionInfo: namespaces loaded in only one run (informational)", "listed",
          paste(c(only_a, "(none)")[1:max(1, length(only_a))], collapse = ", "),
          paste(c(only_b, "(none)")[1:max(1, length(only_b))], collapse = ", "), ok = NA)
  }
  do.call(rbind, rows)
  }

  tab_files <- compare_runs(d$orig, d$repl)
  sa <- file.path(d$orig, "sessionInfo.txt")
  mk <- function(item, method, a, b, ok) data.frame(
    item = item, method = method, original = a, replay = b,
    match = ifelse(ok, "yes", "NO"), stringsAsFactors = FALSE)

  # (e) the failed command is in the log but is not replayed
  lg <- readLines(log_file); sc <- readLines(clean)
  n_err  <- sum(grepl("^CMD\t[^\t]*\tERR\t", lg))
  n_cmd  <- sum(grepl("^CMD\t", lg))
  n_rerun <- sum(grepl("seurat_cluster\"", sc, fixed = TRUE) & !grepl("^#", sc))

  # (f) negative control: the same replay with one analysis parameter changed
  #     (clustering resolution 0.8 -> 2.0) must be detected by the comparison
  ctrl_script <- file.path(d$work, "altered_clean.R")
  writeLines(sub("resolution = 0.8", "resolution = 2.0", sc, fixed = TRUE), ctrl_script)
  dir.create(d$ctrl <- file.path(out_root, "negative_control"), showWarnings = FALSE)
  suppressWarnings(system2(file.path(R.home("bin"), "Rscript"), c("--vanilla", shQuote(ctrl_script)),
                           stdout = FALSE, stderr = FALSE, env = paste0("REPLAY_OUT=", shQuote(d$ctrl))))
  tab_ctl <- compare_runs(d$orig, d$ctrl)
  flagged <- tab_ctl[tab_ctl$match == "NO", , drop = FALSE]

  tab <- rbind(
    tab_files,
    mk("failed commands recorded in the log", "count", as.character(n_err), "1", n_err == 1L),
    mk("failed command re-run by the replay", "count in script, excluding comments",
       as.character(n_rerun), "0", n_rerun == 0L),
    mk("process exit status of the replay", "Rscript exit code", as.character(rs), "0", rs == 0L),
    mk("negative control: altered replay is detected", "number of checks that flagged it",
       as.character(nrow(flagged)), ">= 1", nrow(flagged) >= 1L))
  utils::write.csv(tab, file.path(out_root, "verification_table.csv"), row.names = FALSE)
  all_ok <- all(tab$match != "NO")
  n_chk <- sum(tab$match != "info")

  # ---- report ---------------------------------------------------------------
  si <- readLines(sa)
  hdr <- grep("^# (Reconstructed|Generated|Replays|Not replayed|Commands in log)|^#   - ", sc, value = TRUE)
  rep <- c(
    "# Replay of a logged session",
    "",
    paste0("Result: **", if (all_ok) "all checks passed" else "SOME CHECKS FAILED", "** (",
           sum(tab$match == "yes"), " of ", n_chk, ")."),
    "",
    "## Input",
    "",
    "`SeuratObject::pbmc_small`: 80 cells, 230 genes (ships with the SeuratObject package).",
    paste0("SHA-256 of its RNA assay: `", input_hash, "`."),
    "",
    "## Software environment (original run)",
    "",
    "```", si, "```",
    "",
    paste0("scSidekick ", as.character(utils::packageVersion("scSidekick")), "."),
    "",
    "## What was recorded",
    "",
    paste0("The log holds ", n_cmd, " commands, of which ", n_err, " failed (status ERR). ",
           "The failed command is in the log, listed as a comment in the clean script, and not replayed."),
    "",
    "Header of the reconstructed script:",
    "",
    "```", hdr, "```",
    "",
    "## Comparison of the original and the replayed run",
    "",
    "| Item | Method | Original | Replay | Match |",
    "|---|---|---|---|---|",
    sprintf("| %s | %s | `%s` | `%s` | %s |", tab$item, tab$method,
            ifelse(tab$method == "listed", tab$original, substr(tab$original, 1, 16)),
            ifelse(tab$method == "listed", tab$replay, substr(tab$replay, 1, 16)), tab$match),
    "",
    "Checksums are shortened to 16 characters here; `verification_table.csv` has them in full.",
    "",
    "## Negative control",
    "",
    paste0("To show that the comparison can fail, the clean script was edited (clustering resolution ",
           "0.8 changed to 2.0) and replayed. The comparison flagged ", nrow(flagged), " of ", sum(tab_ctl$match != "info"),
           " checks:"),
    "",
    paste0("- ", flagged$item),
    "",
    "## Notes",
    "",
    "- The `.rds` files differ at the byte level because a Seurat object stores a",
    "  timestamp for each command it ran. The object is therefore compared by content.",
    "- PDF files carry a creation date, so it is removed before the checksum is taken.",
    "- Identical results rely on the seeds typed in the session (`set.seed()` and the",
    "  `seed.use` / `random.seed` arguments), which the clean script replays.",
    "- The logger saves a PNG of each ggplot it sees, which can load a few extra",
    "  graphics namespaces (for example ragg and its dependencies) in the original run.",
    "  They are listed under 'informational' and do not affect any output.",
    "- Both runs used the same machine and the same installed packages. Rerunning on",
    "  another machine compares that machine against its own two runs; to compare",
    "  across machines, diff the two `sessionInfo.txt` files.")
  writeLines(rep, file.path(out_root, "verification_report.md"))

  print(tab[, c("item", "match")], row.names = FALSE)
  message("\n", if (all_ok) "ALL CHECKS PASSED" else "SOME CHECKS FAILED",
          "\nReport: ", file.path(out_root, "verification_report.md"))
  if (!all_ok && from_shell) quit(status = 1L)
  invisible(tab)
})
