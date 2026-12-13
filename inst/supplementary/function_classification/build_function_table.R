# =============================================================================
# Supplementary Table S2: classification of the exported functions.
#
# classification_curated.csv holds the judgement (category, underlying tool or
# source, note) for every exported function. This script joins it to what the
# package itself says (documentation title and source file) and writes
# function_classification.csv. It stops if an exported function has no entry,
# or an entry has no export, so the table cannot drift from the package.
#
# Categories
#   A  Newly implemented procedure: logic written in scSidekick, with no
#      external tool doing the analysis.
#   B  Built on an external method: the core computation is done by a named
#      external tool (or code or a published procedure adapted from one).
#      scSidekick's own contribution is listed in two separate columns:
#      added analysis steps (computation beyond the engine) and added
#      workflow and interface (looping, caching, compatibility fixes, outputs,
#      recording).
#   C  Plotting, data-handling or reporting utility.
#
# Usage (from the package root):  Rscript inst/supplementary/function_classification/build_function_table.R
# =============================================================================
here <- "inst/supplementary/function_classification"
cur  <- utils::read.csv(file.path(here, "classification_curated.csv"), stringsAsFactors = FALSE)
ns   <- readLines("NAMESPACE")
ex   <- sort(sub("^export\\((.*)\\)$", "\\1", grep("^export\\(", ns, value = TRUE)))
ex   <- gsub('"', "", ex)

miss <- setdiff(ex, cur$function.); extra <- setdiff(cur$function., ex)
if (length(miss) || length(extra))
  stop("Classification out of date. Exported but not classified: ", paste(miss, collapse = ", "),
       ". Classified but not exported: ", paste(extra, collapse = ", "), call. = FALSE)
stopifnot(!anyDuplicated(cur$function.), all(cur$category %in% c("A", "B", "C")))

# documentation title of each export (following aliases)
rows <- list()
for (f in list.files("man", "[.]Rd$", full.names = TRUE)) {
  rd <- tools::parse_Rd(f); tg <- vapply(rd, function(x) attr(x, "Rd_tag"), "")
  al <- unlist(lapply(rd[tg == "\\alias"], function(x) as.character(unlist(x))))
  ti <- gsub("\\s+", " ", trimws(paste(unlist(lapply(rd[tg == "\\title"], function(x) as.character(unlist(x)))), collapse = " ")))
  for (a in al) rows[[length(rows) + 1L]] <- data.frame(alias = a, title = ti)
}
ttl <- do.call(rbind, rows); ttl <- ttl[!duplicated(ttl$alias), ]

# source file that defines each export
src <- vapply(cur$function., function(n) {
  for (f in list.files("R", "[.]R$", full.names = TRUE))
    if (any(grepl(paste0("^", gsub(".", "[.]", n, fixed = TRUE), " *<-"), readLines(f, warn = FALSE)))) return(basename(f))
  NA_character_ }, "")

lab <- c(A = "Newly implemented procedure",
         B = "Built on an external method",
         C = "Plotting, data-handling or reporting utility")
out <- data.frame(
  function. = cur$function., category = cur$category, category_label = unname(lab[cur$category]),
  engine_or_source = cur$engine_or_source,
  what_it_does = ttl$title[match(cur$function., ttl$alias)],
  added_analysis_steps = cur$added_analysis_steps,
  added_workflow_and_interface = cur$added_workflow_and_interface,
  note = cur$note, source_file = src, stringsAsFactors = FALSE)
names(out)[1] <- "function"
out <- out[order(out$category, tolower(out$`function`)), ]
utils::write.csv(out, file.path(here, "function_classification.csv"), row.names = FALSE)
message("Wrote ", nrow(out), " rows: ", paste(names(table(out$category)), table(out$category), sep = "=", collapse = ", "))
