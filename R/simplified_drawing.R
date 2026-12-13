# =============================================================================
# simplified_drawing.R
#
# Disclosure for figures drawn in a simplified way to keep the file small:
#   * hidden-cell removal (cull.hidden): cells completely hidden under other
#     cells are not drawn;
#   * vector_merge: each group is drawn as one merged shape.
# Both are opt-in, and both are stated on the figure (a footnote placed outside
# the plot area so it can be cropped), in the .legend file (always), and in the
# PDF metadata. See pdf_embed.R.
# =============================================================================

# Build the disclosure for one figure. `cull_stats` is NULL, or a list with
# `drawn` and `total` (named numeric vectors, one entry per group); `merged` is TRUE when vector_merge was used.
# Returns NULL when nothing was simplified.
.nk_simplification <- function(cull_stats = NULL, merged = FALSE, unit = "cells", draw = NULL) {
  culled <- !is.null(cull_stats) && sum(cull_stats$total) > 0
  merged <- isTRUE(merged)
  if (!culled && !merged) return(NULL)
  fmt <- function(x) format(x, big.mark = ",", trim = TRUE, scientific = FALSE)

  low <- character(0)
  if (culled) {
    drawn <- sum(cull_stats$drawn); total <- sum(cull_stats$total)
    keep_frac <- cull_stats$drawn / pmax(cull_stats$total, 1)
    per_group <- paste0(names(cull_stats$total), " ", fmt(cull_stats$drawn), "/", fmt(cull_stats$total),
                        " (", round(100 * keep_frac), "%)")[cull_stats$total > 0]
    # a group is flagged when its drawn share is far below that of the typical
    # group (the median across groups), i.e. it is mostly hidden under others
    present <- cull_stats$total > 0
    low <- names(keep_frac)[present & keep_frac < 0.5 * stats::median(keep_frac[present])]

    n_drawn <- paste0(fmt(drawn), " of ", fmt(total), " ", unit, " (", round(100 * drawn / total), "%) are drawn")
    grid_txt <- "a grid finer than the dots"
    counts <- paste0(
      "Drawn/total per group: ", paste(per_group, collapse = "; "), ". ",
      if (length(low)) paste0(
        "Groups with a much lower share drawn than the typical group (mostly hidden under other groups ",
        "in this plot): ", paste(low, collapse = ", "), ". ") else "")
    short_counts <- "counts per group are in the legend file"
  }
  paint <- if (is.null(draw)) "in legend order (later groups on top)" else
    paste0("in a set order (", draw$text, ")")
  paint_short <- if (is.null(draw)) "in legend order" else "in a set order (see the legend file)"
  overlap <- paste0("where groups overlap the later group hides the earlier one instead of the ", unit,
                    " being interleaved, so groups can appear more separated than the data are")

  # One note per case: with both options on, each statement has to hold for the
  # combination, so the two single-option notes are never pasted together.
  if (culled && merged) {
    legend <- paste0(
      "NOTE ON DRAWING (hidden-cell removal and merged groups): to reduce file size, ", unit,
      " completely hidden under other ", unit, " were not drawn, and the drawn ", unit,
      " of each group form one merged vector shape. ", n_drawn,
      "; the file does NOT contain the others, which are all in the object. Groups are painted ", paint,
      ". W", substring(overlap, 2), ". Hidden ", unit, " were identified in that same painting order, on ", grid_txt, ". ",
      counts)
    footnote <- paste0(
      "Simplified drawing: ", fmt(drawn), " of ", fmt(total), " ", unit, " drawn (completely hidden ", unit,
      " omitted; ", short_counts, "). Each group is one merged shape painted ", paint_short,
      ", so later groups hide earlier ones and groups can look more separated than the data are.")
  } else if (culled) {
    legend <- paste0(
      "NOTE ON DRAWING (hidden-cell removal): to reduce file size, ", unit,
      " that were completely hidden under other ", unit, " were not drawn, so ", n_drawn, ". ",
      "At the resolution used (", grid_txt, ") the picture is what the full plot shows, and ", unit,
      if (is.null(draw)) paste0(" were drawn in a fixed random order so which group is visible where groups overlap is ",
        "not set by plotting order. ")
      else paste0(" were drawn in a set order (", draw$text, "), so where groups overlap the later group is ",
        "the one that is visible. "),
      "The file does NOT contain the omitted ", unit, "; all of them are in the object. ", counts)
    footnote <- paste0(
      "Simplified drawing: ", fmt(drawn), " of ", fmt(total), " ", unit, " drawn; ", unit,
      " completely hidden under other ", unit, " are omitted (", short_counts, ").")
  } else {
    legend <- paste0(
      "NOTE ON DRAWING (merged groups): to reduce file size, the ", unit, " of each group are drawn ",
      "as one merged vector shape rather than individually. Groups are painted ", paint, ". W", substring(overlap, 2),
      ". All ", unit, " are present in the file. ")
    footnote <- paste0(
      "Simplified drawing: each group is drawn as one merged shape ", paint_short,
      "; later groups hide earlier ones where they overlap, so groups can look more separated than the data are.")
  }
  list(
    legend   = legend,
    footnote = footnote,
    subject  = footnote,
    keywords = paste(c("scSidekick", "simplified drawing",
                       if (culled) "cull.hidden", if (merged) "vector_merge"), collapse = "; "),
    low_groups = low
  )
}

# Place `text` as a small footnote below everything (outside the plot area, so
# it can be cropped). Returns the new plot and the extra height (inches) needed.
.nk_add_footnote <- function(plot, text, pdf_w) {
  lines <- strwrap(text, width = max(40L, floor(pdf_w * 20)))
  extra_h <- 0.1 + 0.12 * length(lines)
  note <- patchwork::wrap_elements(full = grid::textGrob(
    paste(lines, collapse = "\n"), x = grid::unit(0.01, "npc"), y = grid::unit(0.5, "npc"),
    hjust = 0, gp = grid::gpar(fontsize = 6, col = "grey35", lineheight = 1)))
  list(
    plot = patchwork::wrap_plots(list(plot, note), ncol = 1,
                                 heights = grid::unit.c(grid::unit(1, "null"), grid::unit(extra_h, "in"))),
    extra_h = extra_h)
}

# Should the legend/disclosure be written into the PDF? `embed` is "auto"
# (only when the drawing was simplified), TRUE (always) or FALSE (never). NULL
# means "not given": the object's registered setting, then
# options(scSidekick.embed.legend), then TRUE.
.nk_embed_wanted <- function(embed, simplified, seurat_object = NULL) {
  if (is.null(embed)) embed <- .nk_embed_setting(seurat_object)
  if (isTRUE(embed)) return(TRUE)
  if (isFALSE(embed)) return(FALSE)
  if (identical(embed, "auto")) return(isTRUE(simplified))
  stop("`embed.legend` must be TRUE, FALSE or \"auto\".", call. = FALSE)
}

# The effective default for embedding: the object's registered value, else the
# session option, else TRUE (embed).
.nk_embed_setting <- function(seurat_object = NULL) {
  reg <- tryCatch(seurat_object@misc$nk_settings$embed_legend, error = function(e) NULL)
  if (!is.null(reg)) return(reg)
  opt <- getOption("scSidekick.embed.legend")
  if (!is.null(opt)) return(opt)
  TRUE
}

# The Seurat object and `embed.legend` argument of the user-facing function that
# is currently running, found from the call stack (the sidecar writer is called
# deep inside, without them).
.nk_calling_context <- function() {
  obj <- NULL; emb <- NULL; fn <- NULL
  ns  <- tryCatch(asNamespace("scSidekick"), error = function(e) NULL)
  for (i in seq_len(sys.nframe())) {
    f <- tryCatch(sys.function(i), error = function(e) NULL)
    if (!is.function(f)) next
    fr <- sys.frame(i)
    if (is.null(fn) && !is.null(ns) && identical(environment(f), ns)) {
      nm <- tryCatch(as.character(sys.call(i)[[1]]), error = function(e) "")
      nm <- nm[length(nm)]
      if (length(nm) && nzchar(nm) && !startsWith(nm, ".")) fn <- nm
    }
    fm <- names(formals(f))
    if (is.null(obj) && length(fm)) {
      v <- tryCatch(get0(fm[1], envir = fr, inherits = FALSE), error = function(e) NULL)
      if (inherits(v, "Seurat")) obj <- v
    }
    if (is.null(emb) && "embed.legend" %in% fm) {
      v <- tryCatch(get0("embed.legend", envir = fr, inherits = FALSE), error = function(e) NULL)
      if (!is.null(v)) emb <- v
    }
  }
  list(object = obj, embed = emb, fn = fn)
}

# Embed `legend` in the saved PDF as the default behavior of every plotting
# function. Quiet by design: it never warns or errors (a file it cannot process
# stays exactly as it was; the .legend file always has the text), and says so
# once per session.
.nk_embed_hook <- function(path, legend) {
  ctx <- .nk_calling_context()
  want <- .nk_embed_wanted(ctx$embed %||% NULL, simplified = FALSE, seurat_object = ctx$object)
  if (!isTRUE(want)) return(invisible(FALSE))
  if (nchar(legend) > 50000L) legend <- paste0(substr(legend, 1, 49980L), " [truncated]")
  ver <- tryCatch(as.character(utils::packageVersion("scSidekick")), error = function(e) "")
  ok <- .nk_pdf_embed(path, subject = substr(legend, 1, 200), keywords = "scSidekick",
                      creator = trimws(paste("scSidekick", ver, ctx$fn %||% "")), legend = legend)
  if (isTRUE(ok) && !isTRUE(.nk_embed_state$told)) {
    .nk_embed_state$told <- TRUE
    message("scSidekick: each figure's legend is also saved inside the PDF (Document Properties). ",
            "Turn off with options(scSidekick.embed.legend = FALSE) or ",
            "PrepObject(obj, ..., embed.legend = FALSE).")
  }
  invisible(ok)
}
.nk_embed_state <- new.env(parent = emptyenv())

# For a function that embeds itself (PlotDimPlots, which adds a disclosure): embed
# when wanted. A simplified figure, or an explicit `embed`, is reported every time;
# the plain default is quiet (once-per-session notice only).
.nk_embed_after_save <- function(path, legend, simp, embed, seurat_object = NULL,
                                 fn = "PlotDimPlots") {
  if (!.nk_embed_wanted(embed, !is.null(simp), seurat_object)) return(invisible(FALSE))
  loud <- !is.null(simp) || !is.null(embed)
  ok <- .nk_embed_in_pdf(path, legend, simp, fn, quiet = !loud)
  if (!loud && isTRUE(ok) && !isTRUE(.nk_embed_state$told)) {
    .nk_embed_state$told <- TRUE
    message("scSidekick: each figure's legend is also saved inside the PDF (Document Properties). ",
            "Turn off with options(scSidekick.embed.legend = FALSE) or ",
            "PrepObject(obj, ..., embed.legend = FALSE).")
  }
  invisible(ok)
}

# Write the legend (and, when the drawing was simplified, the disclosure) into
# the saved PDF and say what happened. Never errors: a failure leaves the file
# unchanged and is reported (`quiet = TRUE`: not reported).
.nk_embed_in_pdf <- function(path, legend, simp, fn = "PlotDimPlots", quiet = FALSE) {
  ver <- tryCatch(as.character(utils::packageVersion("scSidekick")), error = function(e) "")
  ok <- .nk_pdf_embed(
    path,
    subject  = if (!is.null(simp)) simp$subject else substr(legend, 1, 200),
    keywords = if (!is.null(simp)) simp$keywords else "scSidekick",
    creator  = paste("scSidekick", ver, fn),
    legend   = legend)
  if (quiet) return(invisible(ok))
  if (ok) message("scSidekick: the figure legend",
                  if (!is.null(simp)) " and the drawing disclosure" else "",
                  " are embedded in the PDF metadata (Document Properties / pdftools::pdf_info).")
  else warning("scSidekick: could not embed the legend in the PDF metadata; the figure was ",
               "saved unchanged and the .legend file has the same text.", call. = FALSE)
  invisible(ok)
}


# ---------------------------------------------------------------------------
# Drawing order. By default cells are drawn in a fixed random order (so no group
# is systematically on top) and merged groups in legend order. `draw.order` sets
# it explicitly:
#   NULL      the defaults above
#   "size"    largest group first, smallest last (on top), so small groups are
#             never buried under big ones
#   "levels"  legend order (the factor levels of group.by); later = on top
#   a vector  those groups are drawn last, in that order (the first is lowest of
#             them, the last is on top); the other groups are drawn before them
# Returns NULL, or list(levels = bottom-to-top order of all groups, listed =
# groups placed by the user, text = description for the figure legend).
# ---------------------------------------------------------------------------
.nk_draw_order <- function(grp_lvls, sizes, draw.order = NULL) {
  if (is.null(draw.order)) return(NULL)
  if (length(draw.order) == 1L && identical(draw.order, "size")) {
    sz <- as.numeric(sizes[grp_lvls]); sz[is.na(sz)] <- 0
    lv <- grp_lvls[order(-sz, seq_along(grp_lvls))]
    return(list(levels = lv, listed = lv,
                text = "largest group first, smallest group last, so smaller groups are on top"))
  }
  if (length(draw.order) == 1L && identical(draw.order, "levels"))
    return(list(levels = grp_lvls, listed = grp_lvls,
                text = "in legend order, later groups on top"))
  draw.order <- as.character(draw.order)
  bad <- setdiff(draw.order, grp_lvls)
  if (length(bad))
    stop("draw.order: ", paste0("'", bad, "'", collapse = ", "), " ",
         if (length(bad) == 1L) "is" else "are", " not a level of the grouping variable. ",
         "Levels: ", paste(utils::head(grp_lvls, 12), collapse = ", "),
         if (length(grp_lvls) > 12) ", ..." else "", ". ",
         "Use \"size\", \"levels\", or a vector of levels to draw last (on top).", call. = FALSE)
  draw.order <- unique(draw.order)
  list(levels = c(setdiff(grp_lvls, draw.order), draw.order), listed = draw.order,
       text = paste0("groups drawn last, with the last on top: ", paste(draw.order, collapse = ", "),
                     "; all other groups are drawn before them"))
}
