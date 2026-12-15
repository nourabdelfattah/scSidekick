# =============================================================================
# scSidekick - PrepObject  (prep_object.R)
#
# Exported:
#   PrepObject()   - assign colors + factor levels + analysis defaults
#                    once; all downstream scSidekick functions read from there
#   ShowColors()   - swatch plot of all stored color assignments
#   GetColors()    - retrieve stored color vector for one or all variables
#
# Internal helpers (used by all other scSidekick functions):
#   .nk_colors()   - look up colors for a metadata variable; auto-generates
#                    via Nour_pal if not stored
#   .nk_setting()  - retrieve any scalar setting (group.by, split.by, etc.)
# =============================================================================


# -----------------------------------------------------------------------------
# .nk_colors()
#
# Look up the stored color vector for a metadata variable.
# Falls back to automatic Nour_pal assignment when:
#   * PrepObject has not been run, OR
#   * the variable is not in the stored color map
#
# Palette auto-selection: <= 8 levels -> "all" (warm/compact),  > 8 -> "spectrum"
# -----------------------------------------------------------------------------
.nk_colors <- function(seurat_object, variable_name,
                        palette   = "auto",
                        reverse   = FALSE) {
  if (is.null(variable_name)) return(NULL)

  # -- Check stored color map -------------------------------------------------
  stored <- tryCatch(
    seurat_object@misc$nk_settings$colors[[variable_name]],
    error = function(e) NULL
  )
  if (!is.null(stored) && length(stored) > 0) return(stored)

  # -- Auto-generate from Nour_pal --------------------------------------------
  if (!variable_name %in% colnames(seurat_object@meta.data)) return(NULL)

  col_data <- seurat_object@meta.data[[variable_name]]
  lvls <- if (is.factor(col_data)) levels(col_data) else
    sort(unique(as.character(col_data)))
  n <- length(lvls)

  pal_name <- if (identical(palette, "auto")) {
    if (n <= 8) "all" else "spectrum"
  } else palette

  cols <- scSidekick::Nour_pal(pal_name)(n)
  if (isTRUE(reverse)) cols <- rev(cols)
  stats::setNames(cols, lvls)
}


# Resolve a column argument (`group.by`, `split.by`, `donor.by`) for functions
# that need one: the value passed in, else the default registered with
# PrepObject(), else a clear error. (These functions used to require the
# argument; falling back only affects calls that would previously have failed.)
# Says which column it used.
.nk_require_setting <- function(seurat_object, value, setting, fn, frame = parent.frame()) {
  if (!is.null(value)) return(value)
  g <- tryCatch(.nk_setting(seurat_object, setting), error = function(e) NULL)
  if (is.null(g))
    .nk_stop_missing_setting(setting, frame = frame, seurat_object = seurat_object, fn = fn)
  if (!g %in% colnames(seurat_object@meta.data))
    stop(fn, "(): the ", setting, " registered by PrepObject() ('", g, "') is not a ",
         "column of this object's metadata any more. Pass ", setting, " explicitly, or ",
         "register a new one:\n       ", .nk_obj_label(frame), " <- PrepObject(",
         .nk_obj_label(frame), ", variables = \"<column>\", ", setting, " = \"<column>\")",
         call. = FALSE)
  message("scSidekick: ", fn, "() is using the ", setting,
          " registered by PrepObject(): '", g, "'.")
  g
}
.nk_require_group_by <- function(seurat_object, group.by, fn)
  .nk_require_setting(seurat_object, group.by, "group.by", fn, frame = parent.frame())

# -----------------------------------------------------------------------------
# .nk_setting()
# Retrieve a scalar setting stored by PrepObject (e.g. "group.by", "split.by",
# "object_name", "subset_name").  Returns NULL silently if not found.
# -----------------------------------------------------------------------------
.nk_setting <- function(seurat_object, setting_name) {
  tryCatch(
    seurat_object@misc$nk_settings[[setting_name]],
    error = function(e) NULL
  )
}


# -----------------------------------------------------------------------------
# .nk_autosave()
#
# Returns TRUE (auto-save enabled) unless PrepObject was called with
# AutoSavePlots = FALSE.  Used by every plotting function before walking up
# the stored output_dir: if FALSE the walk-up is suppressed so no files are
# written unless the caller explicitly passes output_dir in the function call.
# -----------------------------------------------------------------------------
.nk_autosave <- function(seurat_object, override = NULL) {
  # A per-call `autosave` argument beats the object's stored setting.
  if (!is.null(override)) {
    if (isTRUE(override) &&
        is.null(tryCatch(.nk_setting(seurat_object, "output_dir"), error = function(e) NULL)))
      warning("autosave = TRUE, but no output folder is registered on this object, so ",
              "nothing is saved. Pass output_dir, or register one once with ",
              "PrepObject(obj, variables = ..., output_dir = \"<folder>\").", call. = FALSE)
    return(isTRUE(override))
  }
  val <- tryCatch(
    seurat_object@misc$nk_settings$autosave_plots,
    error = function(e) NULL
  )
  # Default TRUE when the setting has never been stored
  if (is.null(val)) TRUE else isTRUE(val)
}


# =============================================================================
# PrepObject
# =============================================================================

#' Prepare a Seurat Object for Uniform Downstream Analysis
#'
#' @description
#' Assigns color palettes and factor-level orderings to one or more metadata
#' variables and stores them in \code{seurat_object@misc$nk_settings}.  All
#' downstream scSidekick functions look there first for colors and default
#' parameters; they only fall back to automatic palette generation when a
#' variable is not stored.
#'
#' \strong{Additive by default.} Calling \code{PrepObject} again for a new
#' variable (e.g. after cell-type assignment) does not overwrite existing
#' settings - it only adds or updates the variables you name.  Set
#' \code{force = TRUE} to regenerate a variable that is already stored.
#'
#' \strong{Auto-palette selection:}
#' \itemize{
#'   \item \code{"auto"}: \code{Nour_pal("all")} for variables with \eqn{\leq 8}
#'     levels (warm, distinct), \code{Nour_pal("spectrum")} for \eqn{> 8} levels
#'     (broader color range).
#'   \item Specify per-variable, either \strong{by name}
#'     \code{palettes = c(Cluster = "all", Sample = "spectrum")} or
#'     \strong{by position} (one entry per \code{variables}, same order)
#'     \code{palettes = c("spectrum", "all", "all")}.
#' }
#'
#' @param seurat_object A Seurat object.
#' @param variables Character vector of metadata column names to color and
#'   prepare.  Can be a single name; re-run \code{PrepObject} at any time to
#'   add more.
#' @param palettes Palette name(s).  One of:
#'   \itemize{
#'     \item A \strong{single string} (\code{"auto"}, \code{"all"},
#'       \code{"spectrum"}, \dots) applied to every variable.
#'     \item A \strong{named} character vector keyed by variable
#'       (\code{c(Cluster = "all", Sample = "spectrum")}); names not listed
#'       fall back to \code{"auto"}.
#'     \item An \strong{unnamed} character vector of the same length as
#'       \code{variables}, matched \emph{by position}
#'       (\code{c("spectrum", "all", "all")}).
#'   }
#'   Default \code{"auto"}.
#' @param reverse Logical, named logical vector, or an unnamed logical vector
#'   matched by position to \code{variables}.  \code{TRUE} reverses the palette
#'   for all variables; a named vector reverses selectively
#'   (e.g. \code{c(Cluster = TRUE, Sample = FALSE)}).  Default \code{FALSE}.
#' @param custom_colors Named list of named character vectors that override
#'   automatic palette generation entirely for specific variables.
#'   E.g. \code{list(Sample = c(Control = "#3B4CC0", NRF1_mRNA = "#B40426"))}.
#'   Levels left out of the vector are drawn in gray.
#' @param var_levels Named list of character vectors that set the \emph{factor
#'   level ordering} for each variable, controlling sort order in heatmap
#'   columns, violin plots, and ggplot2 facets.
#'   E.g. \code{list(Sample = c("Control", "NRF1_mRNA"))}.
#'   Levels left out are placed after the listed ones.
#' @param group.by Character.  Store the preferred primary grouping column.
#'   Downstream scSidekick functions use this as the default \code{group.by} when
#'   none is specified in the call.  Pass \code{NA} to explicitly clear a
#'   previously stored value.
#' @param split.by Character.  Store the preferred secondary split column.
#'   Downstream functions use this as the default \code{split.by}.  Pass
#'   \code{NA} to explicitly disable the stored default (even if one exists).
#' @param output_dir Character.  Store the preferred output directory for
#'   saving PDFs and plots.  All downstream scSidekick functions walk up to
#'   this value when their own \code{output_dir} argument is \code{NULL}.
#'   Pass \code{NA} to explicitly clear a stored value.
#' @param object_name Character.  Label used to prefix output file names.
#' @param subset_name Character.  Optional subset label appended to output
#'   file names (e.g. \code{"NoNeurons"}).
#' @param donor.by Character or \code{NULL}.  Metadata column that identifies
#'   the biological replicate / library unit -- the donor, patient, mouse, or
#'   sample from which each cell/spot was obtained.  When set, plotting
#'   functions include the number of unique donors in figure legends
#'   (e.g. "8,691 cells from 36 samples").  Pass \code{NA} to clear a
#'   previously stored value.
#' @param assay_type Character or \code{NULL}.  Sequencing modality.  Controls
#'   the observation-level word used in auto-generated legend and methods text.
#'   Recognized values (same vocabulary as \code{\link{log_analysis_params}}):
#'   \itemize{
#'     \item \code{"scRNAseq"} -- "cells" (default)
#'     \item \code{"snRNAseq"} -- "nuclei"
#'     \item \code{"Visium"}   -- "spots"
#'     \item \code{"VisiumHD"} -- "bins"
#'     \item \code{"Xenium"}   -- "cells"
#'     \item \code{"Spatial"}  -- "spots"
#'     \item \code{"scATACseq"}, \code{"scMultiome"} -- "cells"
#'   }
#'   Pass \code{NULL} to leave unchanged; \code{NA} to clear.
#' @param AutoSavePlots Logical or \code{NULL}.  Controls whether plotting
#'   functions automatically save PDFs to the stored \code{output_dir} when no
#'   \code{output_dir} is passed explicitly in the function call.
#'   \itemize{
#'     \item \code{TRUE} (default when not set): plotting functions walk up and
#'       use the stored \code{output_dir} automatically -- existing behavior.
#'     \item \code{FALSE}: the walk-up is suppressed; functions return the plot
#'       object without saving unless the caller explicitly passes
#'       \code{output_dir = "..."} in the plotting call.
#'   }
#'   Pass \code{NULL} to leave the current setting unchanged.
#' @param embed.legend \code{TRUE}, \code{FALSE}, \code{"auto"} or \code{NULL}. Whether
#'   plotting functions also save each figure's legend INSIDE the PDF (Document
#'   Properties and XMP description), so the text travels with the figure. Default
#'   behavior when nothing is set is \code{TRUE}; \code{"auto"} embeds only for
#'   figures drawn in a simplified way (\code{PlotDimPlots(cull.hidden = )}).
#'   Adds about 6 KB per figure and a fraction of a second (2 s for a 57 MB PDF); the
#'   drawing is never changed. Order of precedence: an \code{embed.legend} argument in
#'   the plotting call (where a function has one), then this setting, then
#'   \code{options(scSidekick.embed.legend = )}, then \code{TRUE}. \code{NULL} leaves
#'   the current setting unchanged.
#' @param force Logical.  If \code{FALSE} (default), variables that already
#'   have stored colors are left unchanged, unless \code{custom_colors} or
#'   \code{var_levels} names them.  If \code{TRUE}, existing colors are
#'   regenerated for every variable listed in \code{variables}.
#'
#' @return The \code{seurat_object} with \code{@misc$nk_settings} updated.
#'   Return the object and re-assign: \code{seurat_object <- PrepObject(...)}.
#'
#' @seealso \code{\link{ShowColors}}, \code{\link{GetColors}}
#'
#' @export
#'
#' @examplesIf requireNamespace("Seurat", quietly = TRUE)
#' pbmc <- SeuratObject::pbmc_small
#' pbmc <- PrepObject(pbmc, variables = c("RNA_snn_res.1", "groups"),
#'                    group.by = "RNA_snn_res.1", split.by = "groups")
#' GetColors(pbmc, "groups")
PrepObject <- function(
    seurat_object,
    variables,
    palettes      = "auto",
    reverse       = FALSE,
    custom_colors = list(),
    var_levels    = list(),
    group.by      = NULL,
    split.by      = NULL,
    donor.by      = NULL,
    assay_type    = NULL,
    output_dir    = NULL,
    object_name   = NULL,
    subset_name   = NULL,
    AutoSavePlots = NULL,
    embed.legend  = NULL,
    force         = FALSE
) {

  # -- 0. Validate -------------------------------------------------------------
  if (!inherits(seurat_object, "Seurat"))
    stop("'seurat_object' must be a Seurat object.")
  if (missing(variables) || length(variables) == 0)
    stop("'variables' must be a non-empty character vector of metadata column names.")

  # Check all variables exist in metadata
  .nk_check_columns(stats::setNames(variables, rep("variables", length(variables))),
                    seurat_object, frame = environment())

  # -- 1. Initialize nk_settings if absent ------------------------------------
  if (is.null(seurat_object@misc$nk_settings))
    seurat_object@misc$nk_settings <- list(colors = list(), levels = list())
  if (is.null(seurat_object@misc$nk_settings$colors))
    seurat_object@misc$nk_settings$colors <- list()
  if (is.null(seurat_object@misc$nk_settings$levels))
    seurat_object@misc$nk_settings$levels <- list()

  # -- 2. Resolve palette + reverse per variable -------------------------------
  # Per-variable lookup priority:
  #   1. NAMED vector/list  -> look up by variable name
  #   2. POSITIONAL vector  -> length == length(variables): map by position
  #      (so palettes = c("spectrum","all","all") follows `variables` order)
  #   3. SINGLE value       -> applied to every variable
  #   4. otherwise          -> "auto"
  .pal_for <- function(var) {
    if (is.character(palettes) && !is.null(names(palettes)))
      palettes[[var]] %||% "auto"
    else if (length(palettes) == length(variables))
      palettes[[match(var, variables)]]
    else if (length(palettes) == 1)
      palettes
    else "auto"
  }
  .rev_for <- function(var) {
    if (is.logical(reverse) && length(reverse) == 1) return(isTRUE(reverse))
    if (!is.null(names(reverse)) && var %in% names(reverse))
      return(isTRUE(reverse[[var]]))
    if (length(reverse) == length(variables))
      return(isTRUE(reverse[[match(var, variables)]]))
    FALSE
  }
  # Simple null-coalescing helper (internal only)
  # -- 3. Assign colors per variable ------------------------------------------
  for (var in variables) {
    col_data <- seurat_object@meta.data[[var]]

    # Factor levels: use var_levels if supplied, else existing factor or sorted unique
    # (computed BEFORE the skip check so we can detect new levels)
    if (!is.null(var_levels[[var]])) {
      # listed levels first; any level left out keeps its cells and goes last
      present <- if (is.factor(col_data)) levels(col_data) else sort(unique(as.character(col_data)))
      lvls <- c(var_levels[[var]], setdiff(present, var_levels[[var]]))
    } else if (is.factor(col_data)) {
      lvls <- levels(col_data)
    } else {
      lvls <- sort(unique(as.character(col_data)))
    }
    n <- length(lvls)

    stored_cols    <- seurat_object@misc$nk_settings$colors[[var]]
    already_stored <- !is.null(stored_cols) && length(stored_cols) > 0
    new_lvls       <- setdiff(lvls, names(stored_cols))

    unchanged <- already_stored && length(new_lvls) == 0 && !isTRUE(force)
    if (unchanged && is.null(custom_colors[[var]]) && is.null(var_levels[[var]])) {
      message("  ", var, ": already stored (use force = TRUE to regenerate). Skipping.")
      next
    }
    if (already_stored && length(new_lvls) > 0) {
      message("  ", var, ": new level(s) detected - regenerating colors: ",
              paste(new_lvls, collapse = ", "))
    }

    # Custom colors take priority
    if (!is.null(custom_colors[[var]])) {
      cols <- custom_colors[[var]]
      # Ensure all levels are covered; fill missing with gray
      missing_lvls <- setdiff(lvls, names(cols))
      if (length(missing_lvls) > 0) {
        grays <- grDevices::gray(seq(0.4, 0.8, length.out = length(missing_lvls)))
        cols  <- c(cols, stats::setNames(grays, missing_lvls))
      }
      cols <- cols[lvls]  # ensure correct order
    } else if (unchanged) {
      cols <- stored_cols[lvls]  # new order, same colors
    } else {
      # Automatic palette
      pal_name <- .pal_for(var)
      if (identical(pal_name, "auto")) pal_name <- if (n <= 8) "all" else "spectrum"
      rev_pal  <- .rev_for(var)
      cols     <- scSidekick::Nour_pal(pal_name)(n)
      if (rev_pal) cols <- rev(cols)
      cols     <- stats::setNames(cols, lvls)
    }

    seurat_object@misc$nk_settings$colors[[var]] <- cols

    # Set factor levels on the metadata column
    seurat_object@meta.data[[var]] <- factor(
      as.character(seurat_object@meta.data[[var]]),
      levels = lvls
    )
    # Propagate to nk_settings$levels for reference
    seurat_object@misc$nk_settings$levels[[var]] <- lvls

    message("  ", var, ": ", n, " levels - ",
            if (!is.null(custom_colors[[var]])) "custom colors"
            else if (unchanged) "stored colors, new order"
            else paste0("Nour_pal('",
                        if (identical(.pal_for(var), "auto"))
                          if (n <= 8) "all" else "spectrum"
                        else .pal_for(var),
                        "')", if (.rev_for(var)) " (reversed)" else ""))
  }

  # -- 4. Store scalar analysis defaults (only update when explicitly supplied) -
  # NA = explicitly clear; NULL = do not touch
  if (!is.null(group.by))
    seurat_object@misc$nk_settings$group.by <-
      if (isTRUE(is.na(group.by))) NULL else as.character(group.by)

  if (!is.null(split.by))
    seurat_object@misc$nk_settings$split.by <-
      if (isTRUE(is.na(split.by))) NULL else as.character(split.by)

  if (!is.null(donor.by)) {
    if (isTRUE(is.na(donor.by))) {
      seurat_object@misc$nk_settings$donor.by <- NULL
    } else {
      don_col <- as.character(donor.by)
      if (!don_col %in% colnames(seurat_object@meta.data))
        warning("donor.by column '", don_col, "' not found in metadata; ",
                "it will be stored but donor counts may not resolve correctly.")
      seurat_object@misc$nk_settings$donor.by <- don_col
    }
  }

  if (!is.null(assay_type))
    seurat_object@misc$nk_settings$assay_type <-
      if (isTRUE(is.na(assay_type))) NULL else as.character(assay_type)

  if (!is.null(output_dir))
    seurat_object@misc$nk_settings$output_dir <-
      if (isTRUE(is.na(output_dir))) NULL else as.character(output_dir)

  if (!is.null(object_name))
    seurat_object@misc$nk_settings$object_name <- as.character(object_name)

  if (!is.null(subset_name))
    seurat_object@misc$nk_settings$subset_name <- as.character(subset_name)

  if (!is.null(AutoSavePlots))
    seurat_object@misc$nk_settings$autosave_plots <- isTRUE(AutoSavePlots)

  if (!is.null(embed.legend)) {
    if (!(isTRUE(embed.legend) || isFALSE(embed.legend) || identical(embed.legend, "auto")))
      stop("`embed.legend` must be TRUE, FALSE, \"auto\" or NULL.", call. = FALSE)
    seurat_object@misc$nk_settings$embed_legend <- embed.legend
  }

  # -- 5. Summary ---------------------------------------------------------------
  cfg <- seurat_object@misc$nk_settings
  message("\nPrepObject complete.")
  message("  Variables with stored colors: ",
          paste(names(cfg$colors), collapse = ", "))
  if (!is.null(cfg$group.by))
    message("  Default group.by:  ", cfg$group.by)
  if (!is.null(cfg$split.by))
    message("  Default split.by:  ", cfg$split.by)
  if (!is.null(cfg$donor.by))
    message("  donor.by:  ", cfg$donor.by)
  if (!is.null(cfg$assay_type))
    message("  assay_type: ", cfg$assay_type)
  if (!is.null(cfg$output_dir))
    message("  Default output_dir: ", cfg$output_dir)
  if (!is.null(cfg$object_name))
    message("  object_name: ", cfg$object_name)
  if (!is.null(cfg$subset_name) && nchar(cfg$subset_name) > 0)
    message("  subset_name: ", cfg$subset_name)
  if (!is.null(cfg$autosave_plots))
    message("  AutoSavePlots: ", cfg$autosave_plots)
  if (!is.null(cfg$embed_legend))
    message("  embed.legend: ", cfg$embed_legend)

  invisible(seurat_object)
}


# =============================================================================
# ShowColors
# =============================================================================

#' Display All Stored Color Assignments
#'
#' @description
#' Plots a swatch grid of every variable stored by \code{\link{PrepObject}}.
#' One column per variable, listing each level next to its color.
#' Useful for verifying color assignments before running analyses.
#'
#' @param seurat_object A Seurat object (must have run \code{PrepObject} first).
#'
#' @return A \code{ggplot2} object (invisibly). The plot is printed to the
#'   active device.
#'
#' @export
#'
#' @examplesIf requireNamespace("Seurat", quietly = TRUE)
#' pbmc <- PrepObject(SeuratObject::pbmc_small, variables = c("groups", "letter.idents"))
#' ShowColors(pbmc)
ShowColors <- function(seurat_object) {
  cfg <- tryCatch(seurat_object@misc$nk_settings$colors, error = function(e) NULL)
  if (is.null(cfg) || length(cfg) == 0) {
    message("No colors stored. Run PrepObject() first.")
    return(invisible(NULL))
  }

  # Build a long data frame: variable | level | hex_color | level_index
  rows <- lapply(names(cfg), function(var) {
    cols <- cfg[[var]]
    data.frame(
      variable    = var,
      level       = names(cols),
      color       = unname(cols),
      level_index = seq_along(cols),
      stringsAsFactors = FALSE
    )
  })
  df <- do.call(rbind, rows)
  df$variable <- factor(df$variable, levels = names(cfg))  # left to right

  # One column per variable, so level names do not run into each other
  text_size <- if (max(df$level_index) > 40) 2.2 else 2.8

  p <- ggplot2::ggplot(df, ggplot2::aes(x = 0, y = level_index)) +
    ggplot2::geom_point(ggplot2::aes(color = color), shape = 15,
                        size = text_size + 0.8) +
    ggplot2::geom_text(ggplot2::aes(x = 0.09, label = level),
                       hjust = 0, size = text_size, color = "black") +
    ggplot2::scale_color_identity() +
    ggplot2::scale_x_continuous(limits = c(-0.05, 1), expand = c(0, 0)) +
    ggplot2::scale_y_reverse(expand = ggplot2::expansion(add = 0.7)) +
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::facet_wrap(~ variable, ncol = min(length(cfg), 5L)) +
    ggplot2::labs(title = "scSidekick stored color assignments") +
    ggplot2::theme_void(base_size = 10) +
    ggplot2::theme(
      strip.text  = ggplot2::element_text(face = "bold", color = "black",
                                          size = 9, hjust = 0,
                                          margin = ggplot2::margin(b = 4)),
      plot.title  = ggplot2::element_text(face = "bold", hjust = 0.5, size = 10,
                                          margin = ggplot2::margin(b = 8)),
      plot.margin = ggplot2::unit(c(0.3, 0.5, 0.3, 0.5), "cm")
    )

  print(p)
  invisible(p)
}


# =============================================================================
# GetColors
# =============================================================================

#' Retrieve Stored Color Vectors from a Prepared Seurat Object
#'
#' @description
#' Returns the named color vector for one metadata variable, or the complete
#' color list if no variable is specified.
#'
#' @param seurat_object A Seurat object.
#' @param variable Character.  Name of the metadata variable to retrieve.
#'   \code{NULL} (default) returns the full list for all stored variables.
#'
#' @return A named character vector (one variable) or a named list (all
#'   variables), or \code{NULL} if nothing is stored.
#'
#' @export
#'
#' @examplesIf requireNamespace("Seurat", quietly = TRUE)
#' pbmc <- PrepObject(SeuratObject::pbmc_small, variables = "groups")
#' GetColors(pbmc)
#' GetColors(pbmc, "groups")
GetColors <- function(seurat_object, variable = NULL) {
  cfg <- tryCatch(seurat_object@misc$nk_settings$colors, error = function(e) NULL)
  if (is.null(cfg)) {
    message("No colors stored. Run PrepObject() first.")
    return(invisible(NULL))
  }
  if (is.null(variable)) cfg else cfg[[variable]]
}
