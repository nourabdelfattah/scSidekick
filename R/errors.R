# =============================================================================
# errors.R
# Shared, actionable error messages. A good error says what is wrong, shows the
# exact line to type (using the user's own object name), and lists the options
# that are actually available.
# =============================================================================

# The name the caller used for its first argument ("srt", "Microglia", ...), so
# an example in an error message can be copied and pasted. `frame` is the
# environment of the user-facing function; falls back to "obj".
.nk_obj_label <- function(frame) {
  tryCatch({
    n <- which(vapply(sys.frames(), identical, logical(1), frame))
    if (!length(n)) return("obj")
    arg <- names(formals(sys.function(n[1])))[1]
    e <- eval(substitute(substitute(A), list(A = as.name(arg))), frame)
    if (is.symbol(e)) as.character(e) else "obj"
  }, error = function(e) "obj")
}

# Name of the user-facing function (for the message), from its frame.
.nk_fn_label <- function(frame, default = "this function") {
  tryCatch({
    n <- which(vapply(sys.frames(), identical, logical(1), frame))
    cl <- sys.call(n[1])
    nm <- as.character(cl[[1]])
    nm <- nm[length(nm)]
    if (nzchar(nm)) nm else default
  }, error = function(e) default)
}

# `setting` was neither passed nor registered by PrepObject(). Says how to fix
# it either way. `reason` overrides the first sentence (e.g. autosave is off).
.nk_stop_missing_setting <- function(setting, frame = parent.frame(2), seurat_object = NULL,
                                     reason = NULL, fn = NULL) {
  fn  <- fn %||% .nk_fn_label(frame); obj <- .nk_obj_label(frame)
  placeholder <- switch(setting, output_dir = "<folder>", "<column>")
  var_col <- if (setting == "output_dir") "<a metadata column to color by>" else "<column>"
  cols <- if (!is.null(seurat_object) && setting != "output_dir")
    .nk_usable_columns(seurat_object) else character(0)
  msg <- c(
    if (!is.null(reason)) reason else
      paste0(fn, "(): no `", setting, "` was given and none is registered on `", obj, "`."),
    "",
    "Fix it one of two ways:",
    "  1. Pass it in this call:",
    paste0("       ", fn, "(", obj, ", ", setting, " = \"", placeholder, "\")"),
    "  2. Register it once, so every function detects it automatically:",
    paste0("       ", obj, " <- PrepObject(", obj, ", variables = \"", var_col, "\", ",
           setting, " = \"", placeholder, "\")"),
    if (length(cols)) c("", paste0("Metadata columns you could use: ", paste(cols, collapse = ", "),
                                   if (length(cols) >= 12L) ", ..." else ""))
  )
  stop(paste(msg, collapse = "\n"), call. = FALSE)
}

# The metadata of a Seurat object or a data frame.
.nk_meta_of <- function(x) {
  if (is.data.frame(x)) return(x)
  tryCatch(x@meta.data, error = function(e) NULL)
}

# A short list of metadata columns that make sense as groupings.
.nk_usable_columns <- function(seurat_object, max_n = 12L) {
  md <- .nk_meta_of(seurat_object)
  if (is.null(md)) return(character(0))
  ok <- vapply(md, function(v) (is.factor(v) || is.character(v)) &&
                 length(unique(v)) <= max(50L, 0.05 * length(v)), logical(1))
  utils::head(colnames(md)[ok], max_n)
}

# One or more metadata columns were named but do not exist. Names each one with
# the closest existing columns ("did you mean"). `col` and `arg` are parallel
# vectors (the missing names and the argument each came from). `seurat_object`
# may be a Seurat object or a data frame.
.nk_stop_no_column <- function(col, arg, seurat_object, frame = parent.frame()) {
  md   <- .nk_meta_of(seurat_object)
  cols <- if (is.null(md)) character(0) else colnames(md)
  arg  <- rep_len(arg, length(col))
  fn   <- .nk_fn_label(frame, "")
  one <- function(cl, a) {
    close <- character(0)
    if (length(cols)) {
      d <- utils::adist(tolower(cl), tolower(cols))[1, ]
      ord <- order(d)[seq_len(min(3L, length(cols)))]
      close <- cols[ord][d[ord] <= max(3, nchar(cl) %/% 2)]
    }
    paste0("  - '", cl, "'", if (nzchar(a)) paste0(" (", a, ")") else "", " is not a column of the metadata.",
           if (length(close)) paste0(" Did you mean: ", paste0("'", close, "'", collapse = ", "), "?") else "")
  }
  usable <- .nk_usable_columns(seurat_object)
  msg <- c(
    paste0(if (nzchar(fn)) paste0(fn, "(): ") else "",
           if (length(col) == 1L) "a metadata column was not found." else "some metadata columns were not found."),
    mapply(one, col, arg, USE.NAMES = FALSE),
    if (length(usable)) paste0("Columns you could use: ", paste(usable, collapse = ", "),
                               if (length(usable) >= 12L) ", ..." else "",
                               if (!is.data.frame(seurat_object))
                                 paste0(" (all of them: colnames(", .nk_obj_label(frame), "@meta.data))") else "")
  )
  stop(paste(msg, collapse = "\n"), call. = FALSE)
}

# Check that every named column exists in the metadata of `x` (a Seurat object
# or a data frame); NULLs are ignored. Names of `cols` label the argument, e.g.
# .nk_check_columns(c(group.by = group.by, split.by = split.by), seurat_object).
.nk_check_columns <- function(cols, x, frame = parent.frame()) {
  cols <- unlist(cols, use.names = TRUE)
  if (!length(cols)) return(invisible(TRUE))
  md <- .nk_meta_of(x)
  if (is.null(md)) return(invisible(TRUE))
  bad <- !cols %in% colnames(md)
  if (!any(bad)) return(invisible(TRUE))
  nm <- names(cols); if (is.null(nm)) nm <- rep("", length(cols))
  .nk_stop_no_column(unname(cols[bad]), nm[bad], x, frame)
}
