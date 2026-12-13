# =============================================================================
# Optional packages that are not on CRAN or Bioconductor
#
# CellChat, copykat and rcellmarker are distributed only on GitHub. They are
# not listed in DESCRIPTION, so installing scSidekick never depends on GitHub.
# A function that needs one of them checks for it first and, when it is
# missing, stops with the exact command that installs it. Their functions are
# looked up by name when called.
# =============================================================================

.nk_ext_install <- c(
  CellChat    = 'remotes::install_github("jinworks/CellChat")',
  copykat     = 'remotes::install_github("navinlabcode/copykat")',
  rcellmarker = 'remotes::install_github("guokai8/rcellmarker")'
)

# TRUE when the package is installed (checked without loading it).
.nk_has_ext <- function(pkg) nzchar(system.file(package = pkg))

# Stop with install instructions when the package is missing.
.nk_need_ext <- function(pkg, used.by, note = NULL) {
  if (!.nk_has_ext(pkg))
    stop(used.by, " needs the '", pkg, "' package, which is installed from ",
         "GitHub (it is not on CRAN or Bioconductor). Install it with:\n  ",
         if (!nzchar(system.file(package = "remotes")))
           'install.packages("remotes"); ',
         .nk_ext_install[[pkg]],
         if (!is.null(note)) paste0("\n", note),
         call. = FALSE)
  invisible(TRUE)
}

# An exported function or dataset of the package, looked up by name.
.nk_ext <- function(pkg, name) getExportedValue(pkg, name)
