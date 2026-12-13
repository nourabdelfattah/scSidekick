#' Curated MSigDB gene-set to biological-theme lookup
#'
#' A hand-checked map from MSigDB gene-set names to a fixed vocabulary of ~26
#' biological themes, used as the default enrichment layer in
#' \code{\link{SummarizePathways}} (before the \code{\link{PathwayTheme}}
#' keyword rules and the \code{\link{MsigdbSetClass}} fallback).
#'
#' Built by \code{data-raw/build_pathway_themes.R} from:
#' \itemize{
#'   \item Hallmark - a 50-set hand map.
#'   \item Reactome - each set rolled up its \code{reactome.db} event
#'     hierarchy to a top-level (or, for the large roots, second-level)
#'     ancestor, crosswalked to the theme vocabulary.
#'   \item GO:BP - the first of a priority-ordered list of anchor GO terms
#'     that is an ancestor (or self) of the set.
#'   \item KEGG / WikiPathways / BioCarta / PID and anything left - the
#'     \code{PathwayTheme()} name-based rules.
#' }
#'
#' @format A data frame with one row per themed gene set and columns:
#' \describe{
#'   \item{pathway}{MSigDB gene-set name (e.g. \code{"REACTOME_NEUTROPHIL_DEGRANULATION"}).}
#'   \item{theme}{Assigned biological theme.}
#'   \item{source}{Which layer assigned it: \code{"hallmark"}, \code{"reactome"},
#'     \code{"go_bp"}, or \code{"keyword"}.}
#'   \item{set_class}{Coarse structural class from \code{\link{MsigdbSetClass}}.}
#' }
#' The \code{msigdbr_version} and \code{built} attributes record provenance.
#'
#' @seealso \code{\link{SummarizePathways}}, \code{\link{PathwayTheme}}
"pathway_themes"
