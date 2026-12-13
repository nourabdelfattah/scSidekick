# =============================================================================
# vector_merge.R
#
# An opt-in alternative point layer for UMAPs with a very large number of
# cells. Ordinary geom_point() draws one grid symbol per cell; at a few
# hundred thousand cells the saved PDF can run into the tens of megabytes,
# because every cell needs its own small set of drawing commands in the PDF
# content stream. Rasterizing fixes the size but pixelates on zoom.
#
# GeomPointMerged keeps everything vector: cells are grouped by their final
# (resolved) color, and each color group is drawn as ONE compound path - a
# union of small polygons, one per cell, filled in a single operation -
# instead of one shape per cell. This cuts a 200k-cell, alpha-blended PDF to
# roughly half its usual size (more with fewer polygon sides) with no loss of
# zoom quality, since it is still pure vector geometry.
#
# Trade-off (the one thing this does NOT preserve): ordinary geom_point()
# draws cells in their data row order, so in a densely overlapping region the
# alpha-blended colors interleave. Grouping by color draws one color's cells
# as a single block, so in that same dense region whichever color is drawn
# last visually dominates instead of blending evenly. For a typical UMAP,
# where clusters are mostly separated and overlap is confined to cluster
# borders, this is rarely visible - but it is a real difference, which is why
# this is opt-in (vector_merge = "auto"/TRUE), never the default.
# =============================================================================

# ggproto Geom: inherits GeomPoint's aesthetics, defaults, and legend key
# (draw_key_point), and only replaces how the panel itself is drawn.
.nk_GeomPointMerged <- ggplot2::ggproto("GeomPointMerged", ggplot2::GeomPoint,
  draw_panel = function(data, panel_params, coord, na.rm = FALSE, vertices = 8) {
    data <- ggplot2::remove_missing(data, na.rm = na.rm,
              c("x", "y", "size", "shape"), name = "geom_point_merged")
    if (nrow(data) == 0) return(grid::nullGrob())
    coords <- coord$transform(data, panel_params)

    # Group by the resolved fill color + alpha (rounded, so near-identical
    # continuous alphas still merge into one path instead of one each).
    a <- coords$alpha; a[is.na(a)] <- 1
    key <- paste(coords$colour, round(a, 3))

    ang   <- seq(0, 2 * pi, length.out = vertices + 1)[-(vertices + 1)]
    cos_a <- cos(ang); sin_a <- sin(ang)

    # Draw groups in the order of the group aesthetic (the legend order), so the
    # painting order is deterministic and can be stated: later groups sit on top.
    ord <- order(coords$group)
    path_grobs <- lapply(split(seq_len(nrow(coords)), factor(key, levels = unique(key[ord]))), function(idx) {
      sub    <- coords[idx, , drop = FALSE]
      n      <- nrow(sub)
      stroke <- sub$stroke; stroke[is.na(stroke)] <- 0
      # Radius in points - the same unit pointsGrob()'s `fontsize` uses for an
      # ordinary geom_point(), so merged and un-merged dots render the same size.
      r_pt <- (sub$size * ggplot2::.pt + stroke * ggplot2::.stroke / 2) / 2
      vx <- grid::unit(rep(sub$x, each = vertices), "npc") +
            grid::unit(rep(r_pt, each = vertices) * rep(cos_a, n), "points")
      vy <- grid::unit(rep(sub$y, each = vertices), "npc") +
            grid::unit(rep(r_pt, each = vertices) * rep(sin_a, n), "points")
      grid::pathGrob(vx, vy, id = rep(seq_len(n), each = vertices), rule = "winding",
                     gp = grid::gpar(fill = sub$colour[1], col = NA, alpha = a[idx][1]))
    })
    do.call(grid::grobTree, c(path_grobs, list(name = "geom_point_merged")))
  }
)

# Drop-in replacement for ggplot2::geom_point(): same aesthetics/arguments,
# plus `vertices` (polygon sides per cell - fewer sides means a smaller file
# and a slightly more faceted dot outline; invisible at typical UMAP point
# sizes down to about 6).
.nk_geom_point_merged <- function(mapping = NULL, data = NULL, stat = "identity",
                                  position = "identity", ..., vertices = 8,
                                  na.rm = FALSE, show.legend = NA, inherit.aes = TRUE) {
  ggplot2::layer(
    data = data, mapping = mapping, stat = stat, geom = .nk_GeomPointMerged,
    position = position, show.legend = show.legend, inherit.aes = inherit.aes,
    params = list(na.rm = na.rm, vertices = vertices, ...)
  )
}

# Internal: should THIS panel use the merged point layer? `vector_merge` is
# "auto" (threshold-gated), TRUE/"always" (force on), or FALSE/"never".
.nk_use_vector_merge <- function(vector_merge, n_cells, threshold) {
  if (isTRUE(vector_merge) || identical(vector_merge, "always")) return(TRUE)
  if (isFALSE(vector_merge) || identical(vector_merge, "never"))  return(FALSE)
  if (identical(vector_merge, "auto")) return(n_cells >= threshold)
  stop("`vector_merge` must be \"auto\", TRUE/\"always\", or FALSE/\"never\".", call. = FALSE)
}
