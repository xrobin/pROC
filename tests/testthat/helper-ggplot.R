layer_geom_class <- function(layer) {
  class(layer$geom)[[1]]
}

layer_geom_classes <- function(plot) {
  unname(vapply(plot@layers, layer_geom_class, character(1)))
}

# The pieces of line that layer i of a plot draws: the runs of points of a
# path between its breaks, with their coordinates
drawn_pieces <- function(plot, i) {
  grob <- ggplot2::layer_grob(plot, i)[[1]]
  points <- data.frame(x = as.numeric(grob$x), y = as.numeric(grob$y))
  drawn <- is.finite(points$x) & is.finite(points$y)
  unname(split(points[drawn, ], list(cumsum(!drawn)[drawn], grob$id[drawn]), drop = TRUE))
}

# Among these pieces, the caps of vertical bars lie along x, those of
# horizontal bars along y, and a stem without length is a single point
piece_spans <- function(pieces) {
  data.frame(
    points = vapply(pieces, nrow, integer(1)),
    along.x = vapply(pieces, function(piece) diff(range(piece$x)) > 0, logical(1)),
    along.y = vapply(pieces, function(piece) diff(range(piece$y)) > 0, logical(1))
  )
}
