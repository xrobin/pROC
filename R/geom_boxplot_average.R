# geom_boxplot_average(): the boxplots of the curves of an average curve at
# its points, the ggplot2 twin of boxplot.average.roc.

geom_boxplot_average <- function(data, ...) {
  UseMethod("geom_boxplot_average")
}

# Vertical boxes of the sensitivities at the specificity of each point, and/or
# horizontal boxes of the specificities at its sensitivity, as in
# boxplot.average.roc. One group per box: geom_boxplot would otherwise put the
# values of a continuous x in one box.
geom_boxplot_average.average.roc <- function(data, specificities, sensitivities, thresholds, mapping = NULL, ...) {
  load.ggplot2()
  # where and in which direction the boxes are drawn is set by the points
  point.argument <- c(vertical = "specificities", horizontal = "sensitivities", threshold = "thresholds")[[data$method]]
  dots <- names(substitute(list(...)))
  if ("orientation" %in% dots) {
    stop(sprintf("'orientation' is set by the averaging method (\"%s\").", data$method))
  }
  aesthetics <- c("x", "y", "group", "xmin", "xmax", "ymin", "ymax")
  positions <- intersect(dots, aesthetics)
  if (length(positions) > 0) {
    stop(sprintf("'%s' is set by '%s'.", positions[1], point.argument))
  }
  positions <- intersect(names(mapping), aesthetics)
  if (length(positions) > 0) {
    stop(sprintf("'mapping' cannot set '%s': it is set by '%s'.", positions[1], point.argument))
  }
  given <- c(specificities = !missing(specificities), sensitivities = !missing(sensitivities), thresholds = !missing(thresholds))
  points <- average_roc_points(data, mget(names(given)[given]))
  percent <- data$percent
  one <- if (percent) 100 else 1
  extras <- size.to.linewidth(list(...))
  if (is.null(extras$width)) {
    extras$width <- 0.04 * one
  }
  # at their points, as in boxplot.average.roc, rather than dodged
  if (is.null(extras$position)) {
    extras$position <- "identity"
  }
  # One box per point and coordinate, with the values of the curves
  boxes <- lapply(names(points$runs), function(coordinate) {
    runs <- points$runs[[coordinate]]
    other <- setdiff(c("sensitivity", "specificity"), coordinate)
    at <- if (points$input == other) points$at else points$means[[other]]
    df <- data.frame(position = rep(as.numeric(at), ncol(runs)), value = as.vector(runs))
    df$box <- rep(seq_along(at), ncol(runs))
    names(df)[1:2] <- c(other, coordinate)
    df
  })
  names(boxes) <- names(points$runs)
  new_ggroc_layer(
    behind = FALSE,
    make_layers = function(plot, named = FALSE) {
      .data <- rlang::.data
      legacy.axes <- ggroc_legacy_axes_from_plot(plot)
      lapply(names(boxes), function(coordinate) {
        df <- boxes[[coordinate]]
        df[["1-specificity"]] <- one - df$specificity
        aes <- ggroc_add_mapping(ggplot2::aes(
          x = .data[[if (legacy.axes) "1-specificity" else "specificity"]],
          y = .data$sensitivity,
          group = .data$box
        ), mapping)
        layer <- do.call(ggplot2::geom_boxplot, c(
          list(mapping = aes, data = df, inherit.aes = FALSE, orientation = if (coordinate == "specificity") "y" else "x"),
          extras
        ))
        layer$geom <- ggroc_geom_boxplot(layer$geom)
        layer
      })
    }
  )
}

# The geom of the boxes. ggroc() sets limits on its x scale, and a scale
# replaces what lies beyond its limits with NA: a vertical box on a limit
# (specificity 0 or 1) would lose the side beyond it, xmin or xmax, that
# GeomBoxplot's setup_data() computes as the position -+ width / 2. As in
# ggroc_geom_errorbar(), this geom keeps them in columns that are not
# positions, out of reach of the scale, and gives them back when drawing.
# 'geom' is the geom of the layer made by geom_boxplot().
# Created when a layer is built: ggplot2 is only suggested.
ggroc_geom_boxplot <- function(geom) {
  ggplot2::ggproto("GeomRocBoxplot", geom,
    setup_data = function(self, data, params) {
      data <- ggplot2::ggproto_parent(geom, self)$setup_data(data, params)
      data[c("box_xmin", "box_xmax")] <- data[c("xmin", "xmax")]
      data
    },
    draw_panel = function(self, data, panel_params, coord, ...) {
      data[c("xmin", "xmax")] <- data[c("box_xmin", "box_xmax")]
      ggplot2::ggproto_parent(geom, self)$draw_panel(data, panel_params, coord, ...)
    }
  )
}
