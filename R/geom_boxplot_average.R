# geom_boxplot_average(): the boxplots of the curves of an average curve at
# its points, the ggplot2 twin of boxplot.average.roc.

geom_boxplot_average <- function(data, ...) {
  UseMethod("geom_boxplot_average")
}

# Vertical boxes of the sensitivities at the specificity of each point, and/or
# horizontal boxes of the specificities at its sensitivity, with the
# statistics of boxplot.average.roc: those of boxplot() ('coef' is its
# 'range'), drawn with stat = "identity". One group per box.
geom_boxplot_average.average.roc <- function(data, specificities, sensitivities, thresholds, mapping = NULL, ..., coef = 1.5) {
  load.ggplot2()
  # what the points and the curves set
  dots <- names(substitute(list(...)))
  if ("orientation" %in% dots) {
    stop(sprintf("'orientation' is set by the averaging method (\"%s\").", data$method))
  }
  if ("stat" %in% dots) {
    stop("'stat' is set by geom_boxplot_average: the statistics are those of 'boxplot'.")
  }
  aesthetics <- c(
    "x", "y", "group", "xmin", "xmax", "ymin", "ymax", "lower", "middle", "upper",
    "xlower", "xmiddle", "xupper", "notchlower", "notchupper", "outliers"
  )
  set.by <- sprintf("the positions of the boxes by '%s' and their values by the curves", average_roc_points_argument(data))
  positions <- intersect(dots, aesthetics)
  if (length(positions) > 0) {
    stop(sprintf("'%s' is set by geom_boxplot_average: %s.", positions[1], set.by))
  }
  positions <- intersect(names(mapping), aesthetics)
  if (length(positions) > 0) {
    stop(sprintf("'mapping' cannot set '%s': %s.", positions[1], set.by))
  }
  if (!roc_utils_is_single_number(coef) || coef < 0) {
    stop("'coef' must be a single non-negative number.")
  }
  points <- average_roc_boxplot_points(data, specificities, sensitivities, thresholds)
  boxes <- average_roc_boxes(points)
  one <- if (data$percent) 100 else 1
  extras <- size.to.linewidth(list(...))
  if (is.null(extras$width)) {
    extras$width <- 0.04 * one
  }
  # at their points, as in boxplot.average.roc, rather than dodged
  if (is.null(extras$position)) {
    extras$position <- "identity"
  }
  new_ggroc_layer(
    behind = FALSE,
    make_layers = function(plot, named = FALSE) {
      legacy.axes <- ggroc_legacy_axes_from_plot(plot)
      lapply(boxes, function(box) {
        layer <- do.call(ggplot2::geom_boxplot, c(
          list(stat = "identity", inherit.aes = FALSE, orientation = if (box$horizontal) "y" else "x"),
          extras
        ))
        df <- ggroc_boxplot_data(box, plot, legacy.axes, one, coef)
        layer$data <- df
        # (set here: geom_boxplot does not know the aesthetics of the
        # outliers and notches that stat_boxplot computes)
        layer$mapping <- ggroc_add_mapping(ggplot2::aes(!!!lapply(rlang::set_names(names(df)), function(column) {
          rlang::expr(.data[[!!column]])
        })), mapping)
        layer$geom <- ggroc_geom_boxplot(layer$geom)
        layer
      })
    }
  )
}

# The data of the boxes of geom_boxplot_average: one row per box, with the
# statistics of boxplot() (see average_roc_boxes) in the aesthetics of
# geom_boxplot. As stat_boxplot, they are computed on the scale of the
# values in the plot (reversed for the specificities of ggroc): the
# outliers and notches stay on that scale, and the other statistics are
# transformed back to the values, that the scale transforms.
ggroc_boxplot_data <- function(box, plot, legacy.axes, one, coef) {
  position <- as.numeric(box$at)
  values <- box$groups
  if (legacy.axes && box$horizontal) {
    values <- lapply(values, function(specificities) one - specificities)
  } else if (legacy.axes) {
    position <- one - position
  }
  axis <- if (box$horizontal) "x" else "y"
  scale <- plot@scales$get_scales(axis)
  transformation <- if (is.null(scale)) list(transform = identity, inverse = identity) else scale$get_transformation()
  stats <- boxplot(lapply(values, transformation$transform), range = coef, plot = FALSE)
  columns <- if (box$horizontal) {
    c("xmin", "xlower", "xmiddle", "xupper", "xmax")
  } else {
    c("ymin", "lower", "middle", "upper", "ymax")
  }
  df <- data.frame(position, seq_along(position), t(transformation$inverse(stats$stats)), t(stats$conf))
  names(df) <- c(if (box$horizontal) "y" else "x", "group", columns, "notchlower", "notchupper")
  df$outliers <- unname(split(stats$out, factor(stats$group, levels = seq_along(position))))
  df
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
