# geom_boxplot_average(): the boxplots of the curves of an average curve at
# its points, the ggplot2 twin of boxplot.average.roc.

geom_boxplot_average <- function(data, ...) {
  UseMethod("geom_boxplot_average")
}

# Vertical boxes of the sensitivities at the specificity of each point, and/or
# horizontal boxes of the specificities at its sensitivity, with the
# statistics of boxplot.average.roc: those of boxplot() ('coef' is its
# 'range'), computed by ggroc_stat_boxplot(). One group per box.
geom_boxplot_average.average.roc <- function(data, specificities, sensitivities, thresholds, mapping = NULL, ..., coef = 1.5) {
  load.ggplot2()
  # what the points and the curves set
  dots <- names(substitute(list(...)))
  if ("orientation" %in% dots) {
    stop(sprintf("'orientation' is set by the averaging method (\"%s\").", data$method))
  }
  if ("position" %in% dots) {
    stop(sprintf("'position' is set by '%s'.", average_roc_points_argument(data)))
  }
  for (statistics in c("stat", "weight")) {
    if (statistics %in% c(dots, names(mapping))) {
      stop(sprintf("'%s' cannot be set: the statistics are those of 'boxplot'.", statistics))
    }
  }
  # the positions and the statistics of the boxes
  aesthetics <- c(
    "x", "y", "group", "xmin", "xmax", "ymin", "ymax", "lower", "middle", "upper",
    "xlower", "xmiddle", "xupper"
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
  points <- average_roc_points(data, specificities, sensitivities, thresholds)
  boxes <- average_roc_boxes(points)
  one <- if (data$percent) 100 else 1
  extras <- size.to.linewidth(list(...))
  # (a mapped width is used as in geom_boxplot)
  if (is.null(extras$width) && !"width" %in% names(mapping)) {
    extras$width <- 0.04 * one
  }
  # at their points, as in boxplot.average.roc, rather than dodged
  extras$position <- "identity"
  new_ggroc_layer(
    behind = FALSE,
    make_layers = function(plot, named = FALSE) {
      legacy.axes <- ggroc_legacy_axes_from_plot(plot)
      .data <- rlang::.data
      lapply(boxes, function(box) {
        # one row per curve and box: the value of the curve at the position
        # of the box, in the coordinates of the plot
        position <- rep(as.numeric(box$at), times = length(box$groups[[1]]))
        value <- as.vector(do.call(rbind, box$groups))
        if (legacy.axes && box$horizontal) {
          value <- one - value
        } else if (legacy.axes) {
          position <- one - position
        }
        df <- data.frame(position = position, value = value, box = rep(seq_along(box$at), times = length(box$groups[[1]])))
        xy <- if (box$horizontal) c(x = "value", y = "position") else c(x = "position", y = "value")
        aes <- ggplot2::aes(x = .data[[!!xy[["x"]]]], y = .data[[!!xy[["y"]]]], group = .data$box)
        layer <- do.call(ggplot2::geom_boxplot, c(
          list(
            mapping = ggroc_add_mapping(aes, mapping), data = df, stat = ggroc_stat_boxplot(),
            inherit.aes = FALSE, orientation = if (box$horizontal) "y" else "x", coef = coef
          ),
          extras
        ))
        layer$geom <- ggroc_geom_boxplot(layer$geom)
        layer
      })
    }
  )
}

# The statistics of the boxes of geom_boxplot_average: those of boxplot()
# (boxplot.stats), in the columns of stat_boxplot. As in stat_boxplot, they
# are computed when the plot is built, on the scale of the values in the plot
# (reversed for the specificities of ggroc).
# Created when a layer is built: ggplot2 is only suggested.
ggroc_stat_boxplot <- function() {
  ggplot2::ggproto("StatRocBoxplot", ggplot2::StatBoxplot,
    compute_group = function(data, scales, width = NULL, na.rm = FALSE, coef = 1.5, flipped_aes = FALSE) {
      data <- ggplot2::flip_data(data, flipped_aes)
      stats <- grDevices::boxplot.stats(data$y, coef)
      df <- as.data.frame(as.list(stats::setNames(stats$stats, c("ymin", "lower", "middle", "upper", "ymax"))))
      df$outliers <- list(stats$out)
      df$notchlower <- stats$conf[1]
      df$notchupper <- stats$conf[2]
      df$x <- data$x[1]
      # (a mapped width, as in StatBoxplot)
      df$width <- if (length(data$width) > 0) data$width[1] else width
      df$relvarwidth <- sqrt(stats$n)
      df$flipped_aes <- flipped_aes
      ggplot2::flip_data(df, flipped_aes)
    }
  )
}

# The geom of the boxes. ggroc() sets limits on its x scale (and users on
# the y scale), and a scale replaces what lies beyond its limits with NA: a
# box on a limit (specificity or sensitivity 0 or 1) would lose the side
# beyond it, that GeomBoxplot's setup_data() computes as the position -+
# width / 2: xmin or xmax for vertical boxes, ymin or ymax for horizontal
# ones. As in ggroc_geom_errorbar(), this geom keeps the sides in columns
# that are not positions, out of reach of the scale, and gives them back when
# drawing.
# 'geom' is the geom of the layer made by geom_boxplot().
# Created when a layer is built: ggplot2 is only suggested.
ggroc_geom_boxplot <- function(geom) {
  sides <- function(flipped_aes) {
    if (isTRUE(flipped_aes)) c("ymin", "ymax") else c("xmin", "xmax")
  }
  ggplot2::ggproto("GeomRocBoxplot", geom,
    setup_data = function(self, data, params) {
      data <- ggplot2::ggproto_parent(geom, self)$setup_data(data, params)
      data[c("side_min", "side_max")] <- data[sides(params$flipped_aes)]
      data
    },
    draw_panel = function(self, data, panel_params, coord, ..., flipped_aes = FALSE) {
      data[sides(flipped_aes)] <- data[c("side_min", "side_max")]
      ggplot2::ggproto_parent(geom, self)$draw_panel(data, panel_params, coord, ..., flipped_aes = flipped_aes)
    }
  )
}
