# geom_errorbar_confint(): the bars of the confidence intervals at points of
# a curve, and the crosses of those of thresholds, from a result of
# confint(). geom_errorbar_ci is the same function.

geom_errorbar_confint <- function(data, ...) {
  UseMethod("geom_errorbar_confint")
}

geom_errorbar_ci <- geom_errorbar_confint

geom_errorbar_confint.confint.roc <- function(data, mapping = NULL, ...) {
  load.ggplot2()
  ci <- roc_utils_confint_points(data, "geom_errorbar_confint", c("se", "sp", "thresholds"))
  extras <- size.to.linewidth(list(...))
  names(extras) <- sub("color", "colour", names(extras))
  percent <- ci$percent
  one <- if (percent) 100 else 1
  if (is.null(extras$width) && is.null(mapping$width)) {
    extras$width <- ggroc_errorbar_width(percent)
  }
  # Vertical bars at the specificity of each point, horizontal ones at its
  # sensitivity: one of the two, or both for the crosses of thresholds
  df <- switch(ci$kind,
    se = data.frame(specificity = as.numeric(ci$at), se_lower = ci$lower, se_upper = ci$upper),
    sp = data.frame(sensitivity = as.numeric(ci$at), sp_lower = ci$lower, sp_upper = ci$upper),
    thresholds = data.frame(
      specificity = ci$specificity[, 2], sensitivity = ci$sensitivity[, 2],
      sp_lower = ci$specificity[, 1], sp_upper = ci$specificity[, 3],
      se_lower = ci$sensitivity[, 1], se_upper = ci$sensitivity[, 3]
    )
  )
  vertical <- ci$kind != "sp"
  horizontal <- ci$kind != "se"
  if (vertical) {
    df <- ggroc_add_one_or_hundred(df, percent)
  }
  new_ggroc_layer(
    behind = FALSE,
    make_layers = function(plot, named = FALSE) {
      colour <- ggroc_curve_colour(plot, named, extras, mapping)
      .data <- rlang::.data
      layers <- list()
      if (vertical) {
        xcol <- ggroc_x_col(plot)
        aes <- ggroc_add_mapping(ggplot2::aes(
          x = .data[[xcol]],
          ymin = .data$se_lower,
          ymax = .data$se_upper,
          !!!colour$mapping
        ), mapping)
        layers <- c(layers, list(do.call(
          ggroc_errorbar_layer,
          c(
            list(mapping = aes, data = df),
            colour$extras,
            list(inherit.aes = FALSE)
          )
        )))
      }
      if (horizontal) {
        if (ggroc_legacy_axes_from_plot(plot)) {
          df$h_xmin <- one - df$sp_upper
          df$h_xmax <- one - df$sp_lower
        } else {
          df$h_xmin <- df$sp_lower
          df$h_xmax <- df$sp_upper
        }
        aes <- ggroc_add_mapping(ggplot2::aes(
          y = .data$sensitivity,
          xmin = .data$h_xmin,
          xmax = .data$h_xmax,
          !!!colour$mapping
        ), mapping)
        layers <- c(layers, list(do.call(
          ggroc_errorbar_layer,
          c(
            list(mapping = aes, data = df),
            colour$extras,
            list(inherit.aes = FALSE, orientation = "y")
          )
        )))
      }
      layers
    }
  )
}

geom_errorbar_confint.list <- function(data, ...) {
  ggroc_layer_list(data, geom_errorbar_confint, ...)
}

# The objects of ci() are not drawn (those that are lists would be taken for
# lists of results)
geom_errorbar_confint.default <- geom_errorbar_confint.ci <- function(data, ...) {
  roc_utils_stop_not_confint("geom_errorbar_confint", data)
}

# The geom of the bars. ggroc() sets limits on its x scale, and a scale
# replaces what lies beyond its limits with NA. ggplot2's GeomErrorbar
# computes the ends of the caps as the position of the bar -+ width / 2: for a
# bar on a limit one end is lost, and the cap with it. This geom keeps the
# ends in columns that are not positions, out of reach of the scale, and gives
# them back when drawing, so that every bar has its caps and an interval
# without length is the tick of its cap.
# It relies on GeomErrorbar's setup_data() leaving the ends of the caps in
# xmin and xmax (ymin and ymax for horizontal bars, params$flipped_aes), and
# on the arguments of its draw_panel().
# Created when a layer is built: ggplot2 is only suggested.
ggroc_geom_errorbar <- function() {
  parent <- ggplot2::GeomErrorbar
  caps <- function(flipped_aes) {
    if (isTRUE(flipped_aes)) c("ymin", "ymax") else c("xmin", "xmax")
  }
  ggplot2::ggproto("GeomRocErrorbar", parent,
    setup_data = function(self, data, params) {
      data <- ggplot2::ggproto_parent(parent, self)$setup_data(data, params)
      data[c("cap_min", "cap_max")] <- data[caps(params$flipped_aes)]
      data
    },
    draw_panel = function(self, data, panel_params, coord, lineend = "butt", width = NULL, flipped_aes = FALSE) {
      data[caps(flipped_aes)] <- data[c("cap_min", "cap_max")]
      ggplot2::ggproto_parent(parent, self)$draw_panel(
        data, panel_params, coord,
        lineend = lineend, width = width, flipped_aes = flipped_aes
      )
    }
  )
}

# ggplot2::geom_errorbar() with the geom above: the same arguments
ggroc_errorbar_layer <- function(mapping = NULL, data = NULL, stat = "identity", position = "identity", ...,
                                 orientation = NA, lineend = "butt", na.rm = FALSE, show.legend = NA, inherit.aes = TRUE) {
  ggplot2::layer(
    mapping = mapping, data = data, geom = ggroc_geom_errorbar(), stat = stat, position = position,
    show.legend = show.legend, inherit.aes = inherit.aes,
    params = list(na.rm = na.rm, orientation = orientation, lineend = lineend, ...)
  )
}
