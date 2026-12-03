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
          ggplot2::geom_errorbar,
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
          ggplot2::geom_errorbar,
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
