# geom_ribbon_confint(): the band of the confidence intervals at points of a
# curve, from a result of confint(). geom_ribbon_ci is the same function.

geom_ribbon_confint <- function(data, ...) {
  UseMethod("geom_ribbon_confint")
}

geom_ribbon_ci <- geom_ribbon_confint

geom_ribbon_confint.confint.roc <- function(data, fill = NULL, colour = NA, mapping = NULL, ...) {
  load.ggplot2()
  ci <- roc_utils_confint_points(data, "geom_ribbon_confint", c("se", "sp", "coords"))
  if (ci$kind == "coords") {
    # against 'x', whatever the axes of the plot
    band <- roc_utils_band(ci$at, ci$lower, ci$upper)
    return(ggroc_pr_polygon_layer(band, fill, colour, mapping, ...))
  }
  extras <- size.to.linewidth(list(...))
  names(extras) <- sub("color", "colour", names(extras))
  if (is.null(extras$fill)) {
    extras$fill <- fill
  }
  if (is.null(extras$colour) && is.null(mapping$colour)) {
    extras$colour <- colour
  }
  roc_utils_warn_low_definition(length(ci$at))
  df <- as.data.frame(roc_utils_roc_band(as.numeric(ci$at), ci$lower, ci$upper, ci$percent, horizontal = ci$kind == "sp", corners = ci$corners))
  df <- ggroc_add_one_or_hundred(df, ci$percent)
  new_ggroc_layer(
    behind = TRUE,
    make_layers = function(plot, named = FALSE) {
      fill <- ggroc_curve_colour(plot, named, extras, mapping, "fill")
      aes <- ggroc_add_mapping(ggroc_xy_aes(plot, fill$mapping), mapping)
      layer <- do.call(
        ggplot2::geom_polygon,
        c(
          list(mapping = aes, data = df),
          fill$extras,
          list(inherit.aes = FALSE)
        )
      )
      list(ggroc_theme_defaults(layer, fill$defaults))
    }
  )
}

geom_ribbon_confint.list <- function(data, ...) {
  ggroc_layer_list(data, geom_ribbon_confint, ...)
}

# The objects of ci() are not drawn (those that are lists would be taken for
# lists of results)
geom_ribbon_confint.default <- geom_ribbon_confint.ci <- function(data, ...) {
  roc_utils_stop_not_confint("geom_ribbon_confint", data)
}
