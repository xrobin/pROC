geom_polygon_auc <- function(data, ...) {
  UseMethod("geom_polygon_auc")
}

# Extra vertices that close the AUC polygon. Set columns by name so empirical
# coords (with threshold) and smooth.roc coords (without) both close to (0, 0).
ggroc_auc_polygon_close <- function(df, specificity, sensitivity, one) {
  extra <- df[rep(NA_integer_, length(specificity)), , drop = FALSE]
  extra[["specificity"]] <- specificity
  extra[["sensitivity"]] <- sensitivity
  extra[["1-specificity"]] <- one - specificity
  rbind(df, extra)
}

geom_polygon_auc.auc <- function(data, fill = NULL, colour = NA, mapping = NULL, ...) {
  load.ggplot2()
  extras <- size.to.linewidth(list(...))
  names(extras) <- sub("color", "colour", names(extras))
  if (is.null(extras$fill)) {
    extras$fill <- fill
  }
  if (is.null(extras$colour) && is.null(mapping$colour)) {
    extras$colour <- colour
  }
  roc <- roc_utils_curve_of_area(data)
  roc$auc <- data
  new_ggroc_layer(
    behind = TRUE,
    make_layers = function(plot, named = FALSE) {
      df <- get.coords.for.ggplot(roc, ignore.partial.auc = FALSE)

      partial.auc <- attr(data, "partial.auc")
      one.or.hundred <- ifelse(attr(data, "percent"), 100, 1)
      if (identical(partial.auc, FALSE)) {
        df <- ggroc_auc_polygon_close(df, 0, 0, one.or.hundred)
      } else if (attr(data, "partial.auc.focus") == "sensitivity") {
        df <- ggroc_auc_polygon_close(df, c(0, 0), partial.auc, one.or.hundred)
      } else {
        df <- ggroc_auc_polygon_close(df, rev(partial.auc), c(0, 0), one.or.hundred)
      }

      fill <- ggroc_curve_colour(plot, named, extras, mapping, "fill")
      aes <- ggroc_add_mapping(ggroc_xy_aes(plot, fill$mapping), mapping)
      layer <- do.call(
        ggplot2::geom_polygon,
        c(list(mapping = aes, data = df), fill$extras, list(inherit.aes = FALSE))
      )
      list(ggroc_theme_defaults(layer, fill$defaults))
    }
  )
}

geom_polygon_auc.roc <- function(data, ...) {
  roc_utils_stop_if_no_auc(data, "data")
  geom_polygon_auc(roc_utils_auc_with_curve(data), ...)
}

geom_polygon_auc.smooth.roc <- geom_polygon_auc.roc

geom_polygon_auc.list <- function(data, ...) {
  ggroc_layer_list(data, geom_polygon_auc, ...)
}
