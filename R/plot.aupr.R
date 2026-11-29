# pROC: Tools Receiver operating characteristic (ROC curves) with
# (partial) area under the curve, confidence intervals and comparison.
# Copyright (C) 2026 Xavier Robin
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <http://www.gnu.org/licenses/>.

# Plots of the precision-recall (aupr) and precision-recall-gain (auprg)
# curves: the curves that aupr() and auprg() integrate.

# The points of the precision-recall curve of a ROC curve, on its scale and
# along the curve from a recall of 0: the points of the curve, and the
# precision interpolated at 'n' recalls, because the curve is not a straight
# line between its points.
roc_utils_pr_points <- function(roc, n = 201) {
  ret <- c("recall", "precision")
  points <- rbind(
    coords(roc, "all", ret = ret, ignore.partial.auc = TRUE),
    coords(roc, seq(0, ifelse(roc$percent, 100, 1), length.out = n), input = "recall", ret = ret)
  )
  # Without positive prediction the precision is 0 / 0: the curve starts at
  # the precision of its first segment, which is constant from the origin
  points <- points[!is.na(points$precision), ]
  # along the curve: the precision decreases at a given recall
  points <- points[order(points$recall, -points$precision), ]
  if (points$recall[1] > 0) {
    points <- rbind(data.frame(recall = 0, precision = points$precision[1]), points)
  }
  points
}

# The points of the precision-recall-gain curve of a ROC curve, on its scale
# and along the curve from a recall gain of 0, where coords() interpolates a
# point: the curve is a straight line between its points (Flach and Kull,
# 2015, Theorem 1)
roc_utils_prg_points <- function(roc) {
  ret <- c("recall.gain", "precision.gain")
  points <- coords(roc, "all", ret = ret, ignore.partial.auc = TRUE)
  # (without positive prediction the recall gain is -Inf)
  points <- rbind(points[points$recall.gain >= 0, ], coords(roc, 0, input = "recall.gain", ret = ret))
  # along the curve: the precision gain decreases at a given recall gain
  points[order(points$recall.gain, -points$precision.gain), ]
}

# What the plots of 'area', an aupr or auprg object, draw: the points of the
# curve (x in the first column, y in the second), the upper limit of the
# axes, their labels, and the baseline as the intercept and slope of a line:
# the prevalence for a PR curve and the minor diagonal for a PRG curve
roc_utils_pr_plot <- function(area) {
  roc <- attr(area, "roc")
  one <- ifelse(attr(area, "percent"), 100, 1)
  unit <- ifelse(attr(area, "percent"), " (%)", "")
  if (inherits(area, "aupr")) {
    list(
      points = roc_utils_pr_points(roc), one = one,
      xlab = paste0("Recall", unit), ylab = paste0("Precision", unit),
      baseline = c(roc_utils_prevalence(roc), 0)
    )
  } else {
    list(
      points = roc_utils_prg_points(roc), one = one,
      xlab = paste0("Recall gain", unit), ylab = paste0("Precision gain", unit),
      baseline = c(one, -1)
    )
  }
}

plot.aupr <- plot.auprg <- function(x, add = FALSE,
                                    xlim = c(0, ifelse(attr(x, "percent"), 100, 1)),
                                    ylim = c(0, ifelse(attr(x, "percent"), 100, 1)),
                                    xlab = NULL, ylab = NULL,
                                    col = par("col"), lty = par("lty"), lwd = 2, type = "l",
                                    identity = !add, identity.col = "darkgrey",
                                    identity.lty = 1, identity.lwd = 1,
                                    panel.first = NULL, ...) {
  curve <- roc_utils_pr_plot(x)
  draw.identity <- function() {
    if (identity) {
      abline(curve$baseline[1], curve$baseline[2], col = identity.col, lty = identity.lty, lwd = identity.lwd)
    }
  }
  if (add) {
    draw.identity()
    lines(curve$points[[1]], curve$points[[2]], type = type, col = col, lty = lty, lwd = lwd, ...)
  } else {
    plot(curve$points[[1]], curve$points[[2]],
      type = type, xlim = xlim, ylim = ylim,
      xlab = if (is.null(xlab)) curve$xlab else xlab, ylab = if (is.null(ylab)) curve$ylab else ylab,
      col = col, lty = lty, lwd = lwd,
      panel.first = {
        panel.first
        draw.identity()
      }, ...
    )
  }
  invisible(x)
}

lines.aupr <- lines.auprg <- function(x, lwd = 2, ...) {
  points <- roc_utils_pr_plot(x)$points
  lines(points[[1]], points[[2]], lwd = lwd, ...)
  invisible(x)
}

# The vertices of the area under the curve of roc_utils_pr_plot(), down to 0
roc_utils_pr_polygon <- function(curve) {
  closed <- curve$points[c(seq_len(nrow(curve$points)), 1, 1), ]
  closed[nrow(closed) - 1:0, ] <- cbind(c(curve$one, 0), 0)
  closed
}

polygon_auc.aupr <- polygon_auc.auprg <- function(x, col = "gainsboro", lty = par("lty"), density = NULL,
                                                  angle = 45, border = NULL, ...) {
  roc_utils_stop_if_no_device("polygon_auc")
  vertices <- roc_utils_pr_polygon(roc_utils_pr_plot(x))
  polygon(vertices[[1]], vertices[[2]], col = col, lty = lty, density = density, angle = angle, border = border, ...)
  invisible(x)
}

polygon_max_auc.aupr <- polygon_max_auc.auprg <- function(x, col = "#EEEEEE", ...) {
  roc_utils_stop_if_no_device("polygon_max_auc")
  one <- ifelse(attr(x, "percent"), 100, 1)
  polygon(c(0, one, one, 0), c(0, 0, one, one), col = col, ...)
  invisible(x)
}

text.aupr <- text.auprg <- text.auc

polygon_ci.ci.coords <- function(x, col = "gainsboro", ...) {
  roc_utils_stop_if_no_device("polygon_ci")
  plot.ci.coords(x, type = "shape", col = col, ...)
  invisible(x)
}

##########  ggplot2  ##########

# x and y of the layers of a PR or PRG plot: the first two columns of 'df'
ggroc_pr_aes <- function(df, extra = list()) {
  .data <- rlang::.data
  columns <- names(df)
  do.call(ggplot2::aes, c(
    list(x = ggplot2::expr(.data[[!!columns[1]]]), y = ggplot2::expr(.data[[!!columns[2]]])),
    extra
  ))
}

ggroc.aupr <- ggroc.auprg <- function(data, ...) {
  load.ggplot2()
  curve <- roc_utils_pr_plot(data)
  # The limits zoom: points of negative precision gain are not dropped
  ggplot2::ggplot(curve$points) +
    do.call(ggplot2::geom_line, c(list(ggroc_pr_aes(curve$points)), size.to.linewidth(list(...)))) +
    ggplot2::coord_cartesian(xlim = c(0, curve$one), ylim = c(0, curve$one)) +
    ggplot2::labs(x = curve$xlab, y = curve$ylab)
}

# A polygon layer of 'df', behind the curve. Its default fill is that of the
# polygons of the curve in ggroc, or the theme-based 'default.fill'.
ggroc_pr_polygon_layer <- function(df, fill, colour, mapping, ..., default.fill = NULL) {
  extras <- size.to.linewidth(list(...))
  names(extras) <- sub("color", "colour", names(extras))
  if (is.null(extras$fill)) {
    extras$fill <- fill
  }
  if (is.null(extras$colour) && is.null(mapping$colour)) {
    extras$colour <- colour
  }
  new_ggroc_layer(
    behind = TRUE,
    make_layers = function(plot, named = FALSE) {
      fill <- if (is.null(default.fill)) {
        ggroc_curve_colour(plot, named, extras, mapping, "fill")
      } else {
        list(extras = extras, defaults = if (is.null(extras$fill) && is.null(mapping$fill)) list(fill = default.fill))
      }
      aes <- ggroc_add_mapping(ggroc_pr_aes(df, fill$mapping), mapping)
      layer <- do.call(
        ggplot2::geom_polygon,
        c(list(mapping = aes, data = df), fill$extras, list(inherit.aes = FALSE))
      )
      list(ggroc_theme_defaults(layer, fill$defaults))
    }
  )
}

geom_polygon_auc.aupr <- geom_polygon_auc.auprg <- function(data, fill = NULL, colour = NA, mapping = NULL, ...) {
  load.ggplot2()
  ggroc_pr_polygon_layer(roc_utils_pr_polygon(roc_utils_pr_plot(data)), fill, colour, mapping, ...)
}

geom_polygon_max_auc.aupr <- geom_polygon_max_auc.auprg <- function(data, fill = NULL, colour = NA, mapping = NULL, ...) {
  load.ggplot2()
  one <- ifelse(attr(data, "percent"), 100, 1)
  ggroc_pr_polygon_layer(data.frame(x = c(0, one, one, 0), y = c(0, 0, one, one)), fill, colour, mapping, ...,
    default.fill = ggroc_theme_mix(0.8)
  )
}

geom_polygon_ci.ci.coords <- function(data, fill = NULL, colour = NA, mapping = NULL, ...) {
  load.ggplot2()
  if (!is.numeric(attr(data, "x"))) {
    stop(sprintf("Only 'ci.coords' with a numeric 'x' can be plotted, not '%s'.", paste(attr(data, "x"), collapse = "', '")))
  }
  if (length(data) > 1) {
    warning(sprintf("'ci.coords' object contains multiple coordinates, only %s will be plotted", names(data)[1]))
  }
  if (length(attr(data, "x")) < 15) {
    warning("Low definition shape.")
  }
  # Draw the band by increasing x, whatever order the CI was computed in
  o <- order(attr(data, "x"))
  df <- data.frame(x = c(attr(data, "x")[o], rev(attr(data, "x")[o])), y = c(data[[1]][o, 1], rev(data[[1]][o, 3])))
  ggroc_pr_polygon_layer(df, fill, colour, mapping, ...)
}

geom_pr_identity <- function(data, ...) {
  UseMethod("geom_pr_identity")
}

geom_pr_identity.aupr <- geom_pr_identity.auprg <- function(data, colour = NULL, mapping = NULL, ...) {
  load.ggplot2()
  extras <- size.to.linewidth(list(...))
  names(extras) <- sub("color", "colour", names(extras))
  if (is.null(extras$colour)) {
    extras$colour <- colour
  }
  curve <- roc_utils_pr_plot(data)
  df <- data.frame(x = 0, xend = curve$one, y = curve$baseline[1])
  df$yend <- df$y + curve$baseline[2] * curve$one
  new_ggroc_layer(
    behind = TRUE,
    make_layers = function(plot) {
      .data <- rlang::.data
      layer <- do.call(
        ggplot2::geom_segment,
        c(
          list(
            data = df,
            mapping = ggroc_add_mapping(ggplot2::aes(
              x = .data$x,
              y = .data$y,
              xend = .data$xend,
              yend = .data$yend
            ), mapping),
            inherit.aes = FALSE
          ),
          extras
        )
      )
      list(ggroc_theme_defaults(layer, if (is.null(extras$colour) && is.null(mapping$colour)) list(colour = ggroc_theme_mix(0.66))))
    }
  )
}
