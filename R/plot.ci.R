# pROC: Tools Receiver operating characteristic (ROC curves) with
# (partial) area under the curve, confidence intervals and comparison.
# Copyright (C) 2010-2014 Xavier Robin, Alexandre Hainard, Natacha Turck,
# Natalia Tiberti, Frédérique Lisacek, Jean-Charles Sanchez
# and Markus Müller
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

# The released plot() methods of the objects of ci(), superseded by the
# drawing of the results of confint() in plot.confint.R, whose band routines
# they share: the internal routines take the points and their bounds.

plot.ci.thresholds <- function(x, length = .01 * ifelse(attr(x, "roc")$percent, 100, 1), col = par("fg"), ...) {
  roc_utils_stop_if_no_device("plot.ci.thresholds")
  roc_utils_draw_crosses(x$specificity, x$sensitivity, length = length, col = col, ...)
  invisible(x)
}

plot.ci.sp <- function(x, type = c("bars", "shape"), length = .01 * ifelse(attr(x, "roc")$percent, 100, 1), col = ifelse(type == "bars", par("fg"), "gainsboro"), no.roc = FALSE, ...) {
  roc_utils_stop_if_no_device("plot.ci.sp")
  type <- match.arg(type)
  if (type == "bars") {
    roc_utils_draw_each_bar(attr(x, "sensitivities"), x[, 1], x[, 3], length = length, col = col, horizontal = TRUE, ...)
  } else {
    roc_utils_warn_low_definition(nrow(x))
    suppressWarnings(roc_utils_draw_roc_band(attr(x, "sensitivities"), x[, 1], x[, 3], attr(x, "roc")$percent, col = col, horizontal = TRUE, ...))
    if (!no.roc) {
      plot(attr(x, "roc"), add = TRUE)
    }
  }
  invisible(x)
}

plot.ci.se <- function(x, type = c("bars", "shape"), length = .01 * ifelse(attr(x, "roc")$percent, 100, 1), col = ifelse(type == "bars", par("fg"), "gainsboro"), no.roc = FALSE, ...) {
  roc_utils_stop_if_no_device("plot.ci.se")
  type <- match.arg(type)
  if (type == "bars") {
    roc_utils_draw_each_bar(attr(x, "specificities"), x[, 1], x[, 3], length = length, col = col, ...)
  } else {
    roc_utils_warn_low_definition(nrow(x))
    suppressWarnings(roc_utils_draw_roc_band(attr(x, "specificities"), x[, 1], x[, 3], attr(x, "roc")$percent, col = col, ...))
    if (!no.roc) {
      plot(attr(x, "roc"), add = TRUE)
    }
  }
  invisible(x)
}

plot.ci.coords <- function(x, type = c("bars", "shape"), length = NULL, col = ifelse(type == "bars", par("fg"), "gainsboro"), ...) {
  roc_utils_stop_if_no_device("plot.ci.coords")
  type <- match.arg(type)
  roc_utils_ci_coords_plot_check(x)
  at <- attr(x, "x")
  if (type == "bars") {
    roc_utils_draw_bars(at, x[[1]][, 1], x[[1]][, 3], length = roc_utils_bar_length(length, at), col = col, ...)
  } else {
    band <- roc_utils_band(at, x[[1]][, 1], x[[1]][, 3])
    suppressWarnings(graphics::polygon(band$x, band$y, col = col, ...))
  }
  invisible(x)
}

# What of a ci.coords can be plotted: a numeric x, and its first coordinate
roc_utils_ci_coords_plot_check <- function(x) {
  if (length(x) > 1) {
    warning(sprintf("'ci.coords' object contains multiple coordinates, only %s will be plotted", names(x)[1]), call. = FALSE)
  }
  if (!is.numeric(attr(x, "x"))) {
    stop(sprintf("Only 'ci.coords' with a numeric 'x' can be plotted, not '%s'.", paste(attr(x, "x"), collapse = "', '")), call. = FALSE)
  }
}

# Draw a ci.coords on the axes of a ROC plot (x = specificity, y = sensitivity)
# with plot.ci.coords. It draws attr(x, "x") horizontally and the first 'ret'
# vertically, which maps onto the ROC axes only for the sensitivity at given
# specificities. Other coordinates are skipped with a warning.
roc_utils_plot_ci_coords_on_roc <- function(x, type, col, ...) {
  ret.se <- NA
  if (roc_utils_is_specificity(attr(x, "input"))) {
    ret.se <- names(x)[roc_utils_is_sensitivity(names(x))][1]
  }
  skipped <- setdiff(names(x), ret.se)
  if (length(skipped) > 0) {
    warning(simpleWarning(sprintf(
      "Only the sensitivity at given specificities of a 'ci.coords' can be drawn on a ROC curve, not '%s' with input '%s'.",
      paste(skipped, collapse = "', '"), attr(x, "input")
    ), call = sys.call(-1)))
  }
  if (!is.na(ret.se)) {
    x[skipped] <- NULL
    plot.ci.coords(x, type = type, col = col, ...)
  }
  invisible(x)
}

##########  The drawings  ##########

# Bars with caps between 'lower' and 'upper' at 'at': vertical with 'at' on
# the horizontal axis, or horizontal with 'at' on the vertical axis.
# 'length' is half the length of the caps, in the units of the axis.
roc_utils_draw_bars <- function(at, lower, upper, length, col, horizontal = FALSE, ...) {
  if (horizontal) {
    suppressWarnings(segments(lower, at, upper, at, col = col, ...))
    suppressWarnings(segments(lower, at - length, lower, at + length, col = col, ...))
    suppressWarnings(segments(upper, at - length, upper, at + length, col = col, ...))
  } else {
    suppressWarnings(segments(at, lower, at, upper, col = col, ...))
    suppressWarnings(segments(at - length, lower, at + length, lower, col = col, ...))
    suppressWarnings(segments(at - length, upper, at + length, upper, col = col, ...))
  }
}

# The same, one bar after the other: the bars of the CIs of the sensitivity
# and of the specificity
roc_utils_draw_each_bar <- function(at, lower, upper, ...) {
  for (i in seq_along(at)) {
    roc_utils_draw_bars(at[i], lower[i], upper[i], ...)
  }
}

# Half the length of the caps of bars drawn against 'at' when none is given:
# a fifth of the mean distance between the points, or 1% of the axis for a
# single point
roc_utils_bar_length <- function(length, at) {
  if (is.null(length)) {
    length <- diff(range(at)) / length(at) / 5
    if (!is.finite(length) || length == 0) {
      length <- abs(diff(par("usr")[1:2])) / 100
    }
  }
  length
}

# A cross at each threshold: the CI of the sensitivity as a vertical bar at
# the specificity of the centre, and the CI of the specificity as a
# horizontal bar at its sensitivity. 'sp' and 'se' have the lower bound, the
# centre and the upper bound in columns.
roc_utils_draw_crosses <- function(sp, se, length, col, ...) {
  for (i in seq_len(nrow(sp))) {
    suppressWarnings(segments(sp[i, 2], se[i, 1], sp[i, 2], se[i, 3], col = col, ...))
    suppressWarnings(segments(sp[i, 2] - length, se[i, 1], sp[i, 2] + length, se[i, 1], col = col, ...))
    suppressWarnings(segments(sp[i, 2] - length, se[i, 3], sp[i, 2] + length, se[i, 3], col = col, ...))
    suppressWarnings(segments(sp[i, 1], se[i, 2], sp[i, 3], se[i, 2], col = col, ...))
    suppressWarnings(segments(sp[i, 1], se[i, 2] + length, sp[i, 1], se[i, 2] - length, col = col, ...))
    suppressWarnings(segments(sp[i, 3], se[i, 2] + length, sp[i, 3], se[i, 2] - length, col = col, ...))
  }
}

# The objects of ci() have their own plot methods
polygon.ci <- function(x, ...) {
  roc_utils_stop_not_confint("polygon", x)
}

arrows.ci <- function(x0, ...) {
  roc_utils_stop_not_confint("arrows", x0)
}

text.ci <- function(x, ...) {
  roc_utils_stop_not_confint("text", x)
}
