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

plot.ci.thresholds <- function(x, length = .01 * ifelse(attr(x, "roc")$percent, 100, 1), col = par("fg"), ...) {
  roc_utils_stop_if_no_device("plot.ci.thresholds")
  bounds <- cbind(x$specificity, x$sensitivity)
  apply(bounds, 1, function(x, ...) {
    suppressWarnings(segments(x[2], x[4], x[2], x[6], col = col, ...))
    suppressWarnings(segments(x[2] - length, x[4], x[2] + length, x[4], col = col, ...))
    suppressWarnings(segments(x[2] - length, x[6], x[2] + length, x[6], col = col, ...))
    suppressWarnings(segments(x[1], x[5], x[3], x[5], col = col, ...))
    suppressWarnings(segments(x[1], x[5] + length, x[1], x[5] - length, col = col, ...))
    suppressWarnings(segments(x[3], x[5] + length, x[3], x[5] - length, col = col, ...))
  }, ...)
  invisible(x)
}

plot.ci.sp <- function(x, type = c("bars", "shape"), length = .01 * ifelse(attr(x, "roc")$percent, 100, 1), col = ifelse(type == "bars", par("fg"), "gainsboro"), no.roc = FALSE, ...) {
  roc_utils_stop_if_no_device("plot.ci.sp")
  type <- match.arg(type)
  if (type == "bars") {
    sapply(1:dim(x)[1], function(n, ...) {
      se <- attr(x, "sensitivities")[n]
      suppressWarnings(segments(x[n, 1], se, x[n, 3], se, col = col, ...))
      suppressWarnings(segments(x[n, 1], se - length, x[n, 1], se + length, col = col, ...))
      suppressWarnings(segments(x[n, 3], se - length, x[n, 3], se + length, col = col, ...))
    }, ...)
  } else {
    if (length(x[, 1]) < 15) {
      warning("Low definition shape.")
    }
    # Draw the band by increasing sensitivity, whatever order the CI was computed in
    o <- order(attr(x, "sensitivities"))
    suppressWarnings(polygon(c(1 * ifelse(attr(x, "roc")$percent, 100, 1), x[o, 1], 0, rev(x[o, 3]), 1 * ifelse(attr(x, "roc")$percent, 100, 1)), c(0, attr(x, "sensitivities")[o], 1 * ifelse(attr(x, "roc")$percent, 100, 1), rev(attr(x, "sensitivities")[o]), 0), col = col, ...))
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
    sapply(1:dim(x)[1], function(n, ...) {
      sp <- attr(x, "specificities")[n]
      suppressWarnings(segments(sp, x[n, 1], sp, x[n, 3], col = col, ...))
      suppressWarnings(segments(sp - length, x[n, 1], sp + length, x[n, 1], col = col, ...))
      suppressWarnings(segments(sp - length, x[n, 3], sp + length, x[n, 3], col = col, ...))
    }, ...)
  } else {
    if (length(x[, 1]) < 15) {
      warning("Low definition shape.")
    }
    # Draw the band by increasing specificity, whatever order the CI was computed in
    o <- order(attr(x, "specificities"))
    suppressWarnings(polygon(c(0, attr(x, "specificities")[o], 1 * ifelse(attr(x, "roc")$percent, 100, 1), rev(attr(x, "specificities")[o]), 0), c(1 * ifelse(attr(x, "roc")$percent, 100, 1), x[o, 1], 0, rev(x[o, 3]), 1 * ifelse(attr(x, "roc")$percent, 100, 1)), col = col, ...))
    if (!no.roc) {
      plot(attr(x, "roc"), add = TRUE)
    }
  }
  invisible(x)
}

# polygon_ci(): the ci.se/ci.sp band, matching plot.ci(type = "shape"),
# always drawn with no.roc = TRUE so it never redraws the curve (and so
# never loses a custom col/lwd) -- the panel.first-safe counterpart to
# polygon_auc()/polygon_max_auc(). ci.thresholds has no band to draw, as
# in geom_polygon_ci().

polygon_ci <- function(x, ...) {
  UseMethod("polygon_ci")
}

polygon_ci.ci.se <- function(x, col = "gainsboro", ...) {
  roc_utils_stop_if_no_device("polygon_ci")
  plot.ci.se(x, type = "shape", col = col, no.roc = TRUE, ...)
  invisible(x)
}

polygon_ci.ci.sp <- function(x, col = "gainsboro", ...) {
  roc_utils_stop_if_no_device("polygon_ci")
  plot.ci.sp(x, type = "shape", col = col, no.roc = TRUE, ...)
  invisible(x)
}

polygon_ci.ci.coords <- function(x, col = "gainsboro", ...) {
  roc_utils_stop_if_no_device("polygon_ci")
  plot.ci.coords(x, type = "shape", col = col, ...)
  invisible(x)
}

plot.ci.coords <- function(x, type = c("bars", "shape"), length = NULL, col = ifelse(type == "bars", par("fg"), "gainsboro"), ...) {
  roc_utils_stop_if_no_device("plot.ci.coords")
  type <- match.arg(type)
  roc_utils_ci_coords_plot_check(x)
  if (is.null(length)) {
    x_range <- range(attr(x, "x"))
    length <- (x_range[2] - x_range[1]) / length(attr(x, "x")) / 5
    if (!is.finite(length) || length == 0) {
      # Single x: no range to scale on, use 1% of the plot's x axis
      length <- abs(diff(par("usr")[1:2])) / 100
    }
  }
  if (type == "bars") {
    x_val <- attr(x, "x")
    suppressWarnings(segments(x_val, x[[1]][, 1], x_val, x[[1]][, 3], col = col, ...))
    suppressWarnings(segments(x_val - length, x[[1]][, 1], x_val + length, x[[1]][, 1], col = col, ...))
    suppressWarnings(segments(x_val - length, x[[1]][, 3], x_val + length, x[[1]][, 3], col = col, ...))
  } else {
    band <- roc_utils_ci_coords_band(x)
    suppressWarnings(polygon(band$x, band$y, col = col, ...))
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

# The vertices of the band of the first coordinate of a ci.coords
roc_utils_ci_coords_band <- function(x) {
  if (length(x[[1]][, 1]) < 15) {
    warning("Low definition shape.", call. = FALSE)
  }
  # Draw the band by increasing x, whatever order the CI was computed in
  o <- order(attr(x, "x"))
  data.frame(x = c(attr(x, "x")[o], rev(attr(x, "x")[o])), y = c(x[[1]][o, 1], rev(x[[1]][o, 3])))
}

# Draw a ci.coords on the axes of a ROC plot (x = specificity, y = sensitivity)
# with plot.ci.coords. It draws attr(x, "x") horizontally and the first 'ret'
# vertically, which maps onto the ROC axes only for the sensitivity at given
# specificities. Other coordinates are skipped with a warning.
roc_utils_plot_ci_coords_on_roc <- function(x, type, col, ...) {
  ret.se <- NA
  if (attr(x, "input") %in% c("specificity", "tnr")) {
    ret.se <- intersect(names(x), c("sensitivity", "tpr", "recall"))[1]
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

# The plotting helpers of the results of confint ("confint.roc"). They draw
# what the data frame has in its columns: its rows are shaped as the object
# of ci() that the drawing methods of that kind of CI take, and drawn by
# these methods.

plot.confint.roc <- function(x, ...) {
  plot(roc_utils_confint_points(x, "plot"), ...)
  invisible(x)
}

polygon_ci.confint.roc <- function(x, ...) {
  polygon_ci(roc_utils_confint_points(x, "polygon_ci", c("se", "sp", "coords")), ...)
  invisible(x)
}

geom_polygon_ci.confint.roc <- function(data, ...) {
  geom_polygon_ci(roc_utils_confint_points(data, "geom_polygon_ci", c("se", "sp", "coords")), ...)
}

geom_errorbar_ci.confint.roc <- function(data, ...) {
  geom_errorbar_ci(roc_utils_confint_points(data, "geom_errorbar_ci", c("se", "sp", "thresholds")), ...)
}

text.confint.roc <- function(x, ...) {
  text(roc_utils_confint_area(x), ...)
}

geom_text_auc.confint.roc <- function(data, ...) {
  geom_text_auc(roc_utils_confint_area(data), ...)
}

# The CIs at the points of a curve of a confint.roc, for the helper 'by' that
# draws the 'kinds' of CI: what the columns hold decides the kind.
# - "se", the sensitivity at given specificities, and "sp", the specificity
#   at given sensitivities, are drawn on the axes of a ROC curve;
# - "thresholds", the specificity and sensitivity of thresholds of the curve
#   (not numbers on the curve of an ordered predictor), are crosses centred
#   on the points of the curve, whatever the order of the rows;
# - "coords", any other coordinate at a numeric 'x', is drawn against 'x'
#   (the first coordinate only, as for a ci.coords).
roc_utils_confint_points <- function(x, by, kinds = c("se", "sp", "thresholds", "coords")) {
  if (!all(c("input", "x", "parm", "lower", "upper") %in% names(x))) {
    stop(sprintf("%s() draws the confidence intervals at points of a curve: a confint result with the columns 'input', 'x', 'parm', 'lower' and 'upper'.", by), call. = FALSE)
  }
  input <- unique(x$input)
  parm <- unique(x$parm)
  if (nrow(x) == 0) {
    stop(sprintf("%s() has no confidence interval to draw: the confint result has no rows.", by), call. = FALSE)
  }
  if (anyNA(input)) {
    stop(sprintf("%s() needs the 'input' of the points, which the confint result does not have (NA).", by), call. = FALSE)
  }
  if (length(input) != 1) {
    stop(sprintf("%s() draws the confidence intervals of one 'input' at a time.", by), call. = FALSE)
  }
  kind <- if (input == "specificity" && identical(parm, "sensitivity")) {
    "se"
  } else if (input == "sensitivity" && identical(parm, "specificity")) {
    "sp"
  } else if (input == "threshold" && setequal(parm, c("specificity", "sensitivity"))) {
    "thresholds"
  } else {
    "coords"
  }
  if (!kind %in% kinds) {
    stop(sprintf(
      "%s() does not draw the confidence intervals of the %s at given %s.", by,
      paste(parm, collapse = " and "), sub("y$", "ies", sub("d$", "ds", input))
    ), call. = FALSE)
  }
  roc <- attr(x, "roc")
  # x is on an axis, or a threshold of the curve
  drawable <- if (kind == "thresholds" && roc_utils_is_ordered_roc(roc)) {
    all(as.character(x$x) %in% levels(roc$thresholds))
  } else {
    is.numeric(x$x)
  }
  if (!drawable) {
    stop(sprintf(
      "%s() only draws the confidence intervals at a numeric 'x' or at thresholds of the curve, not '%s'.",
      by, paste(unique(x$x), collapse = "', '")
    ), call. = FALSE)
  }
  bounds <- function(rows, centre = NA_real_) {
    cbind(x$lower[rows], centre, x$upper[rows], deparse.level = 0)
  }
  if (kind == "se") {
    ci <- structure(bounds(TRUE), specificities = x$x, class = c("ci.se", "ci", "matrix", "array"))
  } else if (kind == "sp") {
    ci <- structure(bounds(TRUE), sensitivities = x$x, class = c("ci.sp", "ci", "matrix", "array"))
  } else if (kind == "thresholds") {
    sp <- which(x$parm == "specificity")
    se <- which(x$parm == "sensitivity")
    thresholds <- x$x[sp]
    # the sensitivity of each threshold, in any order of the rows
    se <- se[match(thresholds, x$x[se])]
    if (length(sp) != sum(x$parm == "sensitivity") || anyNA(se) || anyDuplicated(thresholds)) {
      stop(sprintf("%s() needs the specificity and the sensitivity of each threshold.", by), call. = FALSE)
    }
    centre <- coords(roc, thresholds, input = "threshold", ret = c("specificity", "sensitivity"))
    ci <- structure(
      list(specificity = bounds(sp, centre$specificity), sensitivity = bounds(se, centre$sensitivity)),
      thresholds = thresholds, class = c("ci.thresholds", "ci", "list")
    )
  } else {
    if (length(parm) > 1) {
      warning(sprintf("The confint result has the confidence intervals of several coordinates: only those of the %s are plotted.", parm[1]), call. = FALSE)
    }
    first <- x$parm == parm[1]
    ci <- structure(
      stats::setNames(list(bounds(first)), parm[1]),
      input = input, x = x$x[first], ret = parm[1], class = c("ci.coords", "ci", "list")
    )
  }
  attr(ci, "roc") <- roc
  ci
}

# The CI of the area of a confint.roc, as the ci object the labels take: the
# row of the area whose object the data frame keeps
roc_utils_confint_area <- function(x) {
  area <- intersect(c("auc", "aupr", "auprg"), x$parm)
  if (!all(c("parm", "lower", "upper") %in% names(x)) || "input" %in% names(x) ||
    length(area) != 1 || sum(x$parm == area) != 1 || is.null(attr(x, area))) {
    stop("The label needs a confint result with the confidence interval of one area (\"auc\", \"aupr\" or \"auprg\").", call. = FALSE)
  }
  row <- which(x$parm == area)
  ci <- structure(c(x$lower[row], NA, x$upper[row]), sides = attr(x, "sides"), class = c(paste0("ci.", area), "ci", "numeric"))
  attr(ci, area) <- attr(x, area)
  ci
}
