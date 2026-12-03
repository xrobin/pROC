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

# The released plot() methods of the objects of ci(). The drawings of the
# bands are shared with polygon() on the results of confint() below: the
# internal routines take the points and their bounds.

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

# The band of the CI of the sensitivity at the specificities 'at', or of the
# specificity at the sensitivities 'at' ('horizontal'), on the axes of a ROC
# plot: closed through the two ends of the curve, and drawn by increasing
# 'at' whatever order the CI was computed in. 'corners' tells whether it is
# joined to the end of the ROC space where 'at' is 0, and to the one where it
# is 1 (or 100): where it is not, it stops at its last point.
roc_utils_roc_band <- function(at, lower, upper, percent, horizontal = FALSE, corners = c(TRUE, TRUE)) {
  one <- ifelse(percent, 100, 1)
  o <- order(at)
  along <- c(if (corners[1]) 0, at[o], if (corners[2]) one, rev(at[o]))
  across <- c(if (corners[1]) one, lower[o], if (corners[2]) 0, rev(upper[o]))
  if (horizontal) {
    list(specificity = across, sensitivity = along)
  } else {
    list(specificity = along, sensitivity = across)
  }
}

roc_utils_draw_roc_band <- function(at, lower, upper, percent, col, horizontal = FALSE, ..., corners = c(TRUE, TRUE)) {
  band <- roc_utils_roc_band(at, lower, upper, percent, horizontal, corners)
  # (closed, as it has always been drawn)
  graphics::polygon(c(band$specificity, band$specificity[1]), c(band$sensitivity, band$sensitivity[1]), col = col, ...)
}

# The vertices of the band of a coordinate between 'lower' and 'upper' at
# 'at', drawn by increasing 'at' whatever order the CI was computed in
roc_utils_band <- function(at, lower, upper) {
  if (length(at) < 15) {
    warning("Low definition shape.", call. = FALSE)
  }
  o <- order(at)
  data.frame(x = c(at[o], rev(at[o])), y = c(lower[o], rev(upper[o])))
}

# A band through few points looks like the polygon it is. The warning is
# that of the function that draws it.
roc_utils_warn_low_definition <- function(n) {
  if (n < 15) {
    warning(simpleWarning("Low definition shape.", call = sys.call(-1)))
  }
}

##########  The results of confint  ##########

# polygon() and arrows() draw what the data frame has in its columns: the
# band, and the bars or crosses, of the confidence intervals at points of a
# curve. They only add to a plot, and never draw the curve again: the band
# goes under the curve from plot.roc(panel.first = ).
# The bars and crosses are drawn by graphics::arrows(), with its arguments:
# 'length' is in inches, and 'angle' and 'code' default to the flat heads at
# both ends of an error bar. 0.05 inch is the cap that plot() draws for the
# objects of ci() on a 7 x 7 inch device.

polygon.confint.roc <- function(x, col = "gainsboro", ...) {
  roc_utils_stop_if_no_device("polygon")
  ci <- roc_utils_confint_points(x, "polygon", c("se", "sp", "coords"))
  if (ci$kind == "coords") {
    band <- roc_utils_band(ci$at, ci$lower, ci$upper)
    graphics::polygon(band$x, band$y, col = col, ...)
  } else {
    roc_utils_warn_low_definition(length(ci$at))
    roc_utils_draw_roc_band(ci$at, ci$lower, ci$upper, ci$percent, col = col, horizontal = ci$kind == "sp", ..., corners = ci$corners)
  }
  invisible(x)
}

arrows.confint.roc <- function(x0, length = 0.05, angle = 90, code = 3, ...) {
  roc_utils_stop_if_no_device("arrows")
  ci <- roc_utils_confint_points(x0, "arrows")
  if (ci$kind == "thresholds") {
    sp <- ci$specificity
    se <- ci$sensitivity
    roc_utils_arrows(sp[, 2], se[, 1], se[, 3], horizontal = FALSE, length = length, angle = angle, code = code, ...)
    roc_utils_arrows(se[, 2], sp[, 1], sp[, 3], horizontal = TRUE, length = length, angle = angle, code = code, ...)
  } else {
    roc_utils_arrows(ci$at, ci$lower, ci$upper, horizontal = ci$kind == "sp", length = length, angle = angle, code = code, ...)
  }
  invisible(x0)
}

# The bars from 'lower' to 'upper' at the positions 'at' of the other axis,
# drawn by graphics::arrows() with its arguments. It skips an arrow without
# length with a warning: an interval with equal bounds is drawn as the flat
# cap of the default bar instead, 'length' inches on each side, as plot()
# draws it for the objects of ci(). The graphical parameters in ... are
# recycled over the bars, as graphics::arrows() does.
roc_utils_arrows <- function(at, lower, upper, horizontal, length, angle, code, ...) {
  flat <- lower == upper
  flat <- !is.na(flat) & flat
  # A line between two points given along the bars and across them
  draw <- function(fun, i, along0, across0, along1, across1, ...) {
    xy <- if (horizontal) list(along0, across0, along1, across1) else list(across0, along0, across1, along1)
    par <- lapply(list(...), function(p) if (length(p) > 1) rep_len(p, length(flat))[i] else p)
    do.call(fun, c(xy, par))
  }
  if (!all(flat)) {
    i <- !flat
    draw(graphics::arrows, i, lower[i], at[i], upper[i], at[i], length = length, angle = angle, code = code, ...)
  }
  if (any(flat)) {
    # Inches as the device draws them. xinch() and yinch() use par("pin"),
    # which is no longer that of the plot once plot.roc() has put back the
    # margins it draws with.
    convert <- if (horizontal) graphics::grconvertY else graphics::grconvertX
    half <- diff(convert(c(0, length), "inches", "user"))
    draw(graphics::segments, flat, lower[flat], at[flat] - half, lower[flat], at[flat] + half, ...)
  }
}

# The objects of ci() have their own plot methods
polygon.ci <- function(x, ...) {
  roc_utils_stop_not_confint("polygon", x)
}

arrows.ci <- function(x0, ...) {
  roc_utils_stop_not_confint("arrows", x0)
}

# The CI of an AUC is printed by plot.roc(print.auc = TRUE) from the curve
# that stores it; the CIs of the other areas have no label of their own.
text.ci <- function(x, ...) {
  released <- if (inherits(x, "ci.auc")) "print the one stored in a curve with plot(print.auc = TRUE)"
  roc_utils_stop_not_confint("text", x, released)
}

# No ggplot2 layer draws the objects of ci()
geom_text_auc.ci <- function(data, ...) {
  roc_utils_stop_not_confint("geom_text_auc", data, NULL)
}

# 'released' is how an object of ci() is drawn, if it is.
roc_utils_stop_not_confint <- function(by, x, released = "draw this one with plot()") {
  stop(sprintf(
    "%s() draws the confidence intervals of confint(), not an object of class '%s'%s.", by, class(x)[1],
    if (inherits(x, "ci")) {
      paste0(": compute them with confint()", if (!is.null(released)) paste0(", or ", released))
    } else if (is.data.frame(x)) {
      ": a subset or rbind() of a result of confint() is a plain data frame"
    } else {
      ""
    }
  ), call. = FALSE)
}

text.confint.roc <- function(x, pattern = NULL, ...) {
  roc_utils_stop_if_ci_argument("text", pattern, ...)
  ci <- roc_utils_confint_area(x, "text")
  roc_utils_text_area(roc_utils_ci_area(ci), ci = ci, pattern = pattern, ...)
}

geom_text_auc.confint.roc <- function(data, x = NULL, ...) {
  roc_utils_stop_if_ci_argument("geom_text_auc", x, ...)
  ci <- roc_utils_confint_area(data, "geom_text_auc")
  ggroc_text_area(roc_utils_ci_area(ci), ci = ci, x = x, ...)
}

# The CIs at the points of a curve of a confint.roc, for the helper 'by' that
# draws the 'kinds' of CI: what the columns hold decides the kind. The
# specificity and the sensitivity are those under any of their names
# (roc_utils_is_specificity, roc_utils_is_sensitivity).
# - "se", the sensitivity at given specificities, and "sp", the specificity
#   at given sensitivities, are drawn on the axes of a ROC curve;
# - "thresholds", the specificity and sensitivity of points of the curve, are
#   crosses centred on these points (roc_utils_confint_centre), whatever the
#   order of the rows. The points are given by their threshold, or named
#   ("best"), in which case a smoothed curve has no 'input'. The threshold
#   itself is not drawn, and other coordinates are left out with a warning.
#   A threshold given several times has as many crosses;
# - "coords", any other coordinate at a numeric 'x', is drawn against 'x'
#   (the first coordinate only, as for a ci.coords).
# Returns the kind, whether the curve is in percent, and the points 'at' with
# their 'lower' and 'upper' bounds; for thresholds, the 'specificity' and
# 'sensitivity' of each with the lower bound, the point of the curve and the
# upper bound in columns; for "se" and "sp", the 'corners' of their band
# (roc_utils_confint_corners).
roc_utils_confint_points <- function(x, by, kinds = c("se", "sp", "thresholds", "coords")) {
  if (!all(c("input", "x", "parm", "lower", "upper") %in% names(x))) {
    stop(sprintf("%s() draws the confidence intervals at points of a curve: a confint result with the columns 'input', 'x', 'parm', 'lower' and 'upper'.", by), call. = FALSE)
  }
  input <- unique(x$input)
  parm <- unique(x$parm)
  if (nrow(x) == 0) {
    stop(sprintf("%s() has no confidence interval to draw: the confint result has no rows.", by), call. = FALSE)
  }
  # The specificity and the sensitivity, under any of their names
  sp.name <- parm[roc_utils_is_specificity(parm)][1]
  se.name <- parm[roc_utils_is_sensitivity(parm)][1]
  named <- length(input) == 1 && is.na(input) && !is.numeric(x$x)
  crosses <- !is.na(sp.name) && !is.na(se.name) && (identical(input, "threshold") || named)
  if (anyNA(input) && !crosses) {
    stop(sprintf("%s() needs the 'input' of the points, which the confint result does not have (NA).", by), call. = FALSE)
  }
  if (length(input) != 1) {
    stop(sprintf("%s() draws the confidence intervals of one 'input' at a time.", by), call. = FALSE)
  }
  kind <- if (crosses) {
    "thresholds"
  } else if (roc_utils_is_specificity(input) && length(parm) == 1 && !is.na(se.name)) {
    "se"
  } else if (roc_utils_is_sensitivity(input) && length(parm) == 1 && !is.na(sp.name)) {
    "sp"
  } else {
    "coords"
  }
  if (!kind %in% kinds) {
    stop(if (kind == "thresholds") {
      sprintf("%s() does not draw the confidence intervals of both the specificity and the sensitivity of points of the curve.", by)
    } else {
      sprintf(
        "%s() does not draw the confidence intervals of the %s at points given by their %s.", by,
        paste(parm, collapse = " and "), input
      )
    }, call. = FALSE)
  }
  roc <- attr(x, "roc")
  ci <- list(kind = kind, percent = isTRUE(roc$percent))
  if (kind == "thresholds") {
    left.out <- setdiff(parm, c(sp.name, se.name, "threshold"))
    if (length(left.out)) {
      warning("The confint result has the confidence intervals of several coordinates: only those of the specificity and sensitivity are plotted.", call. = FALSE)
    }
    sp <- which(x$parm == sp.name)
    se <- which(x$parm == se.name)
    thresholds <- x$x[sp]
    # the sensitivity of each threshold, in any order of the rows: the n-th
    # one of a threshold given several times. The thresholds are matched as
    # they are (exactly), each to its number among the distinct ones.
    distinct <- unique(x$x[c(sp, se)])
    nth <- function(i) {
      threshold <- match(x$x[i], distinct)
      (ave(threshold, threshold, FUN = seq_along) - 1) * length(distinct) + threshold
    }
    paired <- match(nth(sp), nth(se))
    if (length(sp) != length(se) || anyNA(paired)) {
      stop(sprintf("%s() needs the specificity and the sensitivity of each threshold.", by), call. = FALSE)
    }
    se <- se[paired]
    centre <- roc_utils_confint_centre(x, thresholds, by)
    ci$at <- thresholds
    ci$specificity <- cbind(x$lower[sp], centre$specificity, x$upper[sp], deparse.level = 0)
    ci$sensitivity <- cbind(x$lower[se], centre$sensitivity, x$upper[se], deparse.level = 0)
  } else {
    if (!is.numeric(x$x)) {
      stop(roc_utils_confint_not_drawable(by, x$x), call. = FALSE)
    }
    if (length(parm) > 1) {
      warning(sprintf("The confint result has the confidence intervals of several coordinates: only those of the %s are plotted.", parm[1]), call. = FALSE)
    }
    first <- x$parm == parm[1]
    ci$at <- x$x[first]
    ci$lower <- x$lower[first]
    ci$upper <- x$upper[first]
    if (kind != "coords") {
      ci$corners <- roc_utils_confint_corners(x, kind, ci$percent)
    }
  }
  ci
}

# The ends of the ROC space that the band of the "se" or "sp" CIs of the
# confint.roc 'x' is joined to (the 'corners' of roc_utils_roc_band): both,
# unless the result is that of a partial AUC (roc_utils_confint_partial)
# whose range is in the coordinate the points are given in. The band of such
# a result ends with the range: it is only joined to the ends that the range
# reaches, whatever the points.
roc_utils_confint_corners <- function(x, kind, percent) {
  auc <- attr(x, "auc")
  focus <- c(se = "specificity", sp = "sensitivity")[[kind]]
  if (!isTRUE(has.partial.auc.auc(auc)) || !identical(attr(auc, "partial.auc.focus"), focus)) {
    return(c(TRUE, TRUE))
  }
  range(attr(auc, "partial.auc")) == c(0, if (percent) 100 else 1)
}

roc_utils_confint_not_drawable <- function(by, at) {
  sprintf(
    "%s() only draws the confidence intervals at a numeric 'x' or at thresholds of the curve, not '%s'.",
    by, paste(unique(at), collapse = "', '")
  )
}

# The points of the curve that the CIs of the confint.roc 'x' at 'at' are of:
# the centres of the crosses. Thresholds of the curve (levels on the curve of
# an ordered predictor, not numbers) are its points. The "best" point is
# searched as ci.coords searched it: on the curve, or within the partial AUC
# kept with the result (roc_utils_confint_partial), with its best.method and
# best.weights. It must be one point: with several best points (best.policy
# "omit" or "random" of ci.coords) there is no centre.
roc_utils_confint_centre <- function(x, at, by) {
  roc <- attr(x, "roc")
  pair <- c("specificity", "sensitivity")
  thresholds <- if (roc_utils_is_ordered_roc(roc)) as.character(at) %in% levels(roc$thresholds) else rep(is.numeric(at), length(at))
  best <- !thresholds & as.character(at) == "best"
  if (!all(thresholds | best)) {
    stop(roc_utils_confint_not_drawable(by, at), call. = FALSE)
  }
  centre <- data.frame(specificity = rep(NA_real_, length(at)), sensitivity = NA_real_)
  if (any(thresholds)) {
    centre[thresholds, ] <- coords(roc, at[thresholds], input = "threshold", ret = pair)
  }
  if (any(best)) {
    source <- if (is.null(attr(x, "auc"))) roc else attr(x, "auc")
    settings <- attributes(x)[intersect(c("best.method", "best.weights"), names(attributes(x)))]
    point <- do.call(coords, c(list(source, x = "best", ret = pair), settings))
    if (nrow(point) != 1) {
      stop(sprintf("%s() has no point of the curve to centre the cross on: the curve has %d best points.", by, nrow(point)), call. = FALSE)
    }
    centre[best, ] <- point[rep(1, sum(best)), ]
  }
  centre
}

# The CI of the area of a confint.roc, as the ci object the labels take: the
# row of the area whose object the data frame keeps. The helper 'by' has no
# label for a multiclass AUC, nor for its CI.
roc_utils_confint_area <- function(x, by) {
  area <- intersect(c("auc", "aupr", "auprg"), x$parm)
  if (!all(c("parm", "lower", "upper") %in% names(x)) || "input" %in% names(x) ||
    length(area) != 1 || sum(x$parm == area) != 1 || is.null(attr(x, area))) {
    stop("The label needs a confint result with the confidence interval of one area (\"auc\", \"aupr\" or \"auprg\").", call. = FALSE)
  }
  if (inherits(attr(x, area), c("multiclass.auc", "mv.multiclass.auc"))) {
    stop(sprintf("%s() does not support the confidence interval of 'multiclass.auc' objects.", by), call. = FALSE)
  }
  row <- which(x$parm == area)
  ci <- structure(c(x$lower[row], NA, x$upper[row]), sides = attr(x, "sides"), class = c(paste0("ci.", area), "ci", "numeric"))
  attr(ci, area) <- attr(x, area)
  ci
}
