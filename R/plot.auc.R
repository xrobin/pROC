# Internal drawing helpers shared by plot.roc.basic.roc (R/plot.roc.R) and the
# exported add-on functions below, so both produce identical output by
# construction: plot.roc(auc.polygon=TRUE, max.auc.polygon=TRUE, print.auc=TRUE)
# and max_polygon()/polygon()/text() draw exactly the same shapes.

roc_utils_draw_max_auc_polygon <- function(auc, col = "#EEEEEE", lty = par("lty"),
                                           density = NULL, angle = 45, border = NULL, ...) {
  percent <- attr(auc, "percent")
  partial.auc <- attr(auc, "partial.auc")
  partial.auc.focus <- attr(auc, "partial.auc.focus")
  if (identical(partial.auc, FALSE)) {
    map.y <- c(0, 1, 1, 0) * ifelse(percent, 100, 1)
    map.x <- c(1, 1, 0, 0) * ifelse(percent, 100, 1)
  } else if (partial.auc.focus == "sensitivity") {
    map.y <- c(partial.auc[2], partial.auc[2], partial.auc[1], partial.auc[1])
    map.x <- c(0, 1, 1, 0) * ifelse(percent, 100, 1)
  } else {
    map.y <- c(0, 1, 1, 0) * ifelse(percent, 100, 1)
    map.x <- c(partial.auc[2], partial.auc[2], partial.auc[1], partial.auc[1])
  }
  graphics::polygon(map.x, map.y, col = col, lty = lty, border = border, density = density, angle = angle, ...)
  invisible(NULL)
}

roc_utils_draw_auc_polygon <- function(roc, auc, col = "gainsboro", lty = par("lty"),
                                       density = NULL, angle = 45, border = NULL, ...) {
  partial.auc <- attr(auc, "partial.auc")
  partial.auc.focus <- attr(auc, "partial.auc.focus")
  se <- sort(roc$sensitivities, decreasing = TRUE)
  sp <- sort(roc$specificities, decreasing = FALSE)

  if (identical(partial.auc, FALSE)) {
    graphics::polygon(c(sp, 0), c(se, 0), col = col, lty = lty, border = border, density = density, angle = angle, ...)
    return(invisible(NULL))
  }

  if (partial.auc.focus == "sensitivity") {
    x.all <- rev(se)
    y.all <- rev(sp)
  } else {
    x.all <- sp
    y.all <- se
  }
  # find the SEs and SPs in the interval
  in.window <- roc_utils_partial_auc_window(x.all, partial.auc)
  x.int <- x.all[in.window]
  y.int <- y.all[in.window]
  # if a limit is not exactly present in the curve, interpolate it
  upper <- roc_utils_interpolate_partial_auc_boundary(x.all, y.all, partial.auc[1])
  if (!is.null(upper)) {
    x.int <- c(x.int, upper$x)
    y.int <- c(y.int, upper$y)
  }
  lower <- roc_utils_interpolate_partial_auc_boundary(x.all, y.all, partial.auc[2])
  if (!is.null(lower)) {
    x.int <- c(lower$x, x.int)
    y.int <- c(lower$y, y.int)
  }
  # anchor to baseline
  x.int <- c(partial.auc[2], x.int, partial.auc[1])
  y.int <- c(0, y.int, 0)
  if (partial.auc.focus == "sensitivity") {
    # for SE, invert x and y again
    graphics::polygon(y.int, x.int, col = col, lty = lty, border = border, density = density, angle = angle, ...)
  } else {
    graphics::polygon(x.int, y.int, col = col, lty = lty, border = border, density = density, angle = angle, ...)
  }
  invisible(NULL)
}

# The AUC label of text.auc, plot.roc(print.auc = TRUE), geom_text_auc and
# geom_text_confint. 'ci' is the CI of 'auc': its bounds first and third,
# and its 'sides' attribute.
roc_utils_auc_label <- function(auc, ci = NULL, pattern = NULL) {
  percent <- attr(auc, "percent")
  partial.auc <- attr(auc, "partial.auc")
  has.ci <- !is.null(ci)
  if (is.null(pattern)) {
    number <- ifelse(percent, "%.1f%%", "%.3f")
    name <- if (inherits(auc, c("aupr", "auprg"))) {
      roc_utils_pr_labels(class(auc))$area
    } else if (identical(partial.auc, FALSE)) {
      "AUC"
    } else {
      "Partial AUC"
    }
    pattern <- paste0(name, ": ", number)
    # A one-sided CI shows its bound only, in ASCII: pdf() has no glyph for >=
    if (has.ci && identical(attr(ci, "sides"), "lower")) {
      return(sprintf(paste0(pattern, " (>", number, ")"), auc, ci[1]))
    } else if (has.ci && identical(attr(ci, "sides"), "upper")) {
      return(sprintf(paste0(pattern, " (<", number, ")"), auc, ci[3]))
    } else if (has.ci) {
      pattern <- paste0(pattern, " (", number, "\u2013", number, ")")
    }
  }
  if (has.ci) {
    sprintf(pattern, auc, ci[1], ci[3])
  } else {
    sprintf(pattern, auc)
  }
}

# 'label' and 'percent' come after '...' so that they are only matched
# exactly: 'lab' in the '...' of plot.roc is the graphical parameter
roc_utils_draw_auc_text <- function(xy = NULL, adj = c(0, 1), col = par("col"),
                                    cex = par("cex"), ..., label, percent) {
  if (is.null(xy)) {
    xy <- c(ifelse(percent, 50, .5), ifelse(percent, 50, .5))
  }
  text(xy[1], xy[2], labels = label, adj = adj, cex = cex, col = col, ...)
  invisible(label)
}

# polygon() and arrows(): pROC's generics over the functions of the graphics
# package, as var, cov and smooth over those of stats. The default methods
# are the graphics functions. They dispatch on the first argument of these
# functions, by its name too: polygon(col = "red", x = ...) draws 'x'.

polygon <- function(x, ...) {
  UseMethod("polygon")
}

polygon.default <- function(x, ...) {
  graphics::polygon(x, ...)
}

arrows <- function(x0, ...) {
  UseMethod("arrows")
}

arrows.default <- function(x0, ...) {
  graphics::arrows(x0, ...)
}

# polygon() of an area: the AUC (or partial AUC) area. Supersedes
# plot.roc(auc.polygon = TRUE); the base graphics twin of geom_polygon_auc().

polygon.basic.auc <- function(x, col = "gainsboro", lty = par("lty"), density = NULL,
                              angle = 45, border = NULL, ...) {
  roc_utils_stop_if_no_device("polygon")
  roc <- roc_utils_curve_of_area(x)
  roc_utils_draw_auc_polygon(roc, x, col = col, lty = lty, density = density, angle = angle, border = border, ...)
  invisible(x)
}

polygon.basic.roc <- function(x, ...) {
  roc_utils_stop_if_no_auc(x)
  polygon(roc_utils_auc_with_curve(x), ...)
  invisible(x)
}

polygon.multiclass.auc <- function(x, ...) {
  stop("polygon() does not support 'multiclass.auc' objects.")
}

polygon.mv.multiclass.auc <- polygon.multiclass.auc

# max_polygon(): the 100% (or partial) max-area rectangle. Supersedes
# plot.roc(max.auc.polygon = TRUE); the base graphics twin of geom_polygon_max_auc().

max_polygon <- function(x, ...) {
  UseMethod("max_polygon")
}

max_polygon.basic.auc <- function(x, col = "#EEEEEE", ...) {
  roc_utils_stop_if_no_device("max_polygon")
  roc_utils_draw_max_auc_polygon(x, col = col, ...)
  invisible(x)
}

max_polygon.basic.roc <- function(x, ...) {
  roc_utils_stop_if_no_auc(x)
  max_polygon(x$auc, ...)
  invisible(x)
}

max_polygon.multiclass.auc <- function(x, ...) {
  stop("max_polygon() does not support 'multiclass.auc' objects.")
}

max_polygon.mv.multiclass.auc <- max_polygon.multiclass.auc

# points() methods: the thresholds. Supersedes plot.roc(print.thres = ...).
# The base graphics twin of geom_roc_threshold().

points.basic.roc <- function(x, thresholds = "best", pattern = NULL, pch = 20,
                             adj = c(-.05, 1.25), col = "black", cex = par("cex"),
                             pattern.cex = cex, best.method = c("youden", "closest.topleft"),
                             best.weights = c(1, 0.5), ...) {
  roc_utils_stop_if_no_device("points")
  co <- roc_utils_marked_thresholds(x, thresholds, best.method, best.weights)
  roc_utils_draw_thresholds(x, co,
    pattern = pattern, pch = pch, adj = adj, col = col, cex = cex,
    pattern.cex = pattern.cex, ...
  )
  invisible(x)
}

# The points 'co' of the curve 'roc' and their labels. Shared by points() and
# plot.roc(print.thres = ...): '...' goes to both points() and text()
roc_utils_draw_thresholds <- function(roc, co, pattern, pch, adj, col, cex, pattern.cex, ...) {
  if (nrow(co) > 0) {
    labels <- roc_utils_threshold_labels(pattern, co$threshold, co$specificity, co$sensitivity, roc$percent)
    points(co$specificity, co$sensitivity, pch = pch, cex = cex, col = col, ...)
    text(co$specificity, co$sensitivity, labels = labels, adj = adj, cex = pattern.cex, col = col, ...)
  }
}

points.basic.auc <- function(x, ...) {
  # The curve, with the (partial) AUC specification of the auc object
  roc <- roc_utils_with_auc(x)
  points(roc, ...)
  invisible(x)
}

# text() methods: the AUC (+ CI) label. Supersedes plot.roc(print.auc = TRUE).
# An area gives its label, and the CI of an area (a result of confint) the
# label with the interval: one object, so that the area and the interval
# cannot be those of two curves.

text.basic.auc <- function(x, pattern = NULL, xy = NULL, adj = c(0, 1),
                           col = par("col"), cex = par("cex"), ...) {
  roc_utils_stop_if_ci_argument("text", "text", pattern, ...)
  roc_utils_text_area(x, pattern = pattern, xy = xy, adj = adj, col = col, cex = cex, ...)
}

text.basic.roc <- function(x, ...) {
  roc_utils_stop_if_no_auc(x)
  text.basic.auc(x$auc, ...)
}

# The label of the area 'x' with its CI 'ci'. The label of a PR area ends at
# 'xy' (text.aupr).
roc_utils_text_area <- function(x, ci = NULL, pattern = NULL, xy = NULL,
                                adj = if (inherits(x, c("aupr", "auprg"))) c(1, 1) else c(0, 1),
                                col = par("col"), cex = par("cex"), ...) {
  roc_utils_stop_if_no_device("text")
  label <- roc_utils_auc_label(x, ci, pattern)
  invisible(roc_utils_draw_auc_text(xy = xy, adj = adj, col = col, cex = cex, ..., label = label, percent = attr(x, "percent")))
}

# 'ci' is not an argument of the labels of an area: in '...' it would reach
# the graphical parameters, where it is ignored. Neither is the interval
# given by position, after the area: 'second' is the argument it would be.
# 'takes' is the function that writes the label of a result of confint().
roc_utils_stop_if_ci_argument <- function(fun, takes, second, ...) {
  if ("ci" %in% names(list(...)) || inherits(second, c("ci", "confint.roc"))) {
    stop(sprintf("%s() has no 'ci' argument: give the result of confint() by itself, as in %s(confint(x)).", fun, takes), call. = FALSE)
  }
}

text.multiclass.auc <- function(x, ...) {
  stop("text() does not support 'multiclass.auc' objects.")
}

text.mv.multiclass.auc <- text.multiclass.auc
