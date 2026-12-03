library(pROC)
data(aSAH)

# The CI of ci() and the result of confint with the same bootstrap replicates
both <- function(of, object = r.s100b, ...) {
  set.seed(42)
  ci <- ci(object, of = of, boot.n = 20, progress = "none", ...)
  set.seed(42)
  list(ci = ci, confint = confint(object, of, boot.n = 20, progress = "none", ...))
}

se <- both("se", specificities = seq(0, 1, 0.05))
sp <- both("sp", sensitivities = seq(0, 1, 0.05))
ppv <- both("coords", x = seq(0, 1, 0.05), input = "specificity", ret = "ppv")
th <- both("thresholds", thresholds = c(0.1, 0.2))

# The bars that arrows() draws for a confint result: those of
# graphics::arrows with a flat head at both ends, and 'length' in inches
flat.arrows <- function(x0, y0, x1, y1, length = 0.05, angle = 90, code = 3, ...) {
  graphics::arrows(x0, y0, x1, y1, length = length, angle = angle, code = code, ...)
}

# The points whose intervals have a length, which graphics::arrows draws:
# it skips the others with a warning
with.length <- function(x) {
  confint_rows(x, !x$x %in% x$x[which(x$lower == x$upper)])
}

# The ci.thresholds with its crosses on the points of the curve, not on the
# medians of the bootstrap
th.curve <- th$ci
th.point <- coords(r.s100b, c(0.1, 0.2), ret = c("specificity", "sensitivity"))
th.curve$specificity[, 2] <- th.point$specificity
th.curve$sensitivity[, 2] <- th.point$sensitivity

test_that("arrows draws the bars of a confint result with graphics::arrows", {
  skip_if(getRversion() < "4.1")
  bars <- with.length(se$confint)
  expect_same_figure(
    function() {
      plot(r.s100b)
      arrows(bars, col = "red", lwd = 2)
    },
    function() {
      plot(r.s100b)
      flat.arrows(bars$x, bars$lower, bars$x, bars$upper, col = "red", lwd = 2)
    }
  )
  # horizontal for the specificity at given sensitivities
  bars <- with.length(sp$confint)
  expect_same_figure(
    function() {
      plot(r.s100b)
      arrows(bars)
    },
    function() {
      plot(r.s100b)
      flat.arrows(bars$lower, bars$x, bars$upper, bars$x)
    }
  )
  # another coordinate against x
  bars <- with.length(ppv$confint)
  expect_same_figure(
    function() {
      plot(r.s100b)
      arrows(bars)
    },
    function() {
      plot(r.s100b)
      flat.arrows(bars$x, bars$lower, bars$x, bars$upper)
    }
  )
  # percent curves, with the same caps: length is in inches
  bars <- with.length(both("se", r.s100b.percent, specificities = seq(0, 100, 5))$confint)
  expect_same_figure(
    function() {
      plot(r.s100b.percent)
      arrows(bars)
    },
    function() {
      plot(r.s100b.percent)
      flat.arrows(bars$x, bars$lower, bars$x, bars$upper)
    }
  )
})

test_that("arrows on a confint result takes the arguments of graphics::arrows", {
  skip_if(getRversion() < "4.1")
  bars <- with.length(se$confint)
  expect_identical(formals(pROC:::arrows.confint.roc)[c("length", "angle", "code")], list(length = 0.05, angle = 90, code = 3))
  expect_same_figure(
    function() {
      plot(r.s100b)
      arrows(bars, length = 0.2, angle = 30, code = 2, col = "blue", lty = 2)
      arrows(confint_rows(bars, 1:3), 0.1)
    },
    function() {
      plot(r.s100b)
      graphics::arrows(bars$x, bars$lower, bars$x, bars$upper, length = 0.2, angle = 30, code = 2, col = "blue", lty = 2)
      graphics::arrows(bars$x[1:3], bars$lower[1:3], bars$x[1:3], bars$upper[1:3], length = 0.1, angle = 90, code = 3)
    }
  )
})

# The flat tick of arrows() for an interval without length: the cap of the
# default bar, 'length' inches on each side
tick <- function(x, y, horizontal = FALSE, length = 0.05, ...) {
  if (horizontal) {
    half <- diff(graphics::grconvertY(c(0, length), "inches", "user"))
    graphics::segments(x, y - half, x, y + half, ...)
  } else {
    half <- diff(graphics::grconvertX(c(0, length), "inches", "user"))
    graphics::segments(x - half, y, x + half, y, ...)
  }
}

test_that("arrows draws an interval without length as a flat tick, without a warning", {
  flat <- se$confint$lower == se$confint$upper
  # the sensitivity is always 1 at a specificity of 0
  expect_true(flat[se$confint$x == 0])
  pdf(NULL)
  on.exit(dev.off())
  plot(r.s100b)
  # graphics::arrows skips it with a warning
  expect_gt(length(capture_warnings(flat.arrows(0, 1, 0, 1))), 0)
  expect_no_warning(arrows(se$confint))
  expect_no_warning(arrows(confint_rows(se$confint, flat)))
  # with the default specificities, whatever the resample
  expect_no_warning(arrows(confint(r.s100b, "se", boot.n = 10, progress = "none")))
  expect_no_warning(arrows(confint(r.s100b, "sp", boot.n = 10, progress = "none")))
  # the other warnings of graphics::arrows still come through
  bars <- with.length(se$confint)
  expected <- capture_warnings(flat.arrows(bars$x, bars$lower, bars$x, bars$upper, foo = 1))
  expect_gt(length(expected), 0)
  expect_identical(capture_warnings(arrows(bars, foo = 1)), expected)

  skip_if(getRversion() < "4.1")
  ticks <- se$confint[flat, ]
  expect_same_figure(
    function() {
      plot(r.s100b)
      arrows(se$confint)
    },
    function() {
      plot(r.s100b)
      flat.arrows(bars$x, bars$lower, bars$x, bars$upper)
      tick(ticks$x, ticks$lower)
    }
  )
  # horizontal bars have a vertical tick
  bars <- with.length(sp$confint)
  ticks <- sp$confint[sp$confint$lower == sp$confint$upper, ]
  expect_gt(nrow(ticks), 0)
  expect_same_figure(
    function() {
      plot(r.s100b)
      arrows(sp$confint)
    },
    function() {
      plot(r.s100b)
      flat.arrows(bars$lower, bars$x, bars$upper, bars$x)
      tick(ticks$lower, ticks$x, horizontal = TRUE)
    }
  )
  # the tick is the cap of the default bar, with the length and the graphical
  # parameters of each interval
  bars.se <- with.length(se$confint)
  col <- rep(c("red", "blue", "darkgreen"), 7)
  expect_same_figure(
    function() {
      plot(r.s100b)
      arrows(se$confint, length = 0.1, angle = 30, code = 2, col = col, lwd = 2)
    },
    function() {
      plot(r.s100b)
      graphics::arrows(bars.se$x, bars.se$lower, bars.se$x, bars.se$upper, length = 0.1, angle = 30, code = 2, col = col[!flat], lwd = 2)
      tick(se$confint$x[flat], se$confint$lower[flat], length = 0.1, col = col[flat], lwd = 2)
    }
  )
})

test_that("arrows draws an arm of a cross without length as a tick at the centre", {
  skip_if(getRversion() < "4.1")
  # No control is above 3.5 and no case below 1.5 in any resample
  tied <- roc(c(0, 0, 1, 1), c(1, 3, 2, 4), quiet = TRUE)
  set.seed(42)
  cross <- confint(tied, "thresholds", thresholds = "best", boot.n = 50, progress = "none")
  expect_identical(cross$x, c(1.5, 3.5, 1.5, 3.5))
  expect_identical(cross$parm, rep(c("specificity", "sensitivity"), each = 2))
  expect_identical(cross$lower == cross$upper, c(FALSE, TRUE, TRUE, FALSE))
  centre <- coords(tied, c(1.5, 3.5), ret = c("specificity", "sensitivity"))
  expect_same_figure(
    function() {
      plot(tied)
      arrows(cross, col = "red")
    },
    function() {
      plot(tied)
      # the sensitivity at each specificity, then the specificity at each sensitivity
      flat.arrows(centre$specificity[2], cross$lower[4], centre$specificity[2], cross$upper[4], col = "red")
      tick(centre$specificity[1], cross$lower[3], col = "red")
      flat.arrows(cross$lower[1], centre$sensitivity[1], cross$upper[1], centre$sensitivity[1], col = "red")
      tick(cross$lower[2], centre$sensitivity[2], horizontal = TRUE, col = "red")
    }
  )
})

test_that("polygon draws the band of a confint result as plot draws that of the ci object, without the curve", {
  skip_if(getRversion() < "4.1")
  for (x in list(se, sp)) {
    expect_same_figure(
      function() plot(r.s100b, panel.first = polygon(x$confint, col = "lightblue", border = "red")),
      function() plot(r.s100b, panel.first = plot(x$ci, type = "shape", no.roc = TRUE, col = "lightblue", border = "red"))
    )
  }
  expect_same_figure(
    function() plot(r.s100b, panel.first = polygon(ppv$confint)),
    function() plot(r.s100b, panel.first = plot(ppv$ci, type = "shape"))
  )
  percent <- both("sp", r.s100b.percent, sensitivities = seq(0, 100, 5))
  expect_same_figure(
    function() plot(r.s100b.percent, panel.first = polygon(percent$confint)),
    function() plot(r.s100b.percent, panel.first = plot(percent$ci, type = "shape", no.roc = TRUE))
  )
})

test_that("arrows and polygon draw the rows that a confint result has", {
  skip_if(getRversion() < "4.1")
  half <- confint_rows(se$confint, se$confint$x >= 0.5)
  expect_same_figure(
    function() {
      plot(r.s100b)
      arrows(half)
    },
    function() {
      plot(r.s100b)
      flat.arrows(half$x, half$lower, half$x, half$upper)
    }
  )
  # whatever their order
  expect_same_figure(
    function() plot(r.s100b, panel.first = polygon(confint_rows(se$confint, 21:1))),
    function() plot(r.s100b, panel.first = polygon(se$confint))
  )
})

# The bands of partial AUCs at 21 points, with the vertices they must have on
# a ROC plot: joined to an end of the ROC space only where the range of the
# partial AUC reaches it, when the range is in the coordinate of the points
band <- function(curve, x, specificity, sensitivity) {
  list(curve = curve, x = x, specificity = specificity, sensitivity = sensitivity)
}
at <- function(object, ...) {
  set.seed(42)
  confint(object, ..., boot.n = 20, progress = "none")
}
high <- seq(0.9, 1, 0.005)
bands <- list()
# c(1, 0.9) reaches the specificity 1 only, in any order
x <- at(auc(r.s100b, partial.auc = c(1, 0.9)), "se", specificities = high)
bands$high <- band(r.s100b, x, c(x$x, 1, rev(x$x)), c(x$lower, 0, rev(x$upper)))
x <- at(auc(r.s100b, partial.auc = c(0.9, 1)), "se", specificities = high)
bands$reversed <- band(r.s100b, x, c(x$x, 1, rev(x$x)), c(x$lower, 0, rev(x$upper)))
# a range in the middle reaches no end, and c(0.2, 0) the specificity 0
x <- at(auc(r.s100b, partial.auc = c(0.8, 0.6)), "se", specificities = seq(0.6, 0.8, 0.01))
bands$middle <- band(r.s100b, x, c(x$x, rev(x$x)), c(x$lower, rev(x$upper)))
x <- at(auc(r.s100b, partial.auc = c(0.2, 0)), "se", specificities = seq(0, 0.2, 0.01))
bands$low <- band(r.s100b, x, c(0, x$x, rev(x$x)), c(1, x$lower, rev(x$upper)))
# on the scale of the curve
x <- at(auc(r.s100b.percent, partial.auc = c(100, 90)), "se", specificities = 100 * high)
bands$percent <- band(r.s100b.percent, x, c(x$x, 100, rev(x$x)), c(x$lower, 0, rev(x$upper)))
# the specificity at sensitivities across a range of sensitivities
x <- at(auc(r.s100b, partial.auc = c(1, 0.9), partial.auc.focus = "sensitivity"), "sp", sensitivities = high)
bands$sensitivity <- band(r.s100b, x, c(x$lower, 0, rev(x$upper)), c(x$x, 1, rev(x$x)))
# a smoothed curve, and a curve built with its partial AUC
x <- at(auc(smooth(r.s100b), partial.auc = c(1, 0.9)), "se", specificities = high)
bands$smooth <- band(smooth(r.s100b), x, c(x$x, 1, rev(x$x)), c(x$lower, 0, rev(x$upper)))
x <- at(r.s100b.partial, "se", specificities = high)
bands$curve <- band(r.s100b.partial, x, c(x$x, 1, rev(x$x)), c(x$lower, 0, rev(x$upper)))
# The ends depend on the range, not on the points: points given beyond the
# range are drawn, without the end that the range does not reach
x <- at(auc(r.s100b, partial.auc = c(1, 0.9)), "se", specificities = seq(0.5, 1, 0.025))
bands$beyond <- band(r.s100b, x, c(x$x, 1, rev(x$x)), c(x$lower, 0, rev(x$upper)))
# Both ends, as ever: a full AUC, and a range in the other coordinate
x <- at(auc(r.s100b), "se", specificities = high)
bands$full <- band(r.s100b, x, c(0, x$x, 1, rev(x$x)), c(1, x$lower, 0, rev(x$upper)))
x <- at(auc(r.s100b, partial.auc = c(1, 0.9), partial.auc.focus = "sensitivity"), "se", specificities = high)
bands$other.se <- band(r.s100b, x, c(0, x$x, 1, rev(x$x)), c(1, x$lower, 0, rev(x$upper)))
x <- at(auc(r.s100b, partial.auc = c(1, 0.9)), "sp", sensitivities = high)
bands$other.sp <- band(r.s100b, x, c(1, x$lower, 0, rev(x$upper)), c(0, x$x, 1, rev(x$x)))

test_that("the band of a partial AUC ends at the edge of its range", {
  skip_if(getRversion() < "4.1")
  for (b in bands) {
    expect_same_figure(
      function() plot(b$curve, panel.first = polygon(b$x)),
      # (closed, as the band of plot.ci is)
      function() {
        plot(b$curve, panel.first = graphics::polygon(
          c(b$specificity, b$specificity[1]), c(b$sensitivity, b$sensitivity[1]),
          col = "gainsboro"
        ))
      }
    )
  }
})

test_that("arrows draws the crosses of thresholds on the points of the curve", {
  skip_if(getRversion() < "4.1")
  specificity <- th$confint[th$confint$parm == "specificity", ]
  sensitivity <- th$confint[th$confint$parm == "sensitivity", ]
  expect_same_figure(
    function() {
      plot(r.s100b)
      arrows(th$confint, col = "red")
    },
    function() {
      plot(r.s100b)
      flat.arrows(th.point$specificity, sensitivity$lower, th.point$specificity, sensitivity$upper, col = "red")
      flat.arrows(specificity$lower, th.point$sensitivity, specificity$upper, th.point$sensitivity, col = "red")
    }
  )
  expect_false(identical(th.curve$specificity[, 2], th$ci$specificity[, 2]))
  expect_doppelganger("plot-confint-thresholds", function() {
    plot(r.s100b)
    arrows(th$confint)
  })
})

test_that("the crosses of thresholds are the bounds of the rows, centred on the points of the curve", {
  crosses <- pROC:::roc_utils_confint_points(th$confint, "arrows")
  expect_identical(crosses$kind, "thresholds")
  expect_identical(crosses$specificity, unname(th.curve$specificity))
  expect_identical(crosses$sensitivity, unname(th.curve$sensitivity))
  # the specificity and sensitivity of thresholds from coords too
  set.seed(42)
  x <- confint(r.s100b, "coords", x = c(0.1, 0.2), input = "threshold", ret = c("specificity", "sensitivity"), boot.n = 20, progress = "none")
  from.coords <- pROC:::roc_utils_confint_points(x, "arrows")
  expect_identical(from.coords$kind, "thresholds")
  expect_identical(from.coords$specificity[, 2], th.point$specificity)
  expect_identical(from.coords$sensitivity[, 2], th.point$sensitivity)
  # in any order of the rows
  for (i in list(c(4, 1, 3, 2), 4:1, c(2, 1, 3, 4))) {
    reordered <- pROC:::roc_utils_confint_points(confint_rows(th$confint, i), "arrows")
    by.threshold <- order(reordered$at)
    expect_identical(reordered$specificity[by.threshold, ], crosses$specificity)
    expect_identical(reordered$sensitivity[by.threshold, ], crosses$sensitivity)
  }
  pdf(NULL)
  on.exit(dev.off())
  plot(r.s100b)
  expect_identical(arrows(confint_rows(th$confint, c(4, 1, 3, 2))), confint_rows(th$confint, c(4, 1, 3, 2)))
  # both are needed for each threshold
  msg <- "arrows() needs the specificity and the sensitivity of each threshold."
  expect_error(arrows(confint_rows(th$confint, 1:3)), msg, fixed = TRUE)
  expect_error(arrows(confint_rows(th$confint, c(1, 4))), msg, fixed = TRUE)
  expect_error(arrows(confint_rows(th$confint, c(1:4, 1))), msg, fixed = TRUE)
  expect_error(arrows(confint_rows(th$confint, c(1, 1, 3, 4))), msg, fixed = TRUE)
})

test_that("a threshold given several times has a cross each time, as with plot.ci", {
  crosses <- pROC:::roc_utils_confint_points(th$confint, "arrows")
  # the n-th specificity of a threshold with its n-th sensitivity
  rows <- confint_rows(th$confint, c(1, 2, 3, 4, 2, 4))
  rows$lower[5:6] <- c(0.5, 0.25)
  twice <- pROC:::roc_utils_confint_points(rows, "arrows")
  expect_identical(twice$at, c(0.1, 0.2, 0.2))
  expect_identical(twice$specificity[1:2, ], crosses$specificity)
  expect_identical(twice$sensitivity[1:2, ], crosses$sensitivity)
  expect_identical(twice$specificity[3, 1], 0.5)
  expect_identical(twice$sensitivity[3, 1], 0.25)
  # in any order of the rows
  expect_identical(pROC:::roc_utils_confint_points(confint_rows(rows, c(6, 1:5)), "arrows")$sensitivity[, 1], twice$sensitivity[c(1, 3, 2), 1])
  # two thresholds that print alike are not one threshold given twice
  nearly <- 0.1 * (1 + .Machine$double.eps)
  expect_false(nearly == 0.1)
  expect_identical(as.character(nearly), as.character(0.1))
  rows <- confint_rows(th$confint, 1:4)
  rows$x <- c(0.1, nearly, 0.1, nearly)
  rows$lower <- c(0.1, 0.2, 0.3, 0.4)
  swapped <- pROC:::roc_utils_confint_points(confint_rows(rows, c(1, 2, 4, 3)), "arrows")
  expect_identical(swapped$at, c(0.1, nearly))
  expect_identical(swapped$specificity[, 1], c(0.1, 0.2))
  expect_identical(swapped$sensitivity[, 1], c(0.3, 0.4))
  # from confint, as the ci object
  set.seed(42)
  x <- confint(r.s100b, "thresholds", thresholds = c(0.1, 0.2, 0.2), boot.n = 20, progress = "none")
  set.seed(42)
  ci <- ci(r.s100b, of = "thresholds", thresholds = c(0.1, 0.2, 0.2), boot.n = 20, progress = "none")
  drawn <- pROC:::roc_utils_confint_points(x, "arrows")
  expect_identical(drawn$specificity[, c(1, 3)], unname(ci$specificity[, c(1, 3)]))
  expect_identical(drawn$sensitivity[, c(1, 3)], unname(ci$sensitivity[, c(1, 3)]))
  pdf(NULL)
  on.exit(dev.off())
  plot(r.s100b)
  expect_identical(arrows(x), x)
  skip_if_not_installed("ggplot2", minimum_version = "4.0.0")
  expect_identical(nrow(ggplot2::layer_data(ggroc(r.s100b) + geom_errorbar_confint(x), 2)), 3L)
})

test_that("the specificity and the sensitivity are drawn under their other names", {
  renamed <- function(x, input = unique(x$input), parm = c(tnr = "specificity", tpr = "sensitivity", recall = "sensitivity")) {
    x$input <- input
    x$parm <- unname(parm[x$parm])
    x
  }
  args <- list(boot.n = 20, progress = "none")
  set.seed(42)
  se.syn <- do.call(confint, c(list(r.s100b, "coords", x = seq(0, 1, 0.05), input = "tnr", ret = "tpr"), args))
  set.seed(42)
  sp.syn <- do.call(confint, c(list(r.s100b, "coords", x = seq(0, 1, 0.05), input = "recall", ret = "tnr"), args))
  set.seed(42)
  th.syn <- do.call(confint, c(list(r.s100b, "coords", x = c(0.1, 0.2), input = "threshold", ret = c("tnr", "tpr")), args))
  expect_identical(unique(se.syn$input), "tnr")
  expect_identical(unique(th.syn$parm), c("tnr", "tpr"))
  named <- list(
    se = renamed(se.syn, "specificity"),
    sp = renamed(sp.syn, "sensitivity"),
    thresholds = renamed(th.syn)
  )
  synonyms <- list(se = se.syn, sp = sp.syn, thresholds = th.syn)
  for (kind in names(named)) {
    expect_identical(pROC:::roc_utils_confint_points(named[[kind]], "arrows")$kind, kind)
    expect_identical(pROC:::roc_utils_confint_points(synonyms[[kind]], "arrows"), pROC:::roc_utils_confint_points(named[[kind]], "arrows"))
  }
  # the band of the ROC plot, not that of another coordinate
  expect_identical(pROC:::roc_utils_confint_points(se.syn, "polygon", c("se", "sp", "coords"))$kind, "se")
  pdf(NULL)
  on.exit(dev.off())
  plot(r.s100b)
  expect_error(polygon(th.syn), "polygon() does not draw the confidence intervals of both the specificity and the sensitivity of points of the curve.", fixed = TRUE)
  skip_if_not_installed("ggplot2", minimum_version = "4.0.0")
  for (kind in names(named)) {
    expect_identical(
      ggplot2::layer_data(ggroc(r.s100b) + geom_errorbar_confint(synonyms[[kind]]), 2),
      ggplot2::layer_data(ggroc(r.s100b) + geom_errorbar_confint(named[[kind]]), 2)
    )
  }
})

test_that("the best threshold within a partial AUC is drawn from the confint of the auc object", {
  pauc <- auc(r.s100b, partial.auc = c(1, 0.9))
  set.seed(42)
  x <- confint(pauc, "thresholds", thresholds = "best", boot.n = 20, progress = "none")
  crosses <- pROC:::roc_utils_confint_points(x, "arrows")
  point <- coords(pauc, "best", ret = c("specificity", "sensitivity"))
  expect_identical(crosses$specificity[, 2], point$specificity)
  expect_identical(crosses$sensitivity[, 2], point$sensitivity)
  pdf(NULL)
  on.exit(dev.off())
  plot(r.s100b)
  expect_identical(arrows(x), x)
})

# The best point of a curve with its confidence intervals, and the same
# result as if it had been computed at the threshold of that point: the two
# hold the same cross
best_cross <- function(object, curve = object, ...) {
  set.seed(42)
  best <- confint(object, "coords", x = "best", boot.n = 50, progress = "none", ...)
  point <- coords(object, "best", ret = c("threshold", "specificity", "sensitivity"), ...)
  at.threshold <- confint_rows(best, best$parm != "threshold")
  at.threshold$x <- point$threshold
  list(best = best, point = point, at.threshold = at.threshold)
}

test_that("the best point of a curve is drawn as a cross from a confint result", {
  pair <- c("specificity", "sensitivity")
  cross <- best_cross(r.s100b)
  expect_identical(cross$best$parm, c("threshold", pair))
  crosses <- pROC:::roc_utils_confint_points(cross$best, "arrows")
  expect_identical(crosses$kind, "thresholds")
  # centred on the best point of the curve, between the bounds of the result
  expect_identical(crosses$specificity, cbind(cross$best$lower[2], cross$point$specificity, cross$best$upper[2]))
  expect_identical(crosses$sensitivity, cbind(cross$best$lower[3], cross$point$sensitivity, cross$best$upper[3]))
  # as the cross at the threshold of that point: the threshold itself is not drawn
  expect_identical(crosses[pair], pROC:::roc_utils_confint_points(cross$at.threshold, "arrows")[pair])
  pdf(NULL)
  on.exit(dev.off())
  plot(r.s100b)
  expect_no_warning(expect_identical(arrows(cross$best), cross$best))
  # in any order of the rows
  expect_identical(pROC:::roc_utils_confint_points(confint_rows(cross$best, 3:1), "arrows"), crosses)
  # the point that the best.method and best.weights of the result give
  for (case in list(
    best_cross(r.ndka, best.method = "closest.topleft"),
    best_cross(r.s100b, best.weights = c(3, 0.5)),
    best_cross(r.s100b.percent)
  )) {
    crosses <- pROC:::roc_utils_confint_points(case$best, "arrows")
    expect_identical(crosses$specificity[, 2], case$point$specificity)
    expect_identical(crosses$sensitivity[, 2], case$point$sensitivity)
  }
  default <- coords(r.ndka, "best", ret = pair)
  expect_false(identical(coords(r.ndka, "best", ret = pair, best.method = "closest.topleft"), default))
  expect_false(identical(coords(r.s100b, "best", ret = pair, best.weights = c(3, 0.5)), coords(r.s100b, "best", ret = pair)))
  # other coordinates are not on the axes of the plot
  set.seed(42)
  several <- confint(r.s100b, "coords", x = "best", ret = c(pair, "ppv"), boot.n = 50, progress = "none")
  expect_warning(
    arrows(several),
    "The confint result has the confidence intervals of several coordinates: only those of the specificity and sensitivity are plotted.",
    fixed = TRUE
  )
})

test_that("the cross of the best point is that of graphics::arrows at the point of the curve", {
  skip_if(getRversion() < "4.1")
  cross <- best_cross(r.s100b)
  expect_same_figure(
    function() {
      plot(r.s100b)
      arrows(cross$best, col = "red")
    },
    function() {
      plot(r.s100b)
      flat.arrows(cross$point$specificity, cross$best$lower[3], cross$point$specificity, cross$best$upper[3], col = "red")
      flat.arrows(cross$best$lower[2], cross$point$sensitivity, cross$best$upper[2], cross$point$sensitivity, col = "red")
    }
  )
})

test_that("the best point is searched where the confidence intervals were computed", {
  pair <- c("specificity", "sensitivity")
  # within the partial AUC of an auc object
  pauc <- auc(r.s100b, partial.auc = c(1, 0.9))
  expect_false(identical(coords(pauc, "best", ret = pair), coords(r.s100b, "best", ret = pair)))
  cross <- best_cross(pauc)
  crosses <- pROC:::roc_utils_confint_points(cross$best, "arrows")
  expect_identical(crosses$specificity[, 2], cross$point$specificity)
  expect_identical(crosses$sensitivity[, 2], cross$point$sensitivity)
  # and of a curve that holds one
  cross <- best_cross(r.s100b.partial1)
  expect_identical(pROC:::roc_utils_confint_points(cross$best, "arrows")$specificity[, 2], cross$point$specificity)
  expect_false(identical(cross$point$specificity, coords(r.s100b, "best", ret = pair)$specificity))
  # on a smoothed curve, whose points have no threshold
  s <- smooth(r.s100b)
  set.seed(42)
  best <- confint(s, "coords", x = "best", boot.n = 50, progress = "none")
  expect_identical(unique(best$input), NA_character_)
  point <- coords(s, "best", ret = pair)
  crosses <- pROC:::roc_utils_confint_points(best, "arrows")
  expect_identical(crosses$specificity, cbind(best$lower[1], point$specificity, best$upper[1]))
  expect_identical(crosses$sensitivity, cbind(best$lower[2], point$sensitivity, best$upper[2]))
  pdf(NULL)
  on.exit(dev.off())
  plot(s)
  expect_identical(arrows(best), best)
  # the best point of the curve of an ordered predictor
  set.seed(42)
  best <- confint(r.wfns, "coords", x = "best", best.policy = "omit", boot.n = 50, progress = "none")
  point <- coords(r.wfns, "best", ret = pair)
  expect_identical(pROC:::roc_utils_confint_points(best, "arrows")$sensitivity[, 2], point$sensitivity)
})

test_that("a cross needs one best point, with its specificity and its sensitivity", {
  pair <- c("specificity", "sensitivity")
  # three best points
  ties <- roc(c(0, 0, 1, 1, 0, 1), c(1, 2, 2, 3, 3, 4), quiet = TRUE)
  expect_identical(nrow(coords(ties, "best")), 3L)
  x <- confint(ties, "coords", x = 2.5, input = "threshold", ret = pair, boot.n = 10, progress = "none")
  x$x <- "best"
  pdf(NULL)
  on.exit(dev.off())
  plot(ties)
  expect_error(arrows(x), "arrows() has no point of the curve to centre the cross on: the curve has 3 best points.", fixed = TRUE)
  best <- confint(r.s100b, "coords", x = "best", boot.n = 10, progress = "none")
  expect_error(
    arrows(confint_rows(best, c(2, 2, 3))),
    "arrows() needs the specificity and the sensitivity of each threshold.",
    fixed = TRUE
  )
  # only the points that coords computes confidence intervals at
  best$x <- "all"
  expect_error(arrows(best), "arrows() only draws the confidence intervals at a numeric 'x' or at thresholds of the curve, not 'all'.", fixed = TRUE)
})

test_that("the thresholds of an ordered predictor are drawn from a confint result", {
  set.seed(42)
  x <- confint(r.wfns, "thresholds", boot.n = 10, progress = "none")
  set.seed(42)
  expected <- ci(r.wfns, of = "thresholds", boot.n = 10, progress = "none")
  # as ci records them
  thresholds <- attr(expected, "thresholds")
  attr(thresholds, "coords") <- NULL
  expect_s3_class(x$x, "ordered")
  expect_identical(x$x, rep(thresholds, 2))
  expect_identical(as.character(x$x[order(x$x)]), rep(as.character(thresholds), each = 2))
  point <- coords(r.wfns, thresholds, input = "threshold", ret = c("specificity", "sensitivity"))
  crosses <- pROC:::roc_utils_confint_points(x, "arrows")
  expect_identical(crosses$specificity, unname(cbind(expected$specificity[, 1], point$specificity, expected$specificity[, 3])))
  expect_identical(crosses$sensitivity, unname(cbind(expected$sensitivity[, 1], point$sensitivity, expected$sensitivity[, 3])))
  pdf(NULL)
  on.exit(dev.off())
  plot(r.wfns)
  expect_identical(arrows(with.length(x)), with.length(x))
  # levels given to coords
  set.seed(42)
  x <- confint(r.wfns, "coords", x = c("2", "4"), input = "threshold", ret = c("specificity", "sensitivity"), boot.n = 10, progress = "none")
  expect_identical(arrows(x), x)
  # only at the thresholds of the curve
  x$x <- rep(c("2", "none"), 2)
  expect_error(arrows(x), "arrows() only draws the confidence intervals at a numeric 'x' or at thresholds of the curve, not '2', 'none'.", fixed = TRUE)
})

test_that("arrows and polygon return the confint result, and only add to the plot", {
  pdf(NULL)
  on.exit(dev.off())
  plot(r.s100b)
  expect_identical(arrows(with.length(se$confint)), with.length(se$confint))
  expect_identical(polygon(se$confint), se$confint)
  # the curve is not drawn again
  skip_if_not_installed("vdiffr")
  skip_if(getRversion() < "4.1")
  file <- tempfile(fileext = ".svg")
  on.exit(unlink(file), add = TRUE)
  vdiffr::write_svg(function() {
    plot(r.s100b, col = "red")
    polygon(se$confint)
    arrows(th$confint)
  }, file, title = "figure")
  # (the bars of graphics::arrows are polylines too, in black)
  expect_identical(sum(grepl("<polyline[^>]*#FF0000", readLines(file))), 1L)
})

test_that("polygon on a confint result gives the warnings of graphics::polygon", {
  pdf(NULL)
  on.exit(dev.off())
  plot(r.s100b)
  msg <- "\"colr\" is not a graphical parameter"
  expect_warning(polygon(se$confint, colr = "red"), msg, fixed = TRUE)
  expect_warning(polygon(sp$confint, colr = "red"), msg, fixed = TRUE)
  expect_warning(polygon(ppv$confint, colr = "red"), msg, fixed = TRUE)
  expect_warning(arrows(with.length(se$confint), colr = "red"), msg, fixed = TRUE)
  # not the shape of plot.ci, as released
  expect_warning(plot(se$ci, type = "shape", colr = "red"), NA)
  expect_warning(plot(sp$ci, type = "shape", colr = "red"), NA)
})

test_that("the objects of ci are not drawn by the helpers of confint results", {
  pdf(NULL)
  on.exit(dev.off())
  plot(r.s100b)
  expect_error(
    polygon(se$ci),
    "polygon() draws the confidence intervals of confint(), not an object of class 'ci.se': compute them with confint(), or draw this one with plot().",
    fixed = TRUE
  )
  expect_error(
    arrows(th$ci),
    "arrows() draws the confidence intervals of confint(), not an object of class 'ci.thresholds': compute them with confint(), or draw this one with plot().",
    fixed = TRUE
  )
  expect_error(
    polygon(ci(r.s100b)),
    "polygon() draws the confidence intervals of confint(), not an object of class 'ci.auc': compute them with confint(), or draw this one with plot().",
    fixed = TRUE
  )
  # they keep their own plot
  expect_identical(plot(se$ci), se$ci)
  expect_identical(plot(th$ci), th$ci)
})

test_that("text writes the label of a confint result: the area with the interval of ci", {
  pdf(NULL)
  on.exit(dev.off())
  plot(r.s100b)
  expect_identical(text(confint(r.s100b)), roc_utils_auc_label(auc(r.s100b), ci(r.s100b)))
  expect_identical(text(confint(r.s100b)), "AUC: 0.731 (0.630\u20130.833)")
  expect_identical(
    text(confint(r.s100b, level = 0.9, sides = "lower")),
    roc_utils_auc_label(auc(r.s100b), ci(r.s100b, conf.level = 0.9, sides = "lower"))
  )
  expect_identical(
    text(confint(r.s100b.percent), pattern = "%.1f [%.1f, %.1f]"),
    roc_utils_auc_label(auc(r.s100b.percent), ci(r.s100b.percent), "%.1f [%.1f, %.1f]")
  )
  partial <- auc(r.s100b, partial.auc = c(1, 0.9))
  set.seed(42)
  x <- confint(partial, boot.n = 10, progress = "none")
  set.seed(42)
  expect_identical(text(x, xy = c(0.2, 0.2)), roc_utils_auc_label(partial, ci(partial, boot.n = 10, progress = "none")))
  # the area among the parameters of a fit
  s.s100b <- smooth(r.s100b)
  expect_identical(text(confint(s.s100b)), roc_utils_auc_label(auc(s.s100b), ci(s.s100b)))
  # precision-recall areas
  for (area in list(aupr(r.s100b), auprg(r.s100b))) {
    set.seed(42)
    x <- confint(area, boot.n = 10, progress = "none")
    set.seed(42)
    expect_identical(text(x), roc_utils_auc_label(area, ci(area, boot.n = 10, progress = "none")))
  }
  expect_identical(text(confint(r.s100b, level = 0.9)), roc_utils_auc_label(auc(r.s100b), ci(r.s100b, conf.level = 0.9)))
  # the interval is not given beside the area, where it could be that of another curve
  msg <- "text() has no 'ci' argument: give it the result of confint() itself, as in text(confint(x))."
  expect_error(text(auc(r.s100b), ci = confint(r.s100b)), msg, fixed = TRUE)
  expect_error(text(r.s100b, ci = confint(r.s100b)), msg, fixed = TRUE)
  expect_error(text(s.s100b, ci = ci(s.s100b)), msg, fixed = TRUE)
  expect_error(text(aupr(r.s100b), ci = confint(r.s100b)), msg, fixed = TRUE)
  # nor beside the confint result of another curve, by name or by position
  expect_error(text(confint(r.s100b), ci = confint(r.wfns)), msg, fixed = TRUE)
  expect_error(text(confint(r.s100b), confint(r.wfns)), msg, fixed = TRUE)
  expect_error(text(confint(r.s100b), ci(r.wfns)), msg, fixed = TRUE)
  expect_error(text(se$confint, ci = confint(r.s100b)), msg, fixed = TRUE)
  # a multiclass AUC has no label, and neither has its interval
  expect_error(text(auc(mc.ovo)), "text() does not support 'multiclass.auc' objects.", fixed = TRUE)
  msg <- "text() does not support the confidence interval of 'multiclass.auc' objects."
  expect_error(text(confint(mc.ovo)), msg, fixed = TRUE)
  expect_error(text(confint(auc(mc.uv.ovo), boot.n = 10, progress = "none")), msg, fixed = TRUE)
  # the area is needed
  msg <- "The label needs a confint result with the confidence interval of one area (\"auc\", \"aupr\" or \"auprg\")."
  expect_error(text(se$confint), msg, fixed = TRUE)
  expect_error(geom_text_auc(se$confint), msg, fixed = TRUE)
  expect_error(text(confint(s.s100b, "parameters")), msg, fixed = TRUE)
  expect_error(text(confint_rows(confint(r.s100b), c(1, 1))), msg, fixed = TRUE)
  unnamed <- confint(r.s100b)
  unnamed$parm <- NULL
  expect_error(text(unnamed), msg, fixed = TRUE)
})

test_that("the points of a curve are needed to draw a confint result", {
  pdf(NULL)
  on.exit(dev.off())
  plot(r.s100b)
  msg <- "arrows() draws the confidence intervals at points of a curve: a confint result with the columns 'input', 'x', 'parm', 'lower' and 'upper'."
  expect_error(arrows(confint(r.s100b)), msg, fixed = TRUE)
  expect_error(arrows(confint(aupr(r.s100b), boot.n = 10, progress = "none")), msg, fixed = TRUE)
  columns <- se$confint
  columns$input <- columns$parm <- NULL
  expect_error(arrows(columns), msg, fixed = TRUE)
  expect_error(
    polygon(confint(r.s100b)),
    "polygon() draws the confidence intervals at points of a curve: a confint result with the columns 'input', 'x', 'parm', 'lower' and 'upper'.",
    fixed = TRUE
  )
  inputs <- se$confint
  inputs$input[1] <- "sensitivity"
  expect_error(arrows(inputs), "arrows() draws the confidence intervals of one 'input' at a time.", fixed = TRUE)
  expect_error(arrows(confint_rows(se$confint, 0)), "arrows() has no confidence interval to draw: the confint result has no rows.", fixed = TRUE)
  # the bars and the band are at numbers on an axis: a named point has none
  best <- confint(r.s100b, "coords", x = "best", boot.n = 10, progress = "none")
  expect_error(
    arrows(confint_rows(best, best$parm == "sensitivity")),
    "arrows() only draws the confidence intervals at a numeric 'x' or at thresholds of the curve, not 'best'.",
    fixed = TRUE
  )
  expect_error(
    polygon(confint_rows(best, best$parm == "sensitivity")),
    "polygon() only draws the confidence intervals at a numeric 'x' or at thresholds of the curve, not 'best'.",
    fixed = TRUE
  )
  # no input with the best point of a smoothed curve
  best <- confint(smooth(r.s100b), "coords", x = "best", boot.n = 10, progress = "none")
  expect_error(
    polygon(confint_rows(best, best$parm == "sensitivity")),
    "polygon() needs the 'input' of the points, which the confint result does not have (NA).",
    fixed = TRUE
  )
  best$x <- 0.5
  expect_error(arrows(best), "arrows() needs the 'input' of the points, which the confint result does not have (NA).", fixed = TRUE)
  # what each helper draws
  msg <- "polygon() does not draw the confidence intervals of both the specificity and the sensitivity of points of the curve."
  expect_error(polygon(th$confint), msg, fixed = TRUE)
  # with the row of the threshold itself too
  with.threshold <- confint(r.s100b, "coords", x = c(0.1, 0.2), input = "threshold", ret = c("threshold", "specificity", "sensitivity"), boot.n = 10, progress = "none")
  expect_identical(unique(with.threshold$parm), c("threshold", "specificity", "sensitivity"))
  expect_error(polygon(with.threshold), msg, fixed = TRUE)
  expect_identical(pROC:::roc_utils_confint_points(with.threshold, "arrows")$kind, "thresholds")
  expect_error(polygon(confint(r.s100b, "coords", x = "best", boot.n = 10, progress = "none")), msg, fixed = TRUE)
  # only the first coordinate, as for a ci.coords
  set.seed(42)
  several <- confint(r.s100b, "coords", x = seq(0, 1, 0.05), input = "specificity", ret = c("ppv", "npv"), boot.n = 20, progress = "none")
  expect_warning(arrows(several), "The confint result has the confidence intervals of several coordinates: only those of the ppv are plotted.", fixed = TRUE)
})

test_that("the ggplot2 layers check what a confint result holds", {
  skip_if_not_installed("ggplot2", minimum_version = "4.0.0")
  expect_error(geom_ribbon_confint(confint(r.s100b)), "geom_ribbon_confint() draws the confidence intervals at points of a curve", fixed = TRUE)
  msg <- "geom_ribbon_confint() does not draw the confidence intervals of both the specificity and the sensitivity of points of the curve."
  expect_error(geom_ribbon_confint(th$confint), msg, fixed = TRUE)
  with.threshold <- confint(r.s100b, "coords", x = c(0.1, 0.2), input = "threshold", ret = c("threshold", "specificity", "sensitivity"), boot.n = 10, progress = "none")
  expect_error(geom_ribbon_confint(with.threshold), msg, fixed = TRUE)
  expect_error(geom_errorbar_confint(ppv$confint), "geom_errorbar_confint() does not draw the confidence intervals of the ppv at points given by their specificity.", fixed = TRUE)
  expect_error(
    geom_errorbar_confint(confint(r.s100b, "coords", x = c(0.5, 0.6), input = "sensitivity", ret = c("ppv", "npv"), boot.n = 10, progress = "none")),
    "geom_errorbar_confint() does not draw the confidence intervals of the ppv and npv at points given by their sensitivity.",
    fixed = TRUE
  )
  expect_error(geom_errorbar_ci(confint_rows(se$confint, 0)), "geom_errorbar_confint() has no confidence interval to draw: the confint result has no rows.", fixed = TRUE)
  # a subset and stacked results are plain data frames
  expect_error(
    geom_ribbon_confint(se$confint[se$confint$x >= 0.5, ]),
    "geom_ribbon_confint() draws the confidence intervals of confint(), not an object of class 'data.frame': a subset or rbind() of a result of confint() is a plain data frame.",
    fixed = TRUE
  )
  expect_error(
    geom_errorbar_ci(rbind(se$confint, se$confint)),
    "geom_errorbar_confint() draws the confidence intervals of confint(), not an object of class 'data.frame': a subset or rbind() of a result of confint() is a plain data frame.",
    fixed = TRUE
  )
})

test_that("geom_ribbon_confint and geom_errorbar_confint draw what the confint result holds", {
  skip_if_not_installed("ggplot2", minimum_version = "4.0.0")
  expect_equal(layer_geom_classes(ggroc(r.s100b) + geom_ribbon_confint(se$confint)), c("GeomPolygon", "GeomLine"))
  expect_equal(layer_geom_classes(ggroc(r.s100b) + geom_errorbar_confint(se$confint)), c("GeomLine", "GeomRocErrorbar"))
  # the bars of the sensitivity and of the specificity, on both x axes
  bars <- ggplot2::layer_data(ggroc(r.s100b) + geom_errorbar_confint(se$confint), 2)
  expect_equal(-bars$x, se$confint$x) # the reversed axis of ggroc
  expect_equal(bars[c("ymin", "ymax")], data.frame(ymin = se$confint$lower, ymax = se$confint$upper))
  bars <- ggplot2::layer_data(ggroc(r.s100b, legacy.axes = TRUE) + geom_errorbar_confint(se$confint, colour = "red"), 2)
  expect_equal(bars$x, 1 - se$confint$x)
  expect_identical(unique(bars$colour), "red")
  bars <- ggplot2::layer_data(ggroc(r.s100b) + geom_errorbar_confint(sp$confint), 2)
  expect_equal(bars$y, sp$confint$x)
  expect_equal(data.frame(lower = -bars$xmin, upper = -bars$xmax), data.frame(lower = sp$confint$lower, upper = sp$confint$upper))
  bars <- ggplot2::layer_data(ggroc(r.s100b, legacy.axes = TRUE) + geom_errorbar_confint(sp$confint), 2)
  expect_equal(data.frame(lower = 1 - bars$xmax, upper = 1 - bars$xmin), data.frame(lower = sp$confint$lower, upper = sp$confint$upper))
  # the rows that are there, and a percent curve
  half <- confint_rows(se$confint, se$confint$x >= 0.5)
  expect_equal(-ggplot2::layer_data(ggroc(r.s100b) + geom_errorbar_confint(half), 2)$x, half$x)
  percent <- both("se", r.s100b.percent, specificities = seq(0, 100, 5))$confint
  band <- (ggroc(r.s100b.percent) + geom_ribbon_confint(percent))@layers[[1]]$data
  expect_equal(band$specificity, c(0, percent$x, 100, rev(percent$x)))
  expect_equal(band$sensitivity, c(100, percent$lower, 0, rev(percent$upper)))
  # the band of other coordinates against x, on a precision-recall plot
  pr <- both("coords", r.wfns, x = seq(0, 1, .05), input = "recall", ret = "precision")$confint
  p <- ggroc(aupr(r.wfns)) + geom_ribbon_confint(pr)
  expect_equal(layer_geom_classes(p), c("GeomPolygon", "GeomLine"))
  expect_equal(p@layers[[1]]$data, data.frame(x = c(pr$x, rev(pr$x)), y = c(pr$lower, rev(pr$upper))))
  # lists of results, named as the curves
  p <- ggroc(list(a = r.s100b, b = r.ndka)) + geom_ribbon_ci(list(a = se$confint, b = confint_rows(se$confint, 21:1)))
  expect_equal(layer_geom_classes(p), c("GeomPolygon", "GeomPolygon", "GeomLine"))
  expect_identical(as.character(unique(p@layers[[1]]$data$name)), "a")
  expect_identical(as.character(unique(p@layers[[2]]$data$name)), "b")
  expect_equal(p@layers[[2]]$data[c("specificity", "sensitivity")], p@layers[[1]]$data[c("specificity", "sensitivity")])
})

test_that("the ribbon of a partial AUC ends at the edge of its range", {
  skip_if_not_installed("ggplot2", minimum_version = "4.0.0")
  for (b in bands) {
    ribbon <- (ggroc(b$curve) + geom_ribbon_confint(b$x))@layers[[1]]$data
    expect_identical(ribbon$specificity, b$specificity)
    expect_identical(ribbon$sensitivity, b$sensitivity)
    expect_identical(ribbon[["1-specificity"]], ifelse(b$curve$percent, 100, 1) - b$specificity)
  }
  # at the 11 points across the range that confint takes by default
  x <- confint(auc(r.s100b, partial.auc = c(1, 0.9)), "se", boot.n = 10, progress = "none")
  expect_warning(p <- ggroc(r.s100b) + geom_ribbon_confint(x), "Low definition shape")
  expect_identical(p@layers[[1]]$data$specificity, c(x$x, 1, rev(x$x)))
  expect_identical(p@layers[[1]]$data$sensitivity, c(x$lower, 0, rev(x$upper)))
})

test_that("geom_errorbar_confint draws the crosses of thresholds on the points of the curve", {
  skip_if_not_installed("ggplot2", minimum_version = "4.0.0")
  crosses <- ggplot2::layer_data(ggroc(r.s100b) + geom_errorbar_confint(th$confint), 2)
  expect_equal(-crosses$x, th.point$specificity) # the reversed axis of ggroc
  expect_equal(crosses$ymin, unname(th$ci$sensitivity[, 1]))
  expect_equal(crosses$ymax, unname(th$ci$sensitivity[, 3]))
  horizontal <- ggplot2::layer_data(ggroc(r.s100b) + geom_errorbar_confint(th$confint), 3)
  expect_equal(horizontal$y, th.point$sensitivity)
  expect_equal(-horizontal$xmin, unname(th$ci$specificity[, 1]))
  expect_equal(-horizontal$xmax, unname(th$ci$specificity[, 3]))
  # in any order of the rows, and for the thresholds of an ordered predictor
  expect_identical(ggplot2::layer_data(ggroc(r.s100b) + geom_errorbar_confint(confint_rows(th$confint, c(4, 1, 3, 2))), 2)[c("x", "ymin", "ymax")], crosses[c("x", "ymin", "ymax")])
  set.seed(42)
  ordered <- confint(r.wfns, "thresholds", boot.n = 10, progress = "none")
  expect_equal(
    -ggplot2::layer_data(ggroc(r.wfns) + geom_errorbar_confint(ordered), 2)$x,
    coords(r.wfns, ordered$x[ordered$parm == "specificity"], input = "threshold", ret = "specificity")$specificity
  )
  expect_ggroc_doppelganger("geom-errorbar-confint-thresholds", function() {
    print(ggroc(r.s100b) + geom_errorbar_confint(th$confint) + geom_roc_threshold(r.s100b, thresholds = c(0.1, 0.2)))
  })
})

test_that("geom_errorbar_confint draws the cross of the best point of a curve", {
  skip_if_not_installed("ggplot2", minimum_version = "4.0.0")
  cross <- best_cross(r.s100b)
  p <- ggroc(r.s100b) + geom_errorbar_confint(cross$best)
  expect_equal(layer_geom_classes(p), c("GeomLine", "GeomRocErrorbar", "GeomRocErrorbar"))
  vertical <- ggplot2::layer_data(p, 2)
  expect_equal(-vertical$x, cross$point$specificity) # the reversed axis of ggroc
  expect_equal(vertical[c("ymin", "ymax")], data.frame(ymin = cross$best$lower[3], ymax = cross$best$upper[3]))
  horizontal <- ggplot2::layer_data(p, 3)
  expect_equal(horizontal$y, cross$point$sensitivity)
  expect_equal(data.frame(lower = -horizontal$xmin, upper = -horizontal$xmax), data.frame(lower = cross$best$lower[2], upper = cross$best$upper[2]))
  # as the cross at the threshold of that point, with the alias too
  at.threshold <- ggroc(r.s100b) + geom_errorbar_ci(cross$at.threshold)
  expect_identical(ggplot2::layer_data(at.threshold, 2), vertical)
  expect_identical(ggplot2::layer_data(at.threshold, 3), horizontal)
  # within a partial AUC, and on a smoothed curve
  pauc <- best_cross(auc(r.s100b, partial.auc = c(1, 0.9)))
  expect_equal(-ggplot2::layer_data(ggroc(r.s100b) + geom_errorbar_confint(pauc$best), 2)$x, pauc$point$specificity)
  s <- smooth(r.s100b)
  set.seed(42)
  smoothed <- confint(s, "coords", x = "best", boot.n = 50, progress = "none")
  expect_equal(
    ggplot2::layer_data(ggroc(s) + geom_errorbar_confint(smoothed), 3)$y,
    coords(s, "best", ret = "sensitivity")$sensitivity
  )
  # a cross has no band, and the band is at numbers on an axis
  expect_error(
    geom_ribbon_confint(cross$best),
    "geom_ribbon_confint() does not draw the confidence intervals of both the specificity and the sensitivity of points of the curve.",
    fixed = TRUE
  )
  expect_error(
    geom_ribbon_confint(confint_rows(cross$best, cross$best$parm == "sensitivity")),
    "geom_ribbon_confint() only draws the confidence intervals at a numeric 'x' or at thresholds of the curve, not 'best'.",
    fixed = TRUE
  )
})

test_that("geom_text_auc writes the label of a confint result: the area with the interval of ci", {
  skip_if_not_installed("ggplot2", minimum_version = "4.0.0")
  label <- function(layer) ggplot2::layer_data(ggroc(r.s100b) + layer, 2)$label
  expect_identical(label(geom_text_auc(confint(r.s100b))), roc_utils_auc_label(auc(r.s100b), ci(r.s100b)))
  expect_identical(label(geom_text_auc(confint(r.s100b, sides = "upper"))), roc_utils_auc_label(auc(r.s100b), ci(r.s100b, sides = "upper")))
  expect_identical(label(geom_text_auc(confint(r.s100b, level = 0.9))), roc_utils_auc_label(auc(r.s100b), ci(r.s100b, conf.level = 0.9)))
  # placed and styled as the label of the area
  placed <- function(p) ggplot2::layer_data(p, 2)[c("x", "y", "hjust", "vjust", "colour")]
  expect_identical(
    placed(ggroc(r.s100b) + geom_text_auc(confint(r.s100b), x = 0.4, colour = "red")),
    placed(ggroc(r.s100b) + geom_text_auc(auc(r.s100b), x = 0.4, colour = "red"))
  )
  # a precision-recall-gain area
  prg <- auprg(r.s100b)
  set.seed(42)
  x <- confint(prg, boot.n = 10, progress = "none")
  set.seed(42)
  expected <- ci(prg, boot.n = 10, progress = "none")
  p <- ggroc(prg) + geom_text_auc(x)
  expect_identical(ggplot2::layer_data(p, 2)$label, roc_utils_auc_label(prg, expected))
  expect_identical(placed(p), placed(ggroc(prg) + geom_text_auc(prg)))
})
