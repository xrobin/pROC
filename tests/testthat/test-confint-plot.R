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

# The ci.thresholds with its crosses on the points of the curve, not on the
# medians of the bootstrap
th.curve <- th$ci
th.point <- coords(r.s100b, c(0.1, 0.2), ret = c("specificity", "sensitivity"))
th.curve$specificity[, 2] <- th.point$specificity
th.curve$sensitivity[, 2] <- th.point$sensitivity

test_that("plot draws a confint result as the ci object", {
  skip_if(getRversion() < "4.1")
  for (x in list(se, sp, ppv)) {
    for (type in c("bars", "shape")) {
      expect_same_figure(
        function() {
          plot(r.s100b)
          plot(x$confint, type = type, col = "red", lwd = 2)
        },
        function() {
          plot(r.s100b)
          plot(x$ci, type = type, col = "red", lwd = 2)
        }
      )
    }
  }
  # percent curves, and the arguments of the plot of a ci.se
  percent <- both("se", r.s100b.percent, specificities = seq(0, 100, 5))
  expect_same_figure(
    function() {
      plot(r.s100b.percent)
      plot(percent$confint, type = "shape", no.roc = TRUE)
      plot(percent$confint, length = 2)
    },
    function() {
      plot(r.s100b.percent)
      plot(percent$ci, type = "shape", no.roc = TRUE)
      plot(percent$ci, length = 2)
    }
  )
  pdf(NULL)
  on.exit(dev.off())
  plot(r.s100b)
  expect_identical(plot(se$confint), se$confint)
})

test_that("plot draws the rows of a confint result", {
  skip_if(getRversion() < "4.1")
  half <- se$ci[11:21, ]
  attributes(half) <- c(attributes(half), attributes(se$ci)[c("class", "roc")])
  attr(half, "specificities") <- attr(se$ci, "specificities")[11:21]
  expect_same_figure(
    function() {
      plot(r.s100b)
      plot(se$confint[se$confint$x >= 0.5, ])
    },
    function() {
      plot(r.s100b)
      plot(half)
    }
  )
})

test_that("plot draws the crosses of thresholds on the points of the curve", {
  skip_if(getRversion() < "4.1")
  expect_same_figure(
    function() {
      plot(r.s100b)
      plot(th$confint, col = "red")
    },
    function() {
      plot(r.s100b)
      plot(th.curve, col = "red")
    }
  )
  expect_false(identical(th.curve$specificity[, 2], th$ci$specificity[, 2]))
  expect_doppelganger("plot-confint-thresholds", function() {
    plot(r.s100b)
    plot(th$confint)
  })
  # the specificity and sensitivity of thresholds from coords too
  set.seed(42)
  x <- confint(r.s100b, "coords", x = c(0.1, 0.2), input = "threshold", ret = c("specificity", "sensitivity"), boot.n = 20, progress = "none")
  crosses <- pROC:::roc_utils_confint_points(x, "plot")
  expect_identical(class(crosses), class(th$ci))
  expect_identical(crosses$specificity[, 2], th.point$specificity)
  expect_identical(crosses$sensitivity[, 2], th.point$sensitivity)
})

test_that("polygon_ci draws a confint result as the ci object", {
  skip_if(getRversion() < "4.1")
  for (x in list(se, sp, ppv)) {
    expect_same_figure(
      function() plot(r.s100b, panel.first = polygon_ci(x$confint, col = "lightblue")),
      function() plot(r.s100b, panel.first = polygon_ci(x$ci, col = "lightblue"))
    )
  }
  pdf(NULL)
  on.exit(dev.off())
  plot(r.s100b)
  expect_identical(polygon_ci(se$confint), se$confint)
  expect_error(polygon_ci(th$confint), "polygon_ci() does not draw the confidence intervals of the specificity and sensitivity at given thresholds.", fixed = TRUE)
})

test_that("text writes the label of a confint result as that of the ci object", {
  pdf(NULL)
  on.exit(dev.off())
  plot(r.s100b)
  expect_identical(text(confint(r.s100b)), text(ci(r.s100b)))
  expect_identical(text(confint(r.s100b)), "AUC: 0.731 (0.630–0.833)")
  expect_identical(text(confint(r.s100b, level = 0.9, sides = "lower")), text(ci(r.s100b, conf.level = 0.9, sides = "lower")))
  expect_identical(text(confint(r.s100b.percent), pattern = "%.1f [%.1f, %.1f]"), text(ci(r.s100b.percent), pattern = "%.1f [%.1f, %.1f]"))
  partial <- auc(r.s100b, partial.auc = c(1, 0.9))
  set.seed(42)
  x <- confint(partial, boot.n = 10, progress = "none")
  set.seed(42)
  expect_identical(text(x, xy = c(0.2, 0.2)), text(ci(partial, boot.n = 10, progress = "none"), xy = c(0.2, 0.2)))
  # the area among the parameters of a fit
  s.s100b <- smooth(r.s100b)
  expect_identical(text(confint(s.s100b)), text(ci(s.s100b)))
  # precision-recall areas
  for (area in list(aupr(r.s100b), auprg(r.s100b))) {
    set.seed(42)
    x <- confint(area, boot.n = 10, progress = "none")
    set.seed(42)
    expect_identical(text(x), text(ci(area, boot.n = 10, progress = "none")))
  }
  # as the ci of text(auc) and text(roc)
  expect_identical(text(r.s100b, ci = confint(r.s100b, level = 0.9)), text(r.s100b, ci = ci(r.s100b, conf.level = 0.9)))
  expect_identical(text(auc(r.s100b), ci = confint(r.s100b)), text(auc(r.s100b), ci = ci(r.s100b)))
  # the area is needed
  msg <- "The label needs a confint result with the confidence interval of one area (\"auc\", \"aupr\" or \"auprg\")."
  expect_error(text(se$confint), msg, fixed = TRUE)
  expect_error(text(confint(s.s100b, "parameters")), msg, fixed = TRUE)
  expect_error(text(rbind(confint(r.s100b), confint(aupr(r.s100b), boot.n = 10, progress = "none"))), msg, fixed = TRUE)
  expect_error(text(confint(r.s100b)[, c("lower", "upper")]), msg, fixed = TRUE)
})

test_that("the points of a curve are needed to plot a confint result", {
  pdf(NULL)
  on.exit(dev.off())
  plot(r.s100b)
  msg <- "plot() draws the confidence intervals at points of a curve: a confint result with the columns 'input', 'x', 'parm', 'lower' and 'upper'."
  expect_error(plot(confint(r.s100b)), msg, fixed = TRUE)
  expect_error(plot(confint(aupr(r.s100b), boot.n = 10, progress = "none")), msg, fixed = TRUE)
  expect_error(plot(se$confint[, c("x", "lower", "upper")]), msg, fixed = TRUE)
  expect_error(plot(rbind(se$confint, sp$confint)), "plot() draws the confidence intervals of one 'input' at a time.", fixed = TRUE)
  best <- confint(r.s100b, "coords", x = "best", best.policy = "random", boot.n = 10, progress = "none")
  expect_error(plot(best), "Only confidence intervals at a numeric 'x' can be plotted, not 'best'.", fixed = TRUE)
  expect_error(plot(th$confint[1:3, ]), "plot() needs the specificity and the sensitivity of each threshold.", fixed = TRUE)
  # only the first coordinate, as for a ci.coords
  set.seed(42)
  several <- confint(r.s100b, "coords", x = seq(0, 1, 0.05), input = "specificity", ret = c("ppv", "npv"), boot.n = 20, progress = "none")
  expect_warning(plot(several), "The confint result has the confidence intervals of several coordinates: only those of the ppv are plotted.", fixed = TRUE)
})

test_that("geom_polygon_ci and geom_errorbar_ci draw a confint result as the ci object", {
  skip_if_not_installed("ggplot2", minimum_version = "4.0.0")
  for (x in list(se, sp)) {
    expect_same_figure(
      function() print(ggroc(r.s100b) + geom_polygon_ci(x$confint, fill = "#1c61b6", alpha = 0.5)),
      function() print(ggroc(r.s100b) + geom_polygon_ci(x$ci, fill = "#1c61b6", alpha = 0.5))
    )
    expect_same_figure(
      function() print(ggroc(r.s100b, legacy.axes = TRUE) + geom_errorbar_ci(x$confint, colour = "red")),
      function() print(ggroc(r.s100b, legacy.axes = TRUE) + geom_errorbar_ci(x$ci, colour = "red"))
    )
  }
  expect_equal(layer_geom_classes(ggroc(r.s100b) + geom_polygon_ci(se$confint)), c("GeomPolygon", "GeomLine"))
  expect_equal(layer_geom_classes(ggroc(r.s100b) + geom_errorbar_ci(se$confint)), c("GeomLine", "GeomErrorbar"))
  # the band of other coordinates, on a precision-recall plot
  pr <- both("coords", r.wfns, x = seq(0, 1, .05), input = "recall", ret = "precision")
  expect_same_figure(
    function() print(ggroc(aupr(r.wfns)) + geom_polygon_ci(pr$confint)),
    function() print(ggroc(aupr(r.wfns)) + geom_polygon_ci(pr$ci))
  )
  # lists of results
  expect_same_figure(
    function() print(ggroc(list(a = r.s100b, b = r.s100b)) + geom_polygon_ci(list(a = se$confint, b = se$confint))),
    function() print(ggroc(list(a = r.s100b, b = r.s100b)) + geom_polygon_ci(list(a = se$ci, b = se$ci)))
  )
  expect_error(geom_polygon_ci(confint(r.s100b)), "geom_polygon_ci() draws the confidence intervals at points of a curve", fixed = TRUE)
  expect_error(geom_polygon_ci(th$confint), "geom_polygon_ci() does not draw the confidence intervals of the specificity and sensitivity at given thresholds.", fixed = TRUE)
  expect_error(geom_errorbar_ci(ppv$confint), "geom_errorbar_ci() does not draw the confidence intervals of the ppv at given specificities.", fixed = TRUE)
})

test_that("geom_errorbar_ci draws the crosses of thresholds on the points of the curve", {
  skip_if_not_installed("ggplot2", minimum_version = "4.0.0")
  expect_same_figure(
    function() print(ggroc(r.s100b) + geom_errorbar_ci(th$confint)),
    function() print(ggroc(r.s100b) + geom_errorbar_ci(th.curve))
  )
  crosses <- ggplot2::layer_data(ggroc(r.s100b) + geom_errorbar_ci(th$confint), 2)
  expect_equal(-crosses$x, th.point$specificity) # the reversed axis of ggroc
  expect_equal(crosses$ymin, unname(th$ci$sensitivity[, 1]))
  expect_equal(crosses$ymax, unname(th$ci$sensitivity[, 3]))
  expect_ggroc_doppelganger("geom-errorbar-ci-confint-thresholds", function() {
    print(ggroc(r.s100b) + geom_errorbar_ci(th$confint) + geom_roc_threshold(r.s100b, thresholds = c(0.1, 0.2)))
  })
})

test_that("geom_text_auc writes the label of a confint result as that of the ci object", {
  skip_if_not_installed("ggplot2", minimum_version = "4.0.0")
  label <- function(layer) ggplot2::layer_data(ggroc(r.s100b) + layer, 2)$label
  expect_identical(label(geom_text_auc(confint(r.s100b))), roc_utils_auc_label(auc(r.s100b), ci(r.s100b)))
  expect_identical(label(geom_text_auc(confint(r.s100b, sides = "upper"))), roc_utils_auc_label(auc(r.s100b), ci(r.s100b, sides = "upper")))
  expect_identical(label(geom_text_auc(r.s100b, ci = confint(r.s100b, level = 0.9))), roc_utils_auc_label(auc(r.s100b), ci(r.s100b, conf.level = 0.9)))
  expect_same_figure(
    function() print(ggroc(r.s100b) + geom_text_auc(confint(r.s100b), x = 0.4, colour = "red")),
    function() print(ggroc(r.s100b) + geom_text_auc(ci(r.s100b), x = 0.4, colour = "red"))
  )
  set.seed(42)
  x <- confint(auprg(r.s100b), boot.n = 10, progress = "none")
  set.seed(42)
  expected <- ci(auprg(r.s100b), boot.n = 10, progress = "none")
  expect_same_figure(
    function() print(ggroc(auprg(r.s100b)) + geom_text_auc(x)),
    function() print(ggroc(auprg(r.s100b)) + geom_text_auc(expected))
  )
  expect_error(geom_text_auc(se$confint), "The label needs a confint result with the confidence interval of one area", fixed = TRUE)
})
