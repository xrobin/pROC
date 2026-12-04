library(pROC)
data(aSAH)

context("plot.aupr")

pr.wfns <- aupr(r.wfns)
prg.wfns <- auprg(r.wfns)
pr.s100b.percent <- aupr(r.s100b.percent)
r.ndka.wrong <- roc(aSAH$outcome, aSAH$ndka, direction = ">", quiet = TRUE)
r.wfns.weighted <- roc(aSAH$outcome, aSAH$wfns, weights = 1 + (seq_len(113) %% 4) / 2, quiet = TRUE)

trapezoids <- function(points) {
  sum(diff(points[[1]]) * (points[[2]][-1] + points[[2]][-nrow(points)]) / 2)
}

test_that("the plotted precision-recall curve is the curve that aupr integrates", {
  for (r in list(r.wfns, r.s100b, r.ndka, r.ndka.wrong, r.wfns.weighted)) {
    points <- roc_utils_pr_plot(aupr(r))$points
    expect_named(points, c("recall", "precision"))
    expect_identical(points$recall[1], 0)
    expect_identical(points$recall[nrow(points)], 1)
    expect_false(is.unsorted(points$recall))
    expect_false(anyNA(points))
    # The trapezoids on the fine grid approximate the exact integral
    expect_equal(trapezoids(points), as.numeric(aupr(r)), tolerance = 1e-4)
    # Every point of the curve is drawn
    observed <- coords(r, "all", ret = c("recall", "precision"))
    observed <- observed[!is.na(observed$precision), ]
    expect_true(all(paste(observed$recall, observed$precision) %in% paste(points$recall, points$precision)))
  }
  points <- roc_utils_pr_plot(pr.s100b.percent)$points
  expect_identical(range(points$recall), c(0, 100))
  expect_equal(trapezoids(points) / 100, as.numeric(pr.s100b.percent), tolerance = 1e-4)
})

test_that("the precision-recall curve starts at the precision of its first segment", {
  # A case first: the precision is 1 from the origin
  first.case <- roc(c(1, 0, 1, 0), c(4, 3, 2, 1), quiet = TRUE, direction = "<")
  expect_equal(unlist(roc_utils_pr_plot(aupr(first.case))$points[1, ]), c(recall = 0, precision = 1))
  # A control first: the precision is 0 without true positive
  first.control <- roc(c(0, 1, 1, 0), c(4, 3, 2, 1), quiet = TRUE, direction = "<")
  expect_equal(unlist(roc_utils_pr_plot(aupr(first.control))$points[1, ]), c(recall = 0, precision = 0))
})

test_that("the plotted precision-recall-gain curve is the curve that auprg integrates", {
  for (r in list(r.wfns, r.s100b, r.ndka.wrong, r.wfns.weighted)) {
    points <- roc_utils_pr_plot(auprg(r))$points
    expect_named(points, c("recall.gain", "precision.gain"))
    expect_equal(range(points$recall.gain), c(0, 1))
    expect_equal(trapezoids(points), as.numeric(auprg(r)))
  }
  # From the counts: the crossing at TP = 41^2 / 113, then the points of the curve
  tp <- c(41^2 / 113, 18, 26, 27, 39, 41)
  fp <- c(4 * 41^2 / (113 * 18), 4, 12, 15, 35, 72)
  expect_equal(
    unname(as.matrix(roc_utils_pr_plot(prg.wfns)$points)),
    cbind(1 - 41 / 72 * (41 - tp) / tp, 1 - 41 / 72 * fp / tp)
  )
  points <- roc_utils_pr_plot(auprg(r.s100b.percent))$points
  expect_equal(range(points$recall.gain), c(0, 100))
  expect_equal(trapezoids(points) / 100, as.numeric(auprg(r.s100b.percent)))
})

test_that("the baseline is the prevalence or the minor diagonal", {
  expect_equal(roc_utils_pr_plot(pr.wfns)$baseline, c(41 / 113, 0))
  expect_equal(roc_utils_pr_plot(pr.s100b.percent)$baseline, c(100 * 41 / 113, 0))
  expect_equal(roc_utils_pr_plot(aupr(r.wfns.weighted))$baseline, c(0.3620253164557, 0))
  expect_equal(roc_utils_pr_plot(prg.wfns)$baseline, c(1, -1))
  expect_equal(roc_utils_pr_plot(auprg(r.s100b.percent))$baseline, c(100, -1))
})

test_that("the labels name the area", {
  expect_identical(roc_utils_auc_label(pr.wfns), "AUPR: 0.709")
  expect_identical(roc_utils_auc_label(prg.wfns), "AUPRG: 0.746")
  expect_identical(roc_utils_auc_label(pr.s100b.percent), "AUPR: 68.7%")
  set.seed(42) # for the exact label
  ci.pr <- ci(pr.wfns, boot.n = 20)
  expect_identical(roc_utils_auc_label(pr.wfns, ci.pr), "AUPR: 0.709 (0.633\u20130.781)")
  expect_identical(roc_utils_auc_label(pr.wfns, pattern = "%.2f"), "0.71")
  # Only the CI of the same kind of area
  expect_identical(roc_utils_auc_label(prg.wfns, ci.pr), "AUPRG: 0.746")
  expect_identical(roc_utils_auc_label(auc(r.wfns), ci.pr), "AUC: 0.824")
  expect_identical(roc_utils_auc_label(pr.wfns, ci.auc(r.wfns)), "AUPR: 0.709")
  # Unchanged for the AUC
  expect_identical(roc_utils_auc_label(auc(r.wfns)), "AUC: 0.824")
  expect_identical(roc_utils_auc_label(auc(r.wfns, partial.auc = c(1, .9))), "Partial AUC: 0.033")
})

test_that("plot, lines and polygons of aupr and auprg return their argument, and text the label", {
  pdf(NULL)
  on.exit(dev.off())
  expect_identical(plot(pr.wfns), pr.wfns)
  expect_identical(plot(pr.wfns, xlab = "Sensitivity", ylab = "PPV"), pr.wfns)
  expect_identical(lines(pr.wfns), pr.wfns)
  expect_identical(plot(prg.wfns, add = TRUE), prg.wfns)
  expect_identical(polygon(pr.wfns), pr.wfns)
  expect_identical(max_polygon(prg.wfns), prg.wfns)
  expect_identical(text(pr.wfns), "AUPR: 0.709")
  set.seed(42)
  confint.prg <- confint(prg.wfns, boot.n = 10, progress = "none")
  set.seed(42)
  expect_identical(text(confint.prg), roc_utils_auc_label(prg.wfns, ci(prg.wfns, boot.n = 10, progress = "none")))
  ci.pr <- confint(r.wfns, "coords", x = seq(0, 1, .05), input = "recall", ret = "precision", boot.n = 10)
  expect_identical(polygon(ci.pr), ci.pr)
  expect_no_warning(expect_identical(arrows(ci.pr), ci.pr))
})

test_that("the polygons of aupr and auprg need an open plot", {
  skip_if(dev.cur() != 1, "a device is open")
  expect_error(polygon(pr.wfns), "needs an open plot")
  expect_error(max_polygon(prg.wfns), "needs an open plot")
  ci.pr <- confint(r.wfns, "coords", x = seq(0, 1, .05), input = "recall", ret = "precision", boot.n = 10)
  expect_error(polygon(ci.pr), "needs an open plot")
})

test_that("plot.aupr draws the precision-recall curve", {
  expect_doppelganger("plot-aupr", function() {
    plot(pr.wfns, panel.first = {
      max_polygon(pr.wfns)
      polygon(pr.wfns)
    })
    text(pr.wfns)
    lines(aupr(r.s100b), col = "blue", lty = 2)
  })
  expect_doppelganger("plot-aupr-percent-weighted", function() {
    weighted <- aupr(roc(aSAH$outcome, aSAH$wfns, weights = 1 + (seq_len(113) %% 4) / 2, percent = TRUE, quiet = TRUE))
    plot(weighted, col = "red", identity.col = "blue", identity.lty = 2, main = "Weighted")
    plot(pr.s100b.percent, add = TRUE)
  })
})

test_that("plot.auprg draws the precision-recall-gain curve", {
  expect_doppelganger("plot-auprg", function() {
    plot(prg.wfns, panel.first = polygon(prg.wfns, col = "lightblue"))
    text(prg.wfns, xy = c(0.1, 0.3), adj = c(0, 1))
  })
  expect_doppelganger("plot-auprg-negative", function() {
    negative <- auprg(r.ndka.wrong)
    plot(negative, ylim = c(-1, 1), panel.first = polygon(negative), identity = FALSE)
  })
})

test_that("polygon draws the band of the confint of coords", {
  set.seed(42) # for the exact band
  ci.pr <- confint(r.wfns, "coords", x = seq(0, 1, .05), input = "recall", ret = "precision", boot.n = 20)
  expect_doppelganger("plot-aupr-polygon-ci", function() {
    plot(pr.wfns, panel.first = polygon(ci.pr, col = "lightblue"))
  })
})

test_that("ggroc plots aupr and auprg objects", {
  skip_if_not_installed("ggplot2", minimum_version = "4.0.0")
  p <- ggroc(pr.wfns)
  expect_identical(layer_geom_classes(p), "GeomLine")
  expect_identical(p@labels$x, "Recall")
  expect_identical(p@labels$y, "Precision")
  expect_false(inherits(p@coordinates, "CoordFixed"))
  expect_equal(p@data, roc_utils_pr_plot(pr.wfns)$points)
  p <- ggroc(auprg(r.s100b.percent), colour = "red", linewidth = 2)
  expect_identical(p@labels$x, "Recall gain (%)")
  expect_identical(p@labels$y, "Precision gain (%)")
  expect_identical(p@layers[[1]]$aes_params$colour, "red")
  expect_equal(p@coordinates$limits$x, c(0, 100))
})

test_that("the ggplot2 layers of aupr and auprg are inserted behind the curve", {
  skip_if_not_installed("ggplot2", minimum_version = "4.0.0")
  ci.pr <- confint(r.wfns, "coords", x = seq(0, 1, .05), input = "recall", ret = "precision", boot.n = 10)
  p <- ggroc(pr.wfns) + geom_polygon_max_auc(pr.wfns) + geom_polygon_auc(pr.wfns) + geom_ribbon_confint(ci.pr) +
    geom_pr_identity(pr.wfns) + geom_text_auc(pr.wfns)
  expect_identical(layer_geom_classes(p), c("GeomPolygon", "GeomPolygon", "GeomPolygon", "GeomSegment", "GeomLine", "GeomText"))
  expect_error(ggplot2::ggplot_build(p), NA)
  # The baselines
  expect_equal(unlist(p@layers[[4]]$data), c(x = 0, xend = 1, y = 41 / 113, yend = 41 / 113))
  p <- ggroc(auprg(r.s100b.percent)) + geom_pr_identity(auprg(r.s100b.percent), colour = "red")
  expect_equal(unlist(p@layers[[1]]$data), c(x = 0, xend = 100, y = 100, yend = 0))
  expect_identical(p@layers[[1]]$aes_params$colour, "red")
  # The label
  p <- ggroc(prg.wfns) + geom_text_auc(prg.wfns, x = 0.2, y = 0.3)
  expect_identical(p@layers[[2]]$data$label, "AUPRG: 0.746")
  # It ends at x: the area under the curve is on the left
  expect_identical(p@layers[[2]]$aes_params$hjust, 1)
  expect_identical((ggroc(r.wfns) + geom_text_auc(auc(r.wfns)))@layers[[2]]$aes_params$hjust, 0)
  set.seed(42)
  p <- ggroc(prg.wfns) + geom_text_confint(confint(prg.wfns, boot.n = 10, progress = "none"))
  set.seed(42)
  expect_identical(p@layers[[2]]$data$label, roc_utils_auc_label(prg.wfns, ci(prg.wfns, boot.n = 10, progress = "none")))
})

test_that("the layers of ROC and precision-recall plots can be mixed", {
  skip_if_not_installed("ggplot2", minimum_version = "4.0.0")
  expect_error(ggplot2::ggplot_build(ggroc(r.wfns) + geom_polygon_auc(pr.wfns) + geom_pr_identity(prg.wfns)), NA)
  expect_error(ggplot2::ggplot_build(ggroc(pr.wfns) + geom_polygon_auc(auc(r.wfns)) + geom_roc_identity(r.wfns)), NA)
})

test_that("geom_polygon_auc takes the colour of the precision-recall curve", {
  skip_if_not_installed("ggplot2", minimum_version = "4.0.0")
  p <- ggroc(pr.s100b.percent, colour = "red") + geom_polygon_auc(pr.s100b.percent)
  expect_identical(p@layers[[1]]$aes_params$fill, ggplot2::alpha("red", 0.25))
  expect_equal(unlist(utils::tail(p@layers[[1]]$data, 2)), c(recall1 = 100, recall2 = 0, precision1 = 0, precision2 = 0))
})

test_that("geom_ribbon_confint validates the confint of coords", {
  skip_if_not_installed("ggplot2", minimum_version = "4.0.0")
  expect_warning(
    geom_ribbon_confint(confint(r.wfns, "coords", x = c(0.2, 0.5), input = "recall", ret = "precision", boot.n = 10)),
    "Low definition shape."
  )
  expect_warning(
    geom_ribbon_confint(confint(r.wfns, "coords", x = seq(0, 1, .05), input = "recall", ret = c("precision", "fpr"), boot.n = 10)),
    "The confint result has the confidence intervals of several coordinates: only those of the precision are plotted.",
    fixed = TRUE
  )
  expect_error(
    geom_ribbon_confint(confint(r.wfns, "coords", x = "best", ret = "specificity", boot.n = 10)),
    "geom_ribbon_confint() only draws the confidence intervals at a numeric 'x' or at thresholds of the curve, not 'best'.",
    fixed = TRUE
  )
})

test_that("ggroc draws aupr and auprg objects", {
  announce_on_skip(skip_if_not_installed("ggplot2", minimum_version = "4.0.0"))
  expect_ggroc_doppelganger(
    "ggroc-aupr",
    ggroc(pr.wfns) + geom_polygon_max_auc(pr.wfns) + geom_polygon_auc(pr.wfns) + geom_pr_identity(pr.wfns) +
      geom_text_auc(pr.wfns)
  )
  negative <- auprg(r.ndka.wrong)
  expect_ggroc_doppelganger(
    "ggroc-auprg-negative",
    ggroc(negative, colour = "red") + geom_polygon_auc(negative) + geom_pr_identity(negative) +
      geom_text_auc(negative, x = 0.1, y = 0.9, hjust = 0)
  )
  set.seed(42) # for the exact band
  ci.pr <- confint(r.s100b.percent, "coords", x = seq(0, 100, 5), input = "recall", ret = "precision", boot.n = 20)
  expect_ggroc_doppelganger(
    "ggroc-aupr-percent-ci",
    ggroc(pr.s100b.percent) + geom_ribbon_confint(ci.pr, fill = "lightblue") + geom_pr_identity(pr.s100b.percent, linetype = 2)
  )
})
