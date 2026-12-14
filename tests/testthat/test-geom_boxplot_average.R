# fold.rocs and fold.rocs.percent: in helper-average.R

# The boxes of a layer, with their position and orientation, and those of
# boxplot.average.roc
layer_boxes <- function(plot, i) {
  data <- ggplot2::layer_data(plot, i)
  flipped <- isTRUE(data$flipped_aes[1])
  boxes <- if (flipped) {
    data.frame(at = data$y, data[c("xmin", "xlower", "xmiddle", "xupper", "xmax")])
  } else {
    data.frame(at = data$x, data[c("ymin", "lower", "middle", "upper", "ymax")])
  }
  boxes <- boxes[order(boxes$at), ]
  list(flipped = flipped, at = boxes$at, stats = unname(t(as.matrix(boxes[-1]))))
}
boxplot_boxes <- function(stats, at) {
  o <- order(at)
  list(at = at[o], stats = unname(stats$stats[, o, drop = FALSE]))
}

test_that("geom_boxplot_average draws the boxes of boxplot.average.roc", {
  skip_on_cran()
  skip_if_not_installed("ggplot2", minimum_version = "4.0.0")
  pdf(NULL)
  on.exit(dev.off(), add = TRUE)

  # vertical: boxes of the sensitivities at the specificities
  vertical <- average_roc(fold.rocs)
  p <- ggroc(vertical) + geom_boxplot_average(vertical)
  expect_identical(layer_geom_classes(p), c("GeomLine", "GeomRocBoxplot"))
  stats <- boxplot(vertical)
  boxes <- layer_boxes(p, 2)
  expect_false(boxes$flipped)
  # the x scale of ggroc is reversed
  expected <- boxplot_boxes(stats$sensitivity, -seq(0, 1, 0.1))
  expect_equal(boxes$at, expected$at)
  expect_equal(boxes$stats, expected$stats)
  # with legacy axes, at 1 - specificity
  boxes <- layer_boxes(ggroc(vertical, legacy.axes = TRUE) + geom_boxplot_average(vertical), 2)
  expect_equal(boxes$at, seq(0, 1, 0.1))

  # horizontal: boxes of the specificities at the sensitivities
  horizontal <- average_roc(fold.rocs, "horizontal")
  at <- c(0.3, 0.6, 0.9)
  p <- ggroc(horizontal) + geom_boxplot_average(horizontal, sensitivities = at)
  stats <- boxplot(horizontal, sensitivities = at)
  boxes <- layer_boxes(p, 2)
  expect_true(boxes$flipped)
  expected <- boxplot_boxes(stats$specificity, at)
  expect_equal(boxes$at, expected$at)
  # (on the reversed scale)
  expect_equal(boxes$stats, -expected$stats[5:1, ])
  boxes <- layer_boxes(ggroc(horizontal, legacy.axes = TRUE) + geom_boxplot_average(horizontal, sensitivities = at), 2)
  expect_equal(boxes$stats, 1 - expected$stats[5:1, ])

  # threshold: both, at the points of the average curve, with percent
  threshold <- average_roc(fold.rocs.percent, "threshold")
  at <- c(0.1, 0.2, 0.3, 0.5)
  p <- ggroc(threshold) + geom_boxplot_average(threshold, thresholds = at)
  expect_identical(layer_geom_classes(p), c("GeomLine", "GeomRocBoxplot", "GeomRocBoxplot"))
  stats <- boxplot(threshold, thresholds = at)
  means <- confint(threshold, thresholds = at, level = 0)
  se <- means$lower[means$parm == "sensitivity"]
  sp <- means$lower[means$parm == "specificity"]
  # (in the order of boxplot: specificity, then sensitivity)
  boxes <- layer_boxes(p, 2)
  expected <- boxplot_boxes(stats$specificity, se)
  expect_equal(boxes$at, expected$at)
  expect_equal(boxes$stats, -expected$stats[5:1, ])
  boxes <- layer_boxes(p, 3)
  expected <- boxplot_boxes(stats$sensitivity, -sp)
  expect_equal(boxes$at, expected$at)
  expect_equal(boxes$stats, expected$stats)
  # the width scales with percent
  vertical.boxes <- ggplot2::layer_data(p, 3)
  expect_equal(vertical.boxes$xmax - vertical.boxes$xmin, rep(4, 4))
})

test_that("geom_boxplot_average has the statistics of boxplot.average.roc with any number of curves", {
  skip_slow()
  skip_if_not_installed("ggplot2", minimum_version = "4.0.0")
  pdf(NULL)
  on.exit(dev.off(), add = TRUE)
  # The statistics and outliers of the boxes of a layer, in the order of
  # boxplot, on the scale of the values: the specificities of ggroc are
  # reversed, or 1 - specificity with legacy axes
  layer_stats <- function(plot, i, legacy.axes) {
    data <- ggplot2::layer_data(plot, i)
    data <- data[order(data$group), ]
    if (isTRUE(data$flipped_aes[1])) {
      value <- if (legacy.axes) function(x) 1 - x else function(x) -x
      stats <- value(t(as.matrix(data[c("xmax", "xupper", "xmiddle", "xlower", "xmin")])))
      list(stats = unname(stats), out = lapply(data$outliers, function(out) sort(value(out))))
    } else {
      list(stats = unname(t(as.matrix(data[c("ymin", "lower", "middle", "upper", "ymax")]))), out = lapply(data$outliers, sort))
    }
  }
  boxplot_stats <- function(stats) {
    out <- split(stats$out, factor(stats$group, levels = seq_len(ncol(stats$stats))))
    list(stats = unname(stats$stats), out = unname(lapply(out, sort)))
  }
  # with an even number of curves, quantile type 7 of stat_boxplot is not fivenum
  for (n in c(4, 10)) {
    rocs <- folds_of_aSAH(n)
    for (method in c("vertical", "horizontal", "threshold")) {
      averaged <- average_roc(rocs, method)
      stats <- boxplot(averaged)
      for (legacy.axes in c(FALSE, TRUE)) {
        p <- ggroc(averaged, legacy.axes = legacy.axes) + geom_boxplot_average(averaged)
        for (i in seq_along(stats)) {
          expect_equal(layer_stats(p, i + 1, legacy.axes), boxplot_stats(stats[[i]]), info = paste(n, method, legacy.axes, names(stats)[i]))
        }
      }
    }
  }
  # (with outliers)
  expect_gt(length(boxplot(average_roc(folds_of_aSAH(10), "threshold"))$sensitivity$out), 0)
  # 'coef' is the 'range' of boxplot
  vertical <- average_roc(fold.rocs)
  p <- ggroc(vertical) + geom_boxplot_average(vertical, coef = 0)
  expect_equal(layer_stats(p, 2, FALSE), boxplot_stats(boxplot(vertical, range = 0)$sensitivity))
})

test_that("geom_boxplot_average draws whole boxes at the limits of the axis", {
  skip_slow()
  skip_if_not_installed("ggplot2", minimum_version = "4.0.0")
  pdf(NULL)
  on.exit(dev.off(), add = TRUE)
  vertical <- average_roc(fold.rocs)
  # ggplot2's own boxes lose the side beyond the limits of the scale of ggroc
  plain <- ggroc(vertical) + ggplot2::geom_boxplot(
    ggplot2::aes(x = specificity, y = sensitivity, group = specificity),
    data = data.frame(specificity = rep(c(0, 1), each = 3), sensitivity = c(0.9, 1, 1, 0.2, 0.3, 0.5)),
    width = 0.04, inherit.aes = FALSE
  )
  expect_warning(ggplot2::ggplotGrob(plain))
  expect_no_warning(ggplot2::ggplotGrob(ggroc(vertical) + geom_boxplot_average(vertical)))
  expect_no_warning(ggplot2::ggplotGrob(ggroc(vertical, legacy.axes = TRUE) + geom_boxplot_average(vertical)))
  # the sides of the boxes, kept for drawing: vertical boxes across x, and
  # horizontal boxes across y, on a y scale with limits
  sides <- function(plot, layer) {
    data <- ggplot2::layer_data(plot, layer)
    expect_true(all(is.finite(c(data$side_min, data$side_max))))
    data$side_max - data$side_min
  }
  expect_equal(sides(ggroc(vertical) + geom_boxplot_average(vertical), 2), rep(0.04, 11))
  horizontal <- average_roc(fold.rocs, "horizontal")
  limited <- ggroc(horizontal) + ggplot2::ylim(0, 1) + geom_boxplot_average(horizontal)
  expect_no_warning(ggplot2::ggplotGrob(limited))
  expect_equal(sides(limited, 2), rep(0.04, 11))
  threshold <- average_roc(fold.rocs, "threshold")
  expect_no_warning(ggplot2::ggplotGrob(ggroc(threshold) + ggplot2::ylim(0, 1) + geom_boxplot_average(threshold)))
})

test_that("geom_boxplot_average takes the points and the arguments of geom_boxplot", {
  skip_if_not_installed("ggplot2", minimum_version = "4.0.0")
  vertical <- average_roc(fold.rocs)
  p <- ggroc(vertical) + geom_boxplot_average(vertical, spec = c(0.2, 0.8), fill = "red", width = 0.1)
  data <- ggplot2::layer_data(p, 2)
  expect_equal(sort(data$x), c(-0.8, -0.2))
  expect_identical(unique(data$fill), "red")
  expect_equal(data$xmax - data$xmin, c(0.1, 0.1))
})

test_that("geom_boxplot_average computes the statistics on the final scale of the plot", {
  skip_if_not_installed("ggplot2", minimum_version = "4.0.0")
  pdf(NULL)
  on.exit(dev.off(), add = TRUE)
  horizontal <- average_roc(fold.rocs, "horizontal")
  at <- c(0.6, 0.9)
  expected <- boxplot(horizontal, sensitivities = at)$specificity
  expect_gt(length(expected$out), 0)
  # a scale added after the layer, as before it
  for (p in list(
    ggroc(horizontal) + geom_boxplot_average(horizontal, sensitivities = at) + ggplot2::scale_x_continuous(),
    ggroc(horizontal) + ggplot2::scale_x_continuous() + geom_boxplot_average(horizontal, sensitivities = at)
  )) {
    data <- ggplot2::layer_data(p, 2)
    data <- data[order(data$y), ]
    expect_equal(unname(t(as.matrix(data[c("xmin", "xlower", "xmiddle", "xupper", "xmax")]))), unname(expected$stats[, order(at)]))
    expect_equal(sort(unlist(data$outliers)), sort(expected$out))
  }
})

test_that("geom_boxplot_average passes the mapping and the arguments to geom_boxplot", {
  skip_on_cran()
  skip_if_not_installed("ggplot2", minimum_version = "4.0.0")
  vertical <- average_roc(fold.rocs)
  # unknown aesthetics, as in geom_boxplot
  expect_warning(ggroc(vertical) + geom_boxplot_average(vertical, mapping = ggplot2::aes(foo = 1)))
  # a mapped width, as in geom_boxplot
  data <- ggplot2::layer_data(ggroc(vertical) + geom_boxplot_average(vertical, specificities = c(0.3, 0.6), mapping = ggplot2::aes(width = 0.2)), 2)
  expect_equal(data$side_max - data$side_min, c(0.2, 0.2))
  # outliers = FALSE, as outline = FALSE in boxplot
  threshold <- average_roc(folds_of_aSAH(10), "threshold")
  with.outliers <- ggplot2::layer_data(ggroc(threshold) + geom_boxplot_average(threshold), 3)
  expect_gt(sum(lengths(with.outliers$outliers)), 0)
  without <- ggplot2::layer_data(ggroc(threshold) + geom_boxplot_average(threshold, outliers = FALSE), 3)
  expect_identical(sum(lengths(without$outliers)), 0L)
})

test_that("geom_boxplot_average checks its arguments", {
  skip_on_cran()
  skip_if_not_installed("ggplot2", minimum_version = "4.0.0")
  vertical <- average_roc(fold.rocs)
  threshold <- average_roc(fold.rocs, "threshold")
  # as boxplot.average.roc
  expect_error(geom_boxplot_average(vertical, sensitivities = 0.5), "'sensitivities' is not available for a curve averaged with method = \"vertical\": use 'specificities' (points given by position are 'specificities').", fixed = TRUE)
  expect_error(geom_boxplot_average(threshold, c(0.1, 0.2)), "'specificities' is not available for a curve averaged with method = \"threshold\": use 'thresholds' (points given by position are 'specificities').", fixed = TRUE)
  expect_error(geom_boxplot_average(vertical, position = "dodge2"), "'position' is set by 'specificities'.", fixed = TRUE)
  expect_error(geom_boxplot_average(vertical, coef = -1), "'coef' must be a single non-negative number.", fixed = TRUE)
  expect_error(geom_boxplot_average(vertical, stat = "boxplot"), "'stat' cannot be set: the statistics are those of 'boxplot'.", fixed = TRUE)
  expect_error(geom_boxplot_average(vertical, weight = 2), "'weight' cannot be set: the statistics are those of 'boxplot'.", fixed = TRUE)
  expect_error(geom_boxplot_average(vertical, mapping = ggplot2::aes(weight = 2)), "'weight' cannot be set: the statistics are those of 'boxplot'.", fixed = TRUE)
  expect_error(geom_boxplot_average(vertical, specificities = 2), "'specificities' must be numbers between 0 and 1.", fixed = TRUE)
  expect_error(geom_boxplot_average(threshold, thresholds = "a"), "'thresholds' must be numbers.", fixed = TRUE)
  # what the points set
  expect_error(geom_boxplot_average(vertical, orientation = "y"), "'orientation' is set by the averaging method (\"vertical\").", fixed = TRUE)
  expect_error(geom_boxplot_average(vertical, x = 0.5), "'x' is set by geom_boxplot_average: the positions of the boxes by 'specificities' and their values by the curves.", fixed = TRUE)
  expect_error(geom_boxplot_average(vertical, middle = 0.5), "'middle' is set by geom_boxplot_average", fixed = TRUE)
  expect_error(geom_boxplot_average(threshold, mapping = ggplot2::aes(group = 1)), "'mapping' cannot set 'group': the positions of the boxes by 'thresholds' and their values by the curves.", fixed = TRUE)
  expect_error(geom_boxplot_average(r.s100b), "no applicable method", fixed = TRUE)
})

test_that("geom_boxplot_average draws the boxes in the coordinates of the plot", {
  vertical <- average_roc(fold.rocs)
  expect_ggroc_doppelganger("geom_boxplot_average-vertical", ggroc(vertical) + geom_boxplot_average(vertical))
  threshold <- average_roc(fold.rocs.percent, "threshold")
  expect_ggroc_doppelganger(
    "geom_boxplot_average-threshold-legacy-percent",
    ggroc(threshold, legacy.axes = TRUE) + geom_boxplot_average(threshold, thresholds = c(0.1, 0.2, 0.3, 0.5), fill = "lightgrey")
  )
})
