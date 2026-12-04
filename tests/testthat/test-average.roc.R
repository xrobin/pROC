# Five curves on parts of aSAH, with ties and steps at the same specificity
fold <- rep(1:5, length.out = nrow(aSAH))
fold.rocs <- lapply(1:5, function(k) {
  roc(aSAH$outcome[fold == k], aSAH$s100b[fold == k], levels = c("Good", "Poor"), direction = "<")
})
fold.aucs <- vapply(fold.rocs, function(r) as.numeric(auc(r)), numeric(1))

test_that("average.roc returns a basic.roc without observations", {
  for (method in c("vertical", "horizontal", "threshold")) {
    averaged <- average.roc(fold.rocs, method = method)
    expect_s3_class(averaged, c("average.roc", "basic.roc"), exact = TRUE)
    expect_s3_class(averaged$auc, c("basic.auc", "numeric"), exact = TRUE)
    expect_identical(averaged$method, method)
    expect_identical(averaged$curves, 5L)
    expect_false(averaged$percent)
    expect_false(is.unsorted(averaged$specificities))
    expect_false(is.unsorted(rev(averaged$sensitivities)))
    expect_identical(range(averaged$specificities), c(0, 1))
    expect_identical(range(averaged$sensitivities), c(0, 1))
  }
  expect_identical(average.roc(fold.rocs)$method, "vertical")
  expect_null(average.roc(fold.rocs)$thresholds)
})

test_that("the AUC of the vertical and horizontal averages is the mean AUC", {
  expect_equal(as.numeric(auc(average.roc(fold.rocs, "vertical"))), mean(fold.aucs))
  expect_equal(as.numeric(auc(average.roc(fold.rocs, "horizontal"))), mean(fold.aucs))
})

test_that("vertical averaging is the mean of the highest sensitivities at each specificity", {
  # Fawcett (2006), algorithm 3: TPR_FOR_FPR() takes the last point at the FP
  # rate, and interpolates between two points
  tpr_for_fpr <- function(roc, fpr) {
    x <- rev(1 - roc$specificities)
    y <- rev(roc$sensitivities)
    i <- max(which(x <= fpr))
    if (x[i] == fpr || i == length(x)) {
      return(y[i])
    }
    y[i] + (y[i + 1] - y[i]) / (x[i + 1] - x[i]) * (fpr - x[i])
  }
  averaged <- average.roc(fold.rocs, "vertical")
  for (fpr in seq(0, 1, 0.1)) {
    expected <- mean(vapply(fold.rocs, tpr_for_fpr, numeric(1), fpr = fpr))
    expect_equal(tpr_for_fpr(averaged, fpr), expected)
  }
})

test_that("horizontal averaging is the vertical averaging of the mirrored curves", {
  mirror <- function(roc) {
    roc[c("sensitivities", "specificities")] <- list(rev(roc$specificities), rev(roc$sensitivities))
    roc
  }
  horizontal <- average.roc(fold.rocs, "horizontal")
  mirrored <- average.roc(lapply(fold.rocs, mirror), "vertical")
  expect_equal(horizontal$sensitivities, rev(mirrored$specificities))
  expect_equal(horizontal$specificities, rev(mirrored$sensitivities))
})

test_that("threshold averaging is the mean point of the curves at each threshold", {
  averaged <- average.roc(fold.rocs, "threshold")
  expect_identical(averaged$direction, "<")
  # every threshold of every curve is the threshold of a point
  thresholds <- roc(aSAH$outcome, aSAH$s100b, levels = c("Good", "Poor"), direction = "<")$thresholds
  expect_identical(averaged$thresholds, thresholds)
  for (i in c(1, 10, 25, length(thresholds))) {
    points <- vapply(fold.rocs, function(r) {
      unlist(coords(r, thresholds[i], input = "threshold", ret = c("specificity", "sensitivity")))
    }, numeric(2))
    expect_equal(averaged$specificities[i], mean(points["specificity", ]))
    expect_equal(averaged$sensitivities[i], mean(points["sensitivity", ]))
  }
})

test_that("the average of one curve, or of the same curves, is that curve", {
  r <- fold.rocs[[1]]
  for (method in c("vertical", "horizontal", "threshold")) {
    for (rocs in list(list(r), list(r, r, r))) {
      averaged <- average.roc(rocs, method)
      expect_equal(as.numeric(averaged$auc), as.numeric(auc(r)))
      expect_equal(
        coords(averaged, seq(0, 1, 0.05), input = "specificity")$sensitivity,
        coords(r, seq(0, 1, 0.05), input = "specificity")$sensitivity
      )
    }
  }
})

test_that("average.roc works with percent, direction > and ordered predictors", {
  percent.rocs <- lapply(1:5, function(k) {
    roc(aSAH$outcome[fold == k], -aSAH$s100b[fold == k], levels = c("Good", "Poor"), direction = ">", percent = TRUE)
  })
  for (method in c("vertical", "horizontal", "threshold")) {
    averaged <- average.roc(percent.rocs, method)
    expect_true(averaged$percent)
    expect_equal(as.numeric(averaged$auc), 100 * as.numeric(average.roc(fold.rocs, method)$auc))
    expect_false(is.unsorted(averaged$specificities))
  }
  ordered.rocs <- lapply(1:5, function(k) {
    roc(aSAH$outcome[fold == k], aSAH$wfns[fold == k], levels = c("Good", "Poor"), direction = "<")
  })
  averaged <- average.roc(ordered.rocs, "threshold")
  expect_true(is.ordered(averaged$thresholds))
  expect_equal(
    averaged$sensitivities[3],
    mean(vapply(ordered.rocs, function(r) coords(r, averaged$thresholds[3], ret = "sensitivity")[1, 1], numeric(1)))
  )
})

test_that("average.roc averages smoothed curves, without their thresholds", {
  smoothed <- lapply(fold.rocs, smooth)
  expect_s3_class(average.roc(smoothed), "average.roc")
  expect_s3_class(average.roc(c(smoothed[1:2], fold.rocs[3:5]), "horizontal"), "average.roc")
  expect_error(average.roc(smoothed, "threshold"), "'rocs' must be a list of 'roc' objects", fixed = TRUE)
})

test_that("average.roc checks its arguments", {
  expect_error(average.roc(fold.rocs[[1]]), "'rocs' must be a list of ROC curves.", fixed = TRUE)
  expect_error(average.roc(list()), "'rocs' must be a list of ROC curves.", fixed = TRUE)
  expect_error(average.roc(list(fold.rocs[[1]], auc(fold.rocs[[2]]))), "'rocs' must be a list of ROC curves.", fixed = TRUE)
  expect_error(average.roc(fold.rocs, "diagonal"), "'arg' should be one of", fixed = TRUE)
  percent.roc <- roc(aSAH$outcome, aSAH$s100b, percent = TRUE)
  expect_error(average.roc(list(fold.rocs[[1]], percent.roc)), "must have the same 'percent'", fixed = TRUE)
  reversed <- roc(aSAH$outcome, aSAH$s100b, levels = c("Good", "Poor"), direction = ">")
  expect_error(average.roc(list(fold.rocs[[1]], reversed), "threshold"), "must have the same 'direction'", fixed = TRUE)
  expect_s3_class(average.roc(list(fold.rocs[[1]], reversed)), "average.roc")
})

test_that("an average curve has coordinates, an AUC and a printed summary", {
  averaged <- average.roc(fold.rocs)
  expect_equal(coords(averaged, 1, input = "specificity")$sensitivity, mean(vapply(fold.rocs, function(r) {
    max(r$sensitivities[r$specificities == 1])
  }, numeric(1))))
  expect_named(coords(averaged, "best"), c("specificity", "sensitivity"))
  partial <- auc(averaged, partial.auc = c(1, 0.9))
  expect_s3_class(partial, c("basic.auc", "numeric"), exact = TRUE)
  expect_true(has.partial.auc(partial))
  expect_equal(as.numeric(partial), mean(vapply(fold.rocs, function(r) as.numeric(auc(r, partial.auc = c(1, 0.9))), numeric(1))))
  expect_identical(
    capture.output(print(averaged)),
    c("", "Call:", "average.roc(rocs = fold.rocs)", "", "Average of 5 ROC curves (vertical averaging)", "Area under the curve: 0.75")
  )
})

test_that("an average curve is plotted like other curves", {
  averaged <- average.roc(fold.rocs)
  pdf(NULL)
  on.exit(dev.off(), add = TRUE)
  expect_identical(plot(averaged, print.auc = TRUE, auc.polygon = TRUE, print.thres = "best"), averaged)
  expect_identical(lines(averaged), averaged)
  expect_identical(points(averaged), averaged)
  expect_identical(polygon(averaged), averaged)
  expect_error(points(averaged, 0.5), "it has no thresholds", fixed = TRUE)
  skip_if_not_installed("ggplot2")
  expect_s3_class(ggroc(c(fold.rocs, list(average = averaged))), "ggplot")
  expect_s3_class(ggroc(averaged) + geom_polygon_auc(averaged) + geom_text_auc(averaged), "ggplot")
})

test_that("an average curve has no variance, confidence interval or test", {
  averaged <- average.roc(fold.rocs)
  r <- fold.rocs[[1]]
  second <- "'roc2' must be an object of class 'roc' or 'smooth.roc'."
  expect_error(cov(r, averaged), second, fixed = TRUE)
  expect_error(cov(r, auc(averaged)), second, fixed = TRUE)
  expect_error(roc.test(r, averaged), second, fixed = TRUE)
  expect_error(power.roc.test(r, averaged), second, fixed = TRUE)
  for (generic in c("confint", "ci", "var", "roc.test", "power.roc.test", "smooth", "are.paired")) {
    expect_error(do.call(generic, list(averaged)))
  }
})
