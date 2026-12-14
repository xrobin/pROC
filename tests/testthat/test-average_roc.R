# fold.rocs: in helper-average.R
fold.aucs <- vapply(fold.rocs, function(r) as.numeric(auc(r)), numeric(1))

test_that("average_roc returns a basic.roc without observations", {
  for (method in c("vertical", "horizontal", "threshold")) {
    averaged <- average_roc(fold.rocs, method = method)
    expect_s3_class(averaged, c("average.roc", "basic.roc"), exact = TRUE)
    expect_s3_class(averaged$auc, c("basic.auc", "numeric"), exact = TRUE)
    expect_identical(averaged$method, method)
    expect_identical(averaged$rocs, fold.rocs)
    expect_null(averaged$cases)
    expect_null(averaged$controls)
    expect_false(averaged$percent)
    expect_false(is.unsorted(averaged$specificities))
    expect_false(is.unsorted(rev(averaged$sensitivities)))
    expect_identical(range(averaged$specificities), c(0, 1))
    expect_identical(range(averaged$sensitivities), c(0, 1))
  }
  expect_identical(average_roc(fold.rocs)$method, "vertical")
  expect_null(average_roc(fold.rocs)$thresholds)
})

test_that("the AUC of the vertical and horizontal averages is the mean AUC", {
  expect_equal(as.numeric(auc(average_roc(fold.rocs, "vertical"))), mean(fold.aucs))
  expect_equal(as.numeric(auc(average_roc(fold.rocs, "horizontal"))), mean(fold.aucs))
})

# Fawcett (2006), algorithm 3: TPR_FOR_FPR() takes the last point at the FP
# rate, and interpolates between two points. (x, y) are increasing.
last_y_at <- function(x, y, at) {
  i <- max(which(x <= at))
  if (x[i] == at || i == length(x)) {
    return(y[i])
  }
  y[i] + (y[i + 1] - y[i]) / (x[i + 1] - x[i]) * (at - x[i])
}

test_that("vertical averaging is the mean of the highest sensitivities at each specificity", {
  tpr_for_fpr <- function(roc, fpr) last_y_at(rev(1 - roc$specificities), rev(roc$sensitivities), fpr)
  averaged <- average_roc(fold.rocs, "vertical")
  for (fpr in seq(0, 1, 0.1)) {
    expected <- mean(vapply(fold.rocs, tpr_for_fpr, numeric(1), fpr = fpr))
    expect_equal(tpr_for_fpr(averaged, fpr), expected)
  }
})

test_that("horizontal averaging is the mean of the highest specificities at each sensitivity", {
  sp_for_se <- function(roc, se) last_y_at(1 - roc$sensitivities, roc$specificities, 1 - se)
  averaged <- average_roc(fold.rocs, "horizontal")
  for (se in seq(0, 1, 0.1)) {
    expected <- mean(vapply(fold.rocs, sp_for_se, numeric(1), se = se))
    expect_equal(sp_for_se(averaged, se), expected)
  }
})

test_that("horizontal averaging is the vertical averaging of the mirrored curves", {
  mirror <- function(roc) {
    roc[c("sensitivities", "specificities")] <- list(rev(roc$specificities), rev(roc$sensitivities))
    roc
  }
  horizontal <- average_roc(fold.rocs, "horizontal")
  mirrored <- average_roc(lapply(fold.rocs, mirror), "vertical")
  expect_equal(horizontal$sensitivities, rev(mirrored$specificities))
  expect_equal(horizontal$specificities, rev(mirrored$sensitivities))
})

test_that("threshold averaging is the mean point of the curves at each threshold", {
  averaged <- average_roc(fold.rocs, "threshold")
  expect_identical(averaged$direction, "<")
  # every threshold of every curve is the threshold of a point
  thresholds <- roc(aSAH$outcome, aSAH$s100b, levels = c("Good", "Poor"), direction = "<")$thresholds
  expect_identical(averaged$thresholds, thresholds)
  # the mean rates of the folds at each threshold, from the observations
  expect_equal(averaged$specificities, vapply(thresholds, function(t) {
    mean(vapply(fold.rocs, function(r) mean(r$controls < t), numeric(1)))
  }, numeric(1)))
  expect_equal(averaged$sensitivities, vapply(thresholds, function(t) {
    mean(vapply(fold.rocs, function(r) mean(r$cases >= t), numeric(1)))
  }, numeric(1)))
})

test_that("the average of one curve, or of the same curves, is that curve", {
  r <- fold.rocs[[1]]
  for (method in c("vertical", "horizontal", "threshold")) {
    for (rocs in list(list(r), list(r, r, r))) {
      averaged <- average_roc(rocs, method)
      expect_equal(as.numeric(averaged$auc), as.numeric(auc(r)))
      expect_equal(
        coords(averaged, seq(0, 1, 0.05), input = "specificity")$sensitivity,
        coords(r, seq(0, 1, 0.05), input = "specificity")$sensitivity
      )
    }
  }
})

test_that("average_roc works with percent, direction > and ordered predictors", {
  percent.rocs <- lapply(1:5, function(k) {
    roc(aSAH$outcome[fold == k], -aSAH$s100b[fold == k], levels = c("Good", "Poor"), direction = ">", percent = TRUE)
  })
  for (method in c("vertical", "horizontal", "threshold")) {
    averaged <- average_roc(percent.rocs, method)
    expect_true(averaged$percent)
    expect_equal(as.numeric(averaged$auc), 100 * as.numeric(average_roc(fold.rocs, method)$auc))
    expect_false(is.unsorted(averaged$specificities))
  }
  ordered.rocs <- lapply(1:5, function(k) {
    roc(aSAH$outcome[fold == k], aSAH$wfns[fold == k], levels = c("Good", "Poor"), direction = "<")
  })
  averaged <- average_roc(ordered.rocs, "threshold")
  expect_true(is.ordered(averaged$thresholds))
  expect_equal(
    averaged$sensitivities[3],
    mean(vapply(ordered.rocs, function(r) coords(r, averaged$thresholds[3], ret = "sensitivity")[1, 1], numeric(1)))
  )
})

test_that("average_roc averages smoothed curves, without their thresholds", {
  smoothed <- lapply(fold.rocs, smooth)
  expect_s3_class(average_roc(smoothed), "average.roc")
  expect_s3_class(average_roc(c(smoothed[1:2], fold.rocs[3:5]), "horizontal"), "average.roc")
  expect_error(average_roc(smoothed, "threshold"), "'rocs' must be a list of 'roc' objects", fixed = TRUE)
})

test_that("average_roc checks its arguments", {
  skip_on_cran()
  expect_error(average_roc(fold.rocs[[1]]), "'rocs' must be a list of ROC curves.", fixed = TRUE)
  expect_error(average_roc(list()), "'rocs' must be a list of ROC curves.", fixed = TRUE)
  expect_error(average_roc(list(fold.rocs[[1]], auc(fold.rocs[[2]]))), "'rocs' must be a list of ROC curves.", fixed = TRUE)
  expect_error(average_roc(fold.rocs, "diagonal"), "'arg' should be one of", fixed = TRUE)
  expect_error(average_roc(list(fold.rocs[[1]], r.s100b.percent)), "must have the same 'percent'", fixed = TRUE)
  reversed <- roc(aSAH$outcome, aSAH$s100b, levels = c("Good", "Poor"), direction = ">")
  expect_error(average_roc(list(fold.rocs[[1]], reversed), "threshold"), "must have the same 'direction'", fixed = TRUE)
  same.levels <- "must have numeric predictors, or ordered predictors with the same levels"
  expect_error(average_roc(list(fold.rocs[[1]], r.wfns), "threshold"), same.levels, fixed = TRUE)
  fewer.levels <- roc(aSAH$outcome, ordered(aSAH$wfns, levels = 1:4), levels = c("Good", "Poor"), direction = "<")
  expect_error(average_roc(list(r.wfns, fewer.levels), "threshold"), same.levels, fixed = TRUE)
  expect_s3_class(average_roc(list(fold.rocs[[1]], reversed)), "average.roc")
})

test_that("an average curve has coordinates, an AUC and a printed summary", {
  averaged <- average_roc(fold.rocs)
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
    c("", "Call:", "average_roc(rocs = fold.rocs)", "", "Average of 5 ROC curves (vertical averaging)", "Area under the curve: 0.75")
  )
})

test_that("an average curve is plotted like other curves", {
  averaged <- average_roc(fold.rocs)
  pdf(NULL)
  on.exit(dev.off(), add = TRUE)
  expect_identical(plot(averaged, print.auc = TRUE, auc.polygon = TRUE, print.thres = "best"), averaged)
  expect_identical(lines(averaged), averaged)
  expect_identical(points(averaged), averaged)
  expect_identical(polygon(averaged), averaged)
  expect_error(points(averaged, 0.5), "Only 'best' 'thresholds' can be marked on a smoothed, average or density ROC curve.", fixed = TRUE)
  skip_if_not_installed("ggplot2", minimum_version = "4.0.0")
  expect_s3_class(ggroc(c(fold.rocs, list(average = averaged))), "ggplot")
  expect_s3_class(ggroc(averaged) + geom_polygon_auc(averaged) + geom_text_auc(averaged), "ggplot")
})

test_that("an average curve has no variance, bootstrap or test", {
  skip_on_cran()
  averaged <- average_roc(fold.rocs)
  r <- fold.rocs[[1]]
  second <- "'roc2' must be an object of class 'roc' or 'smooth.roc'."
  expect_error(cov(r, averaged), second, fixed = TRUE)
  expect_error(cov(r, auc(averaged)), second, fixed = TRUE)
  expect_error(roc.test(r, averaged), second, fixed = TRUE)
  expect_error(power.roc.test(r, averaged), second, fixed = TRUE)
  first <- "'roc1' must be an object of class 'roc' or 'smooth.roc'."
  expect_error(cov(roc2 = r, roc1 = averaged), first, fixed = TRUE)
  expect_error(roc.test(roc2 = r, roc1 = averaged), first, fixed = TRUE)
  expect_error(power.roc.test(roc2 = r, roc1 = averaged), first, fixed = TRUE)
  paired.second <- "'roc2' must be an object of class 'roc', 'smooth.roc', 'auc', 'aupr' or 'auprg'."
  expect_error(are.paired(r, averaged), paired.second, fixed = TRUE)
  expect_error(are.paired(r, auc(averaged)), paired.second, fixed = TRUE)
  expect_error(are.paired(roc2 = r, roc1 = averaged), sub("roc2", "roc1", paired.second), fixed = TRUE)
  refused <- function(what) sprintf("'%s' not available for ROC curves without observations.", what)
  for (x in list(averaged, auc(averaged))) {
    expect_error(var(x), refused("var"), fixed = TRUE)
    expect_error(cov(x, r), refused("cov"), fixed = TRUE)
    expect_error(roc.test(x, r), refused("roc.test"), fixed = TRUE)
    expect_error(are.paired(x, r), refused("are.paired"), fixed = TRUE)
  }
  expect_error(smooth(averaged), refused("smooth"), fixed = TRUE)
  expect_error(power.roc.test(averaged), refused("power.roc.test"), fixed = TRUE)
  expect_error(confint(auc(averaged)), refused("confint"), fixed = TRUE)
  in.list <- "All the elements of the list must be 'roc', 'smooth.roc' or 'auc' objects."
  expect_error(roc.test(list(r, averaged)), in.list, fixed = TRUE)
  expect_error(cov(list(r, averaged)), in.list, fixed = TRUE)
})

test_that("power.roc.test takes the AUC of an average curve as its value", {
  averaged <- average_roc(fold.rocs)
  expected <- power.roc.test(auc = as.numeric(auc(averaged)), ncontrols = 50, ncases = 50)
  expect_equal(power.roc.test(auc = auc(averaged), ncontrols = 50, ncases = 50)$power, expected$power)
  percent <- average_roc(fold.rocs.percent)
  expect_equal(power.roc.test(auc = auc(percent), ncontrols = 50, ncases = 50)$power, expected$power)
  expect_error(
    power.roc.test(auc = auc(averaged, partial.auc = c(1, 0.9)), ncontrols = 50, ncases = 50),
    "Power calculation for one ROC curve is only available for the full AUC.",
    fixed = TRUE
  )
})

test_that("coords of a curve without observations has no counts", {
  averaged <- average_roc(fold.rocs)
  co <- coords(averaged, 0.9, input = "specificity", ret = c("sensitivity", "tp", "fp", "ppv", "accuracy", "fpr", "lr_pos"))
  expect_equal(co$sensitivity, 0.478282828282828)
  expect_identical(c(co$tp, co$fp, co$ppv, co$accuracy), rep(NA_real_, 4))
  expect_equal(co$fpr, 0.1)
  expect_equal(co$lr_pos, co$sensitivity / 0.1)
  co <- coords(averaged, 0.9, input = "specificity", ret = c("sensitivity", "rpp", "lift", "f1", "mcc", "dor"))
  expect_identical(c(co$rpp, co$lift, co$f1, co$mcc), rep(NA_real_, 4))
  expect_equal(co$dor, co$sensitivity * 0.9 / (0.1 * (1 - co$sensitivity)))
  expect_error(coords(averaged, 0.5, input = "rpp"), "Input rpp is not available on a ROC curve without observations.", fixed = TRUE)
  unavailable <- "Input tp is not available on a ROC curve without observations."
  expect_error(coords(averaged, 3, input = "tp"), unavailable, fixed = TRUE)

  # a curve built from densities
  densities <- density_roc(dnorm(seq(-3, 6, 0.1)), dnorm(seq(-3, 6, 0.1), mean = 2))
  co <- coords(densities, 0.9, input = "specificity", ret = c("sensitivity", "tp", "ppv", "fpr"))
  expect_identical(c(co$tp, co$ppv), rep(NA_real_, 2))
  expect_equal(co$fpr, 0.1)
  expect_error(coords(densities, 3, input = "tp"), unavailable, fixed = TRUE)
})

test_that("confint of an average curve is the binomial interval of binom.confint", {
  # Macskassy & Provost (2004), section 3.2: mean +- z sqrt(mean (1 - mean) / k).
  # Expected values from binom::binom.confint(mean * k, k, methods = "asymptotic")
  # (binom 1.1.2), which does not bound them to [0, 1]
  averaged <- average_roc(fold.rocs)
  sp <- c(0.9, 0.7, 0.5, 0.1)
  ci <- confint(averaged, specificities = sp)
  expect_s3_class(ci, c("confint.roc", "data.frame"), exact = TRUE)
  expect_identical(ci$input, rep("specificity", 4))
  expect_identical(ci$x, sp)
  expect_identical(ci$parm, rep("sensitivity", 4))
  expect_equal(ci$lower, c(0.0404351523406475, 0.3307126925928051, 0.3863881568026946, 0.8381529622137042))
  expect_equal(ci$upper, c(0.916130504225009, 1, 1, 1)) # 1.115, 1.135 and 1.112
  expect_identical(attr(ci, "conf.level"), 0.95)
  expect_identical(attr(ci, "k"), 5L)

  # 'k' is the number of curves unless it is given
  ci <- confint(averaged, specificities = sp, level = 0.9, k = 41)
  expect_equal(ci$lower, c(0.349962551283564, 0.608017845714907, 0.650844539746078, 0.934894157808468))
  expect_equal(ci$upper, c(0.606603105282092, 0.837941750244689, 0.870115056213518, 1)) # 1.015
  expect_identical(attr(ci, "k"), 41)

  # Horizontal: the specificity at sensitivities
  ci <- confint(average_roc(fold.rocs, "horizontal"), sensitivities = c(0.5, 0.9))
  expect_identical(ci$input, rep("sensitivity", 2))
  expect_identical(ci$parm, rep("specificity", 2))
  expect_equal(ci$lower, c(0.700373981056834, 0)) # -0.142
  expect_equal(ci$upper, c(1, 0.587123547882841)) # 1.155
})

test_that("confint of an average curve is that of what was averaged", {
  vertical <- average_roc(fold.rocs)
  ci <- confint(vertical)
  expect_identical(ci$x, c(0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1)) # as in confint.roc
  expect_identical(confint(vertical, "se"), ci)
  # matched as in confint.roc
  expect_identical(confint(vertical, "s"), ci)
  expect_identical(confint(vertical, spec = ci$x), ci)
  # an interval holds its mean, and is the point where the mean is 0 or 1
  mean <- coords(vertical, ci$x, input = "specificity", ret = "sensitivity")$sensitivity
  expect_true(all(ci$lower <= mean & mean <= ci$upper))
  expect_identical(c(ci$lower[1], ci$upper[1]), c(1, 1))

  # Thresholds: both coordinates at thresholds of the curve
  threshold <- average_roc(fold.rocs, "threshold")
  ci <- confint(threshold)
  expect_identical(ci$parm, rep(c("specificity", "sensitivity"), each = 11))
  expect_equal(ci$x, rep(c(-Inf, 0.075, 0.125, 0.175, 0.245, 0.31, 0.395, 0.465, 0.54, 0.755, Inf), 2))
  at <- threshold$thresholds[c(10, 20)]
  ci <- confint(threshold, thresholds = at, k = 20)
  half <- function(mean) qnorm(0.975) * sqrt(mean * (1 - mean) / 20)
  sp <- threshold$specificities[c(10, 20)]
  se <- threshold$sensitivities[c(10, 20)]
  expect_equal(ci$lower, pmax(c(sp - half(sp), se - half(se)), 0))
  expect_equal(ci$upper, pmin(c(sp + half(sp), se + half(se)), 1))

  # Percent
  percent <- average_roc(fold.rocs.percent)
  ci <- confint(vertical)
  ci.percent <- confint(percent)
  expect_equal(ci.percent$x, ci$x * 100)
  expect_equal(ci.percent$lower, ci$lower * 100)
  expect_equal(ci.percent$upper, ci$upper * 100)

  expect_output(print(confint(vertical, k = 41)), "95% CI (binomial, k = 41):", fixed = TRUE)
})

test_that("confint of a threshold average takes any threshold, as confint of a curve", {
  skip_on_cran()
  # The specificity and sensitivity of the folds at a threshold, from the observations
  rates <- function(rocs, t, direction) {
    negative <- if (direction == "<") function(x) x < t else function(x) x > t
    c(
      mean(vapply(rocs, function(r) mean(negative(r$controls)), numeric(1))),
      mean(vapply(rocs, function(r) mean(!negative(r$cases)), numeric(1)))
    )
  }
  # CIs without width, at the points themselves
  points <- function(averaged, t) confint(averaged, thresholds = t, level = 0)
  reversed.rocs <- lapply(1:5, function(k) {
    roc(aSAH$outcome[fold == k], -aSAH$s100b[fold == k], levels = c("Good", "Poor"), direction = ">")
  })
  for (rocs in list(fold.rocs, reversed.rocs)) {
    averaged <- average_roc(rocs, "threshold")
    direction <- averaged$direction
    # a typed threshold, one between two values, values of the predictor
    # themselves, and thresholds beyond all values
    value <- averaged$predictor.values[10]
    for (t in c(sign(value) * 0.075, sign(value) * 0.0751, value, averaged$predictor.values[c(1, 50)], -10, 10, -Inf, Inf)) {
      ci <- points(averaged, t)
      expect_identical(ci$x, c(t, t))
      expect_equal(ci$lower, rates(rocs, t, direction), info = paste(direction, t))
      expect_identical(ci$upper, ci$lower)
    }
    # the thresholds of the curve are its points
    ci <- points(averaged, averaged$thresholds)
    expect_identical(ci$lower, c(averaged$specificities, averaged$sensitivities))
  }
  expect_identical(average_roc(fold.rocs, "threshold")$predictor.values, sort(unique(aSAH$s100b)))
  expect_null(average_roc(fold.rocs)$predictor.values)

  # drawn at the point of the curve
  pdf(NULL)
  on.exit(dev.off(), add = TRUE)
  averaged <- average_roc(fold.rocs, "threshold")
  plot(averaged)
  expect_silent(arrows(confint(averaged, thresholds = c(0.075, 0.2))))
})

test_that("confint of an average curve checks its arguments", {
  skip_on_cran()
  vertical <- average_roc(fold.rocs)
  threshold <- average_roc(fold.rocs, "threshold")
  expect_error(confint(vertical, "sp"), "'parm' must be \"se\" for a curve averaged with method = \"vertical\".", fixed = TRUE)
  expect_error(confint(threshold, "se"), "'parm' must be \"thresholds\"", fixed = TRUE)
  expect_error(confint(vertical, level = 95), "'level' must be a single number within the interval [0,1].", fixed = TRUE)
  # level and 'of' first, as in the other confint methods
  expect_error(confint(vertical, "sp", level = 95), "'level' must be a single number within the interval [0,1].", fixed = TRUE)
  expect_error(confint(vertical, of = "se"), "confint() has no 'of' argument: give what to compute the confidence intervals of as 'parm'.", fixed = TRUE)
  expect_error(confint(vertical, k = 0), "'k' must be a single positive number.", fixed = TRUE)
  expect_error(confint(vertical, k = c(5, 10)), "'k' must be a single positive number.", fixed = TRUE)
  expect_error(confint(vertical, c("se", "sp")), "'parm' must be \"se\"", fixed = TRUE)
  expect_error(confint(vertical, sensitivities = 0.5), "'sensitivities' is not available for a curve averaged with method = \"vertical\": use 'specificities' (points given by position are 'specificities').", fixed = TRUE)
  expect_error(confint(threshold, sens = 0.5), "'sensitivities' is not available for a curve averaged with method = \"threshold\": use 'thresholds' (points given by position are 'specificities').", fixed = TRUE)
  # other arguments are disregarded, as in confint.roc
  expect_warning(ci <- confint(vertical, boot.n = 10), disregarded("boot.n"), fixed = TRUE)
  expect_identical(ci, confint(vertical))
  # a point given by position is 'specificities'
  expect_identical(confint(vertical, "se", 0.95, c(0.2, 0.5)), confint(vertical, specificities = c(0.2, 0.5)))
  expect_error(confint(threshold, "thresholds", 0.95, c(0.2, 0.5)), "'specificities' is not available for a curve averaged with method = \"threshold\": use 'thresholds' (points given by position are 'specificities').", fixed = TRUE)
  expect_error(
    confint(average_roc(fold.rocs, "horizontal"), "sp", 0.95, c(0.2, 0.5)),
    "'specificities' is not available for a curve averaged with method = \"horizontal\": use 'sensitivities' (points given by position are 'specificities').",
    fixed = TRUE
  )
  expect_error(confint(vertical, specificities = 90), "'specificities' must be numbers between 0 and 1.", fixed = TRUE)
  expect_error(confint(vertical, specificities = numeric(0)), "'specificities' must be numbers between 0 and 1.", fixed = TRUE)
  expect_error(confint(threshold, thresholds = numeric(0)), "'thresholds' must be numbers.", fixed = TRUE)
  expect_error(confint(threshold, thresholds = c(0.1, NA)), "'thresholds' must be numbers.", fixed = TRUE)
  expect_error(confint(threshold, thresholds = "0.075"), "'thresholds' must be numbers.", fixed = TRUE)
  # an ordered predictor has levels, not numbers, as in confint.roc
  ordered <- average_roc(lapply(1:5, function(k) {
    roc(aSAH$outcome[fold == k], aSAH$wfns[fold == k], levels = c("Good", "Poor"), direction = "<")
  }), "threshold")
  expect_error(confint(ordered, thresholds = 3), "Numeric 'thresholds' is not supported for ordered ROC curves.", fixed = TRUE)
  expect_identical(confint(ordered, thresholds = "3")$x, c("3", "3"))
  expect_error(confint(ordered, thresholds = "6"), "'thresholds' must be levels of the predictor of the average curve.", fixed = TRUE)
  expect_error(confint(ordered, thresholds = character(0)), "'thresholds' must be levels of the predictor of the average curve.", fixed = TRUE)
})

test_that("the confidence intervals of an average curve can be drawn", {
  skip_on_cran()
  pdf(NULL)
  on.exit(dev.off(), add = TRUE)
  for (method in c("vertical", "horizontal", "threshold")) {
    averaged <- average_roc(fold.rocs, method = method)
    plot(averaged)
    expect_silent(arrows(confint(averaged)))
  }
  expect_silent(polygon(confint(average_roc(fold.rocs), specificities = seq(0, 1, 0.05))))
  skip_if_not_installed("ggplot2", minimum_version = "4.0.0")
  for (method in c("vertical", "horizontal", "threshold")) {
    averaged <- average_roc(fold.rocs, method = method)
    expect_s3_class(ggroc(averaged) + geom_errorbar_confint(confint(averaged)), "ggplot")
  }
})

test_that("quantile of an average curve is that of the curves at the points of confint", {
  vertical <- average_roc(fold.rocs)
  # issue #217: at specificity 0.5, type 1 is the range of the 5 folds, type 7 is narrower
  folds <- vapply(fold.rocs, function(r) coords(r, 0.5, input = "specificity")$sensitivity, numeric(1))
  q <- quantile(vertical, c(0.025, 0.975), specificities = 0.5)
  expect_identical(class(q), "data.frame")
  expect_identical(names(q), c("input", "x", "parm", "2.5%", "97.5%"))
  expect_identical(c(q$input, q$parm), c("specificity", "sensitivity"))
  expect_identical(unlist(q[4:5], use.names = FALSE), range(folds))
  expect_equal(unlist(q[4:5], use.names = FALSE), c(0.5454545454545454, 0.9375))
  q7 <- quantile(vertical, c(0.025, 0.975), specificities = 0.5, type = 7)
  expect_equal(unlist(q7[4:5], use.names = FALSE), quantile(folds, c(0.025, 0.975), names = FALSE))
  expect_equal(unlist(q7[4:5], use.names = FALSE), c(0.5575757575757576, 0.93125))

  # at the points of confint by default, with the quartiles as quantile()
  q <- quantile(vertical)
  expect_identical(q$x, confint(vertical)$x)
  expect_identical(names(q), c("input", "x", "parm", "0%", "25%", "50%", "75%", "100%"))
  expect_identical(q[, 1:3], as.data.frame(confint(vertical))[, 1:3])
  for (i in seq_len(nrow(q))) {
    folds <- vapply(fold.rocs, function(r) coords(r, q$x[i], input = "specificity")$sensitivity, numeric(1))
    expect_identical(unlist(q[i, -(1:3)], use.names = FALSE), quantile(folds, seq(0, 1, 0.25), type = 1, names = FALSE))
  }
  # one probability, or none, as quantile()
  expect_identical(names(quantile(vertical, 0.5, specificities = c(0.2, 0.8))), c("input", "x", "parm", "50%"))
  expect_identical(quantile(vertical, numeric(0)), q[, 1:3])

  # horizontal: the specificities at sensitivities
  horizontal <- average_roc(fold.rocs, "horizontal")
  q <- quantile(horizontal, c(0, 1), sensitivities = c(0.5, 0.9))
  expect_identical(q$parm, c("specificity", "specificity"))
  folds <- sapply(fold.rocs, function(r) coords(r, c(0.5, 0.9), input = "sensitivity")$specificity)
  expect_identical(q[["0%"]], apply(folds, 1, min))
  expect_identical(q[["100%"]], apply(folds, 1, max))

  # threshold: both coordinates, from the observations
  threshold <- average_roc(fold.rocs, "threshold")
  at <- c(0.075, 0.2, 0.31)
  q <- quantile(threshold, c(0, 0.5, 1), thresholds = at)
  expect_identical(q$x, rep(at, 2))
  expect_identical(q$parm, rep(c("specificity", "sensitivity"), each = 3))
  sp <- sapply(fold.rocs, function(r) vapply(at, function(t) mean(r$controls < t), numeric(1)))
  se <- sapply(fold.rocs, function(r) vapply(at, function(t) mean(r$cases >= t), numeric(1)))
  expect_equal(q[["0%"]], c(apply(sp, 1, min), apply(se, 1, min)))
  expect_equal(q[["50%"]], c(apply(sp, 1, median), apply(se, 1, median)))
  expect_equal(q[["100%"]], c(apply(sp, 1, max), apply(se, 1, max)))
  # at the points of confint by default
  expect_identical(quantile(threshold, 0.5)$x, confint(threshold)$x)
  # with direction ">"
  reversed.rocs <- lapply(fold.rocs, function(r) roc(r$original.response, -r$original.predictor, levels = r$levels, direction = ">"))
  q <- quantile(average_roc(reversed.rocs, "threshold"), c(0, 1), thresholds = -at)
  sp <- sapply(reversed.rocs, function(r) vapply(-at, function(t) mean(r$controls > t), numeric(1)))
  se <- sapply(reversed.rocs, function(r) vapply(-at, function(t) mean(r$cases <= t), numeric(1)))
  expect_equal(q[["0%"]], c(apply(sp, 1, min), apply(se, 1, min)))
  expect_equal(q[["100%"]], c(apply(sp, 1, max), apply(se, 1, max)))

  # percent
  percent <- average_roc(fold.rocs.percent)
  q.percent <- quantile(percent)
  expect_equal(q.percent$x, quantile(vertical)$x * 100)
  expect_equal(unlist(q.percent[-(1:3)]), unlist(quantile(vertical)[-(1:3)]) * 100)
})

test_that("the mean of the curves is the average curve at any point, steps included", {
  vertical <- average_roc(fold.rocs)
  horizontal <- average_roc(fold.rocs, "horizontal")
  threshold <- average_roc(fold.rocs, "threshold")
  smoothed <- average_roc(c(lapply(fold.rocs[1:2], smooth), fold.rocs[3:5]))
  points <- list(
    average_roc_points(vertical, specificities = c(seq(0, 1, 0.01), unique(vertical$specificities))),
    average_roc_points(horizontal, sensitivities = c(seq(0, 1, 0.01), unique(horizontal$sensitivities))),
    average_roc_points(threshold, thresholds = c(threshold$thresholds, seq(-1, 3, 0.013))),
    average_roc_points(smoothed, specificities = c(seq(0, 1, 0.01), unique(smoothed$specificities)))
  )
  for (p in points) {
    for (coordinate in names(p$means)) {
      expect_equal(rowMeans(p$curves[[coordinate]]), p$means[[coordinate]])
    }
  }
})

test_that("quantile of an average curve checks its arguments", {
  skip_on_cran()
  vertical <- average_roc(fold.rocs)
  expect_error(quantile(vertical, 1.5), "'probs' outside [0,1]", fixed = TRUE)
  expect_error(quantile(vertical, sensitivities = 0.5), "'sensitivities' is not available for a curve averaged with method = \"vertical\": use 'specificities' (points given by position are 'specificities').", fixed = TRUE)
  expect_warning(q <- quantile(vertical, foo = 0.5), disregarded("foo"), fixed = TRUE)
  expect_identical(q, quantile(vertical))
  # the points by name, partially, or by position after probs
  expect_identical(quantile(vertical, 0.5, spec = 0.2), quantile(vertical, 0.5, specificities = 0.2))
  expect_identical(quantile(vertical, 0.5, 0.2), quantile(vertical, 0.5, specificities = 0.2))
  expect_error(
    quantile(average_roc(fold.rocs, "horizontal"), 0.5, 0.2),
    "'specificities' is not available for a curve averaged with method = \"horizontal\": use 'sensitivities' (points given by position are 'specificities').",
    fixed = TRUE
  )
  expect_error(quantile(vertical, specificities = 90), "'specificities' must be numbers between 0 and 1.", fixed = TRUE)
  expect_error(quantile(average_roc(fold.rocs, "threshold"), thresholds = "a"), "'thresholds' must be numbers.", fixed = TRUE)
})

test_that("boxplot of an average curve draws the boxplots of the curves at the points of confint", {
  pdf(NULL)
  on.exit(dev.off(), add = TRUE)
  vertical <- average_roc(fold.rocs)
  expect_silent(stats <- boxplot(vertical, specificities = c(0.2, 0.5, 0.8)))
  folds <- sapply(fold.rocs, function(r) coords(r, c(0.2, 0.5, 0.8), input = "specificity")$sensitivity)
  expect_identical(stats, list(sensitivity = boxplot(split(folds, row(folds)), names = c("0.2", "0.5", "0.8"), plot = FALSE)))
  expect_invisible(boxplot(vertical, add = TRUE))
  # the points by default, matched as in confint
  expect_identical(boxplot(vertical)$sensitivity$names, as.character(confint(vertical)$x))
  expect_identical(boxplot(vertical, spec = c(0.2, 0.5, 0.8)), stats)
  # '...' goes to boxplot
  expect_identical(boxplot(vertical, specificities = c(0.2, 0.5, 0.8), col = "red", border = "blue"), stats)
  # with axes, without a warning
  expect_silent(boxplot(vertical, specificities = c(0.2, 0.5, 0.8), axes = TRUE, add = TRUE))
  # plot = FALSE draws nothing, not even the curve, as in boxplot
  expect_identical(boxplot(vertical, specificities = c(0.2, 0.5, 0.8), plot = FALSE), stats)
  expect_identical(boxplot(vertical, specificities = c(0.2, 0.5, 0.8), range = 0)$sensitivity$out, numeric(0))
  expect_identical(boxplot(vertical, specificities = c(0.2, 0.5, 0.8), pars = NULL), stats)
  # both coordinates with threshold averaging
  threshold <- average_roc(fold.rocs, "threshold")
  stats <- boxplot(threshold, col = "grey")
  expect_identical(names(stats), c("specificity", "sensitivity"))
  expect_identical(stats$sensitivity$names, as.character(confint(threshold)$x[1:11]))
})

test_that("boxplot of an average curve checks its arguments", {
  skip_on_cran()
  pdf(NULL)
  on.exit(dev.off(), add = TRUE)
  vertical <- average_roc(fold.rocs)
  threshold <- average_roc(fold.rocs, "threshold")
  # only the points of the method, as in confint
  expect_error(boxplot(vertical, sensitivities = 0.5), "'sensitivities' is not available for a curve averaged with method = \"vertical\": use 'specificities' (points given by position are 'specificities').", fixed = TRUE)
  expect_error(boxplot(threshold, specificities = 0.5), "'specificities' is not available for a curve averaged with method = \"threshold\": use 'thresholds' (points given by position are 'specificities').", fixed = TRUE)
  # (a point given by position is 'specificities')
  expect_error(boxplot(threshold, c(0.1, 0.2)), "'specificities' is not available for a curve averaged with method = \"threshold\": use 'thresholds' (points given by position are 'specificities').", fixed = TRUE)
  expect_error(boxplot(vertical, pars = "red"), "'pars' must be a list.", fixed = TRUE)
  expect_error(boxplot(vertical, specificities = 90), "'specificities' must be numbers between 0 and 1.", fixed = TRUE)
  # the points set the positions and directions of the boxes, first
  expect_error(boxplot(vertical, at = 0.1), "'at' is set by 'specificities'.", fixed = TRUE)
  expect_error(boxplot(threshold, specificities = 90, at = 0.1), "'at' is set by 'thresholds'.", fixed = TRUE)
  expect_error(boxplot(average_roc(fold.rocs, "horizontal"), horizontal = FALSE), "'horizontal' is set by the averaging method (\"horizontal\").", fixed = TRUE)
})

test_that("boxplot of an average curve draws boxes in the coordinates of the plot", {
  expect_doppelganger("average_roc-boxplot-vertical", function() boxplot(average_roc(fold.rocs)))
  expect_doppelganger("average_roc-boxplot-horizontal", function() {
    plot(average_roc(fold.rocs, "horizontal"), col = "blue")
    boxplot(average_roc(fold.rocs, "horizontal"), sensitivities = c(0.3, 0.6, 0.9), col = "lightblue", add = TRUE)
  })
  percent <- average_roc(fold.rocs.percent, "threshold")
  expect_doppelganger("average_roc-boxplot-threshold-percent", function() boxplot(percent))
  # 'pars' of the user over the narrower boxes; arguments matched exactly,
  # as by boxplot: 'horiz' is not 'horizontal'
  expect_doppelganger("average_roc-boxplot-pars", function() {
    boxplot(average_roc(fold.rocs), specificities = c(0.2, 0.5, 0.8), pars = list(boxwex = 0.1), horiz = TRUE)
  })
  # a single box is as wide as several, as in geom_boxplot_average
  expect_doppelganger("average_roc-boxplot-single", function() boxplot(average_roc(fold.rocs), specificities = 0.5))
  # plot = FALSE draws nothing, not even the curve, as in boxplot
  vertical <- average_roc(fold.rocs)
  expect_same_figure(function() boxplot(vertical, specificities = 0.5, plot = FALSE), function() NULL)
  expect_same_figure(function() boxplot(vertical, specificities = 0.5, plot = 0), function() NULL)
  # labels are passed as they are, as by boxplot (here plotmath)
  alpha <- "not the label"
  expect_same_figure(
    function() boxplot(vertical, specificities = 0.5, ann = TRUE, main = quote(alpha)),
    function() boxplot(vertical, specificities = 0.5, ann = TRUE, main = expression(alpha))
  )
})
