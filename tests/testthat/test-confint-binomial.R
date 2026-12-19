library(pROC)
data(aSAH)

# The bounds of a CI of base R (binom.test, prop.test)
base_bounds <- function(test) {
  as.numeric(test$conf.int)
}

test_that("the binomial CIs are those of Clopper and Pearson (1934) and Newcombe (1998)", {
  binomial <- pROC:::ci_binomial
  # Newcombe (1998), Table I: methods 3 (Wilson) and 5 (Clopper-Pearson)
  k <- c(81, 15, 0, 1)
  n <- c(263, 148, 20, 29)
  wilson <- binomial(k, n, 0.95, "two.sided", "wilson")
  expect_identical(round(wilson[, c(1, 3)], 4), cbind(c(0.2553, 0.0624, 0, 0.0061), c(0.3662, 0.1605, 0.1611, 0.1718)))
  clopper.pearson <- binomial(k, n, 0.95, "two.sided", "clopper.pearson")
  expect_identical(round(clopper.pearson[, c(1, 3)], 4), cbind(c(0.2527, 0.0578, 0, 0.0009), c(0.3676, 0.1617, 0.1684, 0.1776)))
  expect_identical(wilson[, 2], k / n)
  # Clopper and Pearson (1934), example A: 8 out of 30
  expect_identical(round(binomial(8, 30, 0.95, "two.sided", "clopper.pearson")[c(1, 3)], 2), c(0.12, 0.46))
  expect_identical(round(binomial(8, 30, 0.99, "two.sided", "clopper.pearson")[c(1, 3)], 2), c(0.09, 0.52))
})

test_that("confint has binomial CIs of the sensitivities and specificities at thresholds", {
  # tn = 39 and 58 of 72 controls, tp = 31 and 26 of 41 cases
  thresholds <- c(0.115, 0.205)
  x <- confint(r.s100b, "thresholds", thresholds = thresholds, method = "clopper.pearson")
  expect_s3_class(x, c("confint.roc", "data.frame"), exact = TRUE)
  expect_identical(x$parm, rep(c("specificity", "sensitivity"), each = 2))
  expect_identical(x$x, rep(thresholds, 2))
  expected <- list(binom.test(39, 72), binom.test(58, 72), binom.test(31, 41), binom.test(26, 41))
  expect_equal(cbind(x$lower, x$upper), do.call(rbind, lapply(expected, base_bounds)))
  expect_identical(attr(x, "method"), "clopper.pearson")
  expect_null(attr(x, "boot.n"))
  expect_identical(capture.output(print(x))[1], "95% CI (Clopper-Pearson):")

  x <- confint(r.s100b, "thresholds", thresholds = thresholds, level = 0.9, method = "wilson")
  expected <- list(prop.test(39, 72, conf.level = 0.9, correct = FALSE), prop.test(58, 72, conf.level = 0.9, correct = FALSE), prop.test(31, 41, conf.level = 0.9, correct = FALSE), prop.test(26, 41, conf.level = 0.9, correct = FALSE))
  expect_equal(cbind(x$lower, x$upper), do.call(rbind, lapply(expected, base_bounds)))
  expect_identical(capture.output(print(x))[1], "90% CI (Wilson):")
})

test_that("confint has binomial CIs of the rates of coords at thresholds", {
  x <- confint(r.s100b.percent, "coords", x = 0.205, ret = c("threshold", "tpr", "1-specificity", "fnr"), method = "wilson")
  expect_identical(x$parm, c("threshold", "tpr", "1-specificity", "fnr"))
  expected <- list(prop.test(26, 41, correct = FALSE), prop.test(14, 72, correct = FALSE), prop.test(15, 41, correct = FALSE))
  expect_identical(c(x$lower[1], x$upper[1]), c(0.205, 0.205))
  expect_equal(cbind(x$lower, x$upper)[-1, ], 100 * do.call(rbind, lapply(expected, base_bounds)))
  # one-sided, as base R
  x <- confint(r.s100b, "coords", x = 0.205, ret = "specificity", sides = "lower", method = "clopper.pearson")
  expect_equal(c(x$lower, x$upper), base_bounds(binom.test(58, 72, alternative = "greater")))
  x <- confint(r.s100b, "coords", x = 0.205, ret = "sensitivity", sides = "upper", method = "wilson")
  expect_equal(c(x$lower, x$upper), base_bounds(prop.test(26, 41, alternative = "less", correct = FALSE)))
})

test_that("binomial CIs of ordered predictors, special and missing thresholds", {
  skip_on_cran()
  # the levels of an ordered predictor
  x <- confint(r.wfns, "coords", x = "3", method = "clopper.pearson")
  counts <- coords(r.wfns, "3", ret = c("tn", "tp"))
  expected <- list(binom.test(counts$tn, 72), binom.test(counts$tp, 41))
  expect_equal(cbind(x$lower, x$upper), do.call(rbind, lapply(expected, base_bounds)))
  x <- confint(r.wfns, "thresholds", thresholds = "all", method = "wilson")
  expect_identical(nrow(x), 2L * length(r.wfns$thresholds))
  # the special thresholds are determined on the curve once
  best <- coords(r.s100b, "best", ret = "threshold")$threshold
  expect_identical(
    confint(r.s100b, "thresholds", thresholds = "best", method = "wilson")[c("lower", "upper")],
    confint(r.s100b, "thresholds", thresholds = best, method = "wilson")[c("lower", "upper")]
  )
  # a missing threshold has no interval
  x <- confint(r.s100b, "thresholds", thresholds = c(NA, 0.205), method = "clopper.pearson")
  expect_identical(is.na(x$lower), c(TRUE, FALSE, TRUE, FALSE))
  # a perfect curve has binomial intervals: no warning
  perfect <- roc(c(0, 0, 0, 1, 1, 1), c(1, 2, 3, 4, 5, 6), quiet = TRUE)
  expect_no_warning(x <- confint(perfect, "thresholds", thresholds = 3.5, method = "clopper.pearson"))
  expect_equal(x$lower, rep(base_bounds(binom.test(3, 3))[1], 2))
})

test_that("binomial CIs at the limits of the level", {
  skip_on_cran()
  binomial <- pROC:::ci_binomial
  k <- c(0, 3, 5, NA)
  for (method in c("clopper.pearson", "wilson")) {
    expect_identical(binomial(k, 5, 1, "two.sided", method), cbind(c(0, 0, 0, NA), k / 5, c(1, 1, 1, NA)))
    expect_identical(binomial(k, 5, 1, "lower", method), cbind(c(0, 0, 0, NA), k / 5, c(1, 1, 1, NA)))
  }
  expect_identical(binomial(k, 5, 0, "two.sided", "wilson"), cbind(k / 5, k / 5, k / 5))
  # the bounds of k = 0 and n are exact
  wilson <- binomial(c(0, 5), 5, 0.95, "two.sided", "wilson")
  expect_identical(c(wilson[1, 1], wilson[2, 3]), c(0, 1))
})

test_that("binomial CIs are only available for rates at fixed thresholds", {
  skip_on_cran()
  only <- "method = \"wilson\" is only available for the confidence intervals of \"thresholds\" and \"coords\" of curves that are not smoothed."
  expect_error(confint(r.s100b, method = "wilson"), only, fixed = TRUE)
  expect_error(confint(r.s100b, "se", method = "wilson"), only, fixed = TRUE)
  expect_error(confint(smooth(r.s100b), "coords", x = 0.9, input = "specificity", method = "wilson"), only, fixed = TRUE)
  expect_error(
    confint(r.s100b, "thresholds", method = "delong"),
    "Only method = \"bootstrap\", \"clopper.pearson\" and \"wilson\" are available for the confidence intervals of 'thresholds'.",
    fixed = TRUE
  )
  weighted <- roc(aSAH$outcome, aSAH$s100b, weights = rep(1:2, length.out = nrow(aSAH)), quiet = TRUE)
  expect_error(
    confint(weighted, "thresholds", method = "clopper.pearson"),
    "method = \"clopper.pearson\" is not supported for ROC curves with observation weights.",
    fixed = TRUE
  )
  fixed <- "method = \"wilson\" needs fixed thresholds: 'x' must be thresholds, with input = \"threshold\"."
  e <- tryCatch(confint(r.s100b, "coords", x = "best", method = "wilson"), error = identity)
  expect_identical(conditionMessage(e), fixed)
  expect_identical(conditionCall(e), quote(confint.roc(r.s100b, "coords", x = "best", method = "wilson")))
  expect_error(confint(r.s100b, "coords", x = 0.9, input = "specificity", method = "wilson"), fixed, fixed = TRUE)
  expect_error(confint(r.s100b, "coords", x = "precision-recall", method = "wilson"), fixed, fixed = TRUE)
  expect_error(
    confint(r.s100b, "coords", x = 0.205, ret = c("ppv", "sensitivity", "youden"), method = "wilson"),
    "No binomial confidence interval of 'ppv', 'youden': method = \"wilson\" is available for the rates of the cases or of the controls (sensitivity, specificity and their complements).",
    fixed = TRUE
  )
})
