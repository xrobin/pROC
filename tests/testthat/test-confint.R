library(pROC)
data(aSAH)

s.s100b <- smooth(r.s100b)

# The lower and upper bounds of a CI of ci(), without attributes
bounds <- function(ci) {
  if (is.matrix(ci)) unname(ci[, c(1, 3), drop = FALSE]) else matrix(as.numeric(ci)[c(1, 3)], nrow = 1)
}

test_that("confint of a ROC curve is the CI of the AUC, as a matrix", {
  x <- confint(r.s100b)
  expect_identical(x, matrix(as.numeric(ci(r.s100b))[c(1, 3)], nrow = 1, dimnames = list("auc", c("2.5 %", "97.5 %"))))
  # the columns of confint in base R
  expect_identical(colnames(x), colnames(confint(lm(s100b ~ 1, aSAH))))
  expect_identical(confint(r.s100b, "auc"), x)
  expect_identical(confint(r.s100b, 1), x)
  # level is the conf.level, and the other arguments are those of ci
  x <- confint(r.s100b, "auc", level = 0.9, method = "delong", scale = "logit")
  expect_identical(colnames(x), c("5 %", "95 %"))
  expect_identical(unname(x), bounds(ci(r.s100b, conf.level = 0.9, method = "delong", scale = "logit")))
  # on the scale of the curve
  expect_identical(unname(confint(r.s100b.percent)), bounds(ci(r.s100b.percent)))
  expect_equal(confint(r.s100b.percent), confint(r.s100b) * 100)
  # partial AUC
  set.seed(42)
  x <- confint(r.s100b.partial1, boot.n = 10, progress = "none")
  set.seed(42)
  expect_identical(unname(x), bounds(ci(r.s100b.partial1, boot.n = 10, progress = "none")))
})

test_that("confint names the columns of one-sided CIs after their probabilities", {
  lower <- confint(r.s100b, level = 0.9, sides = "lower")
  expect_identical(colnames(lower), c("10 %", "100 %"))
  expect_identical(unname(lower), bounds(ci(r.s100b, conf.level = 0.9, sides = "lower")))
  upper <- confint(s.s100b, level = 0.9, sides = "upper")
  expect_identical(colnames(upper), c("0 %", "90 %"))
  expect_identical(unname(upper[c("a", "b"), ]), bounds(ci(s.s100b, of = "parameters", conf.level = 0.9, sides = "upper")))
  # the open end is 0 or 100, and the other bound keeps its decimals
  expect_identical(colnames(confint(r.s100b, level = 0.975, sides = "lower")), c("2.5 %", "100 %"))
  expect_identical(colnames(confint(r.s100b, level = 0.975, sides = "upper")), c("0 %", "97.5 %"))
  expect_identical(colnames(confint(r.s100b, level = 0.9999, sides = "upper")), c("0 %", "99.99 %"))
  for (level in c(0, 0.975, 0.999, 1)) {
    expect_identical(colnames(confint(s.s100b, "a", level = level)), colnames(confint(lm(s100b ~ 1, aSAH), level = level)))
  }
})

test_that("confint of a binormal fit has the AUC and the parameters", {
  x <- confint(s.s100b)
  expect_identical(dimnames(x), list(c("auc", "a", "b"), c("2.5 %", "97.5 %")))
  expect_identical(unname(x["auc", , drop = FALSE]), bounds(ci(s.s100b)))
  expect_identical(unname(x[c("a", "b"), ]), bounds(ci(s.s100b, of = "parameters")))
  # rows in the order of parm, by name or number
  expect_identical(confint(s.s100b, c("b", "auc")), x[c("b", "auc"), ])
  expect_identical(confint(s.s100b, 2:3), x[c("a", "b"), ])
  expect_identical(confint(s.s100b, "b"), x["b", , drop = FALSE])
  expect_identical(unname(confint(s.s100b, c("a", "b"), level = 0.9)), bounds(ci(s.s100b, of = "parameters", conf.level = 0.9)))
  # the AUC is on the scale of the curve, a and b have no scale
  percent <- confint(smooth(r.s100b.percent))
  expect_equal(percent["auc", ], x["auc", ] * 100)
  expect_equal(percent[c("a", "b"), ], x[c("a", "b"), ])
  # the parameters only have the ML method
  # they are refused before the AUC is bootstrapped
  expect_no_warning(expect_error(confint(s.s100b, method = "delong"), "'arg' should be", fixed = TRUE))
  set.seed(42)
  x <- confint(s.s100b, "auc", method = "bootstrap", boot.n = 10, progress = "none")
  set.seed(42)
  expect_identical(unname(x), bounds(ci(s.s100b, method = "bootstrap", boot.n = 10, progress = "none")))
})

test_that("confint of a proper fit has the AUC and the parameters", {
  skip_if_not_installed("mvtnorm")
  s.proper <- smooth(r.wfns, method = "proper")
  x <- confint(s.proper, level = 0.9)
  expect_identical(dimnames(x), list(c("auc", "da", "c"), c("5 %", "95 %")))
  expect_identical(unname(x["auc", , drop = FALSE]), bounds(ci(s.proper, conf.level = 0.9)))
  expect_identical(unname(x[c("da", "c"), ]), bounds(ci(s.proper, of = "parameters", conf.level = 0.9)))
  expect_identical(confint(s.proper, c("c", "auc"), level = 0.9), x[c("c", "auc"), ])
  expect_identical(confint(s.proper, 2, level = 0.9), x["da", , drop = FALSE])
  # "c" is the parameter, not the coordinates
  expect_identical(confint(s.proper, "c", level = 0.9), x["c", , drop = FALSE])
  expect_identical(confint(s.proper, "d", level = 0.9), x["da", , drop = FALSE])
})

test_that("confint of curves without a maximum-likelihood fit has the AUC only", {
  s.density <- smooth(r.s100b, method = "density")
  expect_identical(rownames(confint(s.density, boot.n = 10, progress = "none")), "auc")
  # curves smoothed by pROC 1.19 hold a and b without their variance
  s.legacy <- s.s100b
  s.legacy$binormal <- NULL
  s.legacy$model <- lm(sp ~ se, data.frame(sp = c(1, 0.5, -0.2), se = c(-1, 0.3, 1)))
  expect_identical(rownames(confint(s.legacy, boot.n = 10, progress = "none")), "auc")
  expect_error(
    confint(s.legacy, c("auc", "a")),
    "Parameters are only available for curves smoothed with method=\"binormal\" or \"proper\" by pROC 1.20 or later.",
    fixed = TRUE
  )
})

test_that("confint matches parm partially, an exact match first", {
  x <- confint(s.s100b)
  expect_identical(confint(s.s100b, "au"), x["auc", , drop = FALSE])
  expect_identical(confint(s.s100b, c("b", "au", "a")), x[c("b", "auc", "a"), ])
  # "a" is the parameter of a binormal curve, and the AUC of the others
  expect_identical(confint(r.s100b, "a"), confint(r.s100b, "auc"))
  # "c" is the coordinates, except on proper curves
  for (parm in c("c", "coord")) {
    set.seed(42)
    obtained <- confint(s.s100b, parm, x = 0.9, input = "specificity", boot.n = 10, progress = "none")
    set.seed(42)
    expect_identical(obtained, confint(s.s100b, "coords", x = 0.9, input = "specificity", boot.n = 10, progress = "none"))
  }
  set.seed(42)
  obtained <- confint(r.s100b, "thres", thresholds = 0.2, boot.n = 10, progress = "none")
  set.seed(42)
  expect_identical(obtained, confint(r.s100b, "thresholds", thresholds = 0.2, boot.n = 10, progress = "none"))
  # ambiguous and unknown names
  msg <- "'parm' must be any of \"auc\", or one of \"se\", \"sp\", \"coords\", \"thresholds\"."
  expect_error(confint(r.s100b, "s"), msg, fixed = TRUE)
  expect_error(confint(r.s100b, "b"), msg, fixed = TRUE)
  expect_error(confint(r.s100b, "aucs"), msg, fixed = TRUE)
  expect_error(confint(r.s100b, 2), msg, fixed = TRUE)
  msg <- "'parm' must be any of \"auc\", \"a\", \"b\", or one of \"se\", \"sp\", \"coords\"."
  expect_error(confint(s.s100b, "da"), msg, fixed = TRUE)
  # the CIs with one row per point are not combined
  expect_error(confint(s.s100b, c("a", "coords")), msg, fixed = TRUE)
  expect_error(confint(s.s100b, c("se", "sp")), msg, fixed = TRUE)
  # no thresholds of smoothed curves, and no parameters of the curves of pROC 1.19
  expect_error(confint(s.s100b, "thresholds"), msg, fixed = TRUE)
  s.legacy <- s.s100b
  s.legacy$binormal <- NULL
  s.legacy$model <- lm(sp ~ se, data.frame(sp = c(1, 0.5, -0.2), se = c(-1, 0.3, 1)))
  expect_error(confint(s.legacy, "da"), "'parm' must be any of \"auc\", or one of \"se\", \"sp\", \"coords\".", fixed = TRUE)
})

test_that("confint has one row per point of the other CIs", {
  cols <- c("2.5 %", "97.5 %")
  for (curve in list(r.s100b, s.s100b)) {
    set.seed(42)
    x <- confint(curve, "se", specificities = c(0.9, 0.95), boot.n = 10, progress = "none")
    set.seed(42)
    expected <- ci.se(curve, specificities = c(0.9, 0.95), boot.n = 10, progress = "none")
    expect_identical(x, matrix(bounds(expected), nrow = 2, dimnames = list(c("0.9", "0.95"), cols)))

    set.seed(42)
    x <- confint(curve, "sp", level = 0.9, sensitivities = 0.8, sides = "lower", boot.n = 10, progress = "none")
    set.seed(42)
    expected <- ci.sp(curve, conf.level = 0.9, sensitivities = 0.8, sides = "lower", boot.n = 10, progress = "none")
    expect_identical(x, matrix(bounds(expected), nrow = 1, dimnames = list("0.8", c("10 %", "100 %"))))

    # one row per coordinate and point, named coordinate.point
    set.seed(42)
    x <- confint(curve, "coords", x = c(0.5, 0.9), input = "specificity", ret = c("sensitivity", "ppv"), boot.n = 10, progress = "none")
    set.seed(42)
    expected <- ci.coords(curve, x = c(0.5, 0.9), input = "specificity", ret = c("sensitivity", "ppv"), boot.n = 10, progress = "none")
    expect_identical(dimnames(x), list(c("sensitivity.0.5", "sensitivity.0.9", "ppv.0.5", "ppv.0.9"), cols))
    expect_identical(unname(x), rbind(bounds(expected$sensitivity), bounds(expected$ppv)))

    # a single point
    set.seed(42)
    x <- confint(curve, "coords", x = 0.9, input = "specificity", ret = c("sensitivity", "ppv"), boot.n = 10, progress = "none")
    set.seed(42)
    expected <- ci.coords(curve, x = 0.9, input = "specificity", ret = c("sensitivity", "ppv"), boot.n = 10, progress = "none")
    expect_identical(dimnames(x), list(c("sensitivity.0.9", "ppv.0.9"), cols))
    expect_identical(unname(x), rbind(bounds(expected$sensitivity), bounds(expected$ppv)))
  }

  set.seed(42)
  x <- confint(r.s100b, "thresholds", thresholds = c(0.1, 0.2), boot.n = 10, progress = "none")
  set.seed(42)
  expected <- ci.thresholds(r.s100b, thresholds = c(0.1, 0.2), boot.n = 10, progress = "none")
  expect_identical(dimnames(x), list(c("specificity.0.1", "specificity.0.2", "sensitivity.0.1", "sensitivity.0.2"), cols))
  expect_identical(unname(x), rbind(bounds(expected$specificity), bounds(expected$sensitivity)))

  # percent curves
  set.seed(42)
  x <- confint(r.s100b.percent, "se", specificities = 90, boot.n = 10, progress = "none")
  set.seed(42)
  expected <- ci.se(r.s100b.percent, specificities = 90, boot.n = 10, progress = "none")
  expect_identical(x, matrix(bounds(expected), nrow = 1, dimnames = list("90%", cols)))
})
