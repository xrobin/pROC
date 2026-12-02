library(pROC)
data(aSAH)

s.s100b <- smooth(r.s100b)

# The lower and upper bounds of a CI of ci(), as columns
bounds <- function(ci) {
  if (is.matrix(ci)) {
    data.frame(lower = unname(ci[, 1]), upper = unname(ci[, 3]))
  } else {
    data.frame(lower = as.numeric(ci)[1], upper = as.numeric(ci)[3])
  }
}

test_that("confint of a ROC curve is the CI of the AUC, as a data frame", {
  x <- confint(r.s100b)
  expect_identical(x, cbind(parm = "auc", bounds(ci(r.s100b))))
  expect_identical(vapply(x, class, ""), c(parm = "character", lower = "numeric", upper = "numeric"))
  expect_identical(confint(r.s100b, "auc"), x)
  # level is the conf.level, and the other arguments are those of ci
  x <- confint(r.s100b, "auc", level = 0.9, method = "delong", scale = "logit")
  expect_identical(x, cbind(parm = "auc", bounds(ci(r.s100b, conf.level = 0.9, method = "delong", scale = "logit"))))
  # on the scale of the curve
  expect_identical(confint(r.s100b.percent), cbind(parm = "auc", bounds(ci(r.s100b.percent))))
  expect_equal(confint(r.s100b.percent)[-1], confint(r.s100b)[-1] * 100)
  # partial AUC
  set.seed(42)
  x <- confint(r.s100b.partial1, boot.n = 10, progress = "none")
  set.seed(42)
  expect_identical(x, cbind(parm = "auc", bounds(ci(r.s100b.partial1, boot.n = 10, progress = "none"))))
})

test_that("confint of an auc object is the CI of that AUC", {
  expect_identical(confint(auc(r.s100b)), cbind(parm = "auc", bounds(ci(auc(r.s100b)))))
  expect_identical(confint(auc(r.s100b)), confint(r.s100b))
  expect_identical(confint(auc(r.s100b.percent)), confint(r.s100b.percent))
  # the AUC of a binormal fit has no parameters
  expect_identical(confint(auc(s.s100b)), cbind(parm = "auc", bounds(ci(auc(s.s100b)))))
  # level is the conf.level, and the other arguments are those of ci
  x <- confint(auc(r.s100b), "a", level = 0.9, method = "delong", sides = "upper")
  expect_identical(x, cbind(parm = "auc", bounds(ci(auc(r.s100b), conf.level = 0.9, method = "delong", sides = "upper"))))
  # partial AUC
  set.seed(42)
  x <- confint(auc(r.s100b, partial.auc = c(1, 0.9)), boot.n = 10, progress = "none")
  set.seed(42)
  expect_identical(x, cbind(parm = "auc", bounds(ci(auc(r.s100b, partial.auc = c(1, 0.9)), boot.n = 10, progress = "none"))))
  expect_identical(confint(auc(r.s100b), character(0)), data.frame(parm = character(0), lower = numeric(0), upper = numeric(0)))
  # ci of an auc object has no 'of'
  expect_error(confint(auc(r.s100b), "se"), "'parm' must be \"auc\".", fixed = TRUE)
  expect_error(confint(auc(s.s100b), "b"), "'parm' must be \"auc\".", fixed = TRUE)
})

test_that("confint of an aupr or auprg object is the CI of that area", {
  for (area in list(aupr(r.s100b), auprg(r.s100b), aupr(r.s100b.percent))) {
    set.seed(42)
    x <- confint(area, level = 0.9, sides = "upper", boot.n = 10, progress = "none")
    set.seed(42)
    expected <- ci(area, conf.level = 0.9, sides = "upper", boot.n = 10, progress = "none")
    expect_identical(x, cbind(parm = class(area), bounds(expected)))
  }
  expect_identical(confint(aupr(r.s100b), character(0)), data.frame(parm = character(0), lower = numeric(0), upper = numeric(0)))
  # ci of these objects has no 'of', and only the bootstrap
  expect_error(confint(aupr(r.s100b), "auc"), "'parm' must be \"aupr\".", fixed = TRUE)
  expect_error(confint(auprg(r.s100b), "auc"), "'parm' must be \"auprg\".", fixed = TRUE)
  expect_error(
    confint(aupr(r.s100b), method = "delong"),
    "Only method = \"bootstrap\" is available for the areas under the precision-recall and precision-recall-gain curves.",
    fixed = TRUE
  )
})

test_that("confint of multiclass curves and AUCs is the CI of the AUC", {
  for (object in list(mc.ovo, auc(mc.ovo))) {
    expect_identical(confint(object), cbind(parm = "auc", bounds(ci(mc.ovo))))
  }
  # level is the conf.level, and the other arguments are those of ci
  x <- confint(mc.ovo, "a", level = 0.9, scale = "logit")
  expect_identical(x, cbind(parm = "auc", bounds(ci(mc.ovo, conf.level = 0.9, scale = "logit"))))
  # univariate curves
  for (object in list(mc.uv.ovo, auc(mc.uv.ovr))) {
    set.seed(42)
    x <- confint(object, boot.n = 10, progress = "none")
    set.seed(42)
    expect_identical(x, cbind(parm = "auc", bounds(ci(object, boot.n = 10, progress = "none"))))
  }
  # as in ci, only the AUC has a CI
  expect_error(confint(mc.ovo, "se"), "'ci.se' not available for multiclass ROC curves.", fixed = TRUE)
  expect_error(confint(auc(mc.uv.ovo), "coords"), "'ci.coords' not available for multiclass ROC curves.", fixed = TRUE)
  expect_error(
    confint(mc.ovo, "parameters"),
    "'parm' must be any of \"auc\", or one of \"thresholds\", \"sp\", \"se\", \"coords\".",
    fixed = TRUE
  )
})

test_that("confint has the bounds of one-sided CIs", {
  lower <- confint(r.s100b, level = 0.9, sides = "lower")
  expect_identical(lower, cbind(parm = "auc", bounds(ci(r.s100b, conf.level = 0.9, sides = "lower"))))
  expect_identical(lower$upper, 1)
  upper <- confint(s.s100b, "parameters", level = 0.9, sides = "upper")
  expect_identical(upper[-1], bounds(ci(s.s100b, of = "parameters", conf.level = 0.9, sides = "upper")))
  expect_identical(upper$lower, c(-Inf, 0))
})

test_that("confint of a binormal fit has the AUC and the parameters", {
  x <- confint(s.s100b)
  expect_identical(x, cbind(parm = c("auc", "a", "b"), rbind(bounds(ci(s.s100b)), bounds(ci(s.s100b, of = "parameters")))))
  # rows in the order of parm
  expect_identical(confint(s.s100b, c("b", "auc")), data.frame(x[c(3, 1), ], row.names = NULL))
  expect_identical(confint(s.s100b, "b"), data.frame(x[3, ], row.names = NULL))
  # "parameters" is all of them, as in ci
  expect_identical(confint(s.s100b, "parameters"), data.frame(x[2:3, ], row.names = NULL))
  expect_identical(confint(s.s100b, c("param", "auc")), data.frame(x[c(2, 3, 1), ], row.names = NULL))
  expect_identical(confint(s.s100b, c("a", "b"), level = 0.9)[-1], bounds(ci(s.s100b, of = "parameters", conf.level = 0.9)))
  # the AUC is on the scale of the curve, a and b have no scale
  percent <- confint(smooth(r.s100b.percent))
  expect_equal(percent[1, -1], x[1, -1] * 100)
  expect_equal(percent[-1, ], x[-1, ])
  # the parameters only have the ML method: they are refused before the AUC is bootstrapped
  expect_no_warning(expect_error(confint(s.s100b, method = "delong"), "The CI of the parameters is only available with method=\"ml\".", fixed = TRUE))
  set.seed(42)
  x <- confint(s.s100b, "auc", method = "bootstrap", boot.n = 10, progress = "none")
  set.seed(42)
  expect_identical(x, cbind(parm = "auc", bounds(ci(s.s100b, method = "bootstrap", boot.n = 10, progress = "none"))))
})

test_that("confint of a proper fit has the AUC and the parameters", {
  skip_if_not_installed("mvtnorm")
  s.proper <- smooth(r.wfns, method = "proper")
  x <- confint(s.proper, level = 0.9)
  expect_identical(x, cbind(
    parm = c("auc", "da", "c"),
    rbind(bounds(ci(s.proper, conf.level = 0.9)), bounds(ci(s.proper, of = "parameters", conf.level = 0.9)))
  ))
  expect_identical(confint(s.proper, c("c", "auc"), level = 0.9), data.frame(x[c(3, 1), ], row.names = NULL))
  expect_identical(confint(s.proper, "parameters", level = 0.9), data.frame(x[2:3, ], row.names = NULL))
  # "c" is the parameter, not the coordinates
  expect_identical(confint(s.proper, "c", level = 0.9), data.frame(x[3, ], row.names = NULL))
  expect_identical(confint(s.proper, "d", level = 0.9), data.frame(x[2, ], row.names = NULL))
})

test_that("confint of curves without a maximum-likelihood fit has the AUC only", {
  s.density <- smooth(r.s100b, method = "density")
  expect_identical(confint(s.density, boot.n = 10, progress = "none")$parm, "auc")
  expect_error(
    confint(s.density, "parameters"),
    "Parameters are only available for curves smoothed with method=\"binormal\" or \"proper\" by pROC 1.20 or later.",
    fixed = TRUE
  )
})

test_that("confint without any parm has no row", {
  expect_identical(confint(s.s100b, character(0)), data.frame(parm = character(0), lower = numeric(0), upper = numeric(0)))
})

test_that("confint has one row per point and coordinate of the other CIs", {
  for (curve in list(r.s100b, s.s100b)) {
    set.seed(42)
    x <- confint(curve, "se", specificities = c(0.9, 0.95), boot.n = 10, progress = "none")
    set.seed(42)
    expected <- ci.se(curve, specificities = c(0.9, 0.95), boot.n = 10, progress = "none")
    expect_identical(x, cbind(input = "specificity", x = c(0.9, 0.95), parm = "sensitivity", bounds(expected)))

    set.seed(42)
    x <- confint(curve, "sp", level = 0.9, sensitivities = 0.8, sides = "lower", boot.n = 10, progress = "none")
    set.seed(42)
    expected <- ci.sp(curve, conf.level = 0.9, sensitivities = 0.8, sides = "lower", boot.n = 10, progress = "none")
    expect_identical(x, cbind(input = "sensitivity", x = 0.8, parm = "specificity", bounds(expected)))

    # the points of each coordinate
    set.seed(42)
    x <- confint(curve, "coords", x = c(0.5, 0.9), input = "specificity", ret = c("sensitivity", "ppv"), boot.n = 10, progress = "none")
    set.seed(42)
    expected <- ci.coords(curve, x = c(0.5, 0.9), input = "specificity", ret = c("sensitivity", "ppv"), boot.n = 10, progress = "none")
    expect_identical(x, cbind(
      input = "specificity", x = c(0.5, 0.9, 0.5, 0.9), parm = rep(c("sensitivity", "ppv"), each = 2),
      rbind(bounds(expected$sensitivity), bounds(expected$ppv))
    ))

    # a single point
    set.seed(42)
    x <- confint(curve, "coords", x = 0.9, input = "sensitivity", ret = c("specificity", "ppv"), boot.n = 10, progress = "none")
    set.seed(42)
    expected <- ci.coords(curve, x = 0.9, input = "sensitivity", ret = c("specificity", "ppv"), boot.n = 10, progress = "none")
    expect_identical(x, cbind(
      input = "sensitivity", x = 0.9, parm = c("specificity", "ppv"),
      rbind(bounds(expected$specificity), bounds(expected$ppv))
    ))
  }

  # x is not always a number
  set.seed(42)
  x <- confint(r.s100b, "coords", x = "best", ret = "specificity", boot.n = 10, progress = "none")
  set.seed(42)
  expected <- ci.coords(r.s100b, x = "best", ret = "specificity", boot.n = 10, progress = "none")
  expect_identical(x, cbind(input = "threshold", x = "best", parm = "specificity", bounds(expected$specificity)))

  set.seed(42)
  x <- confint(r.s100b, "thresholds", thresholds = c(0.1, 0.2), boot.n = 10, progress = "none")
  set.seed(42)
  expected <- ci.thresholds(r.s100b, thresholds = c(0.1, 0.2), boot.n = 10, progress = "none")
  expect_identical(x, cbind(
    input = "threshold", x = c(0.1, 0.2, 0.1, 0.2), parm = rep(c("specificity", "sensitivity"), each = 2),
    rbind(bounds(expected$specificity), bounds(expected$sensitivity))
  ))

  # percent curves
  set.seed(42)
  x <- confint(r.s100b.percent, "se", specificities = 90, boot.n = 10, progress = "none")
  set.seed(42)
  expected <- ci.se(r.s100b.percent, specificities = 90, boot.n = 10, progress = "none")
  expect_identical(x, cbind(input = "specificity", x = 90, parm = "sensitivity", bounds(expected)))
})

test_that("confint matches parm partially, an exact match first", {
  x <- confint(s.s100b)
  expect_identical(confint(s.s100b, "au"), data.frame(x[1, ], row.names = NULL))
  expect_identical(confint(s.s100b, c("b", "au", "a")), data.frame(x[c(3, 1, 2), ], row.names = NULL))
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
  msg <- "'parm' must be any of \"auc\", or one of \"thresholds\", \"sp\", \"se\", \"coords\"."
  expect_error(confint(r.s100b, "s"), msg, fixed = TRUE)
  expect_error(confint(r.s100b, "b"), msg, fixed = TRUE)
  expect_error(confint(r.s100b, "aucs"), msg, fixed = TRUE)
  # as ci, empirical curves have no parameters
  expect_error(confint(r.s100b, "parameters"), msg, fixed = TRUE)
  # parameters are not numbered
  expect_error(confint(r.s100b, 1), msg, fixed = TRUE)
  msg <- "'parm' must be any of \"auc\", \"parameters\", \"a\", \"b\", or one of \"sp\", \"se\", \"coords\"."
  expect_error(confint(s.s100b, "da"), msg, fixed = TRUE)
  # the CIs with one row per point are not combined
  expect_error(confint(s.s100b, c("a", "coords")), msg, fixed = TRUE)
  expect_error(confint(s.s100b, c("se", "sp")), msg, fixed = TRUE)
  # no thresholds of smoothed curves
  expect_error(confint(s.s100b, "thresholds"), msg, fixed = TRUE)
})
