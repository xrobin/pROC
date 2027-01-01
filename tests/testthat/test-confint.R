library(pROC)
data(aSAH)

s.s100b <- smooth(r.s100b)

# The columns of a confint result, without its class and attributes
frame <- function(x) {
  as.data.frame(lapply(x, identity))
}

expect_frame <- function(object, expected) {
  expect_identical(frame(object), frame(expected))
}

# The record of a ci object or confint result: its attributes, without the
# structure and what confint has in columns
record <- function(x) {
  a <- attributes(x)
  a <- a[setdiff(names(a), c(
    "class", "names", "row.names", "dim", "dimnames",
    "specificities", "sensitivities", "thresholds", "x", "input", "ret"
  ))]
  a[order(names(a))]
}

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
  expect_frame(x, cbind(parm = "auc", bounds(ci(r.s100b))))
  expect_identical(vapply(x, class, ""), c(parm = "character", lower = "numeric", upper = "numeric"))
  expect_frame(confint(r.s100b, "auc"), x)
  # level is the conf.level, and the other arguments are those of ci
  x <- confint(r.s100b, "auc", level = 0.9, method = "delong", scale = "logit")
  expect_frame(x, cbind(parm = "auc", bounds(ci(r.s100b, conf.level = 0.9, method = "delong", scale = "logit"))))
  # on the scale of the curve
  expect_frame(confint(r.s100b.percent), cbind(parm = "auc", bounds(ci(r.s100b.percent))))
  expect_equal(frame(confint(r.s100b.percent))[-1], frame(confint(r.s100b))[-1] * 100)
  # the full AUC of a curve that holds a partial AUC (that of auc(curve))
  expect_frame(confint(r.s100b.partial1), confint(r.s100b))
  expect_identical(attr(confint(r.s100b.partial1), "method"), "delong")
  expect_identical(attr(confint(r.s100b.partial1), "auc"), auc(r.s100b.partial1))
  expect_identical(as.numeric(attr(confint(r.s100b.partial1), "auc")), as.numeric(auc(r.s100b)))
  expect_frame(confint(r.s100b.percent.partial1), confint(r.s100b.percent))
})

test_that("confint takes only its own arguments", {
  skip_on_cran()
  # partial AUC arguments: the CI of a partial AUC is that of auc(curve, partial.auc = )
  expect_warning(x <- confint(r.s100b, partial.auc = c(1, 0.8)), disregarded("partial.auc"), fixed = TRUE)
  expect_frame(x, confint(r.s100b))
  r0 <- roc(aSAH$outcome, aSAH$s100b, auc = FALSE, quiet = TRUE)
  expect_warning(x <- confint(r0, partial.auc = c(1, 0.8)), disregarded("partial.auc"), fixed = TRUE)
  expect_frame(x, confint(r.s100b))
  expect_warning(
    x <- confint(r.s100b, reuse.auc = FALSE, partial.auc = c(1, 0.8)),
    disregarded("reuse.auc", "partial.auc"),
    fixed = TRUE
  )
  expect_frame(x, confint(r.s100b))
  # unknown and misspelt arguments, and arguments of ci() that confint does not have
  expect_warning(confint(r.s100b, foo = 1), disregarded("foo"), fixed = TRUE)
  set.seed(42)
  expect_warning(x <- confint(r.s100b, method = "bootstrap", boot.m = 10, boot.n = 20, progress = "none"), disregarded("boot.m"), fixed = TRUE)
  expect_identical(attr(x, "boot.n"), 20)
  expect_warning(confint(r.s100b, conf.level = 0.9), disregarded("conf.level"), fixed = TRUE)
  expect_warning(confint(auc(r.s100b), parallel = TRUE), disregarded("parallel"), fixed = TRUE)
  expect_warning(x <- confint(mc.ovo, partial.auc = c(1, 0.9), conf.level = 0.9), disregarded("partial.auc", "conf.level"), fixed = TRUE)
  expect_frame(x, confint(mc.ovo))
  expect_warning(confint(auc(mc.ovo), foo = 1), "In confint.mv.multiclass.auc(auc(mc.ovo), foo = 1)", fixed = TRUE)
  set.seed(42)
  expect_warning(x <- confint(aupr(r.s100b), boot.m = 5, boot.n = 10, progress = "none"), disregarded("boot.m"), fixed = TRUE)
  expect_identical(attr(x, "boot.n"), 10)
  # names are not matched partially: arguments after '...'
  set.seed(42)
  expect_warning(x <- confint(r.s100b, "se", spec = 0.9, boot.n = 10, progress = "none"), disregarded("spec"), fixed = TRUE)
  expect_identical(x$x, seq(0, 100, 10) / 100)
  # the warning names the call
  expect_warning(confint(r.s100b, foo = 1), "In confint.roc(r.s100b, foo = 1)", fixed = TRUE)
  # the methods of se and sp depend on the curve
  expect_error(
    confint(smooth(r.s100b, method = "density"), "se", method = "ml"),
    "Only method = \"bootstrap\" is available for the confidence intervals of 'se'.",
    fixed = TRUE
  )
  expect_error(
    confint(s.s100b, "sp", method = "delong"),
    "Only method = \"bootstrap\" and \"ml\" are available for the confidence intervals of 'sp'.",
    fixed = TRUE
  )
  expect_error(
    confint(r.s100b, "se", method = "delong"),
    "Only method = \"bootstrap\" and \"asymptotic\" are available for the confidence intervals of 'se'.",
    fixed = TRUE
  )
  expect_error(
    confint(s.s100b, "coords", x = 0.9, input = "specificity", method = "ml"),
    "Only method = \"bootstrap\" is available for the confidence intervals of 'coords'.",
    fixed = TRUE
  )
  set.seed(42)
  x <- confint(r.s100b, "se", method = "boot", boot.n = 10, progress = "none")
  set.seed(42)
  expect_frame(x, confint(r.s100b, "se", boot.n = 10, progress = "none"))
})

test_that("confint warns once about a perfect curve, naming itself", {
  skip_on_cran()
  perfect <- roc(c(0, 0, 0, 1, 1, 1), c(1, 2, 3, 4, 5, 6), quiet = TRUE)
  msg <- "confint() of a ROC curve with AUC == 1 always gives null intervals, which can be misleading."
  expect_warning(x <- confint(perfect), msg, fixed = TRUE)
  expect_identical(c(x$lower, x$upper), c(1, 1))
  expect_warning(confint(auc(perfect)), msg, fixed = TRUE)
  set.seed(42)
  expect_warning(confint(perfect, "se", boot.n = 10, progress = "none"), msg, fixed = TRUE)
  set.seed(42)
  expect_warning(confint(perfect, "thresholds", boot.n = 10, progress = "none"), msg, fixed = TRUE)
  expect_no_warning(confint(perfect, character(0)))
  set.seed(42)
  e <- tryCatch(confint(aupr(perfect), boot.n = 10, progress = "none"), warning = identity)
  expect_identical(conditionMessage(e), msg)
  expect_identical(conditionCall(e), quote(confint.aupr(aupr(perfect), boot.n = 10, progress = "none")))
  set.seed(42)
  expect_warning(confint(auprg(perfect), boot.n = 10, progress = "none"), msg, fixed = TRUE)
  mc.perfect <- multiclass.roc(c(1, 1, 2, 2, 3, 3), c(1, 2, 3, 4, 5, 6), quiet = TRUE)
  e <- tryCatch(confint(mc.perfect), warning = identity)
  expect_identical(conditionMessage(e), msg)
  expect_identical(conditionCall(e), quote(confint.multiclass.roc(mc.perfect)))
})

test_that("confint of an auc object is the CI of that AUC", {
  expect_frame(confint(auc(r.s100b)), cbind(parm = "auc", bounds(ci(auc(r.s100b)))))
  expect_frame(confint(auc(r.s100b)), confint(r.s100b))
  expect_frame(confint(auc(r.s100b.percent)), confint(r.s100b.percent))
  # the AUC only by default, also for the AUC of a binormal fit
  expect_frame(confint(auc(s.s100b)), cbind(parm = "auc", bounds(ci(auc(s.s100b)))))
  # level is the conf.level, and the other arguments are those of ci
  x <- confint(auc(r.s100b), "a", level = 0.9, method = "delong", sides = "upper")
  expect_frame(x, cbind(parm = "auc", bounds(ci(auc(r.s100b), conf.level = 0.9, method = "delong", sides = "upper"))))
  # partial AUC
  set.seed(42)
  x <- confint(auc(r.s100b, partial.auc = c(1, 0.9)), boot.n = 10, progress = "none")
  set.seed(42)
  expect_frame(x, cbind(parm = "auc", bounds(ci(auc(r.s100b, partial.auc = c(1, 0.9)), boot.n = 10, progress = "none"))))
  expect_frame(confint(auc(r.s100b), character(0)), data.frame(parm = character(0), lower = numeric(0), upper = numeric(0)))
})

test_that("confint of an auc object takes the parm of its curve", {
  pauc <- auc(r.s100b, partial.auc = c(1, 0.9))
  # the thresholds and the coordinates are those of ci.thresholds and
  # ci.coords on the AUC: "best" is searched within the partial AUC
  best <- coords(pauc, "best", ret = "threshold")$threshold
  expect_false(identical(best, coords(r.s100b, "best", ret = "threshold")$threshold))
  set.seed(42)
  x <- confint(pauc, "thresholds", thresholds = "best", boot.n = 10, progress = "none")
  set.seed(42)
  expected <- ci.thresholds(pauc, thresholds = "best", boot.n = 10, progress = "none")
  expect_identical(as.vector(attr(expected, "thresholds")), best)
  expect_frame(x, cbind(
    input = "threshold", x = best, parm = c("specificity", "sensitivity"),
    rbind(bounds(expected$specificity), bounds(expected$sensitivity))
  ))
  # the record of the CI, and the partial AUC the best point is searched in
  expect_identical(record(x)[names(record(expected))], record(expected))
  expect_identical(attr(x, "auc"), pauc)
  expect_s3_class(attr(x, "roc"), "roc")
  set.seed(42)
  x <- confint(pauc, "coords", x = "best", ret = c("threshold", "specificity"), boot.n = 10, progress = "none")
  set.seed(42)
  expected <- ci.coords(pauc, x = "best", ret = c("threshold", "specificity"), boot.n = 10, progress = "none")
  expect_frame(x, cbind(
    input = "threshold", x = "best", parm = c("threshold", "specificity"),
    rbind(bounds(expected$threshold), bounds(expected$specificity))
  ))
  expect_identical(record(x)[names(record(expected))], record(expected))
  expect_identical(attr(x, "auc"), pauc)
  # the other intervals are those of its curve, at the points given
  for (area in list(auc(r.s100b), pauc)) {
    set.seed(42)
    x <- confint(area, "se", level = 0.9, specificities = c(0.9, 0.95), boot.n = 10, progress = "none")
    set.seed(42)
    expected <- confint(r.s100b, "se", level = 0.9, specificities = c(0.9, 0.95), boot.n = 10, progress = "none")
    expect_frame(x, expected)
    expect_identical(record(x)[names(record(expected))], record(expected))
    # only a partial AUC is kept
    expect_identical(attr(x, "auc"), if (has.partial.auc(area)) area)
    set.seed(42)
    x <- confint(area, "sp", sensitivities = 0.8, boot.n = 10, progress = "none")
    set.seed(42)
    expect_frame(x, confint(r.s100b, "sp", sensitivities = 0.8, boot.n = 10, progress = "none"))
  }
  # the AUC of a smoothed curve: its parameters, and no thresholds
  expect_frame(confint(auc(s.s100b), c("b", "auc", "a")), confint(s.s100b, c("b", "auc", "a")))
  expect_frame(confint(auc(s.s100b), "parameters"), confint(s.s100b, "parameters"))
  set.seed(42)
  x <- confint(auc(s.s100b), "coords", x = 0.9, input = "specificity", boot.n = 10, progress = "none")
  set.seed(42)
  expected <- ci.coords(auc(s.s100b), x = 0.9, input = "specificity", boot.n = 10, progress = "none")
  expect_frame(x, cbind(
    input = "specificity", x = 0.9, parm = c("specificity", "sensitivity"),
    rbind(bounds(expected$specificity), bounds(expected$sensitivity))
  ))
  msg <- "'parm' must be any of \"auc\", \"parameters\", \"a\", \"b\", or one of \"sp\", \"se\", \"coords\"."
  expect_error(confint(auc(s.s100b), "thresholds"), msg, fixed = TRUE)
  # as for the curve: the intervals with one row per point are alone, and
  # the level is checked first
  msg <- "'parm' must be any of \"auc\", or one of \"thresholds\", \"sp\", \"se\", \"coords\"."
  expect_error(confint(pauc, c("auc", "se")), msg, fixed = TRUE)
  expect_error(confint(pauc, "parameters"), msg, fixed = TRUE)
  expect_error(confint(pauc, "thresholds", level = 2), "'level' must be a single number within the interval [0,1].", fixed = TRUE)
})

test_that("confint of a partial AUC computes se and sp across its range by default", {
  skip_on_cran()
  across <- function(range) seq(min(range), max(range), length.out = 11)
  areas <- list(
    list(curve = r.s100b, range = c(1, 0.9)),
    list(curve = r.s100b.percent, range = c(100, 90)),
    list(curve = r.s100b, range = c(0.8, 0.95))
  )
  for (a in areas) {
    in.sp <- auc(a$curve, partial.auc = a$range)
    in.se <- auc(a$curve, partial.auc = a$range, partial.auc.focus = "sensitivity")
    # the sensitivity across a range of specificities
    set.seed(42)
    x <- confint(in.sp, "se", boot.n = 10, progress = "none")
    set.seed(42)
    expected <- ci.se(a$curve, specificities = across(a$range), boot.n = 10, progress = "none")
    expect_frame(x, cbind(input = "specificity", x = across(a$range), parm = "sensitivity", bounds(expected)))
    expect_identical(record(x)[names(record(expected))], record(expected))
    # the specificity across a range of sensitivities
    set.seed(42)
    x <- confint(in.se, "sp", boot.n = 10, progress = "none")
    set.seed(42)
    expected <- ci.sp(a$curve, sensitivities = across(a$range), boot.n = 10, progress = "none")
    expect_frame(x, cbind(input = "sensitivity", x = across(a$range), parm = "specificity", bounds(expected)))
    # a range in the other coordinate: the whole curve, as ci.se and ci.sp
    set.seed(42)
    x <- confint(in.se, "se", boot.n = 10, progress = "none")
    set.seed(42)
    expect_frame(x, confint(a$curve, "se", boot.n = 10, progress = "none"))
    set.seed(42)
    x <- confint(in.sp, "sp", boot.n = 10, progress = "none")
    set.seed(42)
    expect_frame(x, confint(a$curve, "sp", boot.n = 10, progress = "none"))
  }
  # the points given are used as they are, in or out of the range
  pauc <- auc(r.s100b, partial.auc = c(1, 0.9))
  given <- list(
    list(area = pauc, curve = r.s100b, parm = "se", level = 0.95, points = c(0.5, 0.95)),
    list(area = auc(r.s100b, partial.auc = c(1, 0.9), partial.auc.focus = "sensitivity"), curve = r.s100b, parm = "sp", level = 0.9, points = c(0.5, 0.95)),
    list(area = auc(r.s100b.percent, partial.auc = c(100, 90)), curve = r.s100b.percent, parm = "se", level = 0.95, points = c(50, 95))
  )
  for (p in given) {
    at <- setNames(list(p$points), if (p$parm == "se") "specificities" else "sensitivities")
    set.seed(42)
    x <- do.call(confint, c(list(p$area, p$parm, p$level, boot.n = 10, progress = "none"), at))
    set.seed(42)
    expect_frame(x, do.call(confint, c(list(p$curve, p$parm, p$level, boot.n = 10, progress = "none"), at)))
    expect_identical(x$x, p$points)
  }
  # a level by position is not the points
  set.seed(42)
  x <- confint(pauc, "se", 0.9, boot.n = 10, progress = "none")
  expect_identical(x$x, across(c(1, 0.9)))
  expect_identical(attr(x, "conf.level"), 0.9)
  # the full AUC, and the AUC of a smoothed curve
  set.seed(42)
  x <- confint(auc(r.s100b), "se", boot.n = 10, progress = "none")
  set.seed(42)
  expect_frame(x, confint(r.s100b, "se", boot.n = 10, progress = "none"))
  set.seed(42)
  x <- confint(auc(s.s100b, partial.auc = c(1, 0.9)), "se", boot.n = 10, progress = "none")
  set.seed(42)
  expected <- ci.se(s.s100b, specificities = across(c(1, 0.9)), boot.n = 10, progress = "none")
  expect_frame(x, cbind(input = "specificity", x = across(c(1, 0.9)), parm = "sensitivity", bounds(expected)))
})

test_that("confint of an aupr or auprg object is the CI of that area", {
  skip_on_cran()
  for (area in list(aupr(r.s100b), auprg(r.s100b), aupr(r.s100b.percent))) {
    set.seed(42)
    x <- confint(area, level = 0.9, sides = "upper", boot.n = 10, progress = "none")
    set.seed(42)
    expected <- ci(area, conf.level = 0.9, sides = "upper", boot.n = 10, progress = "none")
    expect_frame(x, cbind(parm = class(area), bounds(expected)))
  }
  expect_frame(confint(aupr(r.s100b), character(0)), data.frame(parm = character(0), lower = numeric(0), upper = numeric(0)))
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
  skip_on_cran()
  for (object in list(mc.ovo, auc(mc.ovo))) {
    expect_frame(confint(object), cbind(parm = "auc", bounds(ci(mc.ovo))))
  }
  # level is the conf.level, and the other arguments are those of ci
  x <- confint(mc.ovo, "a", level = 0.9, scale = "logit")
  expect_frame(x, cbind(parm = "auc", bounds(ci(mc.ovo, conf.level = 0.9, scale = "logit"))))
  # univariate curves
  for (object in list(mc.uv.ovo, auc(mc.uv.ovr))) {
    set.seed(42)
    x <- confint(object, boot.n = 10, progress = "none")
    set.seed(42)
    expect_frame(x, cbind(parm = "auc", bounds(ci(object, boot.n = 10, progress = "none"))))
  }
  expect_frame(confint(mc.ovo, character(0)), data.frame(parm = character(0), lower = numeric(0), upper = numeric(0)))
  # only the AUC has a CI
  for (parm in c("se", "coords", "parameters")) {
    expect_error(confint(mc.ovo, parm), "'parm' must be \"auc\".", fixed = TRUE)
  }
  expect_error(confint(auc(mc.uv.ovo), "coords"), "'parm' must be \"auc\".", fixed = TRUE)
  # the full AUC of a curve, not the AUC stored in it
  mc.partial <- multiclass.roc(mc.response, mc.marker, partial.auc = c(1, 0.9), quiet = TRUE)
  set.seed(42)
  x <- confint(mc.partial, boot.n = 10, progress = "none")
  set.seed(42)
  expect_frame(x, confint(mc.uv.ovo, boot.n = 10, progress = "none"))
})

test_that("confint has the bounds of one-sided CIs", {
  lower <- confint(r.s100b, level = 0.9, sides = "lower")
  expect_frame(lower, cbind(parm = "auc", bounds(ci(r.s100b, conf.level = 0.9, sides = "lower"))))
  expect_identical(lower$upper, 1)
  upper <- confint(s.s100b, "parameters", level = 0.9, sides = "upper")
  expect_frame(upper[-1], bounds(ci(s.s100b, of = "parameters", conf.level = 0.9, sides = "upper")))
  expect_identical(upper$lower, c(-Inf, 0))
})

test_that("confint of a binormal fit has the AUC and the parameters", {
  skip_on_cran()
  x <- confint(s.s100b)
  expect_frame(x, cbind(parm = c("auc", "a", "b"), rbind(bounds(ci(s.s100b)), bounds(ci(s.s100b, of = "parameters")))))
  # rows in the order of parm
  expect_frame(confint(s.s100b, c("b", "auc")), data.frame(x[c(3, 1), ], row.names = NULL))
  expect_frame(confint(s.s100b, "b"), data.frame(x[3, ], row.names = NULL))
  # "parameters" is all of them, as in ci
  expect_frame(confint(s.s100b, "parameters"), data.frame(x[2:3, ], row.names = NULL))
  expect_frame(confint(s.s100b, c("param", "auc")), data.frame(x[c(2, 3, 1), ], row.names = NULL))
  expect_frame(confint(s.s100b, c("a", "b"), level = 0.9)[-1], bounds(ci(s.s100b, of = "parameters", conf.level = 0.9)))
  # the AUC is on the scale of the curve, a and b have no scale
  percent <- confint(smooth(r.s100b.percent))
  expect_equal(frame(percent)[1, -1], frame(x)[1, -1] * 100)
  expect_equal(frame(percent)[-1, ], frame(x)[-1, ])
  # the parameters only have the ML method: they are refused before the AUC is bootstrapped
  expect_no_warning(expect_error(confint(s.s100b, method = "delong"), "The CI of the parameters is only available with method=\"ml\".", fixed = TRUE))
  set.seed(42)
  x <- confint(s.s100b, "auc", method = "bootstrap", boot.n = 10, progress = "none")
  set.seed(42)
  expect_frame(x, cbind(parm = "auc", bounds(ci(s.s100b, method = "bootstrap", boot.n = 10, progress = "none"))))
})

test_that("confint of a proper fit has the AUC and the parameters", {
  skip_on_cran()
  skip_if_not_installed("mvtnorm")
  s.proper <- smooth(r.wfns, method = "proper")
  x <- confint(s.proper, level = 0.9)
  expect_frame(x, cbind(
    parm = c("auc", "da", "c"),
    rbind(bounds(ci(s.proper, conf.level = 0.9)), bounds(ci(s.proper, of = "parameters", conf.level = 0.9)))
  ))
  expect_frame(confint(s.proper, c("c", "auc"), level = 0.9), data.frame(x[c(3, 1), ], row.names = NULL))
  expect_frame(confint(s.proper, "parameters", level = 0.9), data.frame(x[2:3, ], row.names = NULL))
  # "c" is the parameter, not the coordinates
  expect_frame(confint(s.proper, "c", level = 0.9), data.frame(x[3, ], row.names = NULL))
  expect_frame(confint(s.proper, "d", level = 0.9), data.frame(x[2, ], row.names = NULL))
})

test_that("confint of curves without a maximum-likelihood fit has the AUC only", {
  skip_on_cran()
  s.density <- smooth(r.s100b, method = "density")
  expect_identical(confint(s.density, boot.n = 10, progress = "none")$parm, "auc")
  expect_error(
    confint(s.density, "parameters"),
    "Parameters are only available for curves smoothed with method=\"binormal\" or \"proper\".",
    fixed = TRUE
  )
})

test_that("confint without any parm has no row", {
  expect_frame(confint(s.s100b, character(0)), data.frame(parm = character(0), lower = numeric(0), upper = numeric(0)))
})

test_that("confint has one row per point and coordinate of the other CIs", {
  skip_on_cran()
  for (curve in list(r.s100b, s.s100b)) {
    set.seed(42)
    x <- confint(curve, "se", specificities = c(0.9, 0.95), boot.n = 10, progress = "none")
    set.seed(42)
    expected <- ci.se(curve, specificities = c(0.9, 0.95), boot.n = 10, progress = "none")
    expect_frame(x, cbind(input = "specificity", x = c(0.9, 0.95), parm = "sensitivity", bounds(expected)))

    set.seed(42)
    x <- confint(curve, "sp", level = 0.9, sensitivities = 0.8, sides = "lower", boot.n = 10, progress = "none")
    set.seed(42)
    expected <- ci.sp(curve, conf.level = 0.9, sensitivities = 0.8, sides = "lower", boot.n = 10, progress = "none")
    expect_frame(x, cbind(input = "sensitivity", x = 0.8, parm = "specificity", bounds(expected)))

    # the points of each coordinate
    set.seed(42)
    x <- confint(curve, "coords", x = c(0.5, 0.9), input = "specificity", ret = c("sensitivity", "ppv"), boot.n = 10, progress = "none")
    set.seed(42)
    expected <- ci.coords(curve, x = c(0.5, 0.9), input = "specificity", ret = c("sensitivity", "ppv"), boot.n = 10, progress = "none")
    expect_frame(x, cbind(
      input = "specificity", x = c(0.5, 0.9, 0.5, 0.9), parm = rep(c("sensitivity", "ppv"), each = 2),
      rbind(bounds(expected$sensitivity), bounds(expected$ppv))
    ))

    # a single point
    set.seed(42)
    x <- confint(curve, "coords", x = 0.9, input = "sensitivity", ret = c("specificity", "ppv"), boot.n = 10, progress = "none")
    set.seed(42)
    expected <- ci.coords(curve, x = 0.9, input = "sensitivity", ret = c("specificity", "ppv"), boot.n = 10, progress = "none")
    expect_frame(x, cbind(
      input = "sensitivity", x = 0.9, parm = c("specificity", "ppv"),
      rbind(bounds(expected$specificity), bounds(expected$ppv))
    ))
  }

  # x is not always a number
  set.seed(42)
  x <- confint(r.s100b, "coords", x = "best", ret = "specificity", boot.n = 10, progress = "none")
  set.seed(42)
  expected <- ci.coords(r.s100b, x = "best", ret = "specificity", boot.n = 10, progress = "none")
  expect_frame(x, cbind(input = "threshold", x = "best", parm = "specificity", bounds(expected$specificity)))

  set.seed(42)
  x <- confint(r.s100b, "thresholds", thresholds = c(0.1, 0.2), boot.n = 10, progress = "none")
  set.seed(42)
  expected <- ci.thresholds(r.s100b, thresholds = c(0.1, 0.2), boot.n = 10, progress = "none")
  expect_frame(x, cbind(
    input = "threshold", x = c(0.1, 0.2, 0.1, 0.2), parm = rep(c("specificity", "sensitivity"), each = 2),
    rbind(bounds(expected$specificity), bounds(expected$sensitivity))
  ))

  # percent curves
  set.seed(42)
  x <- confint(r.s100b.percent, "se", specificities = 90, boot.n = 10, progress = "none")
  set.seed(42)
  expected <- ci.se(r.s100b.percent, specificities = 90, boot.n = 10, progress = "none")
  expect_frame(x, cbind(input = "specificity", x = 90, parm = "sensitivity", bounds(expected)))
})

test_that("ML confint of the se and sp of a binormal curve matches McNeil & Hanley and ROCFIT", {
  # McNeil & Hanley (1984), Table 1, p. 143: rating 1 is definitely abnormal
  r <- roc(controls = rep(1:5, c(2, 11, 6, 6, 33)), cases = rep(1:5, c(33, 11, 2, 2, 3)), direction = ">")
  s <- smooth(r)
  x <- confint(s, "se", specificities = c(0.95, 0.9, 0.8, 0.5), method = "ml")
  expect_identical(names(x), c("input", "x", "parm", "lower", "upper"))
  # p. 144: 49-84% at 5% FP. All the digits: output of ROCFIT on these data
  expect_equal(x$lower, c(0.4910, 0.6168, 0.7318, 0.8520), tolerance = 2e-4)
  expect_equal(x$upper, c(0.8389, 0.8827, 0.9326, 0.9884), tolerance = 2e-4)
  expect_identical(attr(x, "method"), "ml")
  expect_null(attr(x, "boot.n"))
  expect_output(print(x), "95% CI (maximum likelihood):", fixed = TRUE)

  # Ma & Hall (1993), p. 194: the line a' - b' y of the horizontal band, with
  # y = qnorm(q), and the covariance matrix of a' = a / b and b' = 1 / b
  a <- coef(s)[["a"]]
  b <- coef(s)[["b"]]
  v <- vcov(s)
  v.aa <- v[1, 1] / b^2 - 2 * a * v[1, 2] / b^3 + a^2 * v[2, 2] / b^4
  v.ab <- a * v[2, 2] / b^4 - v[1, 2] / b^3
  v.bb <- v[2, 2] / b^4
  q <- c(0.1, 0.5, 0.8, 0.95)
  y <- qnorm(q)
  sp <- a / b - y / b
  se <- sqrt(v.aa - 2 * y * v.ab + y^2 * v.bb)
  x <- confint(s, "sp", 0.9, sensitivities = q, method = "ml")
  expect_equal(x$lower, pnorm(sp - qnorm(0.95) * se))
  expect_equal(x$upper, pnorm(sp + qnorm(0.95) * se))
})

test_that("ML confint of se and sp takes the arguments of the bootstrap", {
  skip_on_cran()
  at <- c(0, 0.5, NA, 0.9, 1)
  for (parm in c("se", "sp")) {
    ci <- function(curve, at, ...) {
      points <- setNames(list(at), if (parm == "se") "specificities" else "sensitivities")
      do.call(confint, c(list(curve, parm, method = "ml", ...), points))
    }
    x <- ci(s.s100b, at)
    # the ends of the curve are fixed
    expect_identical(x$lower[c(1, 5)], c(1, 0))
    expect_identical(x$upper[c(1, 5)], c(1, 0))
    expect_identical(is.na(x$lower), is.na(at))
    expect_identical(is.na(x$upper), is.na(at))
    x1 <- ci(s.s100b, c(0, 1), level = 1)
    expect_identical(c(x1$lower, x1$upper), c(1, 0, 1, 0))
    # one-sided
    lower <- ci(s.s100b, at, level = 0.975, sides = "lower")
    expect_equal(lower$lower, x$lower)
    expect_identical(lower$upper, c(1, 1, NA, 1, 1))
    upper <- ci(s.s100b, at, level = 0.975, sides = "upper")
    expect_identical(upper$lower, c(0, 0, NA, 0, 0))
    expect_equal(upper$upper, x$upper)
    # percent
    percent <- ci(smooth(r.s100b.percent), at * 100)
    expect_equal(percent$lower, x$lower * 100)
    expect_equal(percent$upper, x$upper * 100)
    # out of range
    name <- if (parm == "se") "specificities" else "sensitivities"
    expect_error(ci(s.s100b, c(0.5, 1.5)), sprintf("'%s' must be numbers within the interval [0,1].", name), fixed = TRUE)
    expect_error(ci(s.s100b, "a"), sprintf("'%s' must be numbers", name), fixed = TRUE)
  }
  # the default points are those of the bootstrap, partial AUC included
  expect_identical(confint(s.s100b, "se", method = "ml")$x, seq(0, 100, 10) / 100)
  expect_equal(confint(auc(s.s100b, partial.auc = c(1, 0.9)), "se", method = "ml")$x, seq(0.9, 1, 0.01))
})

test_that("confint matches parm partially, an exact match first", {
  skip_on_cran()
  x <- confint(s.s100b)
  expect_frame(confint(s.s100b, "au"), data.frame(x[1, ], row.names = NULL))
  expect_frame(confint(s.s100b, c("b", "au", "a")), data.frame(x[c(3, 1, 2), ], row.names = NULL))
  # "a" is the parameter of a binormal curve, and the AUC of the others
  expect_frame(confint(r.s100b, "a"), confint(r.s100b, "auc"))
  # "c" is the coordinates, except on proper curves
  for (parm in c("c", "coord")) {
    set.seed(42)
    obtained <- confint(s.s100b, parm, x = 0.9, input = "specificity", boot.n = 10, progress = "none")
    set.seed(42)
    expect_frame(obtained, confint(s.s100b, "coords", x = 0.9, input = "specificity", boot.n = 10, progress = "none"))
  }
  set.seed(42)
  obtained <- confint(r.s100b, "thres", thresholds = 0.2, boot.n = 10, progress = "none")
  set.seed(42)
  expect_frame(obtained, confint(r.s100b, "thresholds", thresholds = 0.2, boot.n = 10, progress = "none"))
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

test_that("confint results keep the record of the CI", {
  skip_on_cran()
  x <- confint(r.s100b, level = 0.9, sides = "upper")
  expect_s3_class(x, c("confint.roc", "data.frame"), exact = TRUE)
  expected <- ci(r.s100b, conf.level = 0.9, sides = "upper")
  expect_identical(record(x), record(expected))
  expect_identical(attr(x, "method"), "delong")
  expect_identical(attr(x, "conf.level"), 0.9)
  expect_identical(attr(x, "auc"), attr(expected, "auc"))
  # areas
  for (area in list(auc(r.s100b, partial.auc = c(1, 0.9)), aupr(r.s100b), auprg(r.s100b))) {
    set.seed(42)
    x <- confint(area, boot.n = 10, progress = "none")
    set.seed(42)
    expect_identical(record(x), record(ci(area, boot.n = 10, progress = "none")))
  }
  # the points of a curve: the curve is kept
  args <- list(se = list(), sp = list(), coords = list(x = 0.9, input = "specificity"), thresholds = list())
  for (parm in names(args)) {
    set.seed(42)
    x <- do.call(confint, c(list(r.s100b, parm, boot.n = 10, boot.stratified = FALSE, progress = "none"), args[[parm]]))
    set.seed(42)
    expected <- do.call(ci, c(list(r.s100b, of = parm, boot.n = 10, boot.stratified = FALSE, progress = "none"), args[[parm]]))
    expect_identical(record(x), record(expected))
    expect_identical(attr(x, "roc"), attr(expected, "roc"))
  }
  # the AUC and the parameters of a fit: the records of both, by maximum likelihood
  x <- confint(s.s100b)
  expect_identical(record(x)[names(record(ci(s.s100b)))], record(ci(s.s100b)))
  expect_identical(attr(x, "method"), "ml")
  expect_identical(attr(x, "roc"), attr(ci(s.s100b, of = "parameters"), "roc"))
  expect_identical(record(confint(s.s100b, "parameters")), record(ci(s.s100b, of = "parameters")))
  # no CI was computed without any parm
  expect_identical(record(confint(r.s100b, character(0), level = 0.9)), list(conf.level = 0.9))
})

test_that("confint results print the level and the method, then the data frame", {
  skip_on_cran()
  header <- function(x) capture.output(print(x))[1]
  x <- confint(r.s100b)
  expect_output(expect_identical(print(x), x))
  expect_identical(capture.output(print(x))[-1], capture.output(print(frame(x), digits = 4)))
  expect_identical(capture.output(print(x, digits = 7))[-1], capture.output(print(frame(x), digits = 7)))
  expect_identical(header(x), "95% CI (DeLong):")
  expect_identical(header(confint(r.s100b, level = 0.9, sides = "lower", scale = "logit")), "90% one-sided CI (DeLong, logit scale):")
  expect_identical(header(confint(s.s100b)), "95% CI (maximum likelihood):")
  expect_identical(header(confint(r.s100b, method = "bootstrap", boot.n = 10, progress = "none")), "95% CI (10 stratified bootstrap replicates):")
  expect_identical(header(confint(r.s100b, "se", boot.n = 10, boot.stratified = FALSE, progress = "none")), "95% CI (10 non-stratified bootstrap replicates):")
  expect_identical(header(confint(aupr(r.s100b), boot.n = 10, progress = "none")), "95% CI (10 stratified bootstrap replicates):")
  # multiclass curves, and percent curves
  expect_identical(header(confint(mc.ovo, level = 0.9)), "90% CI (DeLong):")
  expect_identical(header(confint(mc.uv.ovr, boot.n = 10, progress = "none")), "95% CI (10 stratified bootstrap replicates):")
  expect_identical(header(confint(r.s100b.percent)), "95% CI (DeLong):")
  set.seed(42)
  x <- confint(r.s100b.percent, "se", specificities = 90, boot.n = 10, progress = "none")
  expect_identical(capture.output(print(x)), c("95% CI (10 stratified bootstrap replicates):", capture.output(print(frame(x), digits = 4))))
  expect_identical(capture.output(print(confint(r.s100b, character(0)))), c("95% CI:", capture.output(print(frame(confint(r.s100b, character(0)))))))
})

test_that("rows and columns of confint results are bare data frames", {
  skip_on_cran()
  bare <- pROC:::roc_utils_confint_bare
  set.seed(42)
  points <- confint(r.s100b, "coords", x = c(0.5, 0.9), input = "specificity", ret = c("sensitivity", "ppv"), boot.n = 10, progress = "none")
  set.seed(42)
  ordered <- confint(r.wfns, "thresholds", boot.n = 10, progress = "none")
  expect_s3_class(ordered$x, "ordered")
  for (x in list(confint(s.s100b), points, ordered, confint(r.s100b, character(0)))) {
    expect_s3_class(x, c("confint.roc", "data.frame"), exact = TRUE)
    expect_identical(attributes(bare(x)), list(names = names(x), row.names = seq_len(nrow(x)), class = "data.frame"))
    n <- nrow(x)
    keep <- rep_len(c(TRUE, FALSE), n)
    # as the bare table, in every form of `[` and what calls it
    expect_identical(x[keep, ], bare(x)[keep, ])
    expect_identical(x[rev(seq_len(n)), ], bare(x)[rev(seq_len(n)), ])
    expect_identical(x[-1, ], bare(x)[-1, ])
    expect_identical(x[0, ], bare(x)[0, ])
    expect_identical(x[, c("lower", "upper")], bare(x)[, c("lower", "upper")])
    expect_identical(x[c("parm", "lower")], bare(x)[c("parm", "lower")])
    expect_identical(x[keep, "upper", drop = FALSE], bare(x)[keep, "upper", drop = FALSE])
    expect_identical(x[0], bare(x)[0])
    expect_identical(x[order(x$lower), ], bare(x)[order(x$lower), ])
    expect_identical(subset(x, lower > 0.5), subset(bare(x), lower > 0.5))
    expect_identical(subset(x, select = -parm), subset(bare(x), select = -parm))
    expect_identical(head(x, 2), head(bare(x), 2))
    expect_identical(tail(x, 1), tail(bare(x), 1))
    expect_identical(unique(x), unique(bare(x)))
    expect_identical(split(x, x$parm), split(bare(x), x$parm))
    # a column is a vector
    expect_identical(x[, "upper"], bare(x)$upper)
    expect_identical(x[["parm"]], bare(x)$parm)
    expect_identical(x$lower, bare(x)$lower)
  }
  expect_identical(class(points[points$parm == "ppv", ]), "data.frame")
  expect_identical(names(attributes(points[1, ])), c("names", "row.names", "class"))
  # na.omit() only subsets a table that has an NA (R >= 4.6)
  holed <- points
  holed$lower[1] <- NA
  expect_s3_class(holed, c("confint.roc", "data.frame"), exact = TRUE)
  expect_identical(na.omit(holed), na.omit(bare(holed)))
  expect_identical(nrow(na.omit(holed)), nrow(points) - 1L)
})

test_that("stacked confint results are a bare data frame", {
  bare <- pROC:::roc_utils_confint_bare
  x <- confint(s.s100b)
  y <- confint(r.ndka, level = 0.9)
  set.seed(42)
  points <- confint(r.s100b, "se", specificities = c(0.5, 0.9), boot.n = 10, progress = "none")
  stacked <- rbind(bare(x), bare(y))
  expect_identical(attributes(stacked), list(names = c("parm", "lower", "upper"), row.names = 1:4, class = "data.frame"))
  expect_identical(rbind(x, y), stacked)
  expect_identical(rbind(x, bare(y)), stacked)
  expect_identical(rbind(bare(x), y), stacked)
  expect_identical(do.call(rbind, list(x, y)), stacked)
  expect_identical(rbind(x, y, x), rbind(bare(x), bare(y), bare(x)))
  expect_identical(rbind(x), bare(x))
  expect_identical(rbind(points, points), rbind(bare(points), bare(points)))
  expect_identical(rbind(x, confint(r.s100b, character(0))), bare(x))
  # the two layouts are not stacked, as data frames with other columns
  expect_error(rbind(x, points), "numbers of columns of arguments do not match", fixed = TRUE)
})

test_that("confint has no 'of' argument: it is 'parm'", {
  skip_on_cran()
  msg <- "confint() has no 'of' argument: give what to compute the confidence intervals of as 'parm'."
  expect_error(confint(r.s100b, of = "se"), msg, fixed = TRUE)
  expect_error(confint(r.s100b, "auc", of = "se"), msg, fixed = TRUE)
  expect_error(confint(smooth(r.s100b), of = "parameters"), msg, fixed = TRUE)
  expect_error(confint(auc(r.s100b), of = "coords"), msg, fixed = TRUE)
  expect_error(confint(aupr(r.s100b), of = "auc"), msg, fixed = TRUE)
  expect_error(confint(auprg(r.s100b), of = "auc"), msg, fixed = TRUE)
  expect_error(confint(mc.ovo, of = "auc"), msg, fixed = TRUE)
  expect_error(confint(auc(mc.uv.ovo), of = "auc"), msg, fixed = TRUE)
  # before anything else
  expect_error(confint(r.s100b, "nope", level = 2, of = "se"), msg, fixed = TRUE)
})

test_that("confint checks level before computing anything", {
  skip_on_cran()
  msg <- "'level' must be a single number within the interval [0,1]."
  expect_error(confint(r.s100b, level = 2), msg, fixed = TRUE)
  expect_error(confint(r.s100b, character(0), level = 2), msg, fixed = TRUE)
  expect_error(confint(r.s100b, level = c(0.9, 0.95)), msg, fixed = TRUE)
  expect_error(confint(r.s100b, level = "0.9"), msg, fixed = TRUE)
  expect_error(confint(auc(r.s100b), level = -0.1), msg, fixed = TRUE)
  # before the bootstrap of a partial AUC, or an unknown parm
  expect_error(confint(r.s100b.partial1, level = 2), msg, fixed = TRUE)
  expect_error(confint(r.s100b, "nothing", level = 2), msg, fixed = TRUE)
  # without evaluating the other arguments
  expect_error(confint(r.s100b, level = 2, foo = stop("evaluated")), msg, fixed = TRUE)
})

test_that("confint checks the method before computing anything", {
  skip_on_cran()
  # the method itself, whatever the parm
  for (object in list(r.s100b, auc(r.s100b), mc.ovo, aupr(r.s100b))) {
    e <- tryCatch(confint(object, character(0), method = "foo"), error = identity)
    expect_s3_class(e, "error")
    expect_identical(conditionMessage(tryCatch(confint(object, "nothing", method = "foo"), error = identity)), conditionMessage(e))
  }
  expect_error(confint(mc.ovo, character(0), method = "ml"))
  expect_error(confint(aupr(r.s100b), character(0), method = "delong"))
  # the method of each interval requested, before computing any and before
  # the warning about a perfect curve
  e <- tryCatch(confint(s.s100b, c("auc", "parameters"), method = "bootstrap", boot.n = 10, progress = "none"), error = identity)
  expect_identical(conditionMessage(e), "The CI of the parameters is only available with method=\"ml\".")
  expect_identical(conditionCall(e), quote(confint.smooth.roc(s.s100b, c("auc", "parameters"), method = "bootstrap", boot.n = 10, progress = "none")))
  perfect <- roc(c(0, 0, 0, 1, 1, 1), c(1, 2, 3, 4, 5, 6), quiet = TRUE)
  mc.perfect <- multiclass.roc(c(1, 1, 2, 2, 3, 3), c(1, 2, 3, 4, 5, 6), quiet = TRUE)
  expect_no_warning(e <- tryCatch(confint(perfect, method = "ml"), error = identity))
  expect_identical(conditionCall(e), quote(confint.roc(perfect, method = "ml")))
  expect_no_warning(expect_error(confint(mc.perfect, method = "ml")))
  expect_no_warning(expect_error(confint(aupr(perfect), method = "delong")))
  perfect.weighted <- roc(c(0, 0, 0, 1, 1, 1), 1:6, weights = c(1, 2, 1, 2, 1, 2), quiet = TRUE)
  expect_no_warning(expect_error(
    confint(perfect.weighted, method = "delong"),
    "DeLong's method is not supported for ROC curves with observation weights. Use method=\"bootstrap\" instead.",
    fixed = TRUE
  ))
  # parameters that the curve does not have, before the methods
  density <- smooth(r.s100b, method = "density")
  for (method in list(NULL, "ml")) {
    expect_no_warning(e <- tryCatch(confint(density, c("auc", "parameters"), method = method, scale = "logit"), error = identity))
    expect_identical(conditionMessage(e), "Parameters are only available for curves smoothed with method=\"binormal\" or \"proper\".")
  }
  # then the warnings, in the same order
  warnings <- function(expr) {
    messages <- character(0)
    withCallingHandlers(expr, warning = function(w) {
      messages <<- c(messages, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
    messages
  }
  expected <- c("'scale' is ignored with the bootstrap method.", "confint() of a ROC curve with AUC == 1 always gives null intervals, which can be misleading.")
  expect_identical(warnings(confint(perfect, method = "bootstrap", scale = "logit", boot.n = 10, progress = "none")), expected)
  expect_identical(warnings(confint(mc.perfect, method = "bootstrap", scale = "logit", boot.n = 10, progress = "none")), expected)
})

test_that("errors of confint name the call of confint", {
  pauc <- auc(r.s100b, partial.auc = c(1, 0.9))
  e <- tryCatch(confint(pauc, method = "delong"), error = identity)
  expect_identical(conditionMessage(e), "DeLong's method is not supported for partial AUC. Use method=\"bootstrap\" instead.")
  expect_identical(conditionCall(e), quote(confint.auc(pauc, method = "delong")))
  e <- tryCatch(confint(r.s100b, "coords", x = "all"), error = identity)
  expect_identical(conditionCall(e), quote(confint.roc(r.s100b, "coords", x = "all")))
  e <- tryCatch(confint(r.s100b, "thresholds", thresholds = c("a", "b")), error = identity)
  expect_identical(conditionCall(e), quote(confint.roc(r.s100b, "thresholds", thresholds = c("a", "b"))))
  # no threshold in the partial AUC range: the curve has them
  narrow <- auc(r.s100b, partial.auc = c(0.999, 0.9985))
  expect_warning(
    expect_error(
      confint(narrow, "thresholds"),
      "No threshold of the ROC curve in the partial AUC range. Pass the curve instead of its partial AUC to consider all thresholds.",
      fixed = TRUE
    ),
    "No coordinates found"
  )
})

test_that("ML confint of the se and sp of a proper curve matches ROC-kit", {
  skip_if_not_installed("mvtnorm")
  # ROC-kit (roc.jar, libroc 1.0.3, 2011) on the same data: standard errors of
  # TPF at the FPF 0.05, 0.1, 0.2, 0.5, 0.8 (rocVarFpfFindTpfProproc) and of
  # FPF at the TPF 0.05, 0.2, 0.5, 0.8, 0.95 (rocVarTpfFindFpfProproc)
  sp <- 1 - c(0.05, 0.1, 0.2, 0.5, 0.8)
  se <- c(0.05, 0.2, 0.5, 0.8, 0.95)
  # singular information (s100b) and not
  expected <- list(
    s100b = list(
      tpf = c(0.0821369688, 0.0771417695, 0.0667790827, 0.0395336305, 0.0154355583),
      fpf = c(3.73907415e-05, 0.00628588348, 0.0662201587, 0.0666772998, 0.0192137535)
    ),
    ndka = list(
      tpf = c(0.0573072871, 0.0686428144, 0.0759830900, 0.0750326829, 0.0529618806),
      fpf = c(0.0127084543, 0.0440665772, 0.0791908936, 0.0877242308, 0.0410858029)
    )
  )
  # the standard error of the rate, by the delta method, and the point
  check <- function(x, rate, sd) {
    z <- cbind(qnorm(x$lower), qnorm(x$upper))
    expect_equal(rowMeans(z), qnorm(rate), tolerance = 1e-4)
    expect_equal((z[, 2] - z[, 1]) / (2 * qnorm(0.95)) * dnorm(qnorm(rate)), sd, tolerance = 1e-4)
  }
  flat <- "The ML confidence intervals can be too narrow: the log-likelihood of the proper binormal fit is flat in one direction, as when d_a is close to 0."
  curves <- list(s100b = proper.s100b, ndka = proper.ndka)
  for (marker in names(curves)) {
    s <- curves[[marker]]
    expect_ml <- if (marker == "s100b") function(x) expect_warning(x, flat, fixed = TRUE) else expect_no_warning
    expect_ml(x <- confint(s, "se", 0.9, specificities = sp))
    expect_identical(attr(x, "method"), "ml")
    v <- pROC:::proper_binormal_invert(pROC:::proper_binormal_fpf, 1 - sp, s$proper$da, s$proper$c)
    check(x, pROC:::proper_binormal_tpf(v, s$proper$da, s$proper$c), expected[[marker]]$tpf)
    expect_ml(x <- confint(s, "sp", 0.9, sensitivities = se))
    v <- pROC:::proper_binormal_invert(pROC:::proper_binormal_tpf, se, s$proper$da, s$proper$c)
    check(x, 1 - pROC:::proper_binormal_fpf(v, s$proper$da, s$proper$c), expected[[marker]]$fpf)
  }
})

test_that("ML confint of the se and sp of proper curves without a regular fit", {
  skip_on_cran()
  skip_if_not_installed("mvtnorm")
  at <- c(0, 0.5, NA, 1)
  # a single point: no variance, but the ends of the curve
  expect_warning(s <- smooth(roc(controls = c(1, 1, 1, 2, 2), cases = c(1, 2, 2, 2, 2), quiet = TRUE), method = "proper"), "single point")
  for (parm in c("se", "sp")) {
    expect_warning(
      x <- confint(s, parm, specificities = at, sensitivities = at),
      "The ML variance of a proper curve through a single point is undefined.",
      fixed = TRUE
    )
    expect_identical(x$lower, c(1, NA, NA, 0))
    expect_identical(x$upper, c(1, NA, NA, 0))
  }
  # perfect performance: the curve has no variance
  expect_warning(s <- smooth(roc(controls = 1:3, cases = 4:6, quiet = TRUE), method = "proper"), "the proper binormal fit is the limit of AUC = 1", fixed = TRUE)
  expect_warning(x <- confint(s, "se", specificities = at), "AUC == 1", fixed = TRUE)
  expect_identical(x$lower, c(1, 1, NA, 1))
  expect_identical(x$upper, c(1, 1, NA, 1))
  # the chance line
  s <- smooth(roc(rep(0:1, each = 20), rep(rep(1:4, each = 5), 2), quiet = TRUE), method = "proper")
  expect_warning(x <- confint(s, "se", specificities = 0.4), "The ML variance of a proper curve with AUC == 0.5 is unstable and can be misleading.", fixed = TRUE)
  expect_true(x$lower < 0.6 && x$upper > 0.6)
})

test_that("the variance of the points of proper curves is computed up to the ends", {
  skip_on_cran()
  skip_if_not_installed("mvtnorm")
  fpf <- c(1e-4, 0.05, 0.5, 0.95, 0.9999)
  z <- function(da, c) pROC:::proper_binormal_probit_tpf(fpf, da, c)$z
  h <- 1e-5
  # with c > 0, TPF is 1 to machine precision at FPF = 0.9999
  for (theta in list(c(0.3, -0.5), c(1.2, 0.3), c(1, 0.5), c(0.5, 0), c(2, -0.05))) {
    rates <- pROC:::proper_binormal_probit_tpf(fpf, theta[1], theta[2])
    expect_equal(rates$gradient[, 1], (z(theta[1] + h, theta[2]) - z(theta[1] - h, theta[2])) / (2 * h), tolerance = 1e-6)
    expect_equal(rates$gradient[, 2], (z(theta[1], theta[2] + h) - z(theta[1], theta[2] - h)) / (2 * h), tolerance = 1e-6)
  }
  expect_identical(pnorm(z(1, 0.5))[5], 1)
  expect_true(all(is.finite(z(1, 0.5))))
})

test_that("confint warns when interpolate does not apply to the intervals", {
  skip_on_cran()
  not.applied <- "'interpolate' only applies to the confidence intervals of \"coords\"."
  expect_warning(
    obtained <- confint(r.s100b, "se", specificities = 0.9, method = "asymptotic", interpolate = "conservative"),
    not.applied,
    fixed = TRUE
  )
  expect_equal(obtained, confint(r.s100b, "se", specificities = 0.9, method = "asymptotic"))
  expect_warning(confint(r.s100b, "sp", sensitivities = 0.9, method = "asymptotic", interpolate = "nearest"), not.applied, fixed = TRUE)
  expect_warning(confint(r.s100b, "auc", interpolate = "linear"), not.applied, fixed = TRUE)
  # An unknown value is refused whatever the intervals
  expect_error(confint(r.s100b, "se", specificities = 0.9, method = "asymptotic", interpolate = "foo"))
  # No warning where it applies
  expect_no_warning(confint(r.s100b, "coords",
    x = 0.9, input = "specificity", ret = "sensitivity", interpolate = "conservative", boot.n = 10, progress = "none"
  ))
})
