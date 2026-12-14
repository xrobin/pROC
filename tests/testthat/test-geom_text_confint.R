context("geom_text_confint")

test_that("geom_text_ci is geom_text_confint", {
  expect_identical(geom_text_ci, geom_text_confint)
})

test_that("geom_text_confint writes the label of a confint result: the area with the interval of ci", {
  skip_on_cran()
  skip_if_not_installed("ggplot2", minimum_version = "4.0.0")
  label <- function(layer) ggplot2::layer_data(ggroc(r.s100b) + layer, 2)$label
  expect_identical(label(geom_text_confint(confint(r.s100b))), roc_utils_auc_label(auc(r.s100b), ci(r.s100b)))
  expect_identical(label(geom_text_confint(confint(r.s100b, sides = "upper"))), roc_utils_auc_label(auc(r.s100b), ci(r.s100b, sides = "upper")))
  expect_identical(label(geom_text_confint(confint(r.s100b, level = 0.9))), roc_utils_auc_label(auc(r.s100b), ci(r.s100b, conf.level = 0.9)))
  # placed and styled as the label of the area
  placed <- function(p) ggplot2::layer_data(p, 2)[c("x", "y", "hjust", "vjust", "colour")]
  expect_identical(
    placed(ggroc(r.s100b) + geom_text_confint(confint(r.s100b), x = 0.4, colour = "red")),
    placed(ggroc(r.s100b) + geom_text_auc(auc(r.s100b), x = 0.4, colour = "red"))
  )
  # a precision-recall-gain area
  prg <- auprg(r.s100b)
  set.seed(42)
  x <- confint(prg, boot.n = 10, progress = "none")
  set.seed(42)
  expected <- ci(prg, boot.n = 10, progress = "none")
  p <- ggroc(prg) + geom_text_confint(x)
  expect_identical(ggplot2::layer_data(p, 2)$label, roc_utils_auc_label(prg, expected))
  expect_identical(placed(p), placed(ggroc(prg) + geom_text_auc(prg)))
})

test_that("geom_text_confint writes the AUC with its interval", {
  skip_if_not_installed("ggplot2", minimum_version = "4.0.0")
  expect_identical(
    ggplot2::layer_data(ggroc(r.s100b) + geom_text_confint(confint(r.s100b)), 2)$label,
    roc_utils_auc_label(r.s100b$auc, ci.auc(r.s100b))
  )
  # of a curve with a stored CI
  roc_ci <- roc(aSAH$outcome, aSAH$s100b, ci = TRUE, quiet = TRUE)
  expect_identical(
    ggplot2::layer_data(ggroc(roc_ci) + geom_text_confint(confint(roc_ci, level = 0.9)), 2)$label,
    roc_utils_auc_label(roc_ci$auc, ci.auc(roc_ci, conf.level = 0.9))
  )
})

test_that("geom_text_confint labels of a list follow the elements, as those of geom_text_auc", {
  skip_if_not_installed("ggplot2", minimum_version = "4.0.0")
  rocs <- list(s100b = r.s100b, wfns = r.wfns, r.ndka)
  cis <- lapply(rocs, confint)
  labels <- vapply(rocs, function(r) roc_utils_auc_label(r$auc, ci.auc(r)), "", USE.NAMES = FALSE)
  expect_identical(ggplot2::layer_data(ggroc(rocs) + geom_text_confint(cis), 2)$label, labels)
  # name = TRUE starts them with the names, also with a pattern
  expect_identical(ggplot2::layer_data(ggroc(rocs) + geom_text_confint(cis, name = TRUE), 2)$label, paste(c("s100b", "wfns", "3"), labels))
  pattern <- "%.2f (%.2f, %.2f)"
  d <- ggplot2::layer_data(ggroc(rocs) + geom_text_confint(cis[1:2], pattern = pattern, name = TRUE), 2)
  expect_identical(d$label, paste(
    c("s100b", "wfns"),
    vapply(rocs[1:2], function(r) roc_utils_auc_label(r$auc, ci.auc(r), pattern), "", USE.NAMES = FALSE)
  ))
  # stacked and placed as the labels of the areas
  placed <- function(p) ggplot2::layer_data(p, 2)[c("x", "y", "hjust", "vjust", "colour", "PANEL")]
  expect_identical(placed(ggroc(rocs) + geom_text_confint(cis, x = 0.4)), placed(ggroc(rocs) + geom_text_auc(rocs, x = 0.4)))
  expect_identical(
    placed(ggroc(rocs) + geom_text_confint(cis) + ggplot2::facet_grid(. ~ name)),
    placed(ggroc(rocs) + geom_text_auc(rocs) + ggplot2::facet_grid(. ~ name))
  )
  # an empty list adds nothing
  expect_equal(layer_geom_classes(ggroc(r.s100b) + geom_text_confint(list())), "GeomLine")
})

test_that("geom_text_confint has no 'ci' argument", {
  skip_on_cran()
  # the interval of another curve is not given beside a confint result
  msg <- "geom_text_confint() has no 'ci' argument: give the result of confint() by itself, as in geom_text_confint(confint(x))."
  expect_error(geom_text_confint(confint(r.s100b), ci = confint(r.wfns)), msg, fixed = TRUE)
  expect_error(geom_text_confint(confint(r.s100b), confint(r.wfns)), msg, fixed = TRUE)
  expect_error(geom_text_confint(confint(r.s100b), ci.auc(r.wfns)), msg, fixed = TRUE)
  expect_error(geom_text_confint(list(s100b = confint(r.s100b)), ci = confint(r.wfns)), msg, fixed = TRUE)
  expect_error(geom_text_confint(list(s100b = confint(r.s100b)), confint(r.wfns)), msg, fixed = TRUE)
  expect_error(geom_text_confint(list(), ci = confint(r.wfns)), msg, fixed = TRUE)
})

test_that("geom_text_confint has no label for the interval of a multiclass AUC", {
  skip_on_cran()
  msg <- "geom_text_confint() does not support the confidence interval of 'multiclass.auc' objects."
  expect_error(geom_text_confint(confint(mc.ovo)), msg, fixed = TRUE)
  expect_error(geom_text_confint(confint(mc.uv.ovo, boot.n = 10, progress = "none")), msg, fixed = TRUE)
})

test_that("geom_text_confint only takes the confint result of an area", {
  skip_on_cran()
  # the areas and the curves are labelled by geom_text_auc
  msg <- "geom_text_confint() draws the confidence intervals of confint(), not an object of class '%s'."
  expect_error(geom_text_confint(auc(r.s100b)), sprintf(msg, "auc"), fixed = TRUE)
  expect_error(geom_text_confint(r.s100b), sprintf(msg, "roc"), fixed = TRUE)
  expect_error(geom_text_confint(smooth(r.s100b)), sprintf(msg, "smooth.roc"), fixed = TRUE)
  expect_error(geom_text_confint(aupr(r.s100b)), sprintf(msg, "aupr"), fixed = TRUE)
  # nor in a list
  expect_error(geom_text_confint(list(s100b = r.s100b, wfns = r.wfns)), sprintf(msg, "roc"), fixed = TRUE)
  # the objects of ci
  msg <- "geom_text_confint() draws the confidence intervals of confint(), not an object of class '%s': compute them with confint()."
  expect_error(geom_text_confint(ci.auc(r.s100b)), sprintf(msg, "ci.auc"), fixed = TRUE)
  expect_error(geom_text_confint(list(s100b = ci.auc(r.s100b), wfns = ci.auc(r.wfns))), sprintf(msg, "ci.auc"), fixed = TRUE)
  # also those that are lists
  expect_error(
    geom_text_confint(ci.thresholds(r.s100b, thresholds = 0.2, boot.n = 10, progress = "none")),
    sprintf(msg, "ci.thresholds"),
    fixed = TRUE
  )
  # a subset of a confint result
  expect_error(
    geom_text_confint(confint(r.s100b)[1, ]),
    "geom_text_confint() draws the confidence intervals of confint(), not an object of class 'data.frame': a subset or rbind() of a result of confint() is a plain data frame.",
    fixed = TRUE
  )
  # the intervals at points of a curve
  set.seed(42)
  points <- confint(r.s100b, "se", specificities = c(0.8, 0.9), boot.n = 10, progress = "none")
  expect_error(
    geom_text_confint(points),
    "The label needs a confint result with the confidence interval of one area (\"auc\", \"aupr\" or \"auprg\").",
    fixed = TRUE
  )
})

test_that("geom_text_confint does not take an area beside confint results in a list", {
  skip_on_cran()
  # the label of the confint result before it is built first
  skip_if_not_installed("ggplot2")
  expect_error(
    geom_text_confint(list(s100b = confint(r.s100b), wfns = auc(r.wfns))),
    "geom_text_confint() draws the confidence intervals of confint(), not an object of class 'auc'.",
    fixed = TRUE
  )
})
