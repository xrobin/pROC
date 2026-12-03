context("geom_errorbar_confint")

test_that("geom_errorbar_confint se bars are drawn in front of the ROC curve", {
  skip_if_not_installed("ggplot2", minimum_version = "4.0.0")
  set.seed(42)
  ci_se <- confint(r.s100b, "se", specificities = seq(0, 1, 0.1), boot.n = 20)
  p <- ggroc(r.s100b) + geom_errorbar_confint(ci_se)
  expect_equal(layer_geom_classes(p), c("GeomLine", "GeomErrorbar"))
})

test_that("geom_errorbar_confint thresholds draws a cross in front of the ROC", {
  skip_if_not_installed("ggplot2", minimum_version = "4.0.0")
  set.seed(42)
  ci_th <- confint(r.s100b, "thresholds", thresholds = "best", boot.n = 20)
  p <- ggroc(r.s100b) + geom_errorbar_confint(ci_th)
  expect_equal(layer_geom_classes(p), c("GeomLine", "GeomErrorbar", "GeomErrorbar"))
})

test_that("geom_errorbar_confint sp screenshot looks normal", {
  skip_if_not_installed("ggplot2", minimum_version = "4.0.0")
  test_screenshot <- function() {
    set.seed(42)
    ci_sp <- confint(r.s100b, "sp", sensitivities = seq(0, 1, 0.1), boot.n = 20)
    print(ggroc(r.s100b) + geom_errorbar_confint(ci_sp))
  }
  expect_ggroc_doppelganger("geom_errorbar_confint.sp.screenshot", test_screenshot)
})

test_that("geom_errorbar_confint thresholds screenshot looks normal", {
  skip_if_not_installed("ggplot2", minimum_version = "4.0.0")
  test_screenshot <- function() {
    set.seed(42)
    ci_th <- confint(r.s100b, "thresholds", thresholds = "best", boot.n = 20)
    print(
      ggroc(r.s100b) +
        geom_errorbar_confint(ci_th) +
        geom_roc_threshold(r.s100b, thresholds = "best")
    )
  }
  expect_ggroc_doppelganger("geom_errorbar_confint.thresholds.screenshot", test_screenshot)
})

test_that("geom_errorbar_ci is geom_errorbar_confint", {
  expect_identical(geom_errorbar_ci, geom_errorbar_confint)
})

test_that("geom_errorbar_confint takes the results of confint only", {
  set.seed(42)
  ci_th <- ci.thresholds(r.s100b, thresholds = "best", boot.n = 10, progress = "none")
  expect_error(
    geom_errorbar_confint(ci_th),
    "geom_errorbar_confint() draws the confidence intervals of confint(), not an object of class 'ci.thresholds': compute them with confint(), or draw this one with plot().",
    fixed = TRUE
  )
  expect_error(
    geom_errorbar_ci(list(ci_th)),
    "geom_errorbar_confint() draws the confidence intervals of confint(), not an object of class 'ci.thresholds': compute them with confint(), or draw this one with plot().",
    fixed = TRUE
  )
})
