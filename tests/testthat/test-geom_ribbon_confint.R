context("geom_ribbon_confint")

test_that("geom_ribbon_confint se is inserted behind the ROC curve", {
  skip_if_not_installed("ggplot2", minimum_version = "4.0.0")
  set.seed(42)
  ci_se <- confint(r.s100b, "se", specificities = seq(0, 1, 0.05), boot.n = 20)
  p <- ggroc(r.s100b) + geom_ribbon_confint(ci_se)
  expect_equal(layer_geom_classes(p), c("GeomPolygon", "GeomLine"))
})

test_that("geom_ribbon_confint se screenshot looks normal", {
  announce_on_skip(skip_if_not_installed("ggplot2", minimum_version = "4.0.0"))
  test_screenshot <- function() {
    set.seed(42)
    ci_se <- confint(r.s100b, "se", specificities = seq(0, 1, 0.05), boot.n = 20)
    print(ggroc(r.s100b) + geom_ribbon_confint(ci_se, fill = "#1c61b6", alpha = 0.5))
  }
  expect_ggroc_doppelganger("geom_ribbon_confint.se.screenshot", test_screenshot)
})

test_that("geom_ribbon_confint sp is inserted behind the ROC curve", {
  skip_if_not_installed("ggplot2", minimum_version = "4.0.0")
  set.seed(42)
  ci_sp <- confint(r.s100b, "sp", sensitivities = seq(0, 1, 0.05), boot.n = 20)
  p <- ggroc(r.s100b) + geom_ribbon_confint(ci_sp)
  expect_equal(layer_geom_classes(p), c("GeomPolygon", "GeomLine"))
})

test_that("geom_ribbon_confint sp screenshot looks normal", {
  announce_on_skip(skip_if_not_installed("ggplot2", minimum_version = "4.0.0"))
  test_screenshot <- function() {
    set.seed(42)
    ci_sp <- confint(r.s100b, "sp", sensitivities = seq(0, 1, 0.05), boot.n = 20)
    print(ggroc(r.s100b) + geom_ribbon_confint(ci_sp, fill = "#1c61b6", alpha = 0.5))
  }
  expect_ggroc_doppelganger("geom_ribbon_confint.sp.screenshot", test_screenshot)
})

test_that("geom_ribbon_confint draws the band in increasing order whatever order the CI was computed in", {
  set.seed(42)
  skip_if_not_installed("ggplot2", minimum_version = "4.0.0")
  ci_sp <- confint(r.s100b, "sp", sensitivities = c(0.75, 0.25, 0.5), boot.n = 10, progress = "none")
  o <- order(ci_sp$x)
  expect_warning(p <- ggroc(r.s100b) + geom_ribbon_confint(ci_sp), "Low definition shape")
  df <- p@layers[[match("GeomPolygon", layer_geom_classes(p))]]$data
  expect_equal(df$sensitivity, c(0, 0.25, 0.5, 0.75, 1, 0.75, 0.5, 0.25))
  expect_equal(df$specificity, c(1, ci_sp$lower[o], 0, rev(ci_sp$upper[o])))

  ci_se <- confint(r.s100b, "se", specificities = c(0.75, 0.25, 0.5), boot.n = 10, progress = "none")
  o <- order(ci_se$x)
  expect_warning(p <- ggroc(r.s100b) + geom_ribbon_confint(ci_se), "Low definition shape")
  df <- p@layers[[match("GeomPolygon", layer_geom_classes(p))]]$data
  expect_equal(df$specificity, c(0, 0.25, 0.5, 0.75, 1, 0.75, 0.5, 0.25))
  expect_equal(df$sensitivity, c(1, ci_se$lower[o], 0, rev(ci_se$upper[o])))
})

test_that("geom_ribbon_ci is geom_ribbon_confint", {
  expect_identical(geom_ribbon_ci, geom_ribbon_confint)
})

test_that("geom_ribbon_confint takes the results of confint only", {
  set.seed(42)
  ci_se <- ci.se(r.s100b, specificities = c(0.25, 0.5), boot.n = 10, progress = "none")
  expect_error(
    geom_ribbon_confint(ci_se),
    "geom_ribbon_confint() draws the confidence intervals of confint(), not an object of class 'ci.se': compute them with confint(), or draw this one with plot().",
    fixed = TRUE
  )
  expect_error(
    geom_ribbon_confint(r.s100b),
    "geom_ribbon_confint() draws the confidence intervals of confint(), not an object of class 'roc'.",
    fixed = TRUE
  )
})
