context("geom_errorbar_confint")

test_that("geom_errorbar_confint se bars are drawn in front of the ROC curve", {
  skip_if_not_installed("ggplot2", minimum_version = "4.0.0")
  set.seed(42)
  ci_se <- confint(r.s100b, "se", specificities = seq(0, 1, 0.1), boot.n = 20)
  p <- ggroc(r.s100b) + geom_errorbar_confint(ci_se)
  expect_equal(layer_geom_classes(p), c("GeomLine", "GeomRocErrorbar"))
})

test_that("geom_errorbar_confint thresholds draws a cross in front of the ROC", {
  skip_if_not_installed("ggplot2", minimum_version = "4.0.0")
  set.seed(42)
  ci_th <- confint(r.s100b, "thresholds", thresholds = "best", boot.n = 20)
  p <- ggroc(r.s100b) + geom_errorbar_confint(ci_th)
  expect_equal(layer_geom_classes(p), c("GeomLine", "GeomRocErrorbar", "GeomRocErrorbar"))
})

test_that("geom_errorbar_confint draws the caps of the bars at the limits of the axis", {
  skip_if_not_installed("ggplot2", minimum_version = "4.0.0")
  # ggplot2's own error bar loses its caps there: the scale of ggroc has limits
  bars <- data.frame(specificity = c(0, 0.5, 1), lower = c(1, 0.6, 0.1), upper = c(1, 0.9, 0.4))
  plain <- ggroc(r.s100b) + ggplot2::geom_errorbar(
    ggplot2::aes(x = specificity, ymin = lower, ymax = upper),
    data = bars, width = 0.02, inherit.aes = FALSE
  )
  expect_identical(sum(piece_spans(drawn_pieces(plain, 2))$along.x), 2L)

  # Each bar is its two caps and its stem
  expect_bars <- function(plot, layer, n, caps, stems) {
    n <- as.integer(n)
    spans <- piece_spans(drawn_pieces(plot, layer))
    expect_identical(spans$points, rep(2L, 3 * n))
    expect_identical(sum(spans[[caps]] & !spans[[stems]]), 2L * n)
  }
  specificities <- seq(0, 1, 0.1)
  ci_se <- confint(r.s100b, "se", specificities = specificities, boot.n = 20, progress = "none")
  expect_bars(ggroc(r.s100b) + geom_errorbar_confint(ci_se), 2, 11, "along.x", "along.y")
  expect_bars(ggroc(r.s100b, legacy.axes = TRUE) + geom_errorbar_ci(ci_se), 2, 11, "along.x", "along.y")
  ci_percent <- confint(r.s100b.percent, "se", specificities = specificities * 100, boot.n = 20, progress = "none")
  expect_bars(ggroc(r.s100b.percent) + geom_errorbar_confint(ci_percent), 2, 11, "along.x", "along.y")
  ci_sp <- confint(r.s100b, "sp", sensitivities = specificities, boot.n = 20, progress = "none")
  expect_bars(ggroc(r.s100b) + geom_errorbar_confint(ci_sp), 2, 11, "along.y", "along.x")
  # The crosses of all the thresholds, with those at the two corners
  ci_th <- confint(r.s100b, "thresholds", thresholds = "all", boot.n = 20, progress = "none")
  n <- nrow(ci_th) / 2
  crosses <- ggroc(r.s100b) + geom_errorbar_confint(ci_th)
  expect_bars(crosses, 2, n, "along.x", "along.y")
  expect_bars(crosses, 3, n, "along.y", "along.x")
  # A list of results: one layer per curve
  curves <- ggroc(list(a = r.s100b, b = r.s100b)) + geom_errorbar_confint(list(a = ci_se, b = ci_se))
  expect_bars(curves, 2, 11, "along.x", "along.y")
  expect_bars(curves, 3, 11, "along.x", "along.y")
})

test_that("geom_errorbar_confint draws an interval without length as the tick of its cap", {
  skip_if_not_installed("ggplot2", minimum_version = "4.0.0")
  # The sensitivity at specificity 0 is 1 in every resample
  ci_se <- confint(r.s100b, "se", specificities = c(0, 0.5), boot.n = 20, progress = "none")
  expect_identical(ci_se$lower[1], ci_se$upper[1])
  p <- ggroc(r.s100b) + geom_errorbar_confint(ci_se)
  spans <- piece_spans(drawn_pieces(p, 2))
  # two caps for each bar, of which the stem of one has no length
  expect_identical(sum(spans$along.x), 4L)
  expect_gte(sum(!spans$along.x & !spans$along.y), 1L)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_no_warning(print(p))
})

test_that("geom_errorbar_confint se screenshot has the caps at the limits of the axis", {
  announce_on_skip(skip_if_not_installed("ggplot2", minimum_version = "4.0.0"))
  test_screenshot <- function() {
    set.seed(42)
    ci_se <- confint(r.s100b, "se", specificities = seq(0, 1, 0.1), boot.n = 20)
    print(ggroc(r.s100b) + geom_errorbar_confint(ci_se))
  }
  expect_ggroc_doppelganger("geom_errorbar_confint.se.screenshot", test_screenshot)
})

test_that("geom_errorbar_confint sp screenshot looks normal", {
  announce_on_skip(skip_if_not_installed("ggplot2", minimum_version = "4.0.0"))
  test_screenshot <- function() {
    set.seed(42)
    ci_sp <- confint(r.s100b, "sp", sensitivities = seq(0, 1, 0.1), boot.n = 20)
    print(ggroc(r.s100b) + geom_errorbar_confint(ci_sp))
  }
  expect_ggroc_doppelganger("geom_errorbar_confint.sp.screenshot", test_screenshot)
})

test_that("geom_errorbar_confint thresholds screenshot looks normal", {
  announce_on_skip(skip_if_not_installed("ggplot2", minimum_version = "4.0.0"))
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
