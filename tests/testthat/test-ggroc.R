context("ggroc")

test_that("ggroc sets coord_fixed like plot.roc asp=1", {
  skip_if_not_installed("ggplot2", minimum_version = "4.0.0")
  expect_equal(ggroc(r.s100b)$coordinates$ratio, 1)
  expect_equal(ggroc(list(a = r.s100b, b = r.wfns))$coordinates$ratio, 1)
})

test_that("ggroc sets plot.roc-style axis labels", {
  skip_on_cran()
  skip_if_not_installed("ggplot2", minimum_version = "4.0.0")
  expect_equal(ggroc(r.s100b)$labels$x, "Specificity")
  expect_equal(ggroc(r.s100b)$labels$y, "Sensitivity")
  expect_equal(ggroc(r.s100b, legacy.axes = TRUE)$labels$x, "1 - Specificity")
  expect_equal(ggroc(r.s100b.percent)$labels$x, "Specificity (%)")
  expect_equal(ggroc(r.s100b.percent)$labels$y, "Sensitivity (%)")
  expect_equal(ggroc(r.s100b.percent, legacy.axes = TRUE)$labels$x, "100 - Specificity (%)")
})


test_that("Ggroc screenshot looks normal", {
  announce_on_skip(skip_if_not_installed("ggplot2", minimum_version = "4.0.0"))
  test_ggplot_screenshot <- function() {
    print(ggroc(r.s100b.percent, alpha = 0.5, colour = "red", linetype = 2, linewidth = 2))
  }
  expect_ggroc_doppelganger("ggroc.screenshot", test_ggplot_screenshot)
})

test_that("Ggroc works with legacy.axis and percent", {
  announce_on_skip(skip_if_not_installed("ggplot2", minimum_version = "4.0.0"))

  # nothing
  test_ggplot_screenshot <- function() {
    print(ggroc(r.s100b))
  }
  expect_ggroc_doppelganger("ggroc.screenshot_base", test_ggplot_screenshot)

  # percent
  test_ggplot_screenshot <- function() {
    print(ggroc(r.s100b.percent))
  }
  expect_ggroc_doppelganger("ggroc.screenshot_percent", test_ggplot_screenshot)

  # legacy.axes
  test_ggplot_screenshot <- function() {
    print(ggroc(r.s100b, legacy.axes = TRUE))
  }
  expect_ggroc_doppelganger("ggroc.screenshot_legacy", test_ggplot_screenshot)

  # percent, legacy.axes
  test_ggplot_screenshot <- function() {
    print(ggroc(r.s100b.percent, legacy.axes = TRUE))
  }
  expect_ggroc_doppelganger("ggroc.screenshot_percent_legacy", test_ggplot_screenshot)
})

test_that("Ggroc list screenshot looks normal", {
  announce_on_skip(skip_if_not_installed("ggplot2", minimum_version = "4.0.0"))
  test_ggplot_list_screenshot <- function() {
    print(ggroc(list(s100b = r.s100b, wfns = r.wfns, ndka = r.ndka)))
  }
  expect_ggroc_doppelganger("ggroc.list.screenshot", test_ggplot_list_screenshot)
})

test_that("Ggroc list can take multiple aes", {
  announce_on_skip(skip_if_not_installed("ggplot2", minimum_version = "4.0.0"))
  test_ggplot_list_screenshot <- function() {
    print(ggroc(list(s100b = r.s100b, wfns = r.wfns, ndka = r.ndka), aes = c("c", "linetype")))
  }
  expect_ggroc_doppelganger("ggroc.list.multi.aes", test_ggplot_list_screenshot)
})

test_that("Ggroc list doesn't get merged with set colour", {
  announce_on_skip(skip_if_not_installed("ggplot2", minimum_version = "4.0.0"))
  test_ggplot_list_screenshot <- function() {
    print(ggroc(list(s100b = r.s100b, wfns = r.wfns, ndka = r.ndka), colour = "red"))
  }
  expect_ggroc_doppelganger("ggroc.list.colour", test_ggplot_list_screenshot)
})

test_that("Ggroc list extra aestetics screenshot looks normal", {
  announce_on_skip(skip_if_not_installed("ggplot2", minimum_version = "4.0.0"))
  test_ggplot_list_extra_aes_screenshot <- function() {
    print(ggroc(list(s100b = r.s100b, wfns = r.wfns, ndka = r.ndka), aes = "linetype", color = "red"))
  }
  expect_ggroc_doppelganger("ggroc.list.extra.aes.screenshot", test_ggplot_list_extra_aes_screenshot)
})

test_that("Ggroc list with group facet screenshot looks normal", {
  announce_on_skip(skip_if_not_installed("ggplot2", minimum_version = "4.0.0"))
  test_ggplot_list_group_facet_screenshot <- function() {
    library(ggplot2)
    g <- ggroc(list(s100b = r.s100b, wfns = r.wfns, ndka = r.ndka), aes = "group") + facet_grid(. ~ name)
    print(g)
  }
  expect_ggroc_doppelganger("ggroc.list.group.facet.screenshot", test_ggplot_list_group_facet_screenshot)
})

test_that("Ggroc aesthetics can be modified with scale_colour_manual", {
  announce_on_skip(skip_if_not_installed("ggplot2", minimum_version = "4.0.0"))
  test_ggplot_list_screenshot <- function() {
    print(ggroc(list(s100b = r.s100b, wfns = r.wfns, ndka = r.ndka), aes = c("c", "linetype")) +
      scale_colour_manual(values = c("purple", "yellow", "purple")))
  }
  expect_ggroc_doppelganger("ggroc.list.scale.colour.manual", test_ggplot_list_screenshot)
})


test_that("Ggroc screenshot looks normal with a single smooth.roc", {
  announce_on_skip(skip_if_not_installed("ggplot2", minimum_version = "4.0.0"))
  test_ggplot_screenshot <- function() {
    print(ggroc(smooth(r.s100b), , alpha = 0.5, colour = "red", linetype = 2, linewidth = 2))
  }
  expect_ggroc_doppelganger("ggroc.smooth.screenshot", test_ggplot_screenshot)
})

test_that("Ggroc screenshot looks normal with a list of smooth.roc", {
  announce_on_skip(skip_if_not_installed("ggplot2", minimum_version = "4.0.0"))
  test_ggplot_screenshot <- function() {
    print(ggroc(list(s100b = smooth(r.s100b), wfns = smooth(r.wfns), ndka = smooth(r.ndka))))
  }
  expect_ggroc_doppelganger("ggroc.smooth.list.screenshot", test_ggplot_screenshot)
})

test_that("ggroc.list binds mixed roc and smooth.roc", {
  skip_on_cran()
  skip_if_not_installed("ggplot2", minimum_version = "4.0.0")
  expect_error(ggroc(list(empirical = r.s100b, binormal = smooth(r.s100b))), NA)
})

test_that("Ggroc mixed empirical and smooth list screenshot looks normal", {
  announce_on_skip(skip_if_not_installed("ggplot2", minimum_version = "4.0.0"))
  test_ggplot_screenshot <- function() {
    print(ggroc(list(empirical = r.s100b, binormal = smooth(r.s100b))))
  }
  expect_ggroc_doppelganger("ggroc.mixed.list.screenshot", test_ggplot_screenshot)
})

test_that("Ggroc converts size to linewidth", {
  skip_on_cran()
  skip_if_not_installed("ggplot2", minimum_version = "4.0.0")
  expect_warning(g <- ggroc(r.s100b, size = 2), class = "deprecatedWarning")
  expect_equal(g$layers[[1]]$aes_params, list(linewidth = 2))
})

test_that("Ggroc list converts size aes to linewidth", {
  skip_if_not_installed("ggplot2", minimum_version = "4.0.0")
  expect_warning(g <- ggroc(list(s100b = r.s100b, wfns = r.wfns), aes = "size"), class = "deprecatedWarning")
  expect_true("linewidth" %in% names(g$mapping))
  expect_false("size" %in% names(g$mapping))
})

test_that("ggroc names unnamed elements of a partially named list by index", {
  skip_if_not_installed("ggplot2", minimum_version = "4.0.0")
  g <- ggroc(list(a = r.s100b, r.wfns))
  expect_equal(sort(unique(as.character(g$data$name))), c("2", "a"))
  g <- ggroc(list(a = r.s100b, r.wfns, r.ndka))
  expect_equal(sort(unique(as.character(g$data$name))), c("2", "3", "a"))
})

test_that("ggroc does not rely on partial argument matching", {
  skip_on_cran()
  skip_if_not_installed("ggplot2", minimum_version = "4.0.0")
  old <- options(warnPartialMatchArgs = TRUE, warnPartialMatchDollar = TRUE)
  on.exit(options(old))
  expect_warning(ggroc(r.s100b), NA)
  expect_warning(ggroc(r.s100b, legacy.axes = TRUE), NA)
  expect_warning(ggroc(r.s100b.percent), NA)
  expect_warning(ggroc(r.s100b.percent, legacy.axes = TRUE), NA)
  expect_warning(ggroc(list(a = r.s100b, b = r.wfns)), NA)
})
