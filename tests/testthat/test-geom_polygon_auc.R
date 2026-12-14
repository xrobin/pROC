context("geom_polygon_auc")

test_that("geom_polygon_auc is inserted behind the ROC curve", {
  skip_if_not_installed("ggplot2", minimum_version = "4.0.0")
  p <- ggroc(r.s100b) + geom_polygon_auc(auc(r.s100b))
  expect_equal(
    layer_geom_classes(p),
    c("GeomPolygon", "GeomLine")
  )
})

test_that("partial AUC polygons stay behind the ROC curve", {
  skip_if_not_installed("ggplot2", minimum_version = "4.0.0")
  auc_sp <- auc(r.s100b, partial.auc = c(0.8, 0.9), partial.auc.focus = "sp")
  auc_se <- auc(r.s100b, partial.auc = c(0.8, 0.9), partial.auc.focus = "se")
  p <- ggroc(r.s100b) + geom_polygon_auc(auc_se) + geom_polygon_auc(auc_sp)
  expect_equal(
    layer_geom_classes(p),
    c("GeomPolygon", "GeomPolygon", "GeomLine")
  )
})

test_that("geom_polygon_auc stays behind the ROC line when other layers are on top", {
  skip_if_not_installed("ggplot2", minimum_version = "4.0.0")
  p <- ggroc(r.s100b) +
    ggplot2::geom_point() +
    geom_polygon_auc(auc(r.s100b))
  expect_equal(
    layer_geom_classes(p),
    c("GeomPolygon", "GeomLine", "GeomPoint")
  )
})

test_that("geom_polygon_auc follows the parent plot's axes", {
  skip_if_not_installed("ggplot2", minimum_version = "4.0.0")
  p <- ggroc(r.s100b, legacy.axes = TRUE) + geom_polygon_auc(auc(r.s100b))
  expect_match(
    rlang::as_label(p@layers[[1]]$mapping$x),
    "1-specificity",
    fixed = TRUE
  )
})

test_that("geom_polygon_auc works on a ggroc.list plot", {
  skip_on_cran()
  skip_if_not_installed("ggplot2", minimum_version = "4.0.0")
  p <- ggroc(list(r.s100b, smooth(r.s100b)), colour = "red", linetype = 2, linewidth = 3) +
    geom_polygon_auc(auc(r.s100b))
  expect_error(ggplot2::ggplot_build(p), NA)
})

test_that("geom_polygon_auc closes a smooth ROC below the identity line", {
  skip_if_not_installed("ggplot2", minimum_version = "4.0.0")
  sm <- smooth(r.s100b)
  p <- ggroc(sm) + geom_polygon_auc(sm)
  d <- p@layers[[1]]$data
  expect_equal(as.numeric(d$specificity[nrow(d)]), 0)
  expect_equal(as.numeric(d$sensitivity[nrow(d)]), 0)
})

test_that("geom_polygon_auc works", {
  test_geom_polygon_auc_screenshot <- function() {
    print(ggroc(r.s100b) + geom_polygon_auc(auc(r.s100b)))
  }
  expect_ggroc_doppelganger("geom_polygon_auc.screenshot", test_geom_polygon_auc_screenshot)
})

test_that("geom_polygon_auc works with percent and legacy.axes = TRUE", {
  announce_on_skip(skip_on_cran())
  test_geom_polygon_auc_percent_legacy_screenshot <- function() {
    print(ggroc(r.s100b.percent, legacy.axes = TRUE) + geom_polygon_auc(auc(r.s100b.percent)))
  }
  expect_ggroc_doppelganger("geom_polygon_auc.percent.legacy.screenshot", test_geom_polygon_auc_percent_legacy_screenshot)
})


test_that("geom_polygon_auc works with percent and legacy.axes = TRUE", {
  announce_on_skip(skip_on_cran())
  test_geom_polygon_auc_partial_screenshot <- function() {
    auc_sp <- auc(r.s100b, partial.auc = c(0.8, 0.9), partial.auc.focus = "sp")
    auc_se <- auc(r.s100b, partial.auc = c(0.8, 0.9), partial.auc.focus = "se")
    print(ggroc(r.s100b) +
      geom_polygon_auc(auc_se) +
      geom_polygon_auc(auc_sp))
  }
  expect_ggroc_doppelganger("geom_polygon_auc.partial.screenshot", test_geom_polygon_auc_partial_screenshot)
})

test_that("geom_polygon_auc gives a clear error on a curve without AUC", {
  skip_on_cran()
  r <- roc(aSAH$outcome, aSAH$s100b, auc = FALSE, quiet = TRUE)
  expect_error(geom_polygon_auc(r), "'data' has no 'auc'")
})

test_that("geom_polygon_auc draws each curve of a list in its own facet", {
  skip_on_cran()
  skip_if_not_installed("ggplot2", minimum_version = "4.0.0")
  rocs <- list(s100b = r.s100b, wfns = r.wfns, ndka = r.ndka)
  p <- ggroc(rocs) + ggplot2::facet_grid(. ~ name) + geom_polygon_auc(rocs)
  expect_equal(
    layer_geom_classes(p),
    c("GeomPolygon", "GeomPolygon", "GeomPolygon", "GeomLine")
  )
  b <- ggplot2::ggplot_build(p)
  expect_equal(as.character(b$layout$layout$name), names(rocs))
  for (i in 1:3) {
    expect_equal(unique(as.integer(b$data[[i]]$PANEL)), i)
  }
})

test_that("geom_polygon_auc names list elements as ggroc does", {
  skip_if_not_installed("ggplot2", minimum_version = "4.0.0")
  rocs <- list(r.s100b, wfns = r.wfns)
  p <- ggroc(rocs) + geom_polygon_auc(rocs)
  expect_equal(
    unname(vapply(p@layers[1:2], function(l) as.character(unique(l$data$name)), character(1))),
    c("1", "wfns")
  )
  expect_equal(levels(p@data$name), c("1", "wfns"))
  expect_error(geom_polygon_auc(list(a = r.s100b, a = r.wfns)), "unique")
})

test_that("geom_polygon_auc keeps the ggroc panel order with a subset of the list", {
  skip_if_not_installed("ggplot2", minimum_version = "4.0.0")
  rocs <- list(s100b = r.s100b, wfns = r.wfns, ndka = r.ndka)
  p <- ggroc(rocs) + ggplot2::facet_grid(. ~ name) +
    geom_polygon_auc(rocs[c("ndka", "s100b")])
  b <- ggplot2::ggplot_build(p)
  expect_equal(as.character(b$layout$layout$name), names(rocs))
  expect_equal(unique(as.integer(b$data[[1]]$PANEL)), 3L)
  expect_equal(unique(as.integer(b$data[[2]]$PANEL)), 1L)
})

test_that("geom_polygon_auc works with a list in facets", {
  test_geom_polygon_auc_list_facet_screenshot <- function() {
    rocs <- list(s100b = r.s100b, wfns = r.wfns, ndka = r.ndka)
    print(ggroc(rocs) + ggplot2::facet_grid(. ~ name) + geom_polygon_auc(rocs))
  }
  expect_ggroc_doppelganger("geom_polygon_auc.list.facet.screenshot", test_geom_polygon_auc_list_facet_screenshot)
})

test_that("geom_polygon_auc of a curve whose auc has no curve draws that curve", {
  skip_on_cran()
  skip_if_not_installed("ggplot2", minimum_version = "4.0.0")
  curve <- roc.test(auc(r.s100b), r.wfns)$roc1
  expect_identical(
    ggplot2::layer_data(ggroc(curve) + geom_polygon_auc(curve), 1),
    ggplot2::layer_data(ggroc(r.s100b) + geom_polygon_auc(r.s100b), 1)
  )
})
