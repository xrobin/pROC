# Skip expect_doppelganger if vdiffr is not installed
expect_doppelganger <- function(title, fig, ...) {
  testthat::skip_if_not_installed("vdiffr")
  vdiffr::expect_doppelganger(title, fig, ...)
}

# expect_doppelganger for ggroc
expect_ggroc_doppelganger <- function(title, fig, ...) {
  testthat::skip_if_not_installed("ggplot2", minimum_version = "4.0.0")
  expect_doppelganger(title, fig, ...)
}

# Expect two functions to draw exactly the same figure
expect_same_figure <- function(fig, expected) {
  testthat::skip_if_not_installed("vdiffr")
  svg <- function(fig) {
    file <- tempfile(fileext = ".svg")
    on.exit(unlink(file))
    vdiffr::write_svg(fig, file, title = "figure")
    readLines(file)
  }
  testthat::expect_identical(svg(fig), svg(expected))
}
