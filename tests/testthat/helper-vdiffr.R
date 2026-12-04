# Skip expect_doppelganger if vdiffr is not installed
expect_doppelganger <- function(title, fig, ...) {
  announce_on_skip({
    testthat::skip_if_not_installed("vdiffr")
    vdiffr::expect_doppelganger(title, fig, ...) # skips on CRAN
  })
}

# expect_doppelganger for ggroc
expect_ggroc_doppelganger <- function(title, fig, ...) {
  announce_on_skip(
    testthat::skip_if_not_installed("ggplot2", minimum_version = "4.0.0")
  )
  expect_doppelganger(title, fig, ...)
}

# Evaluate 'code', typically a skip_*() call. If it skips, announce the vdiffr
# snapshots of the running test first: testthat deletes the snapshots a full
# run doesn't announce, and vdiffr announces a snapshot only when it compares.
announce_on_skip <- function(code) {
  withCallingHandlers(code, skip = function(cnd) {
    local_edition(3) # announce_snapshot_file() needs it; reverts on exit
    for (call in sys.calls()) {
      if (identical(call[[1]], quote(test_that))) {
        for (title in doppelganger_titles(call)) {
          announce_snapshot_file(name = paste0(snapshot_name(title), ".svg"))
        }
      }
    }
  })
}

# Titles of the expect_doppelganger() calls in 'expr'
doppelganger_titles <- function(expr) {
  titles <- character()
  if (is.call(expr)) {
    if (identical(expr[[1]], quote(expect_doppelganger)) ||
      identical(expr[[1]], quote(expect_ggroc_doppelganger))) {
      title <- match.call(expect_doppelganger, expr)$title
      if (!is.character(title)) {
        stop("Snapshot titles must be literal strings: ", deparse(expr)[1])
      }
      titles <- title
    }
    for (arg in as.list(expr)) {
      if (!missing(arg)) {
        titles <- c(titles, doppelganger_titles(arg))
      }
    }
  }
  titles
}

# File name of a snapshot, as vdiffr derives it from the title
snapshot_name <- function(title) {
  name <- gsub("[^a-z0-9]", "-", tolower(title))
  name <- gsub("--+", "-", name)
  gsub("^-|-$", "", name)
}

# Expect two functions to draw exactly the same figure
expect_same_figure <- function(fig, expected) {
  announce_on_skip(testthat::skip_if_not_installed("vdiffr"))
  svg <- function(fig) {
    file <- tempfile(fileext = ".svg")
    on.exit(unlink(file))
    vdiffr::write_svg(fig, file, title = "figure")
    readLines(file)
  }
  testthat::expect_identical(svg(fig), svg(expected))
}
