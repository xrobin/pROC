library(pROC)
data(aSAH)

context("polygon and arrows")

test_that("polygon is graphics::polygon for what is not a pROC object", {
  skip_if(getRversion() < "4.1")
  x <- c(0.2, 0.6, 0.4)
  y <- c(0.2, 0.3, 0.7)
  calls <- list(
    function(polygon) polygon(x, y),
    function(polygon) polygon(x, y, col = "red", border = "blue", lty = 2, lwd = 3),
    function(polygon) polygon(y = y, x = x, density = 10, angle = 30),
    function(polygon) polygon(col = "grey", y = y, x = x),
    function(polygon) polygon(cbind(x, y), col = "grey"),
    function(polygon) polygon(list(x = x, y = y)),
    function(polygon) polygon(data.frame(x, y), border = NA, col = "#FF000080"),
    function(polygon) polygon(c(x, NA, x + 0.2), c(y, NA, y), col = c("red", "blue"), fillOddEven = TRUE)
  )
  for (call in calls) {
    expect_same_figure(
      function() {
        plot.new()
        call(pROC::polygon)
      },
      function() {
        plot.new()
        call(graphics::polygon)
      }
    )
  }
})

test_that("arrows is graphics::arrows for what is not a pROC object", {
  skip_if(getRversion() < "4.1")
  x <- c(0.2, 0.6, 0.4)
  y <- c(0.2, 0.3, 0.7)
  calls <- list(
    function(arrows) arrows(0.1, 0.1, 0.5, 0.5),
    function(arrows) arrows(x, y, x + 0.2, y, length = 0.1, angle = 90, code = 3, col = "red", lwd = 2),
    function(arrows) arrows(y1 = 0.5, x1 = 0.5, y0 = 0.1, x0 = 0.1, lty = 2),
    function(arrows) arrows(x, y, y1 = y + 0.2),
    function(arrows) arrows(length = 0.05, x0 = x, y0 = y, x1 = x + 0.1, y1 = y - 0.1, code = 1)
  )
  for (call in calls) {
    expect_same_figure(
      function() {
        plot.new()
        call(pROC::arrows)
      },
      function() {
        plot.new()
        call(graphics::arrows)
      }
    )
  }
})

test_that("polygon and arrows return what the graphics functions return, with their errors", {
  skip_on_cran()
  pdf(NULL)
  on.exit(dev.off())
  plot.new()
  expect_null(polygon(c(0.2, 0.6, 0.4), c(0.2, 0.3, 0.7)))
  expect_null(arrows(0.1, 0.1, 0.5, 0.5))
  # the errors of the graphics functions
  expect_error(polygon(1:3, 1:2), "'x' and 'y' lengths differ", fixed = TRUE)
  expect_error(arrows(0.1, 0.1), "one of 'x1' and 'y1' must be given", fixed = TRUE)
})

test_that("polygon and arrows dispatch on their first argument, wherever it is in the call", {
  skip_on_cran()
  skip_if(getRversion() < "4.1")
  area <- auc(r.s100b)
  set.seed(42)
  se <- confint(r.s100b, "se", specificities = seq(0, 1, 0.05), boot.n = 20, progress = "none")
  same <- function(call, expected) {
    expect_same_figure(
      function() {
        plot(r.s100b)
        call()
      },
      function() {
        plot(r.s100b)
        expected()
      }
    )
  }
  same(function() polygon(col = "grey", x = se), function() polygon(se, col = "grey"))
  same(function() polygon(border = NA, se), function() polygon(se, border = NA))
  same(function() polygon(border = NA, area), function() polygon(area, border = NA))
  same(function() polygon(col = "red", x = r.s100b), function() polygon(r.s100b, col = "red"))
  same(function() arrows(col = "red", x0 = se), function() arrows(se, col = "red"))
  same(function() arrows(length = 0.1, se), function() arrows(se, length = 0.1))
  pdf(NULL)
  on.exit(dev.off())
  plot(r.s100b)
  expect_identical(polygon(col = "grey", x = se), se)
  expect_identical(polygon(border = NA, area), area)
  expect_identical(arrows(col = "red", x0 = se), se)
  # without it, the errors of the graphics functions
  expect_error(polygon(), "argument \"x\" is missing, with no default", fixed = TRUE)
  expect_error(polygon(y = 1:3, col = "red"), "argument \"x\" is missing, with no default", fixed = TRUE)
  expect_error(arrows(), "one of 'x1' and 'y1' must be given", fixed = TRUE)
  expect_error(arrows(x1 = 0.5, y1 = 0.5), "argument \"x0\" is missing, with no default", fixed = TRUE)
})

test_that("polygon and max_polygon draw the area of the objects that have one", {
  skip_on_cran()
  pdf(NULL)
  on.exit(dev.off())
  plot(r.s100b)
  for (x in list(auc(r.s100b), r.s100b, smooth(r.s100b), auc(r.s100b, partial.auc = c(1, 0.9)), aupr(r.s100b), auprg(r.s100b))) {
    expect_identical(polygon(x), x)
    expect_identical(max_polygon(x), x)
  }
  for (mc.auc in list(auc(mc.ovo), auc(mc.uv.ovo))) {
    expect_error(polygon(mc.auc), "polygon() does not support 'multiclass.auc' objects.", fixed = TRUE)
    expect_error(max_polygon(mc.auc), "max_polygon() does not support 'multiclass.auc' objects.", fixed = TRUE)
  }
})

test_that("polygon of an area is the polygon of plot.roc", {
  skip_if(getRversion() < "4.1")
  partial <- auc(r.s100b, partial.auc = c(1, 0.8))
  expect_same_figure(
    function() {
      plot(r.s100b, panel.first = {
        max_polygon(partial, col = "grey90")
        polygon(partial, col = "lightblue", border = "red")
      })
    },
    function() {
      plot(roc(aSAH$outcome, aSAH$s100b, partial.auc = c(1, 0.8), quiet = TRUE),
        max.auc.polygon = TRUE, max.auc.polygon.col = "grey90", auc.polygon = TRUE, auc.polygon.col = "lightblue", auc.polygon.border = "red"
      )
    }
  )
})
