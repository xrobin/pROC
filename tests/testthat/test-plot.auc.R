context("plot.auc")

# polygon area via the shoelace formula, used to cross-check that the
# partial-AUC polygon vertices (the riskiest part of polygon) enclose
# exactly the AUC's own area. Only valid for uncorrected partial AUCs:
# partial.auc.correct rescales the AUC value (McClish), so it is no longer
# the geometric area of the drawn shape.
polygon_area <- function(x, y) {
  abs(sum(x * c(y[-1], y[1]) - c(x[-1], x[1]) * y)) / 2
}

# trace()'s tracer always runs in the global environment, so a plain local
# `captured <<- ...` would silently create/update a *different* global
# variable instead of the caller's local one. Go through an explicit,
# dedicated global binding instead.
capture_polygon_call <- function(expr) {
  assign(".test_captured_polygon", NULL, envir = globalenv())
  trace(graphics::polygon,
    tracer = quote(assign(".test_captured_polygon", list(x = x, y = y), envir = globalenv())),
    print = FALSE
  )
  on.exit({
    suppressMessages(try(untrace(graphics::polygon), silent = TRUE))
    rm(".test_captured_polygon", envir = globalenv())
  })
  force(expr)
  get(".test_captured_polygon", envir = globalenv())
}

test_that("text(auc), text(confint) and text(roc) match roc_utils_auc_label()", {
  pdf(NULL)
  on.exit(dev.off())

  plot(r.s100b)
  expect_identical(text(auc(r.s100b)), roc_utils_auc_label(auc(r.s100b)))
  expect_identical(text(r.s100b), roc_utils_auc_label(auc(r.s100b)))

  plot(r.s100b.percent)
  expect_identical(text(auc(r.s100b.percent)), roc_utils_auc_label(auc(r.s100b.percent)))

  plot(r.s100b.partial1)
  pauc <- auc(r.s100b, partial.auc = c(0.9, 0.99))
  expect_identical(text(pauc), roc_utils_auc_label(pauc))

  roc_ci <- roc(aSAH$outcome, aSAH$s100b, ci = TRUE, boot.n = 100, quiet = TRUE)
  plot(roc_ci)
  # The CI stored in the curve is not used by default
  expect_identical(text(roc_ci), roc_utils_auc_label(roc_ci$auc))
  expect_identical(text(confint(roc_ci)), roc_utils_auc_label(roc_ci$auc, roc_ci$ci))
})

test_that("text() ignores a non-ci.auc confidence interval", {
  pdf(NULL)
  on.exit(dev.off())

  roc_se_ci <- roc(aSAH$outcome, aSAH$s100b, quiet = TRUE)
  roc_se_ci$ci <- ci.se(roc_se_ci, boot.n = 100)
  plot(roc_se_ci)
  expect_identical(text(roc_se_ci), roc_utils_auc_label(roc_se_ci$auc))
})

test_that("polygon partial polygon area matches the (uncorrected) partial AUC: focus sp", {
  pdf(NULL)
  on.exit(dev.off())

  plot(r.s100b.partial1)
  captured <- capture_polygon_call(polygon(r.s100b.partial1))
  expect_equal(polygon_area(captured$x, captured$y), as.numeric(r.s100b.partial1$auc))
})

test_that("polygon of a curve whose auc has no curve draws that curve", {
  pdf(NULL)
  on.exit(dev.off())

  curve <- roc.test(auc(r.s100b, partial.auc = c(0.9, 0.99)), auc(r.wfns, partial.auc = c(0.9, 0.99)), boot.n = 10)$roc1
  plot(curve)
  captured <- capture_polygon_call(polygon(curve))
  expect_equal(polygon_area(captured$x, captured$y), as.numeric(r.s100b.partial1$auc))
})

test_that("polygon partial polygon area matches the (uncorrected) partial AUC: focus se, percent", {
  pdf(NULL)
  on.exit(dev.off())

  plot(r.s100b.percent.partial2)
  captured <- capture_polygon_call(polygon(r.s100b.percent.partial2))
  # percent-scale coordinates: area is 100x the (already /100) auc value
  expect_equal(polygon_area(captured$x, captured$y), as.numeric(r.s100b.percent.partial2$auc) * 100)
})

test_that("polygon/max_polygon/text work on 'auc', 'roc' and 'smooth.roc'", {
  pdf(NULL)
  on.exit(dev.off())

  aucobj <- auc(r.s100b)
  plot(r.s100b)
  expect_identical(polygon(aucobj), aucobj)
  expect_identical(max_polygon(aucobj), aucobj)
  expect_identical(polygon(r.s100b), r.s100b)
  expect_identical(max_polygon(r.s100b), r.s100b)

  sm <- smooth(r.s100b)
  plot(sm)
  expect_error(polygon(sm), NA)
  expect_error(max_polygon(sm), NA)
  expect_error(text(sm), NA)
})

test_that("panel.first is evaluated once, under the identity line and the curve", {
  pdf(NULL)
  on.exit(dev.off())

  count <- 0
  plot.roc(aSAH$outcome, aSAH$s100b, quiet = TRUE, panel.first = {
    count <- count + 1
  })
  expect_equal(count, 1)
})

test_that("panel.first is not forwarded through '...': no call when combined with add=TRUE", {
  pdf(NULL)
  on.exit(dev.off())

  plot.roc(aSAH$outcome, aSAH$s100b, quiet = TRUE)
  count <- 0
  plot.roc(aSAH$outcome, aSAH$ndka,
    quiet = TRUE, add = TRUE,
    panel.first = {
      count <- count + 1
    }
  )
  expect_equal(count, 0)
})

test_that("panel.first works through plot.roc(response, predictor, ...)", {
  pdf(NULL)
  on.exit(dev.off())

  count <- 0
  plot.roc(aSAH$outcome, aSAH$s100b, quiet = TRUE, panel.first = {
    count <- count + 1
  })
  expect_equal(count, 1)
})

test_that("panel.last is evaluated once, on top of everything plot.roc draws", {
  pdf(NULL)
  on.exit(dev.off())

  count <- 0
  plot.roc(aSAH$outcome, aSAH$s100b,
    quiet = TRUE, print.auc = TRUE, print.thres = TRUE,
    panel.last = {
      count <- count + 1
    }
  )
  expect_equal(count, 1)
})

test_that("panel.last is not forwarded through '...'", {
  pdf(NULL)
  on.exit(dev.off())

  plot.roc(aSAH$outcome, aSAH$s100b, quiet = TRUE)
  count <- 0
  plot.roc(aSAH$outcome, aSAH$ndka,
    quiet = TRUE, add = TRUE,
    panel.last = {
      count <- count + 1
    }
  )
  expect_equal(count, 1) # unlike panel.first, panel.last fires on every call, add=TRUE included
})

test_that("panel.last works through plot.roc(response, predictor, ...)", {
  pdf(NULL)
  on.exit(dev.off())

  count <- 0
  plot.roc(aSAH$outcome, aSAH$s100b, quiet = TRUE, panel.last = {
    count <- count + 1
  })
  expect_equal(count, 1)
})

test_that("polygon/max_polygon/text error on a 'multiclass.auc'", {
  pdf(NULL)
  on.exit(dev.off())

  m.auc <- multiclass.roc(aSAH$gos6, aSAH$s100b, levels = c(3, 4, 5), quiet = TRUE)$auc
  plot(r.s100b)
  expect_error(polygon(m.auc), "multiclass.auc")
  expect_error(max_polygon(m.auc), "multiclass.auc")
  expect_error(text(m.auc), "multiclass.auc")
})

test_that("polygon/max_polygon/text error when no device is open", {
  skip_if(dev.cur() != 1, "a device is already open outside this test")
  expect_error(polygon(auc(r.s100b)), "plot")
  expect_error(max_polygon(auc(r.s100b)), "plot")
  expect_error(text(auc(r.s100b)), "plot")
})

test_that("plot.roc(auc.polygon=TRUE, max.auc.polygon=TRUE, print.auc=TRUE) matches the add-on functions via panel.first", {
  skip_if_not_installed("vdiffr")
  skip_if(getRversion() < "4.1")

  all_in_one <- function() {
    plot(r.s100b.percent.partial1,
      reuse.auc = TRUE, auc.polygon = TRUE, max.auc.polygon = TRUE, print.auc = TRUE
    )
  }
  composed <- function() {
    plot(r.s100b.percent.partial1,
      panel.first = {
        max_polygon(r.s100b.percent.partial1)
        polygon(r.s100b.percent.partial1)
      }
    )
    text(r.s100b.percent.partial1)
  }

  f1 <- tempfile(fileext = ".svg")
  f2 <- tempfile(fileext = ".svg")
  vdiffr::write_svg(all_in_one, f1, title = "all_in_one")
  vdiffr::write_svg(composed, f2, title = "composed")
  expect_identical(readLines(f1), readLines(f2))
})

test_that("the target documentation example renders without error", {
  announce_on_skip(skip_if_not_installed("vdiffr"))
  announce_on_skip(skip_if(getRversion() < "4.1"))
  skip_slow()

  test_target_example <- function() {
    roc4 <- roc(aSAH$outcome, aSAH$s100b, percent = TRUE, quiet = TRUE)
    auc4 <- auc(roc4, partial.auc = c(100, 90), partial.auc.correct = TRUE, partial.auc.focus = "sens")
    set.seed(42)
    ci4 <- confint(auc4, boot.n = 100, level = 0.9, boot.stratified = FALSE)
    plot(roc4,
      grid = TRUE, print.thres = TRUE,
      panel.first = {
        max_polygon(auc4)
        polygon(auc4)
      }
    )
    text(ci4)
  }
  expect_doppelganger("plot.auc.target.example", test_target_example)
})

test_that("polygon() of a confint result never redraws the curve, unlike plot.ci(type='shape', no.roc=FALSE)", {
  pdf(NULL)
  on.exit(dev.off())

  ci_se <- ci.se(r.s100b, specificities = seq(0, 1, .05), boot.n = 20)
  confint_se <- confint(r.s100b, "se", specificities = seq(0, 1, .05), boot.n = 20)

  assign(".test_call_count", 0L, envir = globalenv())
  trace(pROC:::plot.roc.basic.roc,
    tracer = quote(assign(".test_call_count", get(".test_call_count", envir = globalenv()) + 1L, envir = globalenv())),
    print = FALSE
  )
  on.exit(
    {
      suppressMessages(try(untrace(pROC:::plot.roc.basic.roc), silent = TRUE))
      rm(".test_call_count", envir = globalenv())
    },
    add = TRUE
  )

  plot(r.s100b) # counts too, since the trace is already active; reset after
  assign(".test_call_count", 0L, envir = globalenv())
  plot(ci_se, type = "shape")
  expect_equal(get(".test_call_count", envir = globalenv()), 1) # default (no.roc=FALSE) redraws the curve once

  plot(r.s100b)
  assign(".test_call_count", 0L, envir = globalenv())
  polygon(confint_se)
  expect_equal(get(".test_call_count", envir = globalenv()), 0) # polygon() never redraws
})

test_that("polygon() of a confint result preserves custom curve styling when used via panel.first", {
  skip_if_not_installed("vdiffr")
  skip_if(getRversion() < "4.1")

  # Tracing graphics::lines.default does not actually intercept lines()
  # calls (confirmed even for a plain, non-pROC lines() call) -- some base
  # generics dispatch in a way R-level trace() can't see. Inspect the
  # rendered SVG instead: a single <polyline> in the curve's own color
  # means it was drawn exactly once, with no default-styled redraw.
  ci_se <- confint(r.s100b, "se", specificities = seq(0, 1, .05), boot.n = 20)
  f <- tempfile(fileext = ".svg")
  vdiffr::write_svg(function() {
    plot(r.s100b, col = "red", lwd = 4, panel.first = polygon(ci_se))
  }, f, title = "t")
  polylines <- grep("<polyline", readLines(f), value = TRUE, fixed = TRUE)
  expect_length(polylines, 1)
  expect_match(polylines, "#FF0000", fixed = TRUE) # red, preserved
})

test_that("polygon and arrows work on the confint of se and sp", {
  pdf(NULL)
  on.exit(dev.off())

  ci_se <- confint(r.s100b, "se", specificities = seq(0, 1, .05), boot.n = 20)
  ci_sp <- confint(r.s100b, "sp", sensitivities = seq(0, 1, .05), boot.n = 20)
  plot(r.s100b)
  expect_identical(polygon(ci_se), ci_se)
  expect_identical(polygon(ci_sp), ci_sp)
  expect_no_warning(expect_identical(arrows(ci_se), ci_se))
  expect_no_warning(expect_identical(arrows(ci_sp), ci_sp))
})

test_that("polygon and arrows of a confint result error when no device is open", {
  skip_if(dev.cur() != 1, "a device is already open outside this test")
  ci_se <- confint(r.s100b, "se", specificities = seq(0, 1, .05), boot.n = 20)
  expect_error(polygon(ci_se), "'polygon' needs an open plot. Call plot() first, or pass it to plot.roc(panel.first = ...).", fixed = TRUE)
  expect_error(arrows(ci_se), "'arrows' needs an open plot. Call plot() first, or pass it to plot.roc(panel.first = ...).", fixed = TRUE)
})

test_that("plot.ci.se/plot.ci.sp/plot.ci.thresholds/plot.ci.coords error clearly when no device is open", {
  skip_if(dev.cur() != 1, "a device is already open outside this test")
  ci_se <- ci.se(r.s100b, specificities = seq(0, 1, .05), boot.n = 20)
  ci_sp <- ci.sp(r.s100b, sensitivities = seq(0, 1, .05), boot.n = 20)
  ci_th <- ci.thresholds(r.s100b, thresholds = "best", boot.n = 20)
  ci_co <- ci.coords(r.s100b, x = seq(0, 1, .2), input = "recall", ret = "precision", boot.n = 20)
  expect_error(plot(ci_se, type = "shape"), "plot")
  expect_error(plot(ci_sp, type = "bars"), "plot")
  expect_error(plot(ci_th), "plot")
  expect_error(plot(ci_co, type = "bars"), "plot")
})

test_that("polygon() of a confint result via panel.first draws the curve once, unlike plot.ci(type='shape') drawn after", {
  skip_if_not_installed("vdiffr")
  skip_if(getRversion() < "4.1")

  ci_se <- ci.se(r.s100b, specificities = seq(0, 1, .1), boot.n = 20)
  confint_se <- confint(r.s100b, "se", specificities = seq(0, 1, .1), boot.n = 20)

  after <- function() {
    plot(r.s100b)
    expect_warning(plot(ci_se, type = "shape", col = "gainsboro"), "Low definition shape")
  }
  panel_first <- function() {
    plot(r.s100b, panel.first = expect_warning(polygon(confint_se, col = "gainsboro"), "Low definition shape"))
  }

  f1 <- tempfile(fileext = ".svg")
  f2 <- tempfile(fileext = ".svg")
  vdiffr::write_svg(after, f1, title = "after")
  vdiffr::write_svg(panel_first, f2, title = "panel_first")
  count_polylines <- function(f) sum(grepl("<polyline", readLines(f), fixed = TRUE))
  # "after" redraws the curve on top of the shape (one extra <polyline>);
  # panel_first draws it exactly once. Everything else is identical.
  expect_equal(count_polylines(f1), count_polylines(f2) + 1)
})

test_that("text(confint) writes the AUC with its interval", {
  pdf(NULL)
  on.exit(dev.off())

  plot(r.s100b)
  expect_identical(text(confint(r.s100b)), roc_utils_auc_label(r.s100b$auc, ci.auc(r.s100b)))
  # of a curve with a stored CI
  roc_ci <- roc(aSAH$outcome, aSAH$s100b, ci = TRUE, quiet = TRUE)
  expect_identical(text(confint(roc_ci, level = 0.9)), roc_utils_auc_label(roc_ci$auc, ci.auc(roc_ci, conf.level = 0.9)))
  s <- smooth(r.s100b)
  expect_identical(text(confint(s, "auc")), roc_utils_auc_label(s$auc, ci.auc(s)))
})

test_that("text does not take the objects of ci", {
  pdf(NULL)
  on.exit(dev.off())

  plot(r.s100b)
  expect_error(
    text(ci.auc(r.s100b)),
    "text() draws the confidence intervals of confint(), not an object of class 'ci.auc': compute them with confint().",
    fixed = TRUE
  )
  # the other CIs have no label
  expect_error(
    text(ci.aupr(aupr(r.s100b), boot.n = 10, progress = "none")),
    "text() draws the confidence intervals of confint(), not an object of class 'ci.aupr': compute them with confint().",
    fixed = TRUE
  )
  expect_error(
    text(ci.se(r.s100b, boot.n = 10, progress = "none")),
    "text() draws the confidence intervals of confint(), not an object of class 'ci.se': compute them with confint().",
    fixed = TRUE
  )
  # the CI stored in a curve is printed by plot
  roc_ci <- roc(aSAH$outcome, aSAH$s100b, ci = TRUE, quiet = TRUE)
  expect_identical(plot(roc_ci, print.auc = TRUE)$ci, roc_ci$ci)
})

test_that("text has no 'ci' argument", {
  pdf(NULL)
  on.exit(dev.off())

  plot(r.s100b)
  # the area and the interval could be those of two curves
  msg <- "text() has no 'ci' argument: give the result of confint() by itself, as in text(confint(x))."
  expect_error(text(r.s100b, ci = ci.auc(r.s100b)), msg, fixed = TRUE)
  expect_error(text(auc(r.s100b), ci = ci.auc(r.s100b)), msg, fixed = TRUE)
  expect_error(text(smooth(r.s100b), ci = ci.auc(r.s100b)), msg, fixed = TRUE)
  expect_error(text(aupr(r.s100b), ci = ci.auc(r.s100b)), msg, fixed = TRUE)
  # nor by position
  expect_error(text(auc(r.s100b), confint(r.s100b)), msg, fixed = TRUE)
  expect_error(text(r.s100b, ci.auc(r.s100b)), msg, fixed = TRUE)
})

# Two drawings give the same SVG
expect_same_drawing <- function(fig1, fig2) {
  f1 <- tempfile(fileext = ".svg")
  f2 <- tempfile(fileext = ".svg")
  on.exit(unlink(c(f1, f2)))
  vdiffr::write_svg(fig1, f1, title = "fig")
  vdiffr::write_svg(fig2, f2, title = "fig")
  expect_identical(readLines(f1), readLines(f2))
}

test_that("points() marks the thresholds as plot.roc(print.thres = ...)", {
  skip_if_not_installed("vdiffr")
  skip_if(getRversion() < "4.1")
  sm <- smooth(r.s100b)
  cases <- list(
    list(r.s100b, "best"),
    list(r.s100b.percent, "local maximas"),
    list(r.s100b.partial, "all"),
    list(r.s100b, c(0.205, 0.5)),
    list(r.wfns, "best"),
    list(sm, "best")
  )
  for (case in cases) {
    curve <- case[[1]]
    expect_same_drawing(
      function() plot(curve, print.thres = case[[2]]),
      function() {
        plot(curve)
        points(curve, case[[2]])
      }
    )
  }
  # With the styling and best arguments
  expect_same_drawing(
    function() {
      plot(r.s100b,
        print.thres = "best", print.thres.pattern = "%.2f: %.2f, %.2f", print.thres.col = "red",
        print.thres.pch = 3, print.thres.cex = 2, print.thres.pattern.cex = 0.5,
        print.thres.adj = c(0, 0), print.thres.best.method = "closest.topleft",
        print.thres.best.weights = c(2, 0.3)
      )
    },
    function() {
      plot(r.s100b)
      points(r.s100b, "best",
        pattern = "%.2f: %.2f, %.2f", col = "red", pch = 3, cex = 2, pattern.cex = 0.5,
        adj = c(0, 0), best.method = "closest.topleft", best.weights = c(2, 0.3)
      )
    }
  )
})

test_that("points() of an auc object marks the thresholds within its partial AUC", {
  skip_if_not_installed("vdiffr")
  skip_if(getRversion() < "4.1")
  pauc <- auc(r.s100b, partial.auc = c(1, 0.9))
  expect_same_drawing(
    function() plot(r.s100b.partial, print.thres = "best"),
    function() {
      plot(r.s100b)
      points(pauc, "best")
    }
  )
  sm <- smooth(r.s100b)
  spauc <- auc(sm, partial.auc = c(1, 0.9))
  smp <- sm
  smp$auc <- spauc
  expect_same_drawing(
    function() plot(smp, print.thres = "best"),
    function() {
      plot(sm)
      points(spauc)
    }
  )
})

test_that("points() returns its argument invisibly, and needs an open plot", {
  pdf(NULL)
  on.exit(dev.off())
  plot(r.s100b)
  expect_invisible(points(r.s100b))
  expect_identical(points(r.s100b), r.s100b)
  pauc <- auc(r.s100b, partial.auc = c(1, 0.9))
  expect_identical(points(pauc), pauc)
  sm <- smooth(r.s100b)
  expect_identical(points(sm), sm)
  msg <- "Only 'best' 'thresholds' can be marked on a smoothed, average or density ROC curve."
  for (thresholds in list("all", "local maximas", 0.5)) {
    expect_error(points(sm, thresholds), msg, fixed = TRUE)
  }
})

test_that("points() needs an open plot", {
  skip_if(dev.cur() != 1, "a device is already open outside this test")
  expect_error(points(r.s100b), "plot")
  expect_error(points(auc(r.s100b)), "plot")
})

test_that("points() with pattern = NA draws the points without labels", {
  skip_if_not_installed("vdiffr")
  skip_if(getRversion() < "4.1")
  co <- coords(r.s100b, c(0.1, 0.205, 0.5), ret = c("specificity", "sensitivity"))
  cols <- c("red", "green", "blue")
  expect_same_drawing(
    function() {
      plot(r.s100b)
      graphics::points(co$specificity, co$sensitivity, pch = 19, col = cols)
    },
    function() {
      plot(r.s100b)
      expect_silent(points(r.s100b, c(0.1, 0.205, 0.5), pattern = NA, pch = 19, col = cols))
    }
  )
  expect_same_drawing(
    function() {
      plot(r.s100b)
      points(r.s100b, "best", pattern = NA)
    },
    function() {
      plot(r.s100b, print.thres = "best", print.thres.pattern = NA)
    }
  )
})

test_that("points() draws nothing when no threshold is in the partial AUC window", {
  pdf(NULL)
  on.exit(dev.off())
  r <- roc(controls = c(1, 3), cases = c(2, 4), quiet = TRUE)
  plot(r)
  expect_warning(points(auc(r, partial.auc = c(0.8, 0.6))), "No coordinates found")
})

test_that("plot.roc ignores a print.thres that is not a threshold specification, as in 1.19.1", {
  pdf(NULL)
  on.exit(dev.off())
  expect_identical(plot(r.s100b, print.thres = NA), r.s100b)
  expect_identical(plot(r.s100b, print.thres = factor("a")), r.s100b)
})

test_that("the add-ons warn on an invalid graphical parameter, and plot.roc does not", {
  pdf(NULL)
  on.exit(dev.off())
  plot(r.s100b)
  msg <- "\"colr\" is not a graphical parameter"
  expect_warning(polygon(auc(r.s100b), colr = "red"), msg, fixed = TRUE)
  expect_warning(max_polygon(auc(r.s100b), colr = "red"), msg, fixed = TRUE)
  expect_warning(text(auc(r.s100b), colr = "red"), msg, fixed = TRUE)
  expect_warning(points(r.s100b, colr = "red"), msg, fixed = TRUE)
  # The ... of plot.roc goes to all its graphics functions
  expect_no_warning(plot(r.s100b,
    partial.auc = c(1, 0.8), auc.polygon = TRUE, max.auc.polygon = TRUE,
    print.auc = TRUE, print.thres = TRUE, frame.plot = FALSE
  ))
  # Nor on the arguments of the curve
  expect_no_warning(plot(r.s100b, print.auc = TRUE, percent = TRUE))
  # But it does on the AUC label, as text() of a CI of the AUC. sprintf()
  # warns on unused arguments since R 4.1.0
  skip_if(getRversion() < "4.1")
  ci.curve <- r.s100b
  ci.curve$ci <- ci.auc(r.s100b)
  expect_warning(
    plot(ci.curve, ci = TRUE, print.auc = TRUE, print.auc.pattern = "AUC %.2f"),
    "arguments not used by format"
  )
})
