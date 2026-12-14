# Two normal densities on the same points, with a theoretical AUC
dens.x <- seq(-4, 6, length.out = 500)
dens.controls <- dnorm(dens.x)
dens.cases <- dnorm(dens.x, 1.5)

test_that("density_roc returns a basic.roc without observations", {
  curve <- density_roc(dens.controls, dens.cases)
  expect_s3_class(curve, c("density.roc", "basic.roc"), exact = TRUE)
  expect_named(curve, c("sensitivities", "specificities", "percent", "direction", "call", "auc"))
  expect_s3_class(curve$auc, c("basic.auc", "numeric"), exact = TRUE)
  expect_false(curve$percent)
  expect_identical(curve$direction, "<")
  # one point per density value, and the two ends of the curve
  expect_length(curve$sensitivities, 502)
  expect_false(is.unsorted(curve$specificities))
  expect_false(is.unsorted(rev(curve$sensitivities)))
  expect_identical(range(curve$specificities), c(0, 1))
  expect_identical(range(curve$sensitivities), c(0, 1))
  expect_equal(as.numeric(curve$auc), pnorm(1.5 / sqrt(2)), tolerance = 1e-4)
})

test_that("density_roc builds the curve of roc(density.controls = , density.cases = )", {
  skip_on_cran()
  for (percent in c(FALSE, TRUE)) {
    for (direction in c("auto", "<", ">")) {
      for (densities in list(list(dens.controls, dens.cases), list(dens.cases, dens.controls))) {
        curve <- density_roc(densities[[1]], densities[[2]], percent = percent, direction = direction)
        expected <- roc(density.controls = densities[[1]], density.cases = densities[[2]], percent = percent, direction = direction)
        expect_s3_class(expected, c("smooth.roc", "basic.roc"), exact = TRUE)
        for (field in c("sensitivities", "specificities", "percent", "direction")) {
          expect_identical(curve[[field]], expected[[field]])
        }
        expect_identical(as.numeric(curve$auc), as.numeric(expected$auc))
      }
    }
  }
  # the same coordinates and partial AUC
  curve <- density_roc(dens.controls, dens.cases)
  expected <- roc(density.controls = dens.controls, density.cases = dens.cases)
  expect_identical(coords(curve), coords(expected))
  expect_identical(coords(curve, "best"), coords(expected, "best"))
  expect_identical(
    as.numeric(auc(curve, partial.auc = c(1, 0.9), partial.auc.correct = TRUE)),
    as.numeric(auc(expected, partial.auc = c(1, 0.9), partial.auc.correct = TRUE))
  )
  # the same errors, each under its own name, and the same NaN
  numeric <- "'density.cases' and 'density.controls' must be numeric values of density (over the y axis)."
  lengths <- "Length of 'density.controls' and 'density.cases' differ."
  expect_identical(
    conditionCall(expect_error(roc(density.controls = dnorm, density.cases = dens.cases), numeric, fixed = TRUE))[[1]],
    quote(roc.default)
  )
  expect_identical(
    conditionCall(expect_error(roc(density.controls = dens.controls, density.cases = dens.cases[-1]), lengths, fixed = TRUE))[[1]],
    quote(roc.default)
  )
  expect_identical(as.numeric(roc(density.controls = c(0, 0), density.cases = c(0, 0))$auc), NaN)
})

test_that("density_roc resolves direction = \"auto\" to the curve above the diagonal", {
  expect_identical(density_roc(dens.controls, dens.cases)$direction, "<")
  reversed <- density_roc(dens.cases, dens.controls)
  expect_identical(reversed$direction, ">")
  # the mirrored curve: other sums, equal up to rounding
  expect_equal(as.numeric(reversed$auc), as.numeric(density_roc(dens.controls, dens.cases)$auc))
  expect_lt(density_roc(dens.cases, dens.controls, direction = "<")$auc, 0.5)
  expect_identical(density_roc(dens.cases, dens.controls, percent = TRUE)$direction, ">")
})

test_that("density_roc sets negative densities to 0, as density() does", {
  negative <- replace(dens.controls, 1, -1e-17)
  curve <- density_roc(negative, dens.cases)
  expect_identical(curve$specificities, density_roc(replace(dens.controls, 1, 0), dens.cases)$specificities)
})

test_that("density_roc checks its arguments", {
  skip_on_cran()
  numeric <- "'density.cases' and 'density.controls' must be numeric values of density (over the y axis)."
  expect_error(density_roc(dnorm, dens.cases), numeric, fixed = TRUE)
  expect_error(density_roc(dens.controls, "normal"), numeric, fixed = TRUE)
  lengths <- "Length of 'density.controls' and 'density.cases' differ."
  expect_error(density_roc(dens.controls, dens.cases[-1]), lengths, fixed = TRUE)
  expect_error(density_roc(dens.controls, dens.cases, percent = NA), "'percent' must be TRUE or FALSE.", fixed = TRUE)
  expect_error(density_roc(dens.controls, dens.cases, direction = "="), "'arg' should be one of")
  # under its own name
  expect_identical(conditionCall(expect_error(density_roc(dnorm, dens.cases)))[[1]], quote(density_roc))
  expect_identical(conditionCall(expect_error(density_roc(dens.controls, dens.cases[-1])))[[1]], quote(density_roc))
})

test_that("degenerate densities give a curve with NaN or NA", {
  expect_identical(as.numeric(density_roc(c(0, 0), c(0, 0))$auc), NaN)
  expect_identical(as.numeric(density_roc(c(NA, 1), c(1, 2))$auc), NA_real_)
})

test_that("a density curve has coordinates, an AUC and a printed summary", {
  curve <- density_roc(dens.controls, dens.cases)
  # the binormal curve of N(0, 1) and N(1.5, 1)
  binormal <- function(specificity) pnorm(1.5 - qnorm(specificity))
  expect_equal(coords(curve, 0.9, input = "specificity")$sensitivity, binormal(0.9), tolerance = 1e-3)
  expect_named(coords(curve, "best"), c("specificity", "sensitivity"))
  expect_identical(dim(coords(curve)), c(502L, 2L))
  expect_true(all(is.na(coords(curve, "best", ret = c("tp", "ppv")))))
  expect_error(coords(curve, 0.5, input = "tp"), "Input tp is not available on a ROC curve without observations.", fixed = TRUE)
  expect_true(all(is.na(coords(curve, NA_real_, input = "tp"))))
  partial <- auc(curve, partial.auc = c(1, 0.9))
  expect_s3_class(partial, c("basic.auc", "numeric"), exact = TRUE)
  expect_true(has.partial.auc(partial))
  expect_equal(as.numeric(partial), integrate(binormal, 0.9, 1)$value, tolerance = 1e-3)
  expect_identical(
    capture.output(print(curve)),
    c(
      "", "Call:", "density_roc(density.controls = dens.controls, density.cases = dens.cases)", "",
      "Data: densities of controls < cases at 500 points.", "Area under the curve: 0.8556"
    )
  )
  expect_identical(
    capture.output(print(density_roc(dens.cases, dens.controls, percent = TRUE), call = FALSE)),
    c("Data: densities of controls > cases at 500 points.", "Area under the curve: 85.56%")
  )
  capture.output(visible <- withVisible(print(curve, call = FALSE))$visible)
  expect_false(visible)
})

test_that("a density curve is plotted like other curves", {
  curve <- density_roc(dens.controls, dens.cases)
  pdf(NULL)
  on.exit(dev.off(), add = TRUE)
  expect_identical(plot(curve), curve)
  expect_identical(lines(curve), curve)
  expect_identical(points(curve), curve)
  expect_identical(polygon(curve), curve)
  expect_identical(text(curve), "AUC: 0.856")
  expect_error(points(curve, 0.5), "Only 'best' 'thresholds' can be marked on a smoothed, average or density ROC curve.", fixed = TRUE)
  skip_if_not_installed("ggplot2", minimum_version = "4.0.0")
  expect_s3_class(ggroc(list(density = curve, s100b = r.s100b)), "ggplot")
  expect_s3_class(ggroc(curve) + geom_polygon_auc(curve) + geom_text_auc(curve) + geom_roc_threshold(curve), "ggplot")
})

test_that("a density curve has no variance, confidence interval, bootstrap or test", {
  skip_on_cran()
  curve <- density_roc(dens.controls, dens.cases)
  second <- "'roc2' must be an object of class 'roc' or 'smooth.roc'."
  expect_error(cov(r.s100b, curve), second, fixed = TRUE)
  expect_error(roc.test(r.s100b, curve), second, fixed = TRUE)
  expect_error(power.roc.test(r.s100b, curve), second, fixed = TRUE)
  refused <- function(what) sprintf("'%s' not available for ROC curves without observations.", what)
  for (x in list(curve, auc(curve))) {
    expect_error(var(x), refused("var"), fixed = TRUE)
    expect_error(cov(x, r.s100b), refused("cov"), fixed = TRUE)
    expect_error(roc.test(x, r.s100b), refused("roc.test"), fixed = TRUE)
    expect_error(are.paired(x, r.s100b), refused("are.paired"), fixed = TRUE)
    expect_error(confint(x), refused("confint"), fixed = TRUE)
  }
  expect_error(confint(curve, "se"), refused("confint"), fixed = TRUE)
  expect_error(smooth(curve), refused("smooth"), fixed = TRUE)
  expect_error(power.roc.test(curve), refused("power.roc.test"), fixed = TRUE)
  # its AUC is an expected AUC
  expect_s3_class(power.roc.test(auc = as.numeric(curve$auc), ncases = 30, ncontrols = 30), "power.htest")
})

test_that("density curves can be averaged, but not by threshold", {
  curves <- list(density_roc(dens.controls, dens.cases), density_roc(dens.controls, dnorm(dens.x, 1)))
  averaged <- average_roc(curves)
  expect_s3_class(averaged, "average.roc")
  expect_equal(as.numeric(averaged$auc), mean(vapply(curves, function(curve) as.numeric(curve$auc), numeric(1))))
  expect_error(average_roc(curves, method = "threshold"), "'rocs' must be a list of 'roc' objects")
})
