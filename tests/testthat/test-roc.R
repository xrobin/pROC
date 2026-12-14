library(pROC)
data(aSAH)

level.values <- list(
  forward = c("Good", "Poor"),
  reversed = c("Poor", "Good")
)

smooth.methods <- c("binormal", "density", "fitdistr", "logcondens", "logcondens.smooth")

for (marker in c("ndka", "wfns", "s100b")) {
  for (levels.direction in names(level.values)) {
    for (percent in c(FALSE, TRUE)) {
      for (direction in c("auto", "<", ">")) {
        context(sprintf("'roc' function works with percent = %s, marker = %s, levels.direction = %s, direction = %s", percent, marker, levels.direction, direction))
        expected.direction <- ifelse(direction == "auto", ifelse(levels.direction == "forward", "<", ">"), direction)
        r <- roc(aSAH$outcome, aSAH[[marker]], levels = level.values[[levels.direction]], direction = direction, percent = percent, quiet = TRUE)

        test_that("roc.formula produces the same results as roc.default", {
          rf <- roc(as.formula(sprintf("outcome ~ %s", marker)), data = aSAH, levels = level.values[[levels.direction]], direction = direction, percent = percent, quiet = TRUE)
          expect_is(rf, "roc")
          expect_equal(as.numeric(rf$auc), as.numeric(r$auc))
          for (item in c("percent", "sensitivities", "specificities", "thresholds", "direction", "cases", "controls")) {
            expect_identical(rf[[item]], r[[item]], label = sprintf("roc(outcome ~ %s, %s, %s, %s)[[\"%s\"]]", marker, levels.direction, percent, direction, item))
          }
          for (item in c("original.predictor", "original.response", "predictor", "response", "levels")) {
            expect_identical(unname(rf[[item]]), unname(r[[item]]), label = sprintf("roc(outcome ~ %s, %s, %s, %s)[[\"%s\"]]", marker, levels.direction, percent, direction, item))
          }
        })

        test_that("roc.default works with control/cases as well", {
          rcs <- roc(controls = r$controls, cases = r$cases, levels = level.values[[levels.direction]], direction = direction, percent = percent, quiet = TRUE)
          expect_is(rcs, "roc")
          expect_equal(as.numeric(rcs$auc), as.numeric(r$auc))
          for (item in c("percent", "sensitivities", "specificities", "thresholds", "direction", "cases", "controls")) {
            expect_identical(rcs[[item]], r[[item]])
          }
        })

        test_that("roc.default produces the expected results", {
          expect_is(r, "roc")
          expect_identical(r$percent, percent)
          expect_identical(r$direction, expected.direction)
          expect_identical(r$levels, level.values[[levels.direction]])

          expect_equal(r$thresholds, expected.roc[[marker]][[levels.direction]][[expected.direction]][["thresholds"]])
          expect_equal(r$sensitivities, expected.roc[[marker]][[levels.direction]][[expected.direction]][["sensitivities"]] * ifelse(percent, 100, 1))
          expect_equal(r$specificities, expected.roc[[marker]][[levels.direction]][[expected.direction]][["specificities"]] * ifelse(percent, 100, 1))
        })

        if (marker == "wfns") {
          available.smooth.methods <- "binormal"
        } else {
          available.smooth.methods <- smooth.methods
        }
        for (smooth.method in available.smooth.methods) {
          context(sprintf("smooth(roc(...)) works with percent = %s, marker = %s, levels.direction = %s, direction = %s and smooth.method = %s", percent, marker, levels.direction, direction, smooth.method))
          test_that("smoothing a ROC curve produces expected results", {
            skip_slow()
            skip_if(getRversion() < "4.4.0")
            if (smooth.method == "logcondens" || smooth.method == "logcondens.smooth") {
              testthat::skip_if_not_installed("logcondens")
            }
            if (smooth.method == "fitdistr") {
              testthat::skip_if_not_installed("MASS")
            }
            s <- smooth(r, method = smooth.method, 10)
            expect_is(s, "smooth.roc")
            expect_identical(s$percent, percent)
            expect_identical(s$direction, expected.direction)
            expect_equal(s$sensitivities, expected.roc[[marker]][[levels.direction]][[expected.direction]][["smooth"]][[smooth.method]][["sensitivities"]] * ifelse(percent, 100, 1))
            expect_equal(s$specificities, expected.roc[[marker]][[levels.direction]][[expected.direction]][["smooth"]][[smooth.method]][["specificities"]] * ifelse(percent, 100, 1))
          })
          test_that("building curve with smooth=TRUE produces expected results", {
            skip_slow()
            skip_if(getRversion() < "4.4.0")
            context(sprintf("roc(..., smooth=TRUE) works with percent = %s, marker = %s, levels.direction = %s, direction = %s and smooth.method = %s", percent, marker, levels.direction, direction, smooth.method))
            if (smooth.method == "logcondens" || smooth.method == "logcondens.smooth") {
              testthat::skip_if_not_installed("logcondens")
            }
            if (smooth.method == "fitdistr") {
              testthat::skip_if_not_installed("MASS")
            }
            s2 <- roc(aSAH$outcome, aSAH[[marker]],
              levels = level.values[[levels.direction]], direction = direction, percent = percent, quiet = TRUE,
              smooth = TRUE, smooth.n = 10, smooth.method = smooth.method
            )
            expect_is(s2, "smooth.roc")
            expect_identical(s2$percent, percent)
            expect_identical(s2$direction, expected.direction)
            expect_equal(s2$sensitivities, expected.roc[[marker]][[levels.direction]][[expected.direction]][["smooth"]][[smooth.method]][["sensitivities"]] * ifelse(percent, 100, 1))
            expect_equal(s2$specificities, expected.roc[[marker]][[levels.direction]][[expected.direction]][["smooth"]][[smooth.method]][["specificities"]] * ifelse(percent, 100, 1))
          })
        }
      }
    }
  }
}

# dump("expected.roc", file="helper-roc-expected.R")

test_that("roc.default handles NAs", {
  # Generate missing values
  aSAH.missing <- aSAH
  aSAH.missing$ndka[1:20] <- NA
  aSAH.missing$wfns[1:20] <- NA

  # na.rm=FALSE works
  # With NDKA
  expect_true(is.na(roc(aSAH.missing$outcome, aSAH.missing$ndka, na.rm = FALSE)))
  expect_false(is.na(auc(roc(aSAH.missing$outcome, aSAH.missing$ndka, na.rm = TRUE))))
  # With WFNS
  expect_true(is.na(roc(aSAH.missing$outcome, aSAH.missing$wfns, na.rm = FALSE)))
  expect_false(is.na(auc(roc(aSAH.missing$outcome, aSAH.missing$wfns, na.rm = TRUE))))

  # Same as subset
  expect_identical(
    as.numeric(auc(roc(aSAH.missing$outcome, aSAH.missing$ndka, na.rm = TRUE))),
    as.numeric(auc(roc(aSAH[21:113, ]$outcome, aSAH.missing[21:113, ]$ndka)))
  )
  # With ordered
  expect_identical(
    as.numeric(auc(roc(aSAH.missing$outcome, aSAH.missing$wfns, na.rm = TRUE))),
    as.numeric(auc(roc(aSAH[21:113, ]$outcome, aSAH.missing[21:113, ]$wfns)))
  )

  # Also with case/controls
  expect_identical(
    as.numeric(auc(roc(controls = aSAH.missing$ndka[aSAH.missing$outcome == "Good"], cases = aSAH.missing$ndka[aSAH.missing$outcome == "Poor"]))),
    as.numeric(auc(roc(aSAH[21:113, ]$outcome, aSAH.missing[21:113, ]$ndka)))
  )
  # With ordered
  expect_identical(
    as.numeric(auc(roc(controls = aSAH.missing$wfns[aSAH.missing$outcome == "Good"], cases = aSAH.missing$wfns[aSAH.missing$outcome == "Poor"]))),
    as.numeric(auc(roc(aSAH[21:113, ]$outcome, aSAH.missing[21:113, ]$wfns)))
  )
})

test_that("roc.formula takes its response as model.response() gives it, without the row names", {
  d <- aSAH
  d$y <- as.integer(d$outcome)
  expected <- roc(d$y, d$s100b, quiet = TRUE)
  # a one-column matrix, without and with a class, loses its dimensions
  d$m <- matrix(d$y, ncol = 1)
  d$z <- ts(d$m)
  expect_no_warning(rf <- roc(m ~ s100b, d, quiet = TRUE))
  expect_equal_roc_formula(rf, expected)
  expect_no_warning(rf <- roc(z ~ s100b, d, quiet = TRUE))
  expect_identical(as.numeric(rf$auc), as.numeric(expected$auc))
  expect_null(dim(rf$response))
  # the names of the response are not those of the rows
  expect_null(names(roc(outcome ~ s100b, aSAH, subset = age > 40, quiet = TRUE)$response))
})

test_that("roc.formula drops the I() of its response, as model.response() does", {
  skip_on_cran()
  skip_if(getRversion() < "4.1.2", "model.response() keeps I() before R 4.1.2")
  d <- aSAH
  d$y <- as.integer(d$outcome)
  expect_no_warning(rf <- roc(I(y) ~ s100b, d, quiet = TRUE))
  expect_equal_roc_formula(rf, roc(d$y, d$s100b, quiet = TRUE))
})

test_that("roc.formula behaves", {
  skip_on_cran()
  # By this point we've tested the main stuff, so just check a few basic elements
  roc.check.only.items <- c("sensitivities", "specificities", "thresholds", "cases", "controls")

  expect_identical(
    roc(outcome ~ wfns, data = aSAH)[roc.check.only.items],
    roc(aSAH$outcome, aSAH$wfns)[roc.check.only.items]
  )

  # formula without data
  expect_identical(
    roc(aSAH$outcome ~ aSAH$wfns)[roc.check.only.items],
    roc(aSAH$outcome, aSAH$wfns)[roc.check.only.items]
  )

  # formula with data from parent env
  outcome <- aSAH$outcome
  wfns <- aSAH$wfns
  expect_identical(
    roc(outcome ~ wfns)[roc.check.only.items],
    roc(outcome, wfns)[roc.check.only.items]
  )

  expect_identical(
    roc(outcome ~ wfns, data = aSAH, subset = (gender == "Female"))[roc.check.only.items],
    roc(aSAH$outcome[aSAH$gender == "Female"], aSAH$wfns[aSAH$gender == "Female"])[roc.check.only.items]
  )

  # Generate missing values
  aSAH.missing <- aSAH
  aSAH.missing$ndka[1:20] <- NA
  expect_warning(roc1 <- roc(outcome ~ ndka, data = aSAH.missing, na.action = na.omit), "na.omit")
  roc2 <- roc(aSAH[21:113, ]$outcome, aSAH[21:113, ]$ndka)[roc.check.only.items]
  expect_identical(
    roc1[roc.check.only.items],
    roc2[roc.check.only.items]
  )
  # na.fail should fail
  expect_error(roc(outcome ~ ndka, data = aSAH.missing, na.action = na.fail))
  # na.pass and na.fail with their namespace do not warn
  expect_no_warning(roc3 <- roc(outcome ~ ndka, data = aSAH.missing, na.action = stats::na.pass, quiet = TRUE))
  expect_identical(roc3[roc.check.only.items], roc2[roc.check.only.items])
  expect_no_warning(expect_error(roc(outcome ~ ndka, data = aSAH.missing, na.action = stats::na.fail)))
  expect_warning(roc(outcome ~ ndka, data = aSAH.missing, na.action = stats::na.omit, quiet = TRUE), "stats::na.omit", fixed = TRUE)
  # invalid formula should fail
  expect_error(roc(~ndka, data = aSAH))


  # Both na.action and subset
  expect_warning(roc1 <- roc(outcome ~ ndka, data = aSAH.missing, na.action = na.omit, subset = (gender == "Female")), "na.omit")
  roc2 <- roc(aSAH[21:113, ]$outcome[aSAH[21:113, ]$gender == "Female"], aSAH[21:113, ]$ndka[aSAH[21:113, ]$gender == "Female"])
  expect_identical(
    roc1[roc.check.only.items],
    roc2[roc.check.only.items]
  )
})

test_that("roc can't take both response/predictor and case/control", {
  skip_on_cran()
  expect_error(roc(aSAH$outcome, aSAH$ndka, controls = aSAH$ndka[aSAH$outcome == "Good"], cases = aSAH$ndka[aSAH$outcome == "Poor"]))
})

test_that("roc with multiple predictors returns expected ROC curves", {
  roclist <- roc(outcome ~ wfns + ndka + s100b, data = aSAH, quiet = TRUE)
  expect_is(roclist, "list")
  expect_type(roclist, "list")
  expect_length(roclist, 3)
  expect_identical(names(roclist), c("wfns", "ndka", "s100b"))

  expect_equal_roc_formula(roclist$wfns, r.wfns)
  expect_equal_roc_formula(roclist$ndka, r.ndka)
  expect_equal_roc_formula(roclist$s100b, r.s100b)

  attach(aSAH)
  roclist <- roc(outcome ~ wfns + ndka + s100b, quiet = TRUE)
  expect_equal_roc_formula(roclist$wfns, r.wfns)
  expect_equal_roc_formula(roclist$ndka, r.ndka)
  expect_equal_roc_formula(roclist$s100b, r.s100b)
  detach(aSAH)
})

test_that("extra arguments passed to roc with multiple predictors", {
  roclist <- roc(outcome ~ wfns + ndka + s100b,
    data = aSAH, quiet = TRUE,
    percent = TRUE, partial.auc = c(90, 99)
  )

  expect_equal_roc_formula(roclist$wfns, r.wfns.percent.partial1)
  expect_equal_roc_formula(roclist$ndka, r.ndka.percent.partial1)
  expect_equal_roc_formula(roclist$s100b, r.s100b.percent.partial1)
})

test_that("roc works with densitites", {
  range.ndka <- range(aSAH$ndka)
  bw <- bw.nrd0(aSAH$ndka)
  from <- min(aSAH$ndka) - (3 * bw)
  to <- max(aSAH$ndka) + (3 * bw)
  density.controls <- density(aSAH$ndka[aSAH$outcome == "Good"], from = from, to = to, bw = bw)
  density.cases <- density(aSAH$ndka[aSAH$outcome == "Poor"], from = from, to = to, bw = bw)
  density.roc <- roc(density.cases = density.cases$y, density.controls = density.controls$y)
  smoothed.roc <- smooth(r.ndka, method = "density")

  expect_is(density.roc, "smooth.roc")
  expect_equal(density.roc$sensitivities, smoothed.roc$sensitivities)
  expect_equal(density.roc$specificities, smoothed.roc$specificities)
  expect_equal(as.numeric(density.roc$auc), as.numeric(smoothed.roc$auc))
})

test_that("roc.density works with extra arguments", {
  skip_if(getRversion() < "4.4.0")
  range.ndka <- range(aSAH$ndka)
  bw <- bw.nrd0(aSAH$ndka)
  from <- min(aSAH$ndka) - (3 * bw)
  to <- max(aSAH$ndka) + (3 * bw)
  density.controls <- density(aSAH$ndka[aSAH$outcome == "Good"], from = from, to = to, bw = bw)
  density.cases <- density(aSAH$ndka[aSAH$outcome == "Poor"], from = from, to = to, bw = bw)

  density.roc.partial <- roc(
    density.cases = density.cases$y,
    density.controls = density.controls$y,
    partial.auc = c(1, .9), partial.auc.focus = "se",
    partial.auc.correct = TRUE
  )
  expect_equal(as.numeric(density.roc.partial$auc), 0.506196226093)

  density.roc.percent <- roc(
    density.cases = density.cases$y,
    density.controls = density.controls$y,
    percent = TRUE
  )
  expect_equal(as.numeric(density.roc.percent$auc), 60.44728041)
})

test_that("roc doesn't accept density with other arguments", {
  skip_on_cran()
  density.controls <- density(aSAH$ndka[aSAH$outcome == "Good"])
  density.cases <- density(aSAH$ndka[aSAH$outcome == "Poor"])
  expect_error(
    roc(aSAH$outcome, aSAH$ndka, density.cases = density.controls, density.controls = density.cases),
    "incompatible"
  )
  expect_error(
    roc(cases = aSAH$ndka, controls = aSAH$ndka, density.cases = density.controls, density.controls = density.cases),
    "incompatible"
  )
})

test_that("roc.data.frame works", {
  r <- roc(aSAH, outcome, s100b)
  expect_is(r, "roc")
})

test_that("roc.data.frame works with quoted names", {
  r <- roc(aSAH, "outcome", "s100b")
  expect_is(r, "roc")
})

test_that("roc_ works", {
  r <- roc_(aSAH, "outcome", "s100b")
  expect_is(r, "roc")
})

test_that("the superseded ret of roc.data.frame and roc_ returns the curve or its coordinates", {
  calls <- list(
    function(ret) roc(aSAH, outcome, s100b, ret = ret),
    function(ret) roc(aSAH, "outcome", "s100b", ret = ret),
    function(ret) roc_(aSAH, "outcome", "s100b", ret = ret)
  )
  for (call in calls) {
    r <- call("roc")
    expect_is(r, "roc")
    co <- call("coords")
    expect_equal(dim(co), c(51, 3))
    co <- call("all_coords")
    expect_equal(nrow(co), 51)
    expect_true(nrow(co) >= 22)
  }
  # NA and NaN: no curve, no coordinates
  d <- data.frame(y = c(0, 0, 0, 1, 1, 1), x = c(1, NA, 3, 4, 5, 6))
  expect_identical(roc_(d, "y", "x", ret = "coords", na.rm = FALSE, quiet = TRUE), NA)
})


test_that("roc.data.frame reject invalid columns", {
  skip_on_cran()
  outcomes <- aSAH$outcome
  suppressWarnings(expect_error(roc(aSAH, outcomes, s100b), "Column")) # Warning about NSE
  suppressWarnings(expect_error(roc(aSAH, "outcomes", "s100b"), "Column")) # Warning about NSE
  expect_error(roc_(aSAH, "outcomes", "s100b"), "Column")
  s100c <- aSAH$s100b
  suppressWarnings(expect_error(roc(aSAH, outcome, s100c), "Column")) # Warning about NSE
  suppressWarnings(expect_error(roc(aSAH, "outcome", "s100c"), "Column")) # Warning about NSE
  expect_error(roc_(aSAH, "outcome", "s100c"), "Column")
})

test_that("roc reject and warns for invalid levels", {
  skip_on_cran()
  expect_warning(expect_error(roc(aSAH$gos6, aSAH$s100b), "No case observation"), "levels")
  expect_error(roc(aSAH$gos6, aSAH$s100b, levels = levels(aSAH$gos6)), "levels")
  expect_warning(roc(factor(aSAH$gos6), aSAH$s100b, quiet = TRUE), "levels")

  expect_warning(expect_error(roc(aSAH, gos6, s100b), "No case observation"), "levels")
  expect_error(roc(aSAH, gos6, s100b, levels = levels(aSAH$gos6)), "levels")
  dat <- aSAH
  dat$gos6 <- factor(aSAH$gos6)
  expect_warning(roc(dat, gos6, s100b, quiet = TRUE), "levels")
})

test_that("roc reject and warns for invalid predictors", {
  skip_on_cran()
  expect_error(roc(aSAH$outcome, as.character(aSAH$wfns)), "Predictor")
  expect_warning(roc(aSAH$outcome, as.matrix(aSAH$ndka)), class = "deprecatedWarning")
  expect_warning(roc(as.matrix(aSAH$outcome), aSAH$ndka), class = "deprecatedWarning")

  expect_error(roc(aSAH$outcome[1:100], aSAH$ndka), "length")
  expect_error(roc(aSAH$outcome[1:100], aSAH$ndka[1:50]), "length")
})

test_that("roc reject requires cases & controls", {
  skip_on_cran()
  expect_error(roc(aSAH$outcome[aSAH$outcome == "Good"], aSAH$ndka[aSAH$outcome == "Good"]), "case")
  expect_error(roc(aSAH$outcome[aSAH$outcome == "Poor"], aSAH$ndka[aSAH$outcome == "Poor"]), "control")

  expect_error(roc(aSAH[aSAH$outcome == "Good", ], outcome, ndka), "case")
  expect_error(roc(aSAH[aSAH$outcome == "Poor", ], outcome, ndka), "control")
})


test_that("roc works with ordered predictor", {
  wfns2 <- ordered(as.numeric(aSAH$wfns) + 2)
  r <- roc(aSAH$outcome, wfns2)
  expect_equal(
    r$thresholds,
    ordered(c("3", "4", "5", "6", "7", "Inf"), levels = c("3", "4", "5", "6", "7", "Inf"))
  )

  levels(wfns2) <- letters[1:5]
  r <- roc(aSAH$outcome, wfns2)
  expect_equal(
    r$thresholds,
    ordered(c("a", "b", "c", "d", "e", "Inf"), levels = c("a", "b", "c", "d", "e", "Inf"))
  )
})


test_that("roc works with spaces in formula", {
  test_dat <- aSAH[c("outcome", "wfns", "age", "ndka")]
  colnames(test_dat)[3] <- "A ge"

  # All data
  r <- roc(outcome ~ ., data = test_dat, quiet = TRUE)
  expect_equal(length(r), 3)
  expect_equal(names(r), c("wfns", "A ge", "ndka"))
  expect_equal(r$`A ge`$predictor, aSAH$age)

  # One column
  r <- roc(outcome ~ `A ge`, data = test_dat, quiet = TRUE)
  expect_equal(r$predictor, aSAH$age)

  # Two columns
  r <- roc(outcome ~ `A ge` + ndka, data = test_dat, quiet = TRUE)
  expect_equal(names(r), c("A ge", "ndka"))
  expect_equal(r$`A ge`$predictor, aSAH$age)

  # Two columns, different order
  r <- roc(outcome ~ ndka + `A ge`, data = test_dat, quiet = TRUE)
  expect_equal(names(r), c("ndka", "A ge"))
  expect_equal(r$`A ge`$predictor, aSAH$age)
})


test_that("roc works with `with` and formula", {
  skip_on_cran()
  # This is the correct way to do things... with on the formula
  formW <- with(aSAH, as.formula("outcome ~ wfns"))
  roc(formW)

  # This must fail gracefully
  form <- as.formula("outcome ~ wfns")
  expect_error(roc(form), "outcome")

  # Now this can work with #111
  with(aSAH, roc(form))

  # Wrapping functions can mess things up...
  wrap_roc <- function(formula) {
    roc(formula)
  }
  with(aSAH, wrap_roc(form))

  wrap_roc2 <- function(formula) {
    with(aSAH, roc(formula))
  }
  wrap_roc2(form)
})


# The code below can be used to refresh the "expected.roc" data, just in case...
# expected.roc <- list()
# for (marker in c("ndka", "wfns", "s100b")) {
# 	expected.roc[[marker]] <- list()
# 	for (levels.direction in names(level.values)) {
# 		expected.roc[[marker]][[levels.direction]] <- list()
# 		for (direction in c("<", ">")) {
# 			r <- roc(aSAH$outcome, aSAH[[marker]], levels = level.values[[levels.direction]], direction = direction, percent = FALSE, quiet = TRUE)
# 			if (!isTRUE(percent) && direction != "auto") {
# 				expected.roc[[marker]][[levels.direction]][[direction]] <- r[c("sensitivities", "specificities", "thresholds")]
# 				expected.roc[[marker]][[levels.direction]][[direction]][["auc"]] <- as.numeric(r$auc)
# 			}
# 			for (smooth.method in available.smooth.methods) {
# 				s <- smooth(r, method=smooth.method, 10)
# 				expected.roc[[marker]][[levels.direction]][[expected.direction]][["smooth"]][[smooth.method]][["sensitivities"]] <- s$sensitivities
# 				expected.roc[[marker]][[levels.direction]][[expected.direction]][["smooth"]][[smooth.method]][["specificities"]] <- s$specificities
# 			}
# 		}
# 	}
# }
# save("expected.roc", system.file("extdata", "test-roc-expected.R", package="pROC"), file = "dump_roc_expected.R")

test_that("formula and data.frame interfaces return NA and NaN like roc.default", {
  d <- data.frame(y = c(0, 0, 0, 1, 1, 1), x = c(1, NA, 3, 4, 5, 6))
  expect_identical(roc(d$y, d$x, na.rm = FALSE, quiet = TRUE), NA)
  expect_identical(roc(y ~ x, d, na.rm = FALSE, quiet = TRUE), NA)
  expect_identical(roc(d, y, x, na.rm = FALSE, quiet = TRUE), NA)
  expect_identical(roc_(d, "y", "x", na.rm = FALSE, quiet = TRUE), NA)
  d$z <- d$x + 1
  expect_identical(roc(y ~ x + z, d, na.rm = FALSE, quiet = TRUE), list(x = NA, z = NA))
  d2 <- data.frame(y = c(0, 0, 1, 1), x = c(1, 2, 3, Inf))
  expect_warning(r <- roc(y ~ x, d2, quiet = TRUE), "Infinite")
  expect_identical(r, NaN)
})

test_that("roc with densities resolves direction = 'auto' even if auc = FALSE", {
  x <- seq(-5, 10, length.out = 200)
  dc <- dnorm(x, 0, 1)
  dk <- dnorm(x, 2, 1)
  expect_identical(roc(density.controls = dc, density.cases = dk)$direction, "<")
  expect_identical(roc(density.controls = dc, density.cases = dk, auc = FALSE)$direction, "<")
  a <- roc(density.controls = dk, density.cases = dc, auc = TRUE)
  b <- roc(density.controls = dk, density.cases = dc, auc = FALSE)
  expect_identical(a$direction, ">")
  expect_identical(b$direction, ">")
  expect_null(b$auc)
  expect_equal(b$sensitivities, a$sensitivities)
  expect_equal(b$specificities, a$specificities)
  expect_equal(as.numeric(auc(b)), as.numeric(a$auc))
})

test_that("roc with densities evaluates panel.first on its own plot", {
  x <- seq(-5, 10, length.out = 200)
  dc <- dnorm(x, 0, 1)
  dk <- dnorm(x, 2, 1)
  pdf(NULL)
  on.exit(dev.off())
  for (d in list(list(dc, dk), list(dk, dc))) {
    plot.new()
    plot.window(c(0, 10), c(0, 10)) # another plot before the ROC curve
    usr <- list()
    roc(
      density.controls = d[[1]], density.cases = d[[2]], plot = TRUE,
      panel.first = usr[[length(usr) + 1]] <- par("usr")
    )
    expect_length(usr, 1)
    expect_gt(usr[[1]][1], usr[[1]][2]) # the reversed specificity axis of the ROC plot
  }
})

test_that("formulas without response or with unsupported terms give a clear error", {
  skip_on_cran()
  d <- data.frame(y = c(0, 0, 0, 1, 1, 1), x = c(1, 3, 2, 4, 2.5, 6), z = c(2, 1, 3, 5, 4, 6))
  expect_error(roc(~x, d), "a response is required")
  expect_error(auc(~x, d), "a response is required")
  expect_error(roc.test(~ x + z, d), "a response is required")
  expect_error(roc(y ~ . - z, d), "only formulas of type response~predictor")
  expect_error(roc(y ~ x:z, d), "only formulas of type response~predictor")
  expect_named(roc(y ~ ., d, quiet = TRUE), c("x", "z"))
})

test_that("na.action attribute is kept when responses outside levels are removed", {
  r <- roc(c(0, 0, 1, 1, 2, NA, 0, 1), c(1, 2, 3, 4, 5, 6, 7, NA), levels = c(0, 1), quiet = TRUE)
  expected <- structure(c(6L, 8L), class = "omit")
  expect_identical(attr(r$response, "na.action"), expected)
  expect_identical(attr(r$predictor, "na.action"), expected)
  r <- roc(factor(c("a", "a", "b", "b", "c", NA, "a", "b")), c(1, 2, 3, 4, 5, 6, 7, NA), levels = c("a", "b"), quiet = TRUE)
  expect_identical(attr(r$response, "na.action"), expected)
  # No NA: no attribute
  r <- roc(c(0, 0, 1, 1, 2), c(1, 2, 3, 4, 5), levels = c(0, 1), quiet = TRUE)
  expect_null(attr(r$response, "na.action"))
})

test_that("density with cases/controls error names the right arguments", {
  skip_on_cran()
  x <- seq(0, 1, length.out = 10)
  expect_error(
    roc(controls = 1:2, cases = 3:4, density.controls = x, density.cases = rev(x)),
    "'density.*' arguments incompatible with 'cases/controls'.",
    fixed = TRUE
  )
})

test_that("roc_ works when called from a function through Map", {
  skip_on_cran()
  d <- data.frame(y = c(0, 0, 0, 1, 1, 1), x = c(1, 3, 2, 4, 2.5, 6), z = c(2, 1, 3, 5, 4, 6))
  f <- function(pred) {
    a <- 1
    roc_(d, "y", pred, quiet = TRUE)
  }
  rocs <- Map(f, c("x", "z"))
  expect_s3_class(rocs$x, "roc")
  expect_s3_class(rocs$z, "roc")
  expect_error(roc_(d, "y", "w"), "Column 'w' not present in data d", fixed = TRUE)
  expect_warning(expect_error(roc(d, y, w), "Column 'w' not present in data d", fixed = TRUE), "non-standard evaluation")
})

test_that("roc with densities, direction = 'auto' and a corrected partial AUC below the diagonal", {
  x <- seq(-4, 6, length.out = 256)
  expect_warning(r <- roc(density.controls = dnorm(x, 2), density.cases = dnorm(x, 0), partial.auc = c(1, .8), partial.auc.correct = TRUE), NA)
  expect_equal(r$direction, ">")
  r.gt <- roc(density.controls = dnorm(x, 2), density.cases = dnorm(x, 0), partial.auc = c(1, .8), partial.auc.correct = TRUE, direction = ">")
  expect_equal(as.numeric(r$auc), as.numeric(r.gt$auc))
})

test_that("formula methods with subset can plot and smooth", {
  set.seed(42)
  pdf(NULL)
  on.exit(dev.off())
  r.female <- roc(outcome ~ s100b, aSAH, subset = gender == "Female", quiet = TRUE)
  r <- roc(outcome ~ s100b, aSAH, subset = gender == "Female", plot = TRUE, quiet = TRUE)
  expect_equal(as.numeric(r$auc), as.numeric(r.female$auc))
  s <- roc(outcome ~ s100b, aSAH, subset = gender == "Female", smooth = TRUE, quiet = TRUE)
  expect_equal(s$sensitivities, smooth(r.female)$sensitivities)
  rl <- roc(outcome ~ s100b + ndka, aSAH, subset = gender == "Female", plot = TRUE, quiet = TRUE)
  expect_equal(as.numeric(rl$s100b$auc), as.numeric(r.female$auc))
  expect_equal(
    as.numeric(auc(outcome ~ s100b, aSAH, subset = gender == "Female", smooth = TRUE, quiet = TRUE)),
    as.numeric(auc(smooth(r.female)))
  )
  expect_equal(
    as.numeric(ci(outcome ~ s100b, aSAH, subset = gender == "Female", plot = TRUE, quiet = TRUE)),
    as.numeric(ci(r.female))
  )
  expect_equal(
    as.numeric(ci.auc(outcome ~ s100b, aSAH, subset = gender == "Female", plot = TRUE, quiet = TRUE)),
    as.numeric(ci.auc(r.female))
  )
  expect_s3_class(ci.se(outcome ~ s100b, aSAH, subset = gender == "Female", plot = TRUE, boot.n = 2, quiet = TRUE), "ci.se")
  expect_s3_class(ci.sp(outcome ~ s100b, aSAH, subset = gender == "Female", plot = TRUE, boot.n = 2, quiet = TRUE), "ci.sp")
  expect_s3_class(ci.thresholds(outcome ~ s100b, aSAH, subset = gender == "Female", plot = TRUE, boot.n = 2, quiet = TRUE), "ci.thresholds")
})

test_that("a data.frame response gives a clear error", {
  skip_on_cran()
  set.seed(42)
  expect_error(auc(aSAH["outcome"], aSAH$s100b, quiet = TRUE), "'response' must be a vector or factor")
  expect_error(ci(aSAH["outcome"], aSAH$s100b, quiet = TRUE), "'response' must be a vector or factor")
  expect_error(roc(list(aSAH$outcome), aSAH$s100b, quiet = TRUE), "'response' must be a vector or factor")
})

test_that("duplicated levels give a clear error", {
  skip_on_cran()
  expect_error(roc(aSAH$outcome, aSAH$s100b, levels = c("Good", "Good"), quiet = TRUE), "'levels' must contain two different values")
  y <- as.numeric(aSAH$outcome == "Poor")
  expect_error(roc(y, aSAH$s100b, levels = c(0, 0), quiet = TRUE), "'levels' must contain two different values")
  expect_error(roc(y, aSAH$s100b, levels = c(1, "1"), quiet = TRUE), "'levels' must contain two different values")
})

test_that("roc.test and multiclass.roc formula methods with subset can plot and smooth", {
  skip_on_cran()
  pdf(NULL)
  on.exit(dev.off())
  # gos6 has no observation for level 2
  data <- transform(aSAH, gos6 = droplevels(gos6))
  female <- data[data$gender == "Female", ]
  male <- data[data$gender == "Male", ]
  set.seed(42)
  t <- roc.test(outcome ~ s100b + ndka, data, subset = gender == "Female", smooth = TRUE, method = "bootstrap", boot.n = 10, quiet = TRUE)
  set.seed(42)
  t.female <- roc.test(outcome ~ s100b + ndka, female, smooth = TRUE, method = "bootstrap", boot.n = 10, quiet = TRUE)
  expect_equal(t$p.value, t.female$p.value)
  expect_equal(t$estimate, t.female$estimate)
  t <- roc.test(outcome ~ s100b + ndka, data, subset = gender == "Female", plot = TRUE, quiet = TRUE)
  expect_equal(t$p.value, roc.test(outcome ~ s100b + ndka, female, quiet = TRUE)$p.value)
  expect_equal(
    as.numeric(multiclass.roc(gos6 ~ s100b, data, subset = gender == "Male", plot = TRUE, quiet = TRUE)$auc),
    as.numeric(multiclass.roc(gos6 ~ s100b, male, quiet = TRUE)$auc)
  )
  # sub (subtitle) is a plot argument, not a partial match of subset
  t <- roc.test(outcome ~ s100b + ndka, data, plot = TRUE, sub = "All patients", quiet = TRUE)
  expect_equal(t$p.value, roc.test(outcome ~ s100b + ndka, data, quiet = TRUE)$p.value)
  expect_equal(
    as.numeric(multiclass.roc(gos6 ~ s100b, data, plot = TRUE, sub = "All patients", quiet = TRUE)$auc),
    as.numeric(multiclass.roc(gos6 ~ s100b, data, quiet = TRUE)$auc)
  )
})

test_that("roc stops on an invalid 'percent'", {
  skip_on_cran()
  for (percent in list(NA, "yes", c(TRUE, FALSE), NULL)) {
    expect_error(roc(aSAH$outcome, aSAH$s100b, percent = percent, quiet = TRUE), "'percent' must be TRUE or FALSE", fixed = TRUE)
  }
  expect_error(roc(controls = 1:3, cases = 2:5, percent = NA, quiet = TRUE), "'percent' must be TRUE or FALSE", fixed = TRUE)
})

test_that("coords of a curve built from densities has the rates that need no counts", {
  controls <- density(aSAH$s100b[aSAH$outcome == "Good"], from = 0, to = 2.1, n = 200)$y
  cases <- density(aSAH$s100b[aSAH$outcome == "Poor"], from = 0, to = 2.1, n = 200)$y
  for (percent in c(FALSE, TRUE)) {
    scale <- if (percent) 100 else 1
    r <- density_roc(controls, cases, percent = percent)
    co <- coords(r, c(0.5, 0.9) * scale, input = "specificity", ret = c("se", "sp", "fpr", "fnr", "1-specificity", "1-sensitivity", "lr_pos", "lr_neg"))
    expect_equal(co$fpr, scale - co$specificity)
    expect_equal(co$fnr, scale - co$sensitivity)
    expect_equal(co[["1-specificity"]], co$fpr)
    expect_equal(co[["1-sensitivity"]], co$fnr)
    expect_equal(co$lr_pos, co$sensitivity / co$fpr)
    expect_equal(co$lr_neg, co$fnr / co$specificity)
    expect_equal(coords(r, 0.1 * scale, input = "fpr", ret = "specificity")$specificity, 0.9 * scale)
    expect_equal(coords(r, 0.3 * scale, input = "fnr", ret = "sensitivity")$sensitivity, 0.7 * scale)
  }
})

test_that("a formula in a variable is not replaced by another one of its name within with()", {
  assign("pROC.test.formula", outcome ~ s100b, envir = globalenv())
  on.exit(rm("pROC.test.formula", envir = globalenv()))
  f <- function(data) {
    pROC.test.formula <- outcome ~ ndka
    with(data, roc(pROC.test.formula, quiet = TRUE))
  }
  expect_equal(as.numeric(f(aSAH)$auc), as.numeric(r.ndka$auc))
  expect_equal(as.numeric(with(aSAH, auc(outcome ~ wfns, quiet = TRUE))), as.numeric(r.wfns$auc))
})

test_that("curves and their AUC have the basic classes", {
  expect_s3_class(r.s100b, c("roc", "basic.roc"), exact = TRUE)
  expect_s3_class(smooth(r.s100b), c("smooth.roc", "basic.roc"), exact = TRUE)
  expect_s3_class(auc(r.s100b), c("auc", "basic.auc", "numeric"), exact = TRUE)
  expect_s3_class(r.s100b$auc, c("auc", "basic.auc", "numeric"), exact = TRUE)
  expect_s3_class(auc(smooth(r.s100b)), c("auc", "basic.auc", "numeric"), exact = TRUE)
  expect_s3_class(auc(r.s100b, partial.auc = c(1, 0.9)), c("auc", "basic.auc", "numeric"), exact = TRUE)
})

test_that("cov and roc.test stop on a second curve that is not a ROC curve", {
  skip_on_cran()
  not.a.curve <- structure(list(sensitivities = c(1, 0), specificities = c(0, 1)), class = "foo")
  expect_error(cov(r.s100b, not.a.curve), "'roc2' must be an object of class 'roc' or 'smooth.roc'.", fixed = TRUE)
  expect_error(roc.test(r.s100b, not.a.curve), "'roc2' must be an object of class 'roc' or 'smooth.roc'.", fixed = TRUE)
})
