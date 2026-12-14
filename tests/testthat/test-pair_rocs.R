library(pROC)
data(aSAH)

# Curves on aSAH that lost different observations
s100b.na <- replace(aSAH$s100b, c(1, 5), NA)
ndka.na <- replace(aSAH$ndka, c(2, 5, 9), NA)
r.s100b.na <- roc(aSAH$outcome, s100b.na, quiet = TRUE)
r.ndka.na <- roc(aSAH$outcome, ndka.na, quiet = TRUE)

test_that("pair_rocs keeps every observation with na.pass", {
  pair <- pair_rocs(r.s100b.na, r.ndka.na, r.wfns)
  expect_identical(pair$rocs, list(r.s100b.na, r.ndka.na, r.wfns))
  # one row per patient in at least one curve
  expect_identical(nrow(pair$controls) + nrow(pair$cases), nrow(aSAH))
  # the positions give the predictor of each patient in each curve
  is.case <- aSAH$outcome == "Poor"
  for (class in list(list(rows = !is.case, field = "controls"), list(rows = is.case, field = "cases"))) {
    positions <- pair[[class$field]]
    data <- aSAH[class$rows, ]
    expect_identical(pair$rocs[[1]][[class$field]][positions[, 1]], s100b.na[class$rows])
    expect_identical(pair$rocs[[2]][[class$field]][positions[, 2]], ndka.na[class$rows])
    expect_identical(pair$rocs[[3]][[class$field]][positions[, 3]], data$wfns)
  }
})

test_that("pair_rocs of curves with the same observations", {
  pair <- pair_rocs(r.s100b, r.ndka)
  expect_identical(pair$rocs, list(r.s100b, r.ndka))
  expect_identical(pair$controls, cbind(seq_along(r.s100b$controls), seq_along(r.s100b$controls)))
  expect_identical(pair$cases, cbind(seq_along(r.s100b$cases), seq_along(r.s100b$cases)))
})

test_that("pair_rocs with na.omit gives the curves of are.paired", {
  pair <- pair_rocs(r.s100b.na, r.ndka.na, na.action = na.omit)
  paired <- are.paired(r.s100b.na, r.ndka.na, return.paired.rocs = TRUE)
  expect_identical(pair$rocs, list(attr(paired, "roc1"), attr(paired, "roc2")))
  expect_identical(pair$controls, cbind(seq_along(pair$rocs[[1]]$controls), seq_along(pair$rocs[[1]]$controls)))
  expect_identical(pair$cases, cbind(seq_along(pair$rocs[[1]]$cases), seq_along(pair$rocs[[1]]$cases)))
  # also given by name
  expect_identical(pair_rocs(r.s100b.na, r.ndka.na, na.action = "na.omit"), pair)
})

test_that("the curves built again by pair_rocs can be paired again", {
  # only the first curve loses observations: both are built again
  pair <- pair_rocs(r.s100b, r.ndka.na, na.action = na.omit)
  expect_true(are.paired(pair$rocs[[1]], pair$rocs[[2]]))
  expect_identical(pair_rocs(pair$rocs[[1]], pair$rocs[[2]])$rocs, pair$rocs)
})

test_that("pair_rocs names the curves as given", {
  pair <- pair_rocs(a = r.s100b.na, b = r.ndka.na)
  expect_named(pair$rocs, c("a", "b"))
  expect_identical(colnames(pair$cases), c("a", "b"))
  expect_identical(colnames(pair$controls), c("a", "b"))
})

test_that("pair_rocs pairs smoothed curves and areas", {
  pair <- pair_rocs(smooth(r.s100b.na), auc(r.ndka.na, partial.auc = c(1, 0.8)), na.action = na.omit)
  expect_s3_class(pair$rocs[[1]], "smooth.roc")
  expect_identical(attr(pair$rocs[[2]]$auc, "partial.auc"), c(1, 0.8))
  expect_length(pair$rocs[[2]]$cases, nrow(pair$cases))
})

test_that("pair_rocs pairs curves built from controls and cases", {
  r1 <- roc(controls = c(1, 2, NA, 4), cases = c(3, 5, 6), quiet = TRUE)
  r2 <- roc(controls = c(2, 1, 3, 2), cases = c(NA, 4, 5), quiet = TRUE)
  pair <- pair_rocs(r1, r2)
  expect_identical(pair$controls, cbind(c(1L, 2L, NA, 3L), 1:4))
  expect_identical(pair$cases, cbind(1:3, c(NA, 1L, 2L)))
})

test_that("pair_rocs refuses what it cannot pair", {
  skip_on_cran()
  expect_error(pair_rocs(r.s100b), "at least two ROC curves", fixed = TRUE)
  expect_error(pair_rocs(r.s100b, a = 1), "'a' must be an object of class", fixed = TRUE)
  expect_error(pair_rocs(r.s100b, roc(aSAH$outcome[-1], aSAH$ndka[-1], quiet = TRUE)), "curve 1 and curve 2 do not hold the same observations", fixed = TRUE)
  expect_error(pair_rocs(r.s100b, roc(aSAH$outcome, aSAH$ndka, weights = rep(1:2, length.out = 113), quiet = TRUE)), "different observation weights", fixed = TRUE)
  x <- seq(-3, 3, length.out = 10)
  expect_error(pair_rocs(r.s100b, roc(density.controls = dnorm(x), density.cases = dnorm(x, 1))), "curve 2 has no observations", fixed = TRUE)
  expect_error(pair_rocs(r.s100b.na, r.ndka.na, na.action = na.fail), "missing values")
  expect_no_error(pair_rocs(r.s100b, r.ndka, na.action = na.fail))
})
