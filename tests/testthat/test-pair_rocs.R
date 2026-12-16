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
  fields <- c("cases", "controls", "thresholds", "sensitivities", "specificities", "response", "original.response")
  for (i in 1:2) {
    expect_identical(pair$rocs[[i]][fields], attr(paired, paste0("roc", i))[fields])
    expect_identical(as.numeric(pair$rocs[[i]]$auc), as.numeric(attr(paired, paste0("roc", i))$auc))
  }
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

test_that("pair_rocs builds plain curves again", {
  r <- roc(aSAH$outcome, s100b.na, partial.auc = c(1, 0.8), ci = TRUE, quiet = TRUE)
  pair <- pair_rocs(r, r.ndka.na, na.action = na.omit)
  ok <- !is.na(s100b.na) & !is.na(ndka.na)
  # the full AUC of roc(), no CI
  expect_equal(as.numeric(pair$rocs[[1]]$auc), as.numeric(auc(roc(aSAH$outcome[ok], s100b.na[ok], quiet = TRUE))))
  expect_identical(attr(pair$rocs[[1]]$auc, "partial.auc"), FALSE)
  expect_null(pair$rocs[[1]]$ci)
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
  expect_error(pair_rocs(r.s100b, a = 1), "'a' must be a ROC curve (class 'roc')", fixed = TRUE)
  expect_error(pair_rocs(smooth(r.s100b), r.ndka), "curve 1 must be a ROC curve (class 'roc')", fixed = TRUE)
  expect_error(pair_rocs(r.s100b, auc(r.ndka)), "curve 2 must be a ROC curve (class 'roc')", fixed = TRUE)
  expect_error(pair_rocs(r.s100b, roc(aSAH$outcome[-1], aSAH$ndka[-1], quiet = TRUE)), "curve 1 and curve 2 do not hold the same observations", fixed = TRUE)
  expect_error(pair_rocs(r.s100b, roc(aSAH$outcome, aSAH$ndka, weights = rep(1:2, length.out = 113), quiet = TRUE)), "different observation weights", fixed = TRUE)
  x <- seq(-3, 3, length.out = 10)
  expect_error(pair_rocs(r.s100b, roc(density.controls = dnorm(x), density.cases = dnorm(x, 1))), "curve 2 must be a ROC curve (class 'roc')", fixed = TRUE)
  expect_error(pair_rocs(r.s100b.na, r.ndka.na, na.action = na.fail), "missing values")
  expect_no_error(pair_rocs(r.s100b, r.ndka, na.action = na.fail))
})

test_that("paired.na.action = na.omit gives the results of the patients in both curves", {
  ok <- !is.na(s100b.na) & !is.na(ndka.na)
  q1 <- roc(aSAH$outcome[ok], s100b.na[ok], quiet = TRUE)
  q2 <- roc(aSAH$outcome[ok], ndka.na[ok], quiet = TRUE)
  tested <- c("statistic", "p.value", "estimate", "conf.int")
  expect_equal(
    unclass(roc.test(r.s100b.na, r.ndka.na, paired.na.action = na.omit))[tested],
    unclass(roc.test(q1, q2))[tested],
    ignore_attr = TRUE
  )
  expect_equal(cov(r.s100b.na, r.ndka.na, paired.na.action = na.omit), cov(q1, q2))
})

test_that("paired.na.action in every paired function", {
  skip_on_cran()
  ok <- !is.na(s100b.na) & !is.na(ndka.na)
  q1 <- roc(aSAH$outcome[ok], s100b.na[ok], quiet = TRUE)
  q2 <- roc(aSAH$outcome[ok], ndka.na[ok], quiet = TRUE)
  q3 <- roc(aSAH$outcome[ok], aSAH$wfns[ok], quiet = TRUE)
  tested <- c("statistic", "p.value", "estimate", "conf.int")
  same <- function(a, b) expect_equal(unclass(a)[tested], unclass(b)[tested], ignore_attr = TRUE)
  set.seed(42) # for the exact values
  a <- roc.test(r.s100b.na, r.ndka.na, method = "bootstrap", boot.n = 10, paired.na.action = "na.omit")
  set.seed(42)
  same(a, roc.test(q1, q2, method = "bootstrap", boot.n = 10))
  # smoothed curves, with the ML fit
  same(
    roc.test(smooth(r.s100b.na), smooth(r.ndka.na), method = "ml", paired.na.action = na.omit),
    roc.test(smooth(q1), smooth(q2), method = "ml")
  )
  expect_equal(
    cov(smooth(r.s100b.na), smooth(r.ndka.na), method = "ml", paired.na.action = na.omit),
    cov(smooth(q1), smooth(q2), method = "ml")
  )
  numbers <- function(res) unlist(res[c("ncases", "ncontrols", "power")])
  expect_equal(numbers(power.roc.test(r.s100b.na, r.ndka.na, paired.na.action = na.omit)), numbers(power.roc.test(q1, q2)))
  # lists and PR areas
  expect_equal(
    roc.test(list(r.s100b.na, r.ndka.na, r.wfns), paired.na.action = na.omit)$statistic,
    roc.test(list(q1, q2, q3))$statistic
  )
  expect_equal(cov(list(r.s100b.na, r.ndka.na, r.wfns), paired.na.action = na.omit), cov(list(q1, q2, q3)))
  set.seed(42)
  a <- roc.test(aupr(r.s100b.na), aupr(r.ndka.na), boot.n = 10, paired = TRUE, paired.na.action = na.omit)
  set.seed(42)
  same(a, roc.test(aupr(q1), aupr(q2), boot.n = 10, paired = TRUE))
  # na.fail: only curves that lost the same patients
  expect_error(roc.test(r.s100b.na, r.ndka.na, paired.na.action = na.fail), "missing values")
  expect_error(cov(list(r.s100b.na, r.ndka.na), paired.na.action = na.fail), "missing values")
  expect_equal(roc.test(r.s100b, r.ndka, paired.na.action = na.fail)$p.value, roc.test(r.s100b, r.ndka)$p.value)
  # ignored for unpaired curves
  expect_equal(roc.test(r.s100b.na, r.ndka.na, paired = FALSE, paired.na.action = na.fail)$p.value, roc.test(r.s100b.na, r.ndka.na, paired = FALSE)$p.value)
  msg <- "'paired.na.action' must be a function"
  expect_error(roc.test(r.s100b.na, r.ndka.na, paired.na.action = "no such function"), msg, fixed = TRUE)
  expect_error(cov(r.s100b.na, r.ndka.na, paired.na.action = 1), msg, fixed = TRUE)
  expect_error(power.roc.test(r.s100b.na, r.ndka.na, paired.na.action = NULL), msg, fixed = TRUE)
  expect_error(roc.test(list(r.s100b.na, r.ndka.na), paired.na.action = NA), msg, fixed = TRUE)
})

test_that("curves built again by a paired.na.action that keeps some missing values can be paired again", {
  skip_on_cran()
  # drops the first patient only: the curves stay partially paired
  drop1 <- function(d) d[-1, , drop = FALSE]
  pair <- pair_rocs(r.s100b.na, r.ndka.na, na.action = drop1)
  expect_true(are.paired(pair$rocs[[1]], pair$rocs[[2]]))
  expect_identical(pair_rocs(pair$rocs[[1]], pair$rocs[[2]])[c("cases", "controls")], pair[c("cases", "controls")])
  without1 <- function(x) roc(aSAH$outcome[-1], x[-1], quiet = TRUE)
  numbers <- function(res) unlist(res[c("ncases", "ncontrols", "power")])
  expect_equal(
    numbers(power.roc.test(r.s100b.na, r.ndka.na, paired.na.action = drop1, power = 0.9)),
    numbers(power.roc.test(without1(s100b.na), without1(ndka.na), power = 0.9))
  )
})
