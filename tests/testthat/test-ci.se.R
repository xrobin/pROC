library(pROC)
data(aSAH)

context("ci.se")

s.s100b <- smooth(r.s100b)

# Only test whether ci.se runs and returns without error.
# Uses a very small number of iterations for speed
# Doesn't test whether the results are correct.


for (stratified in c(TRUE, FALSE)) {
  for (test.roc in list(r.s100b, smooth(r.s100b))) {
    test_that("ci.se with default specificities", {
      n <- round(runif(1, 3, 9)) # keep boot.n small
      obtained <- ci.se(test.roc,
        method = "bootstrap",
        boot.n = n,
        boot.stratified = stratified, conf.level = .91
      )
      expect_is(obtained, "ci.se")
      expect_is(obtained, "ci")
      expect_equal(dim(obtained), c(11, 3))
      expect_equal(attr(obtained, "conf.level"), .91)
      expect_equal(attr(obtained, "boot.n"), n)
      expect_equal(colnames(obtained), c("4.5%", "50%", "95.5%"))
      expect_equal(attr(obtained, "boot.stratified"), stratified)
    })

    test_that("ci.se accepts one specificity", {
      n <- round(runif(1, 3, 9)) # keep boot.n small
      obtained <- ci.se(test.roc,
        method = "bootstrap",
        specificities = 0.9, boot.n = n,
        boot.stratified = stratified, conf.level = .91
      )
      expect_is(obtained, "ci.se")
      expect_is(obtained, "ci")
      expect_equal(dim(obtained), c(1, 3))
      expect_equal(attr(obtained, "conf.level"), .91)
      expect_equal(attr(obtained, "boot.n"), n)
      expect_equal(colnames(obtained), c("4.5%", "50%", "95.5%"))
      expect_equal(attr(obtained, "boot.stratified"), stratified)
    })
  }
}

test_that("ci.se names itself in the multiclass error", {
  skip_on_cran()
  mc <- multiclass.roc(aSAH$gos6, aSAH$s100b, levels = c(3, 4, 5), quiet = TRUE)
  expect_error(ci.se(mc), "'ci.se' not available for multiclass ROC curves.", fixed = TRUE)
})

test_that("ci.se of a smoothed curve gives an NA interval when no resample can be smoothed", {
  set.seed(42)
  s <- smooth(r.s100b)
  # Every resample fails to smooth
  s$smoothing.args$method <- "density"
  s$smoothing.args$density.controls <- function(x, ...) stop("not smoothable")
  expect_warning(obtained <- ci.se(s, specificities = c(0.5, 0.9), method = "bootstrap", boot.n = 3, progress = "none"), "NA value")
  expect_equal(dim(obtained), c(2, 3))
  expect_true(all(is.na(obtained)))
})

test_that("ci.se of a smoothed curve with a corrected partial AUC does not warn for each resample", {
  skip_on_cran()
  set.seed(42)
  # smooth() recomputed the corrected pAUC of every resample, warning when below the diagonal
  # Each value twice (once shifted by 0.05), so that nearly all the resamples can be smoothed
  controls <- c(0.1, 0.5, 0.9, 1.3, 1.6, 2.0, 2.4, 2.9)
  cases <- c(0.3, 0.8, 1.2, 1.7, 2.2, 2.6, 3.1, 3.4)
  resp <- rep(0:1, each = 16)
  pred <- c(controls, controls + 0.05, cases, cases + 0.05)
  s <- smooth(roc(resp, pred, partial.auc = c(1, 0.9), partial.auc.correct = TRUE, quiet = TRUE))
  expect_no_warning(ci.se(s, method = "bootstrap", boot.n = 50), message = "Partial AUC correction not defined")
})

test_that("ci.se with NA specificities gives NA rows", {
  set.seed(42)
  ci <- ci.se(r.s100b, specificities = c(0.5, NA), boot.n = 10)
  set.seed(42)
  ci1 <- ci.se(r.s100b, specificities = 0.5, boot.n = 10)
  expect_identical(unclass(ci)[1, ], unclass(ci1)[1, ])
  expect_identical(unname(unclass(ci)[2, ]), rep(NA_real_, 3))
  expect_output(print(ci), "NA")
})

test_that("ci.se is one-sided with sides", {
  skip_on_cran()
  boot.ci <- function(roc, ...) {
    set.seed(42) # the same replicates for each side
    ci.se(roc, if (roc$percent) c(90, 50) else c(0.9, 0.5), method = "bootstrap", boot.n = 20, ...)
  }
  for (roc in list(r.s100b, r.s100b.percent, smooth(r.s100b))) {
    two.sided <- boot.ci(roc, conf.level = 0.9)
    max <- ifelse(roc$percent, 100, 1)
    lower <- boot.ci(roc, sides = "lower")
    expect_equal(unclass(lower)[, 1:2], unclass(two.sided)[, 1:2], check.attributes = FALSE)
    expect_equal(unname(unclass(lower)[, 3]), c(max, max))
    upper <- boot.ci(roc, sides = "upper")
    expect_equal(unclass(upper)[, 2:3], unclass(two.sided)[, 2:3], check.attributes = FALSE)
    expect_equal(unname(unclass(upper)[, 1]), c(0, 0))
    expect_identical(attr(upper, "sides"), "upper")
    expect_identical(attr(two.sided, "sides"), "two.sided")
  }
  expect_output(print(lower), "95% one-sided CI (20 stratified bootstrap replicates):", fixed = TRUE)
  # An NA specificity stays NA, and ci() and roc(ci = TRUE) pass sides on
  set.seed(42)
  expect_identical(unname(ci.se(r.s100b, c(0.9, NA), boot.n = 20, sides = "lower")[2, ]), rep(NA_real_, 3))
  set.seed(42)
  expect_identical(attr(ci(r.s100b, of = "se", boot.n = 20, sides = "upper"), "sides"), "upper")
  set.seed(42)
  expect_identical(attr(roc(aSAH$outcome, aSAH$s100b, ci = TRUE, of = "se", boot.n = 20, sides = "upper", quiet = TRUE)$ci, "sides"), "upper")
  expect_null(attr(lower + 0, "sides"))
})

test_that("ci.se of a binormal curve is by maximum likelihood by default", {
  points <- c(0.5, 0.9)
  for (curve in list(s.s100b, smooth(r.s100b.percent))) {
    at <- points * ifelse(curve$percent, 100, 1)
    ci <- ci.se(curve, at)
    x <- confint(curve, "se", specificities = at)
    expect_identical(attr(ci, "method"), "ml")
    expect_identical(attr(x, "method"), "ml")
    expect_identical(unname(ci[, 1]), x$lower)
    expect_identical(unname(ci[, 3]), x$upper)
    # the point of the curve
    expect_equal(unname(ci[, 2]), coords(curve, at, input = "specificity", ret = "sensitivity")[, 1], tolerance = 1e-4)
    expect_identical(rownames(ci), paste0(at, if (curve$percent) "%"))
    expect_identical(colnames(ci), c("2.5%", "50%", "97.5%"))
  }
  expect_output(print(ci), "95% CI (maximum likelihood):", fixed = TRUE)
})

test_that("ci.se takes the method of confint", {
  skip_on_cran()
  ml <- ci.se(s.s100b, 0.9)
  expect_identical(ci(s.s100b, of = "se", specificities = 0.9, method = "ml"), ml)
  for (shortcut in list(
    ci.se(aSAH$outcome, aSAH$s100b, specificities = 0.9, smooth = TRUE, method = "ml", quiet = TRUE),
    ci.se(outcome ~ s100b, aSAH, specificities = 0.9, smooth = TRUE, method = "ml", quiet = TRUE)
  )) {
    expect_equal(shortcut[, ], ml[, ])
  }
  only <- "Only method = \"bootstrap\" is available for the confidence intervals of 'se'."
  expect_error(ci.se(r.s100b, method = "ml"), only, fixed = TRUE)
  expect_error(ci.se(smooth(r.s100b, method = "density"), method = "ml"), only, fixed = TRUE)
  expect_error(ci.se(s.s100b, method = "delong"), "Only method = \"bootstrap\" and \"ml\" are available", fixed = TRUE)
  # the point of the curve is kept where the variance is undefined
  n <- list(controls = c(1, 1000, 2, 0), cases = c(0, 10, 10000, 7))
  flat <- smooth(roc(controls = rep(1:4, n$controls), cases = rep(1:4, n$cases), direction = "<"))
  expect_warning(ci <- ci.se(flat, 0.5), "is undefined")
  expect_identical(unname(is.na(ci[1, ])), c(TRUE, FALSE, TRUE))
  # a bootstrap CI stays one when its arguments are re-used
  r <- r.s100b
  r$ci <- ci.se(r, 0.9, boot.n = 10)
  expect_identical(attr(smooth(r, reuse.ci = TRUE)$ci, "method"), "bootstrap")
})

test_that("ci.se of a proper curve is by maximum likelihood by default", {
  skip_on_cran()
  skip_if_not_installed("mvtnorm")
  at <- c(0.5, 0.9)
  ci <- ci.se(proper.ndka, at)
  x <- confint(proper.ndka, "se", specificities = at)
  expect_identical(attr(ci, "method"), "ml")
  expect_identical(unname(ci[, 1]), x$lower)
  expect_identical(unname(ci[, 3]), x$upper)
  expect_equal(unname(ci[, 2]), coords(proper.ndka, at, input = "specificity", ret = "sensitivity")[, 1], tolerance = 1e-4)
  # the bootstrap is still available
  set.seed(42)
  expect_identical(attr(ci.se(proper.ndka, at, method = "bootstrap", boot.n = 2, progress = "none"), "boot.n"), 2)
})
