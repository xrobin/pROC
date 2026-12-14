library(pROC)
data(aSAH)


test_that("var with delong works", {
  expect_equal(var(r.wfns), 0.00146991470882363)
  expect_equal(var(r.ndka), 0.0031908105493913)
  expect_equal(var(r.s100b), 0.00266868245717244)
})


test_that("var works with auc", {
  expect_equal(var(auc(r.wfns)), 0.00146991470882363)
  expect_equal(var(auc(r.ndka)), 0.0031908105493913)
  expect_equal(var(auc(r.s100b)), 0.00266868245717244)
})


test_that("var with delong and percent works", {
  expect_equal(var(r.wfns.percent), 14.6991470882363)
  expect_equal(var(r.ndka.percent), 31.908105493913)
  expect_equal(var(r.s100b.percent), 26.6868245717244)
})


test_that("var works with auc and percent", {
  expect_equal(var(auc(r.wfns.percent)), 14.6991470882363)
  expect_equal(var(auc(r.ndka.percent)), 31.908105493913)
  expect_equal(var(auc(r.s100b.percent)), 26.6868245717244)
})


test_that("var with delong and percent works", {
  expect_equal(var(roc(aSAH$outcome, -aSAH$ndka, percent = TRUE)), 31.908105493913)
  expect_equal(var(roc(aSAH$outcome, -aSAH$s100b, percent = TRUE)), 26.6868245717244)
})

# Only test whether var runs and returns without error.
# Uses a very small number of iterations for speed
# Doesn't test whether the results are correct.
test_that("bootstrap var runs with roc, auc and smooth.roc objects", {
  skip_slow()
  for (roc1 in list(r.s100b, auc(r.s100b), smooth(r.s100b), r.s100b.partial1, r.s100b.partial1$auc)) {
    n <- round(runif(1, 3, 9)) # keep boot.n small
    for (stratified in c(TRUE, FALSE)) {
      stratified <- sample(c(TRUE, FALSE), 1)
      obtained <- var(roc1,
        method = "bootstrap",
        boot.n = n, boot.stratified = stratified
      )
      expect_is(obtained, "numeric")
      expect_false(is.na(obtained))
    }
  }
})

test_that("var errors on curves smoothed with numeric densities", {
  skip_on_cran()
  set.seed(42)
  x <- seq(0, 1, length.out = 64)
  s1 <- smooth(r.s100b, method = "density", density.controls = dnorm(x, .2, .2), density.cases = dnorm(x, .5, .2))
  s2 <- smooth(r.ndka, method = "density", density.controls = dnorm(x, .2, .2), density.cases = dnorm(x, .4, .2))
  expect_error(var(s1, boot.n = 2), "smoothed with numeric density.controls and density.cases")
})

test_that("var errors on curves built from numeric densities", {
  skip_on_cran()
  set.seed(42)
  x <- seq(-4, 6, length.out = 64)
  d1 <- roc(density.controls = dnorm(x), density.cases = dnorm(x, 1))
  d2 <- roc(density.controls = dnorm(x), density.cases = dnorm(x, 2))
  expect_error(var(d1, boot.n = 2), "smoothed with numeric density.controls and density.cases")
})

test_that("var with unsupported obuchowski cases errors without claiming to use bootstrap", {
  skip_on_cran()
  set.seed(42)
  expect_error(var(smooth(r.s100b), method = "obuchowski"), "Use method=\"bootstrap\" instead")
  expect_error(var(r.s100b.partial2, method = "obuchowski"), "Use method=\"bootstrap\" instead")
})

test_that("obuchowski var of a corrected partial AUC is on the corrected scale", {
  # McClish: (1 + (auc - min) / (max - min)) / 2, with min = 0.11 * 0.09 / 2 and max = 0.09
  slope <- 1 / (2 * (0.09 - 0.11 * 0.09 / 2))
  r.corrected <- auc(r.s100b, partial.auc = c(0.9, 0.99), partial.auc.correct = TRUE)
  expect_equal(var(r.corrected, method = "obuchowski"), var(auc(r.s100b, partial.auc = c(0.9, 0.99)), method = "obuchowski") * slope^2)
  r.corrected.percent <- auc(r.s100b.percent, partial.auc = c(90, 99), partial.auc.correct = TRUE)
  expect_equal(var(r.corrected.percent, method = "obuchowski"), var(r.corrected, method = "obuchowski") * 100^2)
})

test_that("var works on smoothed percent curves", {
  skip_on_cran()
  s <- smooth(r.s100b)
  s.percent <- smooth(r.s100b.percent)
  set.seed(42)
  v <- var(s, method = "bootstrap", boot.n = 20, progress = "none")
  set.seed(42)
  v.percent <- var(s.percent, method = "bootstrap", boot.n = 20, progress = "none")
  expect_equal(v.percent, v * 100^2)
  set.seed(42)
  expect_equal(var(auc(s.percent), method = "bootstrap", boot.n = 20, progress = "none"), v * 100^2)
})

test_that("var of a smoothed curve with a corrected partial AUC does not warn for each resample", {
  skip_on_cran()
  set.seed(42)
  # smooth() recomputed the corrected pAUC of every resample, warning when below the diagonal
  # Each value twice (once shifted by 0.05), so that nearly all the resamples can be smoothed
  controls <- c(0.1, 0.5, 0.9, 1.3, 1.6, 2.0, 2.4, 2.9)
  cases <- c(0.3, 0.8, 1.2, 1.7, 2.2, 2.6, 3.1, 3.4)
  resp <- rep(0:1, each = 16)
  pred <- c(controls, controls + 0.05, cases, cases + 0.05)
  s <- smooth(roc(resp, pred, partial.auc = c(1, 0.9), partial.auc.correct = TRUE, quiet = TRUE))
  expect_no_warning(var(s, boot.n = 50), message = "Partial AUC correction not defined")
})
