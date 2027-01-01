library(pROC)
data(aSAH)

test_that("cov with delong works", {
  expect_equal(cov(r.wfns, r.ndka), -0.000532967856762438)
  expect_equal(cov(r.ndka, r.s100b), -0.000756164938056579)
  expect_equal(cov(r.s100b, r.wfns), 0.00119615567376754)
})


test_that("cov with obuchowski works", {
  # (the correlations come from a fit: the tolerance is that of the fit)
  expect_equal(cov(r.wfns, r.ndka, method = "obuchowski"), -0.000382733842262, tolerance = 1e-4)
  expect_equal(cov(r.ndka, r.s100b, method = "obuchowski"), -0.000570081839275, tolerance = 1e-4)
  expect_equal(cov(r.s100b, r.wfns, method = "obuchowski"), 0.00100430805233, tolerance = 1e-4)
})


test_that("cov works with auc and mixed roc/auc", {
  expect_equal(cov(auc(r.wfns), auc(r.ndka)), -0.000532967856762438)
  expect_equal(cov(auc(r.ndka), r.s100b), -0.000756164938056579)
  expect_equal(cov(r.s100b, auc(r.wfns)), 0.00119615567376754)
})


test_that("cov with delong and percent works", {
  expect_equal(cov(r.wfns.percent, r.ndka.percent), -5.32967856762438)
  expect_equal(cov(r.ndka.percent, r.s100b.percent), -7.56164938056579)
  expect_equal(cov(r.s100b.percent, r.wfns.percent), 11.9615567376754)
})


test_that("cov with delong, percent and mixed roc/auc works", {
  expect_equal(cov(auc(r.wfns.percent), r.ndka.percent), -5.32967856762438)
  expect_equal(cov(r.ndka.percent, auc(r.s100b.percent)), -7.56164938056579)
  expect_equal(cov(auc(r.s100b.percent), auc(r.wfns.percent)), 11.9615567376754)
})


test_that("cov with obuchowski, percent and mixed roc/auc works", {
  expect_equal(cov(auc(r.wfns.percent), r.ndka.percent, method = "obuchowski"), -3.82733842262, tolerance = 1e-4)
  expect_equal(cov(r.ndka.percent, auc(r.s100b.percent), method = "obuchowski"), -5.70081839275, tolerance = 1e-4)
  expect_equal(cov(auc(r.s100b.percent), auc(r.wfns.percent), method = "obuchowski"), 10.0430805233, tolerance = 1e-4)
})


test_that("cov of curves that differ only in their scale does not warn", {
  skip_on_cran()
  expect_no_warning(cov(r.wfns, r.ndka.percent))
  expect_no_warning(cov(r.wfns.percent, r.ndka))
  # Also mixing auc/roc
  expect_no_warning(cov(auc(r.wfns), r.ndka.percent))
  expect_no_warning(cov(r.wfns, auc(r.ndka.percent)))
})


test_that("cov with delong, percent and direction = >", {
  expect_equal(cov(r.ndka.percent, r.s100b.percent), -7.56164938056579)
})


test_that("cov with delong, percent, direction = > and mixed roc/auc", {
  r1 <- roc(aSAH$outcome, -aSAH$ndka, percent = TRUE)
  r2 <- roc(aSAH$outcome, -aSAH$s100b, percent = TRUE)
  expect_equal(cov(r1, r2), -7.56164938056579)
  expect_equal(cov(auc(r1), auc(r2)), -7.56164938056579)
  expect_equal(cov(auc(r1), r2), -7.56164938056579)
  expect_equal(cov(r1, auc(r2)), -7.56164938056579)
})


test_that("cov with bootstrap works", {
  skip_slow()
  RNGkind(sample.kind = "Rejection")
  set.seed(42)
  expect_equal(cov(r.wfns, r.ndka, method = "bootstrap", boot.n = 100), -0.000648524)
  expect_equal(cov(r.ndka.percent, r.s100b.percent, method = "bootstrap", boot.n = 100), -7.17528365)
  expect_equal(cov(r.s100b.partial1, r.wfns.partial1, method = "bootstrap", boot.n = 100), 2.294465e-05)
  expect_equal(cov(r.wfns, r.ndka, method = "bootstrap", boot.n = 100, boot.stratified = FALSE), -0.0007907488)
})

test_that("bootstrap cov works with mixed roc, auc and smooth.roc objects", {
  skip_slow()
  for (roc1 in list(r.s100b, auc(r.s100b), smooth(r.s100b), r.s100b.partial2, auc(r.s100b, partial.auc = c(.9, .99), partial.auc.focus = "se"))) {
    for (roc2 in list(r.wfns, auc(r.wfns), smooth(r.wfns), r.wfns.partial1, auc(r.wfns, partial.auc = c(0.9, 0.99)))) {
      n <- round(runif(1, 3, 9)) # keep boot.n small
      stratified <- sample(c(TRUE, FALSE), 1)
      suppressWarnings( # All sorts of warnings are expected
        obtained <- cov(roc1, roc2,
          method = "bootstrap",
          boot.n = n, boot.stratified = stratified
        )
      )
      expect_is(obtained, "numeric")
      expect_false(is.na(obtained))
    }
  }
})

test_that("bootstrap cov works with smooth and !reuse.auc", {
  skip_slow()
  # First calculate cov by giving full curves
  roc1 <- smooth(roc(aSAH$outcome, aSAH$wfns, partial.auc = c(0.9, 1), partial.auc.focus = "sensitivity"))
  roc2 <- smooth(roc(aSAH$outcome, aSAH$s100b, partial.auc = c(0.9, 1), partial.auc.focus = "sensitivity"))

  suppressWarnings(RNGkind(sample.kind = "Rejection"))

  set.seed(42) # For reproducible CI
  expected_cov <- cov(roc1, roc2, boot.n = 100)
  expect_equal(expected_cov, 1.03464461926563e-05)

  # Now with reuse.auc
  set.seed(42) # For reproducible CI
  obtained_cov <- cov(smooth(r.wfns), smooth(r.s100b),
    reuse.auc = FALSE,
    partial.auc = c(0.9, 1), partial.auc.focus = "sensitivity",
    boot.n = 100
  )
  expect_equal(expected_cov, obtained_cov)
})

test_that("cov keeps the partial AUC of auc objects of smoothed curves", {
  skip_on_cran()
  a1 <- auc(smooth(r.s100b), partial.auc = c(1, .8))
  a2 <- auc(smooth(r.ndka), partial.auc = c(1, .8))
  s1 <- smooth(roc(aSAH$outcome, aSAH$s100b, quiet = TRUE, partial.auc = c(1, .8)))
  s2 <- smooth(roc(aSAH$outcome, aSAH$ndka, quiet = TRUE, partial.auc = c(1, .8)))
  set.seed(42)
  c.auc <- cov(a1, a2, boot.n = 10)
  set.seed(42)
  c.smooth <- cov(s1, s2, boot.n = 10)
  expect_equal(c.auc, c.smooth)
})

test_that("cov errors on curves smoothed with numeric densities", {
  skip_on_cran()
  set.seed(42)
  x <- seq(0, 1, length.out = 64)
  s1 <- smooth(r.s100b, method = "density", density.controls = dnorm(x, .2, .2), density.cases = dnorm(x, .5, .2))
  s2 <- smooth(r.ndka, method = "density", density.controls = dnorm(x, .2, .2), density.cases = dnorm(x, .4, .2))
  expect_error(cov(s1, s2, boot.n = 2), "smoothed with numeric density.controls and density.cases")
})

test_that("cov errors on curves built from numeric densities", {
  skip_on_cran()
  set.seed(42)
  x <- seq(-4, 6, length.out = 64)
  d1 <- roc(density.controls = dnorm(x), density.cases = dnorm(x, 1))
  d2 <- roc(density.controls = dnorm(x), density.cases = dnorm(x, 2))
  expect_error(cov(d1, d2, boot.n = 2), "smoothed with numeric density.controls and density.cases")
})

test_that("obuchowski cov depends on the ranks and the direction of the predictors only", {
  skip_on_cran()
  # Obuchowski and McClish (1997), p. 1539: r_A and r_N are "the correlations
  # of the underlying bivariate normal distributions". The correlation of
  # the values of s100b and ndka in the cases is +0.66, and -0.03 on the log
  # scale.
  expected <- cov(r.s100b, r.ndka, method = "obuchowski")
  logs <- cov(
    roc(aSAH$outcome, log(aSAH$s100b), quiet = TRUE), roc(aSAH$outcome, log(aSAH$ndka), quiet = TRUE),
    method = "obuchowski"
  )
  expect_equal(logs, expected, tolerance = 1e-4)
  expect_warning(
    reversed <- cov(roc(aSAH$outcome, -aSAH$s100b, quiet = TRUE), r.ndka, method = "obuchowski"),
    "different direction"
  )
  expect_equal(reversed, expected, tolerance = 1e-4)
})

test_that("obuchowski cov of percent curves with partial AUC is the fraction cov times 100^2", {
  expect_equal(
    cov(r.s100b.percent.partial1, r.ndka.percent.partial1, method = "obuchowski"),
    cov(r.s100b.partial1, r.ndka.partial1, method = "obuchowski") * 100^2
  )
})

test_that("obuchowski cov refuses a full and a partial AUC", {
  skip_on_cran()
  expect_warning(
    expect_error(cov(r.ndka, r.s100b.partial1, method = "obuchowski"), "between a full and a partial AUC"),
    "Different AUC specifications"
  )
  expect_warning(
    expect_error(cov(r.s100b.partial1, r.ndka, method = "obuchowski"), "between a full and a partial AUC"),
    "Different AUC specifications"
  )
})

test_that("obuchowski cov of corrected partial AUCs is on the corrected scale", {
  # McClish: (1 + (auc - min) / (max - min)) / 2, with min = 0.11 * 0.09 / 2 and max = 0.09
  slope <- 1 / (2 * (0.09 - 0.11 * 0.09 / 2))
  r1 <- auc(r.s100b, partial.auc = c(0.9, 0.99), partial.auc.correct = TRUE)
  r2 <- auc(r.ndka, partial.auc = c(0.9, 0.99), partial.auc.correct = TRUE)
  expect_equal(cov(r1, r2, method = "obuchowski"), cov(auc(r.s100b, partial.auc = c(0.9, 0.99)), auc(r.ndka, partial.auc = c(0.9, 0.99)), method = "obuchowski") * slope^2)
})

test_that("cov pairs curves with NAs at different positions", {
  x1 <- aSAH$s100b
  x2 <- aSAH$ndka
  x1[c(3, 50)] <- NA
  x2[c(10, 90)] <- NA
  r1 <- roc(aSAH$outcome, x1, quiet = TRUE)
  r2 <- roc(aSAH$outcome, x2, quiet = TRUE)
  ok <- !is.na(x1) & !is.na(x2)
  q1 <- roc(aSAH$outcome[ok], x1[ok], quiet = TRUE)
  q2 <- roc(aSAH$outcome[ok], x2[ok], quiet = TRUE)
  # DeLong: all the observations (Zhou and Gatsonis, 1996)
  expect_equal(cov(r1, r2), zhou_gatsonis(x1, x2, aSAH$outcome == "Poor")$S[1, 2])
  # Obuchowski: the patients of both curves
  expect_equal(cov(r1, r2, method = "obuchowski"), cov(q1, q2, method = "obuchowski"))
  # the bootstrap resamples the patients
  set.seed(42)
  c.na <- cov(r1, r2, method = "bootstrap", boot.n = 10)
  set.seed(42)
  resampled <- bootstrap_partially_paired(x1, x2, aSAH$outcome == "Poor", 10)
  expect_equal(c.na, cov(resampled[1, ], resampled[2, ]))
})

test_that("cov selects the bootstrap when only roc2 has a partial AUC", {
  skip_on_cran()
  set.seed(42)
  expect_warning(res.12 <- cov(r.ndka, r.s100b.partial1, boot.n = 10), "Different AUC specifications")
  set.seed(42)
  expect_warning(res.21 <- cov(r.s100b.partial1, r.ndka, boot.n = 10), "Different AUC specifications")
  expect_equal(res.12, res.21)
})

test_that("cov works on curves smoothed in roc() with a partial AUC", {
  skip_on_cran()
  r1 <- roc(aSAH$outcome, aSAH$s100b, smooth = TRUE, partial.auc = c(1, .8), quiet = TRUE)
  r2 <- roc(aSAH$outcome, aSAH$ndka, smooth = TRUE, partial.auc = c(1, .8), quiet = TRUE)
  s1 <- smooth(roc(aSAH$outcome, aSAH$s100b, partial.auc = c(1, .8), quiet = TRUE))
  s2 <- smooth(roc(aSAH$outcome, aSAH$ndka, partial.auc = c(1, .8), quiet = TRUE))
  set.seed(42)
  expected <- cov(s1, s2, boot.n = 10)
  set.seed(42)
  expect_equal(cov(r1, r2, boot.n = 10), expected)
})

test_that("cov compares the smoothing arguments of the curves", {
  skip_on_cran()
  set.seed(42)
  msg <- "Different smoothing parameters"
  s2 <- smooth(r.ndka)
  # curves returned by roc.test
  t <- roc.test(smooth(r.s100b), s2, method = "bootstrap", boot.n = 5)
  expect_no_warning(cov(t$roc1, s2, method = "bootstrap", boot.n = 5), message = msg)
  # real differences are reported
  expect_warning(cov(smooth(r.s100b, n = 100), s2, method = "bootstrap", boot.n = 5), msg)
  # and so are the other arguments given to smooth, as in 1.19.1
  s1.col <- roc(aSAH$outcome, aSAH$s100b, smooth = TRUE, col = "red", quiet = TRUE)
  expect_warning(cov(s1.col, s2, boot.n = 5), msg)
})


test_that("cov with a list of curves works", {
  rocs <- list(s100b = r.s100b, ndka = r.ndka, wfns = r.wfns)
  S <- cov(rocs)
  expect_identical(dimnames(S), list(names(rocs), names(rocs)))
  expect_equal(diag(S), vapply(rocs, var, numeric(1)))
  expect_equal(S["s100b", "ndka"], cov(r.s100b, r.ndka))
  expect_equal(S["wfns", "s100b"], cov(r.wfns, r.s100b))
  expect_equal(S["ndka", "wfns"], cov(r.ndka, r.wfns))
  expect_equal(unname(cov(list(auc(r.s100b), r.ndka, auc(r.wfns)))), unname(S))
  expect_equal(unname(cov(list(r.s100b.percent, r.ndka.percent, r.wfns.percent))), unname(S) * 100^2)
  expect_error(cov(list(r.s100b.partial, r.ndka.partial), method = "delong"), "not supported for partial AUC")
  expect_error(cov(list(smooth(r.s100b), smooth(r.ndka)), method = "delong"), "not supported for smoothed ROCs")
  expect_error(cov(rocs, method = "obuchowski"), "available for a list of ROC curves")
  expect_no_warning(expect_equal(cov(rocs, method = "delong", paired = TRUE), S))
  expect_no_warning(cov(list(r.s100b.percent, r.ndka)))
})

test_that("cov with other lists is stats::cov", {
  skip_on_cran()
  df <- data.frame(a = 1:3, b = c(2, 4, 7))
  expect_identical(cov(df), stats::cov(df))
  expect_error(cov(list(1:3, 4:6)))
})

test_that("cov with a list of curves follows DeLong et al. (1988)", {
  rocs <- list(r.s100b, r.ndka, r.wfns.num)
  m <- length(r.s100b$cases)
  n <- length(r.s100b$controls)
  # The kernel (p. 839) and the X and Y components (p. 840)
  psi <- function(x, y) (y < x) + (y == x) / 2
  V10 <- sapply(rocs, function(r) rowMeans(outer(r$cases, r$controls, psi)))
  V01 <- sapply(rocs, function(r) colMeans(outer(r$cases, r$controls, psi)))
  theta <- colMeans(V10)
  # S10 and S01 as computed in the example (p. 842)
  S10 <- (crossprod(V10) - m * tcrossprod(theta)) / (m - 1)
  S01 <- (crossprod(V01) - n * tcrossprod(theta)) / (n - 1)
  expect_equal(cov(rocs), S10 / m + S01 / n)
  # Eq. 5 (p. 841)
  L <- rbind(c(1, -1, 0), c(1, 0, -1))
  X2 <- theta %*% t(L) %*% solve(L %*% (S10 / m + S01 / n) %*% t(L)) %*% L %*% theta
  expect_equal(unname(roc.test(rocs, contrast = L)$statistic), drop(X2))
})

test_that("bootstrap cov with a list of curves works", {
  rocs <- list(s100b = r.s100b.partial, ndka = r.ndka.partial, wfns = r.wfns.partial)
  set.seed(42)
  S <- cov(rocs, boot.n = 20, boot.return = TRUE, progress = FALSE)
  expect_identical(dimnames(S), list(names(rocs), names(rocs)))
  resampled <- attr(S, "resampled.values")
  expect_identical(dim(resampled), c(3L, 20L))
  expect_equal(unname(S[1:3, 1:3]), stats::cov(t(resampled)))
  # The two-curve covariance and variance
  set.seed(42)
  expect_equal(S["s100b", "ndka"], cov(r.s100b.partial, r.ndka.partial, boot.n = 20, progress = FALSE))
  set.seed(42)
  expect_equal(S["wfns", "wfns"], var(r.wfns.partial, boot.n = 20, progress = FALSE))
  # Percent
  set.seed(42)
  S.percent <- cov(list(r.s100b.percent, r.ndka.percent), method = "bootstrap", boot.n = 20, progress = FALSE)
  set.seed(42)
  expect_equal(S.percent, cov(list(r.s100b, r.ndka), method = "bootstrap", boot.n = 20, progress = FALSE) * 100^2)
})

test_that("bootstrap cov with a list of smoothed curves works", {
  skip_on_cran()
  smoothed <- list(smooth(r.s100b), smooth(r.ndka), smooth(r.wfns.num))
  set.seed(42)
  S <- cov(smoothed, boot.n = 10, progress = FALSE)
  set.seed(42)
  expect_equal(S[1, 2], cov(smoothed[[1]], smoothed[[2]], method = "bootstrap", boot.n = 10, progress = FALSE))
})

test_that("cov with a list of unpaired curves has no covariance", {
  skip_on_cran()
  rocs <- list(s100b = r.s100b, ndka = roc(aSAH$outcome[-1], aSAH$ndka[-1], quiet = TRUE), wfns = roc(aSAH$outcome[-(1:2)], aSAH$wfns[-(1:2)], quiet = TRUE))
  expect_message(S <- cov(rocs), "Setting paired: FALSE", fixed = TRUE)
  variances <- diag(vapply(rocs, var, numeric(1)))
  dimnames(variances) <- list(names(rocs), names(rocs))
  expect_equal(S, variances)
  # Paired curves treated as unpaired
  paired <- list(r.s100b, r.ndka, r.wfns)
  expect_silent(S <- cov(paired, paired = FALSE))
  expect_equal(S, diag(diag(cov(paired))))
  set.seed(42)
  expect_silent(S <- cov(paired, paired = FALSE, method = "bootstrap", boot.n = 10, progress = FALSE))
  expect_equal(S[row(S) != col(S)], rep(0, 6))
  expect_error(cov(rocs, paired = TRUE), "'paired = TRUE' cannot be applied to unpaired ROC curves.", fixed = TRUE)
})

test_that("cov of a percent and a fraction curve is on the scale of both", {
  expected <- 100 * cov(r.s100b, r.wfns)
  expect_no_warning(expect_equal(cov(r.s100b.percent, r.wfns), expected))
  expect_no_warning(expect_equal(cov(r.s100b, r.wfns.percent), expected))
  expected <- 100 * cov(r.s100b, r.wfns, method = "obuchowski")
  expect_no_warning(expect_equal(cov(r.s100b.percent, r.wfns, method = "obuchowski"), expected))
  expect_no_warning(expect_equal(cov(r.s100b, r.wfns.percent, method = "obuchowski"), expected))
  # lists: each curve on its own scale, as var() of it
  expect_no_warning(S <- suppressMessages(cov(list(r.s100b, r.wfns.percent, r.ndka))))
  expect_equal(unname(diag(S)), c(var(r.s100b), var(r.wfns.percent), var(r.ndka)))
  expect_equal(S[1, 2], 100 * cov(r.s100b, r.wfns))
  expect_no_warning(S <- cov(list(r.s100b.percent, r.wfns), paired = FALSE))
  expect_equal(unname(diag(S)), c(var(r.s100b.percent), var(r.wfns)))
})

test_that("cov compares the partial AUCs of curves on different scales as roc.test does", {
  skip_on_cran()
  partial <- auc(r.s100b, partial.auc = c(1, 0.8))
  partial.percent <- auc(r.ndka.percent, partial.auc = c(100, 80))
  expect_no_warning(cov(partial, partial.percent, boot.n = 10))
  expect_no_warning(cov(list(partial, partial.percent), boot.n = 10))
  expect_warning(cov(partial, auc(r.ndka.percent, partial.auc = c(100, 90)), boot.n = 10), "Different AUC specifications")
})

test_that("cov checks 'method' before returning 0 for unpaired curves", {
  skip_on_cran()
  unpaired <- roc(aSAH$outcome[1:50], aSAH$ndka[1:50], quiet = TRUE)
  expect_error(cov(r.s100b, unpaired, method = "foo", paired = FALSE), "'arg' should be one of")
  expect_equal(cov(r.s100b, unpaired, method = "delong", paired = FALSE), 0)
})

test_that("the DeLong covariance is the same with and without its factor", {
  rocs <- list(r.s100b, r.wfns, r.ndka)
  expect_identical(pROC:::delong.cov(rocs, factor = FALSE), pROC:::delong.cov(rocs)[c("theta", "S")])
})
