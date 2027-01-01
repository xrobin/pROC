library(pROC)
data(aSAH)

context("power.roc.test")

# define variables shared among multiple tests here

test_that("power.roc.test basic function", {
  res <- power.roc.test(r.s100b)
  expect_equal(as.numeric(res$auc), as.numeric(r.s100b$auc))
  expect_equal(res$ncases, length(r.s100b$cases))
  expect_equal(res$ncontrols, length(r.s100b$controls))
  expect_equal(res$sig.level, 0.05)
  expect_equal(res$power, 0.9941118, tolerance = 0.000001)
  # The power of roc.test(r.s100b)
  z <- unname(roc.test(r.s100b)$statistic)
  expect_equal(res$power, pnorm(z - qnorm(0.975)))
  expect_equal(power.roc.test(r.s100b, alternative = "one.sided")$power, pnorm(z - qnorm(0.95)))
  # An AUC below 0.5
  r.reversed <- roc(aSAH$outcome, aSAH$s100b, direction = ">", quiet = TRUE)
  expect_equal(power.roc.test(r.reversed)$power, res$power)
  # Each parameter is solved from the others
  expect_equal(power.roc.test(r.s100b, power = res$power)$ncases, res$ncases)
  expect_equal(power.roc.test(r.s100b, power = res$power, sig.level = NULL)$sig.level, 0.05)
  # Obuchowski et al. (2004) on request
  expect_equal(power.roc.test(r.s100b, method = "obuchowski")$power, 0.9904833, tolerance = 0.000001)
  # As t.test(x, paired = TRUE)
  expect_error(power.roc.test(r.s100b, paired = TRUE), "'roc2' is missing for paired test", fixed = TRUE)
})

test_that("power.roc.test with percent works", {
  res <- power.roc.test(r.s100b.percent)
  expect_equal(as.numeric(res$auc), as.numeric(r.s100b$auc))
  expect_equal(res$ncases, length(r.s100b$cases))
  expect_equal(res$ncontrols, length(r.s100b$controls))
  expect_equal(res$sig.level, 0.05)
  expect_equal(res$power, 0.9941118, tolerance = 0.000001)
})

test_that("power.roc.test with given auc function", {
  res <- power.roc.test(ncases = 41, ncontrols = 72, auc = 0.73, sig.level = 0.05)
  expect_equal(as.numeric(res$auc), 0.73)
  expect_equal(res$ncases, 41)
  expect_equal(res$ncontrols, 72)
  expect_equal(res$sig.level, 0.05)
  expect_equal(res$power, 0.9897453, tolerance = 0.000001)
})


test_that("power.roc.test sig.level can be omitted", {
  res <- power.roc.test(ncases = 41, ncontrols = 72, auc = 0.73)
  expect_equal(res$sig.level, 0.05)
  expect_equal(res$power, 0.9897453, tolerance = 0.000001)
})

test_that("power.roc.test can determine ncases & ncontrols", {
  res <- power.roc.test(auc = as.numeric(r.s100b$auc), sig.level = 0.05, power = 0.95, kappa = 1.7)
  expect_equal(as.numeric(res$auc), as.numeric(r.s100b$auc))
  expect_equal(res$sig.level, 0.05)
  expect_equal(res$power, 0.95)
  expect_equal(res$ncases, 29.29764, tolerance = 0.000001)
  expect_equal(res$ncontrols, 49.806, tolerance = 0.000001)
})

test_that("power.roc.test can determine sig.level", {
  res <- power.roc.test(ncases = 41, ncontrols = 72, auc = 0.73, power = 0.95, sig.level = NULL)
  expect_equal(as.numeric(res$auc), 0.73)
  expect_equal(res$ncases, 41)
  expect_equal(res$ncontrols, 72)
  expect_equal(res$power, 0.95)
  expect_equal(res$sig.level, 0.009238584, tolerance = 0.000001)
})

test_that("power.roc.test can determine AUC", {
  res <- power.roc.test(ncases = 41, ncontrols = 72, sig.level = 0.05, power = 0.95)
  expect_equal(res$ncases, 41)
  expect_equal(res$ncontrols, 72)
  expect_equal(res$power, 0.95)
  expect_equal(res$sig.level, 0.05)
  expect_equal(as.numeric(res$auc), 0.6961054, tolerance = 0.000001)
})

test_that("power.roc.test can take 2 ROC curves with DeLong variance", {
  res <- power.roc.test(r.ndka, r.wfns)
  expect_equal(res$ncases, 41)
  expect_equal(res$ncontrols, 72)
  expect_equal(as.numeric(res$auc1), as.numeric(r.ndka$auc))
  expect_equal(as.numeric(res$auc2), as.numeric(r.wfns$auc))
  expect_equal(res$power, 0.7989318, tolerance = 0.000001)
  expect_equal(res$sig.level, 0.05)
  expect_equal(res$alternative, "two.sided")
})


test_that("power.roc.test can take 2 percent ROC curves with DeLong variance", {
  res <- power.roc.test(r.ndka.percent, r.wfns.percent)
  expect_equal(res$ncases, 41)
  expect_equal(res$ncontrols, 72)
  expect_equal(as.numeric(res$auc1), as.numeric(r.ndka$auc))
  expect_equal(as.numeric(res$auc2), as.numeric(r.wfns$auc))
  expect_equal(res$power, 0.7989318, tolerance = 0.000001)
  expect_equal(res$sig.level, 0.05)
  expect_equal(res$alternative, "two.sided")
})

test_that("power.roc.test can take 2 ROC curves with Obuchowski variance", {
  res <- power.roc.test(r.ndka, r.wfns, method = "obuchowski")
  expect_equal(res$ncases, 41)
  expect_equal(res$ncontrols, 72)
  expect_equal(as.numeric(res$auc1), as.numeric(r.ndka$auc))
  expect_equal(as.numeric(res$auc2), as.numeric(r.wfns$auc))
  expect_equal(res$power, 0.787519503991429, tolerance = 0.000001)
  expect_equal(res$sig.level, 0.05)
  expect_equal(res$alternative, "two.sided")
})

test_that("power.roc.test ncases/ncontrols can take 2 ROC curves with DeLong variance", {
  res <- power.roc.test(r.ndka, r.wfns, power = 0.9)
  expect_equal(res$ncases, 55.03693, tolerance = 0.000001)
  expect_equal(res$ncontrols, 96.65022, tolerance = 0.000001)
  expect_equal(as.numeric(res$auc1), as.numeric(r.ndka$auc))
  expect_equal(as.numeric(res$auc2), as.numeric(r.wfns$auc))
  expect_equal(res$power, 0.9)
  expect_equal(res$sig.level, 0.05)
  expect_equal(res$alternative, "two.sided")
})

test_that("power.roc.test ncases/ncontrols can take 2 ROC curves with Obuchowski variance", {
  res <- power.roc.test(r.ndka, r.wfns, power = 0.9, method = "obuchowski")
  expect_equal(res$ncases, 55.682824387396, tolerance = 0.000001)
  expect_equal(res$ncontrols, 97.7844720949393, tolerance = 0.000001)
  expect_equal(as.numeric(res$auc1), as.numeric(r.ndka$auc))
  expect_equal(as.numeric(res$auc2), as.numeric(r.wfns$auc))
  expect_equal(res$power, 0.9)
  expect_equal(res$sig.level, 0.05)
  expect_equal(res$alternative, "two.sided")
})

test_that("power.roc.test sig.level can take 2 ROC curves with DeLong variance", {
  res <- power.roc.test(r.ndka, r.wfns, power = 0.9, sig.level = NULL)
  expect_equal(res$ncases, 41)
  expect_equal(res$ncontrols, 72)
  expect_equal(as.numeric(res$auc1), as.numeric(r.ndka$auc))
  expect_equal(as.numeric(res$auc2), as.numeric(r.wfns$auc))
  expect_equal(res$power, 0.9)
  expect_equal(res$sig.level, 0.1294626, tolerance = 0.000001)
  expect_equal(res$alternative, "two.sided")
})

test_that("power.roc.test sig.level can take 2 ROC curves with Obuchowski variance", {
  res <- power.roc.test(r.ndka, r.wfns, power = 0.9, sig.level = NULL, method = "obuchowski")
  expect_equal(res$ncases, 41)
  expect_equal(res$ncontrols, 72)
  expect_equal(as.numeric(res$auc1), as.numeric(r.ndka$auc))
  expect_equal(as.numeric(res$auc2), as.numeric(r.wfns$auc))
  expect_equal(res$power, 0.9)
  expect_equal(res$sig.level, 0.12996821035527, tolerance = 0.000001)
  expect_equal(res$alternative, "two.sided")
})

test_that("power.roc.test defaults to bootstrap with partial AUC", {
  skip_on_cran()
  set.seed(42)
  res.default <- power.roc.test(r.wfns.partial, r.ndka.partial, power = 0.9, boot.n = 100)
  set.seed(42)
  res.bootstrap <- power.roc.test(r.wfns.partial, r.ndka.partial, power = 0.9, boot.n = 100, method = "bootstrap")
  expect_equal(res.default, res.bootstrap)
  expect_true(is.finite(res.default$ncases))
  expect_equal(as.numeric(res.default$auc1), as.numeric(r.wfns.partial$auc))

  # All three modes
  set.seed(42)
  expect_true(is.finite(power.roc.test(r.wfns.partial, r.ndka.partial, boot.n = 100)$power))
  set.seed(42)
  expect_true(is.finite(power.roc.test(r.wfns.partial, r.ndka.partial, power = 0.9, sig.level = NULL, boot.n = 100)$sig.level))
})

test_that("power.roc.test refuses explicit DeLong with partial AUC", {
  skip_on_cran()
  expect_error(
    power.roc.test(r.wfns.partial, r.ndka.partial, power = 0.9, method = "delong"),
    "DeLong's method is not supported for partial AUC"
  )
})

test_that("power.roc.test still defaults to DeLong with full AUC", {
  expect_equal(
    power.roc.test(r.ndka, r.wfns, power = 0.9),
    power.roc.test(r.ndka, r.wfns, power = 0.9, method = "delong")
  )
})


test_that("power.roc.test works with partial AUC", {
  a.wfns <- auc(r.wfns, partial.auc = c(1, 0.9))
  a.ndka <- auc(r.ndka, partial.auc = c(1, 0.9))
  res <- power.roc.test(a.wfns, a.ndka, power = 0.9, method = "obuchowski")

  expect_equal(res$ncases, 222.155025809156, tolerance = 0.000001)
  expect_equal(res$ncontrols, 390.125898981933, tolerance = 0.000001)
  expect_equal(as.numeric(res$auc1), as.numeric(a.wfns))
  expect_equal(as.numeric(res$auc2), as.numeric(a.ndka))
  expect_equal(res$power, 0.9)
  expect_equal(res$sig.level, 0.05)
  expect_equal(res$alternative, "two.sided")
})

test_that("power.roc.test works with binormal parameters", {
  ob.params <- list(
    A1 = 2.6, B1 = 1, A2 = 1.9, B2 = 1, rn = 0.6, ra = 0.6, FPR11 = 0,
    FPR12 = 0.2, FPR21 = 0, FPR22 = 0.2, delta = 0.037
  )

  # Example 2 of Obuchowski and McClish (1997): with kappa = 1 the paper
  # requires 240 patients in total (120 cases and 120 controls)
  res1 <- power.roc.test(ob.params, power = 0.8, sig.level = 0.05)
  expect_equal(res1$ncases, 119.7869, tolerance = 0.000001)
  expect_equal(res1$ncontrols, 119.7869, tolerance = 0.000001)
  expect_equal(res1$power, 0.8)
  expect_equal(res1$sig.level, 0.05)
  # With kappa = 2 the paper reports 109 cases and 218 controls, from rounded
  # intermediate values (V0 = 0.0168; unrounded, it is 0.0164)
  res.kappa2 <- power.roc.test(ob.params, power = 0.8, sig.level = 0.05, kappa = 2)
  expect_equal(res.kappa2$ncases, 106.85, tolerance = 0.01, scale = 1)
  expect_equal(res.kappa2$ncontrols, 2 * res.kappa2$ncases)

  res2 <- power.roc.test(ob.params, power = 0.8, sig.level = NULL, ncases = 107)
  expect_equal(res2$ncases, 107)
  expect_equal(res2$ncontrols, 107)
  expect_equal(res2$power, 0.8)
  expect_equal(res2$sig.level, 0.07258085, tolerance = 0.000001)

  res3 <- power.roc.test(ob.params, power = NULL, sig.level = 0.05, ncases = 107)
  expect_equal(res3$ncases, 107)
  expect_equal(res3$ncontrols, 107)
  expect_equal(res3$sig.level, 0.05)
  expect_equal(res3$power, 0.7605865, tolerance = 0.000001)
})

## With only binormal parameters given
# From example 2 of Obuchowski and McClish, 1997.


test_that("power.roc.test returns correct results from litterature", {
  context("Check results in Obuchowski 2004 Table 4")
  # Note: the table reports at least 10 in each cell, and adapts
  # the complement value to match kappa. So in 0.25/0.95 we have 10/40
  # although both values are < 10.
  # Note2: some values don't match exactly, specifically
  # expected.ncases[0.5, 0.6] and expected.ncontrols[4, 0.6]
  # are off by 1 (< 1%).
  kappas <- c(0.25, 0.5, 1, 2, 4)
  thetas <- c(0.6, 0.7, 0.8, 0.9, 0.95)
  expected.ncontrols <- matrix(
    c(
      84,     20,     10,     10,     10,
      101,    25,     10,     10,     10,
      135,    33,     14,     10,     10,
      203,    50,     21,     20,     20,
      # 339,	84,	40,	40,	40
      340,    84,     40,     40,     40 # Fixed
    ),
    nrow = 5, byrow = TRUE,
    dimnames = list(kappas, thetas)
  )
  expected.ncases <- matrix(
    c(
      334,    80,     40,     40,     40,
      # 201,	49,	20,	20,	20,
      202,    49,     20,     20,     20, # Fixed
      135,    33,     14,     10,     10,
      102,    25,     11,     10,     10,
      85,     21,     10,     10,     10
    ),
    nrow = 5, byrow = TRUE,
    dimnames = list(kappas, thetas)
  )

  for (kappa in kappas) {
    for (theta in thetas) {
      context(sprintf("kappa: %s, theta: %s", kappa, theta))
      pr <- power.roc.test(auc = theta, sig.level = 0.05, power = 0.9, kappa = kappa, alternative = "one.sided")
      expect_equal(max(10, ifelse(ceiling(pr$ncases) < 10, 10, 0) * kappa, ceiling(pr$ncontrols)), expected.ncontrols[as.character(kappa), as.character(theta)])
      expect_equal(max(10, ifelse(ceiling(pr$ncontrols) < 10, 10, 0) / kappa, ceiling(pr$ncases)), expected.ncases[as.character(kappa), as.character(theta)])
    }
  }
})


test_that("kappa works with a single ROC curve", {
  # kappa from data
  res <- power.roc.test(r.s100b, sig.level = 0.05, power = 0.9)
  expect_equal(res$ncases, 21.4767358)
  expect_equal(res$ncontrols, 37.7152434)
  expect_equal(res$ncases / res$ncontrols, length(r.s100b$cases) / length(r.s100b$controls))
  # set kappa
  res <- power.roc.test(r.s100b, sig.level = 0.05, power = 0.9, kappa = 1)
  expect_equal(res$ncases, 24.9481547)
  expect_equal(res$ncontrols, 24.9481547)
  res <- power.roc.test(r.s100b, sig.level = 0.05, power = 0.9, kappa = 1, method = "obuchowski")
  expect_equal(res$ncases, 29.5697422)
  expect_equal(res$ncontrols, 29.5697422)
  # The bootstrap variance cannot be computed for another kappa
  expect_warning(
    power.roc.test(r.s100b, power = 0.9, kappa = 1, method = "bootstrap", boot.n = 10),
    "'kappa' cannot be taken into account in the variance"
  )
})


test_that("kappa works with two ROC curves", {
  # kappa from data
  res <- power.roc.test(r.s100b, r.ndka, sig.level = 0.05, power = 0.9)
  expect_equal(res$ncases, 222.7252378)
  expect_equal(res$ncontrols, 391.1272468)
  expect_equal(res$ncases / res$ncontrols, length(r.s100b$cases) / length(r.s100b$controls))
  # set kappa
  res <- power.roc.test(r.s100b, r.ndka, sig.level = 0.05, power = 0.9, kappa = 1)
  expect_equal(res$ncases, 259.6976276)
  expect_equal(res$ncontrols, 259.6976276)
  # ...
})

test_that("power.roc.test with bootstrap uses the variance of each AUC", {
  skip_on_cran()
  # The variances must be computed over the replicates (rows of
  # resampled.values), not over the two curves of a single replicate.
  zalpha <- qnorm(1 - 0.05 / 2)
  zbeta <- qnorm(0.9)
  delta <- as.numeric(r.s100b$auc - r.ndka$auc)
  n <- length(r.s100b$cases)
  set.seed(42)
  res <- power.roc.test(r.s100b, r.ndka, power = 0.9, method = "bootstrap", boot.n = 100)
  set.seed(42)
  cv <- cov(r.s100b, r.ndka, method = "bootstrap", boot.n = 100, boot.return = TRUE)
  rv <- attr(cv, "resampled.values")
  var1 <- var(rv[1, ]) * n
  var2 <- var(rv[2, ]) * n
  cov12 <- as.numeric(cv) * n
  # The variance of the difference in both terms (Jung, 2024)
  va <- var1 + var2 - 2 * cov12
  expect_equal(res$ncases, (zalpha + zbeta)^2 * va / delta^2)
})

test_that("power.roc.test with DeLong uses all the observations of partially paired curves", {
  skip_on_cran()
  x1 <- replace(aSAH$s100b, c(3, 50), NA)
  x2 <- replace(aSAH$ndka, c(10, 90), NA)
  r1 <- roc(aSAH$outcome, x1, quiet = TRUE)
  r2 <- roc(aSAH$outcome, x2, quiet = TRUE)
  zg <- zhou_gatsonis(x1, x2, aSAH$outcome == "Poor")
  # the patients in either curve
  M <- 41
  N <- 72
  delta <- zg$theta[1] - zg$theta[2]
  v <- M * sum(zg$S * c(1, -1, -1, 1))
  zalpha <- qnorm(0.975)
  res <- power.roc.test(r1, r2, method = "delong")
  expect_equal(c(res$ncases, res$ncontrols), c(M, N))
  expect_equal(c(as.numeric(res$auc1), as.numeric(res$auc2)), zg$theta)
  expect_equal(res$power, pnorm((sqrt(M * delta^2) - zalpha * sqrt(v)) / sqrt(v)))
  res <- power.roc.test(r1, r2, method = "delong", power = 0.9)
  expect_equal(res$ncases, (zalpha + qnorm(0.9))^2 * v / delta^2)
  expect_equal(res$ncontrols, res$ncases * N / M)
  # another ratio of controls to cases, with the same proportions in either
  # or both curves (Zhou and Gatsonis, 1996, p. 1690)
  kappa <- 3
  p <- zg$m / M
  q <- zg$n / N
  per.case <- zg$var10 / p + zg$var01 / (kappa * q)
  cov12 <- zg$xi10 * (zg$m12 / M) / prod(p) + zg$xi01 * (zg$n12 / N) / (prod(q) * kappa)
  res <- power.roc.test(r1, r2, method = "delong", power = 0.9, kappa = kappa)
  expect_equal(res$ncases, (zalpha + qnorm(0.9))^2 * (sum(per.case) - 2 * cov12) / delta^2)
  expect_equal(res$ncontrols, kappa * res$ncases)
})

test_that("power.roc.test re-pairs curves with NAs at different positions", {
  skip_on_cran()
  x1 <- aSAH$s100b
  x2 <- aSAH$ndka
  x1[c(3, 50)] <- NA
  x2[c(10, 90)] <- NA
  r1 <- roc(aSAH$outcome, x1, quiet = TRUE)
  r2 <- roc(aSAH$outcome, x2, quiet = TRUE)
  ok <- !is.na(x1) & !is.na(x2)
  q1 <- roc(aSAH$outcome[ok], x1[ok], quiet = TRUE)
  q2 <- roc(aSAH$outcome[ok], x2[ok], quiet = TRUE)
  numeric_fields <- function(res) {
    unlist(res[c("ncases", "ncontrols", "auc1", "auc2", "sig.level", "power")])
  }
  # the AUCs returned are those of their curves
  res <- power.roc.test(r1, r2, method = "obuchowski")
  expect_equal(as.numeric(res$auc1), as.numeric(auc(attr(res$auc1, "roc"))))
  expect_no_error(var(res$auc1))
  for (method in "obuchowski") {
    expect_equal(
      numeric_fields(power.roc.test(r1, r2, method = method)),
      numeric_fields(power.roc.test(q1, q2, method = method))
    )
    expect_equal(
      numeric_fields(power.roc.test(r1, r2, method = method, power = 0.9)),
      numeric_fields(power.roc.test(q1, q2, method = method, power = 0.9))
    )
    expect_equal(
      numeric_fields(power.roc.test(r1, r2, method = method, power = 0.9, sig.level = NULL)),
      numeric_fields(power.roc.test(q1, q2, method = method, power = 0.9, sig.level = NULL))
    )
  }
  # the bootstrap resamples the patients in either curve
  set.seed(42)
  res <- power.roc.test(r1, r2, method = "bootstrap", boot.n = 20)
  set.seed(42)
  resampled <- bootstrap_partially_paired(x1, x2, aSAH$outcome == "Poor", 20)
  expect_equal(c(res$ncases, res$ncontrols), c(41, 72))
  expect_equal(c(as.numeric(res$auc1), as.numeric(res$auc2)), c(as.numeric(auc(r1)), as.numeric(auc(r2))))
  v <- 41 * var(resampled[1, ] - resampled[2, ])
  delta <- as.numeric(auc(r1)) - as.numeric(auc(r2))
  expect_equal(res$power, pnorm((sqrt(41 * delta^2) - qnorm(0.975) * sqrt(v)) / sqrt(v)))
})

test_that("power.roc.test accepts the auc of a percent ROC curve", {
  # Not first: an auc object as the first argument is its curve (power.roc.test.auc)
  res <- power.roc.test(ncases = 41, ncontrols = 72, auc = auc(r.s100b.percent))
  expect_equal(as.numeric(res$auc), as.numeric(r.s100b$auc))
  expect_equal(res$power, 0.9904833, tolerance = 0.000001)
  res <- power.roc.test(sig.level = 0.05, power = 0.95, kappa = 1.7, auc = auc(r.s100b.percent))
  expect_equal(res$ncases, 29.29764, tolerance = 0.000001)
  expect_equal(res$ncontrols, 49.806, tolerance = 0.000001)
})

test_that("power.roc.test returns NaN for an auc outside 0-1, as in 1.19.1", {
  skip_on_cran()
  # As base R's power.prop.test(), no range check: qnorm() gives NaN (P1)
  expect_warning(res <- power.roc.test(auc = 73, ncases = 41, ncontrols = 72), "NaNs produced")
  expect_true(is.nan(res$power))
  expect_warning(res <- power.roc.test(auc = -0.1, ncases = 41, ncontrols = 72), "NaNs produced")
  expect_true(is.nan(res$power))
})

test_that("power.roc.test accepts a vector of AUCs", {
  res <- power.roc.test(auc = c(0.7, 0.8, 0.9), power = 0.9)
  expect_length(res$ncases, 3)
  expect_equal(res$ncases[2], power.roc.test(auc = 0.8, power = 0.9)$ncases)
  expect_warning(res <- power.roc.test(auc = c(0.7, 1.2), power = 0.9), "NaNs produced")
  expect_true(is.nan(res$ncases[2]))
})

test_that("power.roc.test with binormal parameters accepts FPR bounds in any order", {
  base <- list(A1 = 2.6, B1 = 1, A2 = 1.9, B2 = 1, rn = 0.6, ra = 0.6, delta = 0.037)
  lower.upper <- c(base, list(FPR11 = 0, FPR12 = 0.2, FPR21 = 0, FPR22 = 0.2))
  upper.lower <- c(base, list(FPR11 = 0.2, FPR12 = 0, FPR21 = 0.2, FPR22 = 0))
  mixed <- c(base, list(FPR11 = 0.2, FPR12 = 0, FPR21 = 0, FPR22 = 0.2))
  expected <- power.roc.test(lower.upper, power = 0.8)$ncases
  expect_equal(power.roc.test(upper.lower, power = 0.8)$ncases, expected)
  expect_equal(power.roc.test(mixed, power = 0.8)$ncases, expected)
  expect_equal(power.roc.test(mixed, ncases = 107)$power, power.roc.test(lower.upper, ncases = 107)$power)
  expect_equal(
    power.roc.test(mixed, ncases = 107, power = 0.8, sig.level = NULL)$sig.level,
    power.roc.test(lower.upper, ncases = 107, power = 0.8, sig.level = NULL)$sig.level
  )
})

test_that("power.roc.test with binormal parameters requires all four FPR bounds", {
  skip_on_cran()
  base <- list(A1 = 2.6, B1 = 1, A2 = 1.9, B2 = 1, rn = 0.6, ra = 0.6, delta = 0.037)
  expect_error(power.roc.test(c(base, list(FPR11 = 0.2, FPR12 = 0)), power = 0.8), "FPR21, FPR22")
  expect_error(power.roc.test(c(base, list(FPR11 = 0.2, FPR12 = 0, FPR21 = 0)), power = 0.8), "FPR22")
})

test_that("power.roc.test warns on different AUC specifications, as roc.test", {
  skip_on_cran()
  expect_warning(
    res <- power.roc.test(r.s100b.partial1, r.ndka, boot.n = 10),
    "Different AUC specifications"
  )
  expect_s3_class(res, "power.htest")
})

test_that("power.roc.test with obuchowski refuses different AUC specifications", {
  skip_on_cran()
  expect_warning(
    expect_error(power.roc.test(r.s100b.partial1, r.ndka, method = "obuchowski"), "between a full and a partial AUC"),
    "Different AUC specifications"
  )
  expect_warning(
    expect_error(power.roc.test(r.s100b.partial1, r.ndka.partial, method = "obuchowski"), "must be identical"),
    "Different AUC specifications"
  )
})

test_that("power.roc.test with binormal parameters refuses different FPR ranges", {
  skip_on_cran()
  base <- list(A1 = 2.6, B1 = 1, A2 = 1.9, B2 = 1, rn = 0.6, ra = 0.6, delta = 0.037)
  expect_error(power.roc.test(c(base, list(FPR11 = 0, FPR12 = 0.2, FPR21 = 0, FPR22 = 0.4)), power = 0.8), "must be identical")
  expect_error(power.roc.test(c(base, list(FPR11 = 0, FPR12 = 0.4, FPR21 = 0, FPR22 = 0.2)), power = 0.8), "must be identical")
})

test_that("power.roc.test bootstraps a partial AUC with one ROC curve", {
  for (curve in list(r.s100b.partial, r.s100b.percent.partial1, auc(r.s100b, partial.auc = c(1, 0.9)))) {
    res <- power.roc.test(curve, boot.n = 10)
    expect_true(res$power >= 0 && res$power <= 1)
  }
  expect_true(power.roc.test(r.s100b.partial, power = 0.9, boot.n = 10)$ncases >= 0)
  # The power of roc.test, against the area under the diagonal
  for (curve in list(r.s100b.partial, r.s100b.partial2, r.s100b.percent.partial1)) {
    set.seed(42)
    z <- unname(roc.test(curve, boot.n = 10)$statistic)
    set.seed(42)
    expect_equal(power.roc.test(curve, boot.n = 10)$power, pnorm(abs(z) - qnorm(0.975)))
  }
  expect_true(power.roc.test(r.s100b, reuse.auc = FALSE, partial.auc = c(1, 0.8), boot.n = 10)$power <= 1)
  # Obuchowski et al. (2004) is for the full AUC
  expect_error(power.roc.test(r.s100b.partial, method = "obuchowski"), "only available for the full AUC")
  expect_error(power.roc.test(auc(r.s100b, partial.auc = c(1, 0.9)), power = 0.9, method = "obuchowski"), "only available for the full AUC")
  # The auc object of a partial AUC as the 'auc' of the numeric method
  expect_error(power.roc.test(ncases = 41, ncontrols = 72, auc = auc(r.s100b, partial.auc = c(1, 0.9))), "only available for the full AUC")
  expect_error(power.roc.test(power = 0.9, auc = auc(r.s100b.percent, partial.auc = c(90, 99))), "only available for the full AUC")
  expect_error(power.roc.test(power = 0.9, auc = auc(r.s100b, partial.auc = c(1, 0.8))), "only available for the full AUC")
  corrected <- auc(r.s100b, partial.auc = c(1, 0.8), partial.auc.correct = TRUE)
  expect_error(power.roc.test(power = 0.9, auc = corrected), "only available for the full AUC")
  # Full AUC still works, also when recomputed
  expect_equal(power.roc.test(r.s100b, reuse.auc = FALSE)$power, power.roc.test(r.s100b)$power)
  # Plain numbers and full auc objects are unchanged
  expect_equal(power.roc.test(auc = 0.16, power = 0.9)$ncases, 12.262971, tolerance = 1e-6)
  expect_equal(
    power.roc.test(power = 0.9, auc = auc(r.s100b))$ncases,
    power.roc.test(auc = as.numeric(r.s100b$auc), power = 0.9)$ncases
  )
  expect_equal(
    power.roc.test(r.s100b, power = 0.9, method = "obuchowski")$ncases,
    power.roc.test(auc = as.numeric(r.s100b$auc), power = 0.9, kappa = 72 / 41)$ncases
  )
})

test_that("Obuchowski variance and covariance use the binormal A and B parameters", {
  # Binormal data: controls ~ N(0, 1), cases ~ N(2, 2), so that
  # qnorm(TPR) = A + B * qnorm(FPR) with A = 2 / 2 = 1 and B = 1 / 2.
  controls <- qnorm(ppoints(60))
  cases <- 2 + 2 * qnorm(ppoints(60))
  r <- roc(controls = controls, cases = cases, direction = "<", quiet = TRUE)
  rp <- auc(r, partial.auc = c(1, 0.8))
  # Ratios to the formulas with the true parameters (relative tolerance)
  expect_equal(
    var(r, method = "obuchowski") / (pROC:::var_params_obuchowski(1, 0.5, 1) / 60),
    1,
    tolerance = 0.05
  )
  expect_equal(
    var(rp, method = "obuchowski") / (pROC:::var_params_obuchowski(1, 0.5, 1, 0.2, 0) / 60),
    1,
    tolerance = 0.05
  )
  expect_equal(
    cov(rp, rp, method = "obuchowski", paired = TRUE) / (pROC:::cov_params_obuchowski(1, 0.5, 1, 0.5, 1, 1, 1, 0.2, 0, 0.2, 0) / 60),
    1,
    tolerance = 0.05
  )
})

test_that("power.roc.test uses the covariance under the null hypothesis with Obuchowski", {
  # Obuchowski & McClish (1997) / DESIGNROC: V0 = 2 * V(A1, B1) - 2 * C(A1, B1, A1, B1)
  p <- list(A1 = 1.5, B1 = 1, A2 = 1, B2 = 1, rn = 0.5, ra = 0.5, delta = pnorm(1.5 / sqrt(2)) - pnorm(1 / sqrt(2)))
  v1 <- pROC:::var_params_obuchowski(p$A1, p$B1, 1)
  v2 <- pROC:::var_params_obuchowski(p$A2, p$B2, 1)
  c0 <- pROC:::cov_params_obuchowski(p$A1, p$B1, p$A1, p$B1, p$rn, p$ra, 1)
  ca <- pROC:::cov_params_obuchowski(p$A1, p$B1, p$A2, p$B2, p$rn, p$ra, 1)
  v0 <- 2 * v1 - 2 * c0
  va <- v1 + v2 - 2 * ca
  expected <- (qnorm(0.975) * sqrt(v0) + qnorm(0.8) * sqrt(va))^2 / p$delta^2
  expect_equal(power.roc.test(p, power = 0.8)$ncases, expected)
  expect_equal(expected, 118.5139, tolerance = 1e-6) # DESIGNROC: 118.535 (single precision)
  # Same with ROC curves: null covariance from the binormal parameters of roc1
  res <- power.roc.test(r.ndka, r.wfns, power = 0.9, method = "obuchowski")
  n <- length(r.ndka$cases)
  v1 <- var(r.ndka, method = "obuchowski") * n
  v2 <- var(r.wfns, method = "obuchowski") * n
  ca <- cov(r.ndka, r.wfns, method = "obuchowski") * n
  c0 <- pROC:::cov0.roc.obuchowski(r.ndka, r.wfns)
  v0 <- 2 * v1 - 2 * c0
  va <- v1 + v2 - 2 * ca
  delta <- as.numeric(r.ndka$auc - r.wfns$auc)
  expect_equal(res$ncases, (qnorm(0.975) * sqrt(v0) + qnorm(0.9) * sqrt(va))^2 / delta^2)
})

test_that("power.roc.test with two ROC curves computes the variance at the requested kappa", {
  skip_on_cran()
  observed.kappa <- length(r.s100b$controls) / length(r.s100b$cases)
  expect_equal(
    power.roc.test(r.s100b, r.ndka, power = 0.9, kappa = observed.kappa),
    power.roc.test(r.s100b, r.ndka, power = 0.9)
  )
  # DeLong: n_cases * var = var(X) + var(Y) / kappa
  V1 <- pROC:::delongPlacements(r.s100b)
  V2 <- pROC:::delongPlacements(r.ndka)
  delta <- as.numeric(r.s100b$auc - r.ndka$auc)
  for (kappa in c(0.25, 4)) {
    var1 <- var(V1$X) + var(V1$Y) / kappa
    var2 <- var(V2$X) + var(V2$Y) / kappa
    cov12 <- cov(V1$X, V2$X) + cov(V1$Y, V2$Y) / kappa
    va <- var1 + var2 - 2 * cov12
    res <- power.roc.test(r.s100b, r.ndka, power = 0.9, kappa = kappa)
    expect_equal(res$ncases, (qnorm(0.975) + qnorm(0.9))^2 * va / delta^2)
    expect_equal(res$ncontrols, kappa * res$ncases)
  }
  # More controls per case need fewer cases
  ncases <- sapply(c(0.25, 1, 4), function(kappa) power.roc.test(r.s100b, r.ndka, power = 0.9, kappa = kappa)$ncases)
  expect_true(all(diff(ncases) < 0))
  ncases <- sapply(c(0.25, 1, 4), function(kappa) power.roc.test(r.s100b, r.ndka, power = 0.9, kappa = kappa, method = "obuchowski")$ncases)
  expect_true(all(diff(ncases) < 0))
})

test_that("power.roc.test warns that kappa does not enter the bootstrap variance", {
  skip_on_cran()
  set.seed(42)
  expect_warning(
    power.roc.test(r.s100b, r.ndka, power = 0.9, kappa = 4, method = "bootstrap", boot.n = 10),
    "'kappa' cannot be taken into account"
  )
})

test_that("power.roc.test with two ROC curves returns NA with a single case", {
  # The DeLong variance is undefined (NA) with one case or control
  resp <- c(0, 1, 0, 0)
  r1 <- roc(resp, c(0.1, 0.25, 0.2, 0.3), direction = "<", quiet = TRUE)
  r2 <- roc(resp, c(0.3, 0.25, 0.1, 0.2), direction = "<", quiet = TRUE)
  expect_true(is.na(power.roc.test(r1, r2, power = 0.8)$ncases))
  expect_true(is.na(power.roc.test(r1, r2)$power))
  expect_true(is.na(power.roc.test(r1, r2, power = 0.8, sig.level = NULL)$sig.level))
  expect_true(is.na(power.roc.test(r1, r2, power = 0.8, kappa = 2)$ncases))
})

test_that("power.roc.test names the missing arguments", {
  skip_on_cran()
  pl <- list(A1 = 2.6, B1 = 1, A2 = 1.9, B2 = 1, rn = 0.6, ra = 0.6, delta = 0.037)
  # neither power nor sample size: auc is given (numeric) or does not exist (list)
  expect_error(power.roc.test(auc = 0.8), "'power' or 'ncontrols' and 'ncases' (or one of these with 'kappa') must be provided.", fixed = TRUE)
  expect_error(power.roc.test(pl), "'power' or 'ncontrols' and 'ncases' (or one of these with 'kappa') must be provided.", fixed = TRUE)
  # incomplete sample size without kappa
  expect_error(power.roc.test(auc = 0.8, ncases = 10, kappa = NULL), "'ncontrols' and 'ncases' (or one of these with 'kappa') must be provided.", fixed = TRUE)
  expect_error(power.roc.test(pl, ncases = 10, kappa = NULL), "'ncontrols' and 'ncases' (or one of these with 'kappa') must be provided.", fixed = TRUE)
  expect_error(power.roc.test(auc = 0.8, ncases = 10, kappa = NULL, power = 0.8, sig.level = NULL), "'ncontrols' and 'ncases' (or one of these with 'kappa') must be provided.", fixed = TRUE)
  expect_error(power.roc.test(pl, ncases = 10, kappa = NULL, power = 0.8, sig.level = NULL), "'ncontrols' and 'ncases' (or one of these with 'kappa') must be provided.", fixed = TRUE)
  # the AUC can be determined without it
  expect_error(power.roc.test(power = 0.8), "'ncontrols' and 'ncases' (or one of these with 'kappa') or 'auc1' must be provided.", fixed = TRUE)
})

test_that("power.roc.test rejects missing or vector arguments", {
  skip_on_cran()
  expect_error(power.roc.test(auc = 0.8, ncases = NA, ncontrols = 50), "'ncases' must be a single positive number", fixed = TRUE)
  expect_error(power.roc.test(auc = 0.8, ncases = 40, ncontrols = c(50, 60)), "'ncontrols' must be a single positive number", fixed = TRUE)
  expect_error(power.roc.test(auc = 0.8, ncases = 40, kappa = NA), "'kappa' must be a single positive number", fixed = TRUE)
  expect_error(power.roc.test(auc = 0.8, ncases = 40, ncontrols = 50, sig.level = NA), "'sig.level' must be a single number ranging from 0 to 1", fixed = TRUE)
  expect_error(power.roc.test(auc = 0.8, power = c(0.8, 0.9)), "'power' must be a single number ranging from 0 to 1", fixed = TRUE)
  expect_error(power.roc.test(r.s100b, kappa = NA), "'kappa' must be a single positive number", fixed = TRUE)
  expect_error(power.roc.test(r.s100b, sig.level = NA), "'sig.level' must be a single number ranging from 0 to 1", fixed = TRUE)
  expect_error(power.roc.test(r.s100b, r.ndka, power = NA), "'power' must be a single number ranging from 0 to 1", fixed = TRUE)
  for (kappa in list(NA, c(1, 2), -1)) {
    expect_error(power.roc.test(r.s100b, r.ndka, power = 0.9, kappa = kappa), "'kappa' must be a single positive number", fixed = TRUE)
  }
  parslist <- list(A1 = 2.6, B1 = 1, A2 = 1.9, B2 = 1, rn = 0.6, ra = 0.6, delta = 0.037, FPR11 = 0, FPR12 = 0.2, FPR21 = 0, FPR22 = 0.2)
  expect_error(power.roc.test(parslist, ncases = NA, power = 0.9), "'ncases' must be a single positive number", fixed = TRUE)
  # A logical is a number, as in base R arithmetic
  expect_identical(power.roc.test(auc = 0.8, ncases = 40, ncontrols = 50, sig.level = TRUE)$power, power.roc.test(auc = 0.8, ncases = 40, ncontrols = 50, sig.level = 1)$power)
})

# Two curves on bivariate binormal data: controls N(0, 1) and cases
# N(sqrt(2) * qnorm(auc), 1) for each test, with correlation rho between the
# two tests within each class. No random numbers: the normal quantiles, and
# for the independent part of z2 a fixed permutation of them (uncorrelated)
binormal.rocs <- function(n, auc1, auc2, rho) {
  z1 <- qnorm(ppoints(n))
  z2 <- rho * z1 + sqrt(1 - rho^2) * z1[(seq_len(n) * 7919) %% n + 1]
  draw <- function(mu) {
    cbind(z1 + mu[1], z2 + mu[2])
  }
  controls <- draw(c(0, 0))
  cases <- draw(sqrt(2) * qnorm(c(auc1, auc2)))
  list(
    roc(controls = controls[, 1], cases = cases[, 1], direction = "<", quiet = TRUE),
    roc(controls = controls[, 2], cases = cases[, 2], direction = "<", quiet = TRUE)
  )
}

test_that("power.roc.test with DeLong reproduces Jung (2024)", {
  skip_on_cran()
  # Jung SH (2024), Pharmaceutical Statistics 23:557-569, Table 3: total
  # sample size N for gamma = 0.5 (as many cases as controls), power 0.8 and
  # two-sided alpha = 0.05, for the test of Eqs. 3-5. Large samples estimate
  # the variance of the AUC difference.
  r <- binormal.rocs(20000, 0.60, 0.75, 0.3)
  expect_equal(2 * power.roc.test(r[[1]], r[[2]], power = 0.8, paired = TRUE)$ncases, 139, tolerance = 0.05)
  r <- binormal.rocs(20000, 0.70, 0.85, 0.6)
  expect_equal(2 * power.roc.test(r[[1]], r[[2]], power = 0.8, paired = TRUE)$ncases, 69, tolerance = 0.05)
})

test_that("power.roc.test with DeLong does not depend on the order of the curves", {
  for (args in list(list(power = 0.9), list(), list(power = 0.9, sig.level = NULL))) {
    res12 <- do.call(power.roc.test, c(list(r.wfns, r.s100b), args))
    res21 <- do.call(power.roc.test, c(list(r.s100b, r.wfns), args))
    expect_equal(res12[c("ncases", "power", "sig.level")], res21[c("ncases", "power", "sig.level")])
  }
  expect_equal(power.roc.test(r.wfns, r.s100b, power = 0.9)$ncases, 88.2866617, tolerance = 1e-9)
})

test_that("power.roc.test with DeLong is finite when the better, correlated curve is roc1", {
  skip_on_cran()
  # 1.19.1 gave NaN ("NaNs produced"): its null variance was negative
  r <- binormal.rocs(100, 0.95, 0.80, 0.9)
  expect_no_warning(res <- power.roc.test(r[[1]], r[[2]], power = 0.8, paired = TRUE))
  expect_true(is.finite(res$ncases))
  expect_no_warning(res <- power.roc.test(r[[1]], r[[2]], paired = TRUE))
  expect_true(is.finite(res$power))
})

test_that("power.roc.test takes auc objects as their curves", {
  # One curve: the AUC and the sample size of the curve
  expect_equal(power.roc.test(auc(r.s100b)), power.roc.test(r.s100b))
  expect_equal(power.roc.test(auc(r.s100b), power = 0.9), power.roc.test(r.s100b, power = 0.9))
  # Two curves, as auc objects or mixed with a curve: 1.19.1 read the
  # second auc as 'ncontrols' and returned a one-curve power
  ref <- power.roc.test(r.s100b, r.ndka)
  expect_equal(unclass(power.roc.test(auc(r.s100b), auc(r.ndka))), unclass(ref))
  expect_equal(unclass(power.roc.test(auc(r.s100b), r.ndka)), unclass(ref))
  expect_equal(unclass(power.roc.test(r.s100b, auc(r.ndka))), unclass(ref))
  expect_equal(power.roc.test(auc(r.s100b), auc(r.ndka))$power, 0.2846123, tolerance = 1e-6)
})

test_that("power.roc.test works with one binormal smoothed curve", {
  s <- smooth(r.s100b)
  res <- power.roc.test(s)
  expect_equal(as.numeric(res$auc), as.numeric(s$auc))
  # The sample size of the curve that was smoothed
  expect_equal(res$ncases, length(r.s100b$cases))
  expect_equal(res$ncontrols, length(r.s100b$controls))
  # The power of roc.test(s), with the ML variance
  z <- unname(roc.test(s)$statistic)
  expect_equal(res$power, pnorm(z - qnorm(0.975)))
  expect_equal(res$power, 0.9946889, tolerance = 1e-6)
  expect_equal(power.roc.test(s, method = "ml"), res)
  expect_equal(power.roc.test(auc(s)), res)
  expect_equal(power.roc.test(smooth(r.s100b.percent))$power, res$power)
  # Each parameter is solved from the others
  expect_equal(power.roc.test(s, power = res$power)$ncases, res$ncases)
  expect_equal(power.roc.test(s, power = res$power, sig.level = NULL)$sig.level, 0.05)
  # The ML variance cannot be computed for another kappa
  expect_warning(
    res.kappa <- power.roc.test(s, power = 0.9, kappa = 1),
    "'kappa' cannot be taken into account in the variance"
  )
  expect_equal(res.kappa$ncases, power.roc.test(s, power = 0.9)$ncases)
  expect_equal(res.kappa$ncontrols, res.kappa$ncases)
})

test_that("power.roc.test works with two binormal smoothed curves", {
  skip_slow()
  s1 <- smooth(r.s100b)
  s2 <- smooth(r.ndka)
  expect_message(res <- power.roc.test(s1, s2), "Setting paired: TRUE")
  expect_equal(res$ncases, length(r.s100b$cases))
  expect_equal(res$ncontrols, length(r.s100b$controls))
  # The power of roc.test(s1, s2), which compares the AUCs of the paired fit
  rt <- roc.test(s1, s2, paired = TRUE)
  expect_equal(as.numeric(res$auc1), rt$estimate[[1]])
  expect_equal(as.numeric(res$auc2), rt$estimate[[2]])
  expect_equal(res$power, pnorm(rt$statistic[[1]] - qnorm(0.975)))
  expect_equal(res$power, 0.3550417, tolerance = 1e-6)
  expect_equal(
    power.roc.test(s1, s2, alternative = "one.sided", paired = TRUE)$power,
    pnorm(rt$statistic[[1]] - qnorm(0.95))
  )
  # The same test with the curves in the other order
  expect_equal(power.roc.test(s2, s1, paired = TRUE)$power, res$power)
  expect_equal(power.roc.test(s1, s2, method = "ml", paired = TRUE), res)
  # auc objects, percent, arguments given by name
  expect_equal(power.roc.test(auc(s1), auc(s2), paired = TRUE), res)
  expect_equal(power.roc.test(roc2 = s2, roc1 = s1, paired = TRUE), res)
  expect_equal(power.roc.test(smooth(r.s100b.percent), smooth(r.ndka.percent), paired = TRUE)$power, res$power)
  # Each parameter is solved from the others
  expect_equal(power.roc.test(s1, s2, power = res$power, paired = TRUE)$ncases, res$ncases)
  expect_equal(power.roc.test(s1, s2, power = res$power, sig.level = NULL, paired = TRUE)$sig.level, 0.05)
  # The ML variance cannot be computed for another kappa
  expect_warning(
    res.kappa <- power.roc.test(s1, s2, power = 0.9, kappa = 1, paired = TRUE),
    "'kappa' cannot be taken into account in the variance"
  )
  expect_equal(res.kappa$ncases, power.roc.test(s1, s2, power = 0.9, paired = TRUE)$ncases)
  expect_equal(res.kappa$ncontrols, res.kappa$ncases)
})

test_that("power.roc.test with smoothed curves with different missing values follows roc.test", {
  skip_slow()
  ndka <- aSAH$ndka
  ndka[1:5] <- NA
  s1 <- smooth(r.s100b)
  s2 <- smooth(roc(aSAH$outcome, ndka, quiet = TRUE))
  # ML: the paired fit to all the observations, without re-pairing
  res <- power.roc.test(s1, s2, paired = TRUE)
  rt <- roc.test(s1, s2, paired = TRUE)
  expect_equal(res$power, pnorm(rt$statistic[[1]] - qnorm(0.975)))
  expect_equal(as.numeric(res$auc1), rt$estimate[[1]])
  expect_equal(as.numeric(res$auc2), rt$estimate[[2]])
  # The observations in either curve
  expect_equal(res$ncases, length(r.s100b$cases))
  expect_equal(res$ncontrols, length(r.s100b$controls))
  res21 <- power.roc.test(s2, s1, paired = TRUE)
  expect_equal(res21[c("ncases", "ncontrols", "power")], res[c("ncases", "ncontrols", "power")])
  # Each parameter is solved from the others
  size <- power.roc.test(s1, s2, power = res$power, paired = TRUE)
  expect_equal(size$ncases, res$ncases)
  expect_equal(size$ncontrols, res$ncontrols)
  expect_equal(power.roc.test(s1, s2, power = res$power, sig.level = NULL, paired = TRUE)$sig.level, 0.05)
  # Bootstrap: all the observations, as ML
  set.seed(42)
  z <- unname(roc.test(s1, s2, method = "bootstrap", boot.n = 10, paired = TRUE)$statistic)
  set.seed(42)
  res <- power.roc.test(s1, s2, method = "bootstrap", boot.n = 10, paired = TRUE)
  expect_equal(res$power, pnorm(z - qnorm(0.975)))
  expect_equal(res$ncases, length(r.s100b$cases))
  expect_equal(res$ncontrols, length(r.s100b$controls))
})

test_that("power.roc.test bootstraps the other smoothed curves", {
  s1 <- smooth(r.s100b, method = "density")
  s2 <- smooth(r.ndka, method = "density")
  # One curve: the power of roc.test
  set.seed(42)
  z <- unname(roc.test(s1, boot.n = 10)$statistic)
  set.seed(42)
  res <- power.roc.test(s1, boot.n = 10)
  expect_equal(res$power, pnorm(z - qnorm(0.975)))
  expect_equal(res$ncases, length(r.s100b$cases))
  # Two curves
  set.seed(42)
  z <- unname(roc.test(s1, s2, boot.n = 10, paired = TRUE)$statistic)
  set.seed(42)
  res <- power.roc.test(s1, s2, boot.n = 10, paired = TRUE)
  expect_equal(res$power, pnorm(z - qnorm(0.975)))
  expect_equal(res$ncases, length(r.s100b$cases))
  skip_slow()
  # A smoothed curve with an empirical curve, in any order, and as auc objects
  for (curves in list(list(s1, r.ndka), list(r.s100b, s2), list(auc(s1), r.ndka), list(r.s100b, auc(s2)))) {
    expect_warning(
      res <- power.roc.test(curves[[1]], curves[[2]], boot.n = 10, paired = TRUE),
      "Different smoothing parameters"
    )
    expect_equal(res$ncases, length(r.s100b$cases))
    expect_equal(res$ncontrols, length(r.s100b$controls))
  }
  # Partial AUC of a binormal smoothed curve
  res <- power.roc.test(auc(smooth(r.s100b), partial.auc = c(1, 0.8)), boot.n = 10)
  expect_equal(res$ncases, length(r.s100b$cases))
  # The bootstrap variance cannot be computed for another kappa
  expect_warning(
    power.roc.test(s1, power = 0.9, kappa = 1, boot.n = 10),
    "'kappa' cannot be taken into account in the variance"
  )
  expect_warning(
    power.roc.test(s1, s2, power = 0.9, kappa = 1, boot.n = 10, paired = TRUE),
    "'kappa' cannot be taken into account in the variance"
  )
})

test_that("power.roc.test refuses the methods that var and cov refuse for smoothed curves", {
  skip_on_cran()
  s1 <- smooth(r.s100b)
  s2 <- smooth(r.ndka)
  for (method in c("delong", "obuchowski")) {
    msg <- "not supported for smoothed ROCs"
    expect_error(power.roc.test(s1, method = method), msg, fixed = TRUE)
    expect_error(power.roc.test(auc(s1), method = method), msg, fixed = TRUE)
    expect_error(power.roc.test(s1, s2, method = method, paired = TRUE), msg, fixed = TRUE)
    # With an empirical curve: after the warning of cov
    expect_warning(
      expect_error(power.roc.test(s1, r.ndka, method = method, paired = TRUE), msg, fixed = TRUE),
      "Different smoothing parameters"
    )
  }
  # ML is for the full AUC of binormal and proper smoothed curves
  msg <- "The ML method is only supported"
  expect_error(power.roc.test(r.s100b, method = "ml"), msg, fixed = TRUE)
  expect_error(power.roc.test(r.s100b, r.ndka, method = "ml", paired = TRUE), msg, fixed = TRUE)
  expect_error(power.roc.test(smooth(r.s100b, method = "density"), method = "ml"), msg, fixed = TRUE)
  expect_error(power.roc.test(auc(s1, partial.auc = c(1, 0.8)), method = "ml"), msg, fixed = TRUE)
  # Corrected partial AUCs, as with empirical curves
  corrected <- auc(s1, partial.auc = c(1, 0.8), partial.auc.correct = TRUE)
  expect_error(power.roc.test(corrected), "Cannot compute power with corrected partial AUCs", fixed = TRUE)
})

test_that("power.roc.test errors on curves built from numeric densities", {
  skip_on_cran()
  x <- seq(-5, 6, length.out = 512)
  numeric.density <- roc(density.controls = dnorm(x), density.cases = dnorm(x, 1))
  msg <- "Cannot compute the power of ROC curves smoothed with numeric density.controls and density.cases."
  expect_error(power.roc.test(numeric.density), msg, fixed = TRUE)
  expect_error(power.roc.test(numeric.density, r.ndka), msg, fixed = TRUE)
  expect_error(power.roc.test(r.ndka, numeric.density, paired = TRUE), msg, fixed = TRUE)
})

test_that("power.roc.test explains that an auc object given as 'auc' is a curve", {
  skip_on_cran()
  expect_error(power.roc.test(auc = auc(r.s100b), power = 0.9), "as.numeric()", fixed = TRUE)
})

test_that("power.roc.test uses the partial AUC of auc objects", {
  pauc1 <- auc(r.s100b, partial.auc = c(1, 0.9))
  pauc2 <- auc(r.ndka, partial.auc = c(1, 0.9))
  res.auc <- power.roc.test(pauc1, pauc2, method = "obuchowski")
  res.roc <- power.roc.test(r.s100b.partial, r.ndka.partial, method = "obuchowski")
  expect_equal(res.auc$power, res.roc$power)
  expect_equal(as.numeric(res.auc$auc1), as.numeric(pauc1))
})

# Two unpaired curves, with different numbers of cases and controls
u.s100b <- roc(aSAH$outcome[1:60], aSAH$s100b[1:60], quiet = TRUE)
u.ndka <- roc(aSAH$outcome[61:113], aSAH$ndka[61:113], quiet = TRUE)

test_that("power.roc.test of unpaired curves is the power of the unpaired roc.test", {
  expect_message(res <- power.roc.test(u.s100b, u.ndka), "Setting paired: FALSE")
  z <- roc.test(u.s100b, u.ndka, paired = FALSE)$statistic[[1]]
  expect_equal(res$power, pnorm(z - qnorm(0.975)))
  expect_equal(res$power, 0.289806, tolerance = 1e-6)
  # The numbers of each curve
  expect_identical(res$ncases, c(20L, 21L))
  expect_identical(res$ncontrols, c(40L, 32L))
  expect_equal(as.numeric(res$auc1), as.numeric(u.s100b$auc))
  expect_equal(as.numeric(res$auc2), as.numeric(u.ndka$auc))
  expect_equal(
    power.roc.test(u.s100b, u.ndka, alternative = "one.sided", paired = FALSE)$power,
    pnorm(z - qnorm(0.95))
  )
  # The same test with the curves in the other order
  res21 <- power.roc.test(u.ndka, u.s100b, paired = FALSE)
  expect_equal(res21$power, res$power)
  expect_identical(res21$ncases, c(21L, 20L))
  # auc objects, percent
  expect_equal(unclass(power.roc.test(auc(u.s100b), auc(u.ndka), paired = FALSE)), unclass(res))
  u.s100b.percent <- roc(aSAH$outcome[1:60], aSAH$s100b[1:60], percent = TRUE, quiet = TRUE)
  u.ndka.percent <- roc(aSAH$outcome[61:113], aSAH$ndka[61:113], percent = TRUE, quiet = TRUE)
  expect_equal(power.roc.test(u.s100b.percent, u.ndka.percent, paired = FALSE)$power, res$power)
  # The significance level is solved from the power
  expect_equal(power.roc.test(u.s100b, u.ndka, power = res$power, sig.level = NULL, paired = FALSE)$sig.level, 0.05)
  # Paired curves tested as unpaired: one number of cases and controls
  res <- power.roc.test(r.s100b, r.ndka, paired = FALSE)
  expect_equal(res$power, pnorm(roc.test(r.s100b, r.ndka, paired = FALSE)$statistic[[1]] - qnorm(0.975)))
  expect_identical(res$ncases, length(r.s100b$cases))
  expect_identical(res$ncontrols, length(r.s100b$controls))
  expect_equal(power.roc.test(r.s100b, r.ndka, power = res$power, paired = FALSE)$ncases, res$ncases)
  # The numbers of each curve when only those of the controls differ
  good <- which(aSAH$outcome == "Good")
  poor <- which(aSAH$outcome == "Poor")
  r1 <- roc(aSAH$outcome[c(good[1:40], poor[1:20])], aSAH$s100b[c(good[1:40], poor[1:20])], quiet = TRUE)
  r2 <- roc(aSAH$outcome[c(good[41:72], poor[21:40])], aSAH$ndka[c(good[41:72], poor[21:40])], quiet = TRUE)
  res <- power.roc.test(r1, r2, paired = FALSE)
  expect_identical(res$ncases, c(20L, 20L))
  expect_identical(res$ncontrols, c(40L, 32L))
  # Deprecated arguments still warn
  expect_warning(power.roc.test(u.s100b, u.ndka, method = "obuchowski", parallel = TRUE, paired = FALSE), "'parallel' is deprecated")
})

test_that("power.roc.test of unpaired curves warns about a perfect curve as var does", {
  skip_on_cran()
  perfect1 <- roc(rep(0:1, each = 10), 1:20, quiet = TRUE)
  perfect2 <- roc(rep(0:1, each = 12), 1:24, quiet = TRUE)
  msg <- "var() of a ROC curve with AUC == 1 is always 0 and can be misleading."
  expect_warning(res <- power.roc.test(perfect1, u.ndka, paired = FALSE), msg, fixed = TRUE)
  expect_equal(res$power, pnorm(roc.test(perfect1, u.ndka, paired = FALSE)$statistic[[1]] - qnorm(0.975)))
  expect_warning(res <- power.roc.test(perfect1, perfect2, paired = FALSE), msg, fixed = TRUE)
  expect_identical(res$power, NaN)
  expect_no_warning(power.roc.test(u.s100b, u.ndka, paired = FALSE))
  # The curve that is tested: a smoothed curve of a perfect one has a variance
  perfect <- roc(controls = seq(-2, 2, length.out = 15), cases = seq(2.5, 6.5, length.out = 15), quiet = TRUE)
  expect_no_warning(power.roc.test(
    smooth(perfect, method = "density"), smooth(u.ndka, method = "density"),
    boot.n = 10, paired = FALSE
  ))
})

test_that("power.roc.test of unpaired curves uses the method of roc.test", {
  power_of <- function(roc.test) pnorm(abs(roc.test$statistic[[1]]) - qnorm(0.975))
  # ML for binormal smoothed curves
  s1 <- smooth(u.s100b)
  s2 <- smooth(u.ndka)
  res <- power.roc.test(s1, s2, paired = FALSE)
  rt <- roc.test(s1, s2, paired = FALSE)
  expect_equal(res$power, power_of(rt))
  expect_equal(c(as.numeric(res$auc1), as.numeric(res$auc2)), unname(rt$estimate))
  expect_identical(res$ncases, c(20L, 21L))
  expect_equal(power.roc.test(s1, s2, method = "ml", paired = FALSE), res)
  expect_equal(power.roc.test(auc(s1), auc(s2), paired = FALSE), res)
  # The methods that roc.test and var refuse
  expect_error(power.roc.test(u.s100b, u.ndka, method = "ml", paired = FALSE), "The ML method is only supported", fixed = TRUE)
  expect_error(power.roc.test(s1, s2, method = "delong", paired = FALSE), "not supported for smoothed ROCs", fixed = TRUE)
  expect_error(power.roc.test(s1, s2, method = "obuchowski", paired = FALSE), "not supported for smoothed ROCs", fixed = TRUE)
  expect_error(
    power.roc.test(auc(u.s100b, partial.auc = c(1, 0.8)), u.ndka, method = "delong", paired = FALSE),
    "not supported for partial AUC",
    fixed = TRUE
  )
  expect_error(power.roc.test(u.s100b, u.ndka, paired = TRUE), "'paired = TRUE' cannot be applied to unpaired ROC curves.", fixed = TRUE)
  skip_on_cran()
  # Bootstrap: the variances of the resampling of roc.test, without the
  # covariance of the resampled AUCs
  # (partial AUC, other smoothings, a smoothed curve with an empirical one)
  power_of_resampled <- function(roc.test, cov) {
    rv <- attr(cov, "resampled.values")
    z <- abs(diff(roc.test$estimate)[[1]]) / sqrt(var(rv[1, ]) + var(rv[2, ]))
    pnorm(z - qnorm(0.975))
  }
  d1 <- smooth(u.s100b, method = "density")
  d2 <- smooth(u.ndka, method = "density")
  for (curves in list(
    list(u.s100b, u.ndka, method = "bootstrap"),
    list(auc(u.s100b, partial.auc = c(1, 0.8)), auc(u.ndka, partial.auc = c(1, 0.8))),
    list(d1, d2)
  )) {
    set.seed(42)
    rt <- do.call(roc.test, c(curves, list(boot.n = 10, paired = FALSE)))
    set.seed(42)
    cv <- do.call(cov, c(list(curves[1:2]), curves[-(1:2)], list(boot.n = 10, boot.return = TRUE, paired = FALSE)))
    set.seed(42)
    res <- do.call(power.roc.test, c(curves, list(boot.n = 10, paired = FALSE)))
    expect_equal(res$power, power_of_resampled(rt, cv))
    expect_identical(res$ncases, c(20L, 21L))
  }
  set.seed(42)
  expect_warning(rt <- roc.test(s1, u.ndka, boot.n = 10, paired = FALSE), "Different smoothing parameters")
  set.seed(42)
  expect_warning(
    cv <- cov(list(s1, u.ndka), boot.n = 10, boot.return = TRUE, paired = FALSE),
    "Different smoothing parameters"
  )
  set.seed(42)
  expect_warning(res <- power.roc.test(s1, u.ndka, boot.n = 10, paired = FALSE), "Different smoothing parameters")
  expect_equal(res$power, power_of_resampled(rt, cv))
})

test_that("power.roc.test of unpaired curves works with percent and every method", {
  skip_on_cran()
  u.s100b.percent <- roc(aSAH$outcome[1:60], aSAH$s100b[1:60], percent = TRUE, quiet = TRUE)
  u.ndka.percent <- roc(aSAH$outcome[61:113], aSAH$ndka[61:113], percent = TRUE, quiet = TRUE)
  # ML
  expect_equal(
    power.roc.test(smooth(u.s100b.percent), smooth(u.ndka.percent), paired = FALSE)$power,
    power.roc.test(smooth(u.s100b), smooth(u.ndka), paired = FALSE)$power
  )
  # Bootstrap
  set.seed(42)
  res.percent <- power.roc.test(u.s100b.percent, u.ndka.percent, method = "bootstrap", boot.n = 10, paired = FALSE)
  set.seed(42)
  res <- power.roc.test(u.s100b, u.ndka, method = "bootstrap", boot.n = 10, paired = FALSE)
  expect_equal(res.percent$power, res$power)
  # Obuchowski
  expect_equal(
    power.roc.test(u.s100b.percent, u.ndka.percent, method = "obuchowski", paired = FALSE)$power,
    power.roc.test(u.s100b, u.ndka, method = "obuchowski", paired = FALSE)$power
  )
  expect_equal(
    power.roc.test(u.s100b.percent, u.ndka.percent, method = "obuchowski", power = 0.9, paired = FALSE)$ncases,
    power.roc.test(u.s100b, u.ndka, method = "obuchowski", power = 0.9, paired = FALSE)$ncases
  )
})

test_that("power.roc.test of unpaired proper binormal curves uses ML", {
  skip_slow()
  skip_if_not_installed("mvtnorm")
  s1 <- smooth(u.s100b, method = "proper")
  s2 <- smooth(u.ndka, method = "proper")
  z <- roc.test(s1, s2, paired = FALSE)$statistic[[1]]
  expect_equal(power.roc.test(s1, s2, paired = FALSE)$power, pnorm(z - qnorm(0.975)))
  # The sample size: the variance per case of each curve
  expect_warning(
    res <- power.roc.test(s1, s2, power = 0.9, paired = FALSE),
    "'kappa' cannot be taken into account in the variance"
  )
  va <- var(s1) * 20 + var(s2) * 21
  expect_equal(res$ncases, (qnorm(0.975) + qnorm(0.9))^2 * va / as.numeric(s1$auc - s2$auc)^2)
  expect_equal(res$ncontrols, 2 * res$ncases)
})

test_that("power.roc.test computes the sample size of unpaired curves", {
  # Obuchowski et al. (2004), Eq. 4 without covariance, for the same numbers
  # of cases and controls in each curve
  V1 <- pROC:::delongPlacements(u.s100b)
  V2 <- pROC:::delongPlacements(u.ndka)
  delta <- as.numeric(u.s100b$auc - u.ndka$auc)
  # kappa defaults to the ratio of roc1
  for (kappa in list(NULL, 0.5, 4)) {
    res <- power.roc.test(u.s100b, u.ndka, power = 0.9, kappa = kappa, paired = FALSE)
    if (is.null(kappa)) {
      kappa <- 2
    }
    # DeLong: n_cases * var = var(X) + var(Y) / kappa
    va <- var(V1$X) + var(V1$Y) / kappa + var(V2$X) + var(V2$Y) / kappa
    expect_equal(res$ncases, (qnorm(0.975) + qnorm(0.9))^2 * va / delta^2)
    expect_equal(res$ncontrols, kappa * res$ncases)
  }
  expect_equal(power.roc.test(u.s100b, u.ndka, power = 0.9, paired = FALSE)$ncases, 104.3298, tolerance = 1e-6)
  expect_equal(
    power.roc.test(u.ndka, u.s100b, power = 0.9, kappa = 2, paired = FALSE)$ncases,
    power.roc.test(u.s100b, u.ndka, power = 0.9, paired = FALSE)$ncases
  )
  # ML: the variance per case of each curve
  s1 <- smooth(u.s100b)
  s2 <- smooth(u.ndka)
  expect_warning(
    res <- power.roc.test(s1, s2, power = 0.9, paired = FALSE),
    "'kappa' cannot be taken into account in the variance"
  )
  va <- var(s1) * 20 + var(s2) * 21
  expect_equal(res$ncases, (qnorm(0.975) + qnorm(0.9))^2 * va / as.numeric(s1$auc - s2$auc)^2)
  expect_equal(res$ncontrols, 2 * res$ncases)
  # Bootstrap: the variance per case of each curve
  set.seed(42)
  expect_warning(
    res <- power.roc.test(u.s100b, u.ndka, power = 0.9, method = "bootstrap", boot.n = 10, paired = FALSE),
    "'kappa' cannot be taken into account in the variance"
  )
  set.seed(42)
  rv <- attr(cov(list(u.s100b, u.ndka), method = "bootstrap", boot.n = 10, boot.return = TRUE, paired = FALSE), "resampled.values")
  va <- var(rv[1, ]) * 20 + var(rv[2, ]) * 21
  expect_equal(res$ncases, (qnorm(0.975) + qnorm(0.9))^2 * va / delta^2)
  # No warning for curves with the ratio of 'kappa'
  set.seed(42)
  expect_no_warning(res <- power.roc.test(r.s100b, r.ndka, method = "bootstrap", boot.n = 10, paired = FALSE))
  set.seed(42)
  expect_no_warning(size <- power.roc.test(r.s100b, r.ndka, power = res$power, method = "bootstrap", boot.n = 10, paired = FALSE))
  expect_equal(size$ncases, res$ncases)
})

test_that("power.roc.test of unpaired curves works with Obuchowski variance", {
  skip_on_cran()
  # The parameters of the curves without correlation
  p1 <- pROC:::binormal_params_obuchowski(r.s100b)
  p2 <- pROC:::binormal_params_obuchowski(r.ndka)
  parslist <- list(
    A1 = p1[["A"]], B1 = p1[["B"]], A2 = p2[["A"]], B2 = p2[["B"]], rn = 0, ra = 0,
    delta = as.numeric(r.s100b$auc - r.ndka$auc)
  )
  expect_equal(
    power.roc.test(r.s100b, r.ndka, method = "obuchowski", paired = FALSE)$power,
    power.roc.test(parslist, ncases = 41, ncontrols = 72)$power
  )
  expect_equal(
    power.roc.test(r.s100b, r.ndka, method = "obuchowski", power = 0.9, sig.level = NULL, paired = FALSE)$sig.level,
    power.roc.test(parslist, ncases = 41, ncontrols = 72, power = 0.9, sig.level = NULL)$sig.level
  )
  for (kappa in c(72 / 41, 1)) {
    expect_equal(
      power.roc.test(r.s100b, r.ndka, method = "obuchowski", power = 0.9, kappa = kappa, paired = FALSE)$ncases,
      power.roc.test(parslist, power = 0.9, kappa = kappa)$ncases
    )
  }
  # Curves of different sizes: each variance for its curve, and under the
  # null hypothesis the parameters of roc1 for both
  p1 <- pROC:::binormal_params_obuchowski(u.s100b)
  p2 <- pROC:::binormal_params_obuchowski(u.ndka)
  v <- function(p, kappa) pROC:::var_params_obuchowski(p[["A"]], p[["B"]], kappa)
  va <- v(p1, 40 / 20) / 20 + v(p2, 32 / 21) / 21
  v0 <- v(p1, 40 / 20) / 20 + v(p1, 32 / 21) / 21
  delta <- abs(as.numeric(u.s100b$auc - u.ndka$auc))
  res <- power.roc.test(u.s100b, u.ndka, method = "obuchowski", paired = FALSE)
  expect_equal(res$power, pnorm((delta - qnorm(0.975) * sqrt(v0)) / sqrt(va)))
  expect_identical(res$ncases, c(20L, 21L))
  res <- power.roc.test(u.s100b, u.ndka, method = "obuchowski", power = 0.9, paired = FALSE)
  expect_equal(res$ncases, (qnorm(0.975) * sqrt(2 * v(p1, 2)) + qnorm(0.9) * sqrt(v(p1, 2) + v(p2, 2)))^2 / delta^2)
  res <- power.roc.test(u.s100b, u.ndka, method = "obuchowski", power = 0.9, kappa = 1, paired = FALSE)
  expect_equal(res$ncases, (qnorm(0.975) * sqrt(2 * v(p1, 1)) + qnorm(0.9) * sqrt(v(p1, 1) + v(p2, 1)))^2 / delta^2)
  expect_equal(res$ncontrols, res$ncases)
  res <- power.roc.test(u.s100b, u.ndka, method = "obuchowski", power = 0.9, sig.level = NULL, paired = FALSE)
  expect_equal(res$sig.level, 2 * pnorm((delta - qnorm(0.9) * sqrt(va)) / sqrt(v0), lower.tail = FALSE))
  expect_identical(res$ncases, c(20L, 21L))
  # Its null hypothesis is defined for one AUC specification
  expect_error(
    power.roc.test(auc(u.s100b, partial.auc = c(1, 0.8)), u.ndka, method = "obuchowski", paired = FALSE),
    "The FPR ranges of the two ROC curves must be identical.",
    fixed = TRUE
  )
  pauc1 <- auc(u.s100b, partial.auc = c(1, 0.8))
  pauc2 <- auc(u.ndka, partial.auc = c(1, 0.8))
  expect_equal(power.roc.test(pauc1, pauc2, method = "obuchowski", paired = FALSE)$power, 0.2861708, tolerance = 1e-6)
})

test_that("power.roc.test names the test of roc.test in its title", {
  title_of <- function(...) paste(roc.test(...)$method, "power calculation")
  s1 <- smooth(r.s100b)
  s2 <- smooth(r.ndka)
  # One curve
  expect_identical(power.roc.test(r.s100b)$method, title_of(r.s100b))
  expect_identical(power.roc.test(s1)$method, title_of(s1))
  expect_identical(
    power.roc.test(r.s100b, method = "bootstrap", boot.n = 10)$method,
    title_of(r.s100b, method = "bootstrap", boot.n = 10)
  )
  expect_identical(power.roc.test(r.s100b.partial1, boot.n = 10)$method, title_of(r.s100b.partial1, boot.n = 10))
  # Two curves, paired and unpaired
  for (paired in c(TRUE, FALSE)) {
    expect_identical(power.roc.test(r.s100b, r.ndka, paired = paired)$method, title_of(r.s100b, r.ndka, paired = paired))
    expect_identical(power.roc.test(s1, s2, paired = paired)$method, title_of(s1, s2, paired = paired))
    expect_identical(
      power.roc.test(r.s100b, r.ndka, method = "bootstrap", boot.n = 10, paired = paired)$method,
      title_of(r.s100b, r.ndka, method = "bootstrap", boot.n = 10, paired = paired)
    )
  }
  # Obuchowski's method is no test of roc.test
  expect_identical(
    power.roc.test(r.s100b, method = "obuchowski")$method,
    "Obuchowski's method for one ROC curve power calculation"
  )
  expect_identical(
    power.roc.test(auc = 0.8, ncases = 20, ncontrols = 20)$method,
    "Obuchowski's method for one ROC curve power calculation"
  )
  expect_identical(
    power.roc.test(r.s100b, r.ndka, method = "obuchowski", paired = TRUE)$method,
    "Obuchowski's method for two correlated ROC curves power calculation"
  )
  expect_identical(
    power.roc.test(r.s100b, r.ndka, method = "obuchowski", paired = FALSE)$method,
    "Obuchowski's method for two ROC curves power calculation"
  )
  parslist <- list(A1 = 2.6, B1 = 1, A2 = 1.9, B2 = 1, rn = 0.6, ra = 0.6, delta = 0.037)
  expect_identical(
    power.roc.test(parslist, power = 0.8)$method,
    "Obuchowski's method for two correlated ROC curves power calculation"
  )
  parslist$rn <- parslist$ra <- 0
  expect_identical(
    power.roc.test(parslist, power = 0.8)$method,
    "Obuchowski's method for two ROC curves power calculation"
  )
  # A missing correlation gives NA
  parslist$ra <- NA
  expect_identical(power.roc.test(parslist, power = 0.8)$ncases, NA_real_)
})

test_that("power.roc.test of ROC curves takes planned ncases and ncontrols", {
  # The power at the computed sample size is the requested power
  for (method in c("delong", "obuchowski")) {
    n <- power.roc.test(r.s100b, r.ndka, power = 0.8, kappa = 3, method = method, paired = TRUE)
    res <- power.roc.test(r.s100b, r.ndka, ncases = n$ncases, ncontrols = n$ncontrols, method = method, paired = TRUE)
    expect_equal(res$power, 0.8)
    expect_equal(c(res$ncases, res$ncontrols), c(n$ncases, n$ncontrols))
    expect_equal(power.roc.test(r.s100b, r.ndka, ncases = n$ncases, ncontrols = n$ncontrols, method = method, paired = TRUE, power = 0.8, sig.level = NULL)$sig.level, 0.05)
    # curves of different sizes
    n <- power.roc.test(u.s100b, u.ndka, power = 0.8, kappa = 0.5, method = method, paired = FALSE)
    expect_equal(power.roc.test(u.s100b, u.ndka, ncases = n$ncases, ncontrols = n$ncontrols, method = method, paired = FALSE)$power, 0.8)
    n <- power.roc.test(r.s100b, power = 0.9, kappa = 2, method = method)
    expect_equal(power.roc.test(r.s100b, ncases = n$ncases, ncontrols = n$ncontrols, method = method)$power, 0.9)
  }
  # The numbers of the curves give the power of the curves. Not for unpaired
  # curves of different sizes: the planned numbers are those of each curve.
  expect_equal(power.roc.test(r.s100b, r.ndka, ncases = 41, ncontrols = 72, paired = TRUE)$power, power.roc.test(r.s100b, r.ndka, paired = TRUE)$power)
  expect_equal(power.roc.test(r.s100b, r.ndka, ncases = 41, ncontrols = 72, paired = FALSE)$power, power.roc.test(r.s100b, r.ndka, paired = FALSE)$power)
  expect_equal(power.roc.test(r.s100b, ncases = 41, ncontrols = 72)$power, power.roc.test(r.s100b)$power)
  # One of them is deduced from the other with kappa, by default that of roc1
  both <- power.roc.test(r.s100b, r.ndka, ncases = 82, ncontrols = 144, paired = TRUE)
  expect_equal(power.roc.test(r.s100b, r.ndka, ncases = 82, paired = TRUE)[c("ncases", "ncontrols", "power")], both[c("ncases", "ncontrols", "power")])
  expect_equal(power.roc.test(r.s100b, r.ndka, ncontrols = 144, paired = TRUE)[c("ncases", "ncontrols", "power")], both[c("ncases", "ncontrols", "power")])
  expect_equal(power.roc.test(u.s100b, u.ndka, ncases = 82, paired = FALSE)$ncontrols, 164)
  expect_equal(power.roc.test(r.s100b, ncases = 82)$ncontrols, 144)
  expect_equal(power.roc.test(r.s100b, ncases = 82, kappa = 2)$power, power.roc.test(r.s100b, ncases = 82, ncontrols = 164)$power)
})

test_that("power.roc.test of ROC curves checks the planned ncases and ncontrols", {
  skip_on_cran()
  expect_error(power.roc.test(r.s100b, r.ndka, ncases = 82, ncontrols = 144, kappa = 2), "'kappa' cannot be given with both 'ncontrols' and 'ncases'", fixed = TRUE)
  expect_error(power.roc.test(r.s100b, r.ndka, ncases = 82, power = 0.8), "'power' or 'sig.level' must be NULL with 'ncases' or 'ncontrols'", fixed = TRUE)
  expect_error(power.roc.test(r.s100b, ncontrols = 82, power = 0.8), "'power' or 'sig.level' must be NULL with 'ncases' or 'ncontrols'", fixed = TRUE)
  for (n in list(-1, 0, 1:2, "a", NA)) {
    expect_error(power.roc.test(r.s100b, ncases = n), "'ncases' must be a single positive number", fixed = TRUE)
    expect_error(power.roc.test(r.s100b, r.ndka, ncontrols = n), "'ncontrols' must be a single positive number", fixed = TRUE)
  }
  # The bootstrap and ML variances cannot be computed for another ratio
  expect_warning(
    power.roc.test(r.s100b, ncases = 200, ncontrols = 400, method = "bootstrap", boot.n = 10),
    "'kappa' cannot be taken into account in the variance"
  )
  expect_warning(
    power.roc.test(smooth(r.s100b, method = "binormal"), ncases = 200, ncontrols = 400),
    "'kappa' cannot be taken into account in the variance"
  )
})

test_that("a power too low for any sample size gives NaN", {
  expect_identical(power.roc.test(auc = 0.75, power = 0.001)$ncases, NaN)
  expect_identical(power.roc.test(r.s100b, r.ndka, power = 1e-6)$ncases, NaN)
  expect_identical(power.roc.test(r.s100b, power = 1e-6)$ncases, NaN)
  # the lowest powers that have one are unchanged
  expect_equal(power.roc.test(auc = 0.75, ncases = power.roc.test(auc = 0.75, power = 0.03)$ncases, kappa = 1)$power, 0.03)
})

test_that("power.roc.test gives the power of roc.test against mu", {
  # DeLong: the variance of the difference in both terms
  d <- as.numeric(auc(r.s100b)) - as.numeric(auc(r.ndka))
  se <- sqrt(var(r.s100b) + var(r.ndka) - 2 * cov(r.s100b, r.ndka))
  test <- power.roc.test(r.s100b, r.ndka, alternative = "one.sided", mu = -0.05)
  expect_equal(test$power, pnorm((d + 0.05) / se - qnorm(0.95)))
  expect_identical(test$mu, -0.05)
  # The sample size gives back the power
  size <- power.roc.test(r.s100b, r.ndka, alternative = "one.sided", mu = -0.05, power = 0.9)
  expect_equal(power.roc.test(r.s100b, r.ndka, alternative = "one.sided", mu = -0.05, ncases = size$ncases)$power, 0.9)
  # mu = 0 is the test of no difference, which has no 'mu' in the result
  expect_equal(power.roc.test(r.s100b, r.ndka, mu = 0)$power, power.roc.test(r.s100b, r.ndka)$power)
  expect_null(power.roc.test(r.s100b, r.ndka)$mu)
  # One curve
  test <- power.roc.test(r.s100b, alternative = "one.sided", mu = 0.6)
  expect_equal(test$power, pnorm((as.numeric(auc(r.s100b)) - 0.6) / sqrt(var(r.s100b)) - qnorm(0.95)))
})

test_that("power.roc.test takes mu on the scale of roc1", {
  skip_on_cran()
  expect_equal(
    power.roc.test(r.s100b.percent, r.ndka, alternative = "one.sided", mu = -5)$power,
    power.roc.test(r.s100b, r.ndka, alternative = "one.sided", mu = -0.05)$power
  )
  expect_equal(
    power.roc.test(r.s100b.percent, mu = 60)$power,
    power.roc.test(r.s100b, mu = 0.6)$power
  )
})

test_that("power.roc.test checks mu and refuses it with Obuchowski's method", {
  skip_on_cran()
  expect_error(power.roc.test(r.s100b, r.ndka, mu = c(-0.1, 0.1)), "'mu' must be a single number")
  expect_error(power.roc.test(r.s100b, r.ndka, mu = NA), "'mu' must be a single number")
  expect_error(power.roc.test(r.s100b, r.ndka, method = "obuchowski", mu = -0.05), "'mu' is not supported with method = \"obuchowski\"")
  expect_error(power.roc.test(r.s100b, method = "obuchowski", mu = 0.6), "'mu' is not supported with method = \"obuchowski\"")
  expect_error(power.roc.test(auc = 0.73, power = 0.9, mu = 0.6), "'mu' is not supported with power.roc.test without a ROC curve")
  expect_error(power.roc.test(ncases = 41, ncontrols = 72, power = 0.95, mu = 0.6), "'mu' is not supported with power.roc.test without a ROC curve")
})

test_that("power.roc.test gives the power of the two one-sided tests of equivalence", {
  d <- as.numeric(auc(r.s100b)) - as.numeric(auc(r.ndka))
  se <- sqrt(var(r.s100b) + var(r.ndka) - 2 * cov(r.s100b, r.ndka))
  test <- power.roc.test(r.s100b, r.ndka, alternative = "equivalence", mu = c(-0.2, 0.25))
  z <- qnorm(0.95)
  expect_equal(test$power, pnorm((0.25 - d) / se - z) - pnorm((-0.2 - d) / se + z))
  expect_identical(test$mu, c(-0.2, 0.25))
  expect_identical(test$sig.level, 0.05)
  # The sample size and the level give back the power
  size <- power.roc.test(r.s100b, r.ndka, alternative = "equivalence", mu = 0.25, power = 0.8)
  expect_equal(power.roc.test(r.s100b, r.ndka, alternative = "equivalence", mu = 0.25, ncases = size$ncases)$power, 0.8)
  expect_equal(size$ncontrols, size$ncases * 72 / 41)
  level <- power.roc.test(r.s100b, r.ndka, alternative = "equivalence", mu = 0.25, power = 0.8, sig.level = NULL)
  expect_equal(power.roc.test(r.s100b, r.ndka, alternative = "equivalence", mu = 0.25, sig.level = level$sig.level)$power, 0.8)
  # One curve: its AUC within the bounds
  test <- power.roc.test(r.s100b, alternative = "equivalence", mu = c(0.6, 0.9))
  auc <- as.numeric(auc(r.s100b))
  se <- sqrt(var(r.s100b))
  expect_equal(test$power, pnorm((0.9 - auc) / se - z) - pnorm((0.6 - auc) / se + z))
})

test_that("power.roc.test of equivalence handles differences outside the bounds", {
  skip_on_cran()
  # d is about 0.12: no sample size outside the bounds, and a power below the level
  expect_identical(power.roc.test(r.s100b, r.ndka, alternative = "equivalence", mu = 0.1, power = 0.8)$ncases, NaN)
  expect_lt(power.roc.test(r.s100b, r.ndka, alternative = "equivalence", mu = 0.1)$power, 0.05)
  expect_identical(power.roc.test(r.s100b, r.ndka, alternative = "equivalence", mu = 0.25, power = 1)$ncases, Inf)
  # Very wide bounds with few cases: the power is 0, not negative
  expect_identical(power.roc.test(r.s100b, r.ndka, alternative = "equivalence", mu = 0.25, ncases = 1e-4, ncontrols = 1e-4)$power, 0)
  expect_error(power.roc.test(r.s100b, r.ndka, alternative = "equivalence"), "'mu' must give the equivalence bounds")
  expect_error(power.roc.test(r.s100b, r.ndka, alternative = "equivalence", mu = 0.2, method = "obuchowski"), "'mu' is not supported with method = \"obuchowski\"")
})

test_that("power.roc.test of equivalence solves degenerate levels and variances as the other alternatives", {
  skip_on_cran()
  for (alternative in c("one.sided", "equivalence")) {
    size <- function(...) power.roc.test(r.s100b, r.ndka, alternative = alternative, mu = 0.25, ...)$ncases
    # A level of 0 never rejects
    expect_identical(size(power = 0.8, sig.level = 0), Inf)
    # Any sample size has a higher power: no sample size
    expect_identical(size(power = 0, sig.level = 0.05), NaN)
    expect_identical(size(power = 0.1, sig.level = 0.6), NaN)
    expect_identical(size(power = 0.8, sig.level = 1), NaN)
  }
  # Without variance, any sample size or level rejects (with a warning of var)
  perfect <- roc(rep(0:1, each = 20), c(1:20, 31:50), quiet = TRUE)
  msg <- "var() of a ROC curve with AUC == 1 is always 0 and can be misleading."
  for (args in list(list(alternative = "one.sided", mu = 0.9), list(alternative = "equivalence", mu = c(0.9, 1.1)))) {
    expect_warning(res <- do.call(power.roc.test, c(list(perfect, power = 0.8), args)), msg, fixed = TRUE)
    expect_identical(res$ncases, 0)
    expect_warning(res <- do.call(power.roc.test, c(list(perfect, power = 0.8, sig.level = NULL), args)), msg, fixed = TRUE)
    expect_identical(res$sig.level, 0)
  }
  # Without a variance (a single case), NA
  one <- roc(c(1, rep(0, 10)), c(2, 1:10 / 3), quiet = TRUE)
  for (args in list(list(alternative = "one.sided", mu = 0.6), list(alternative = "equivalence", mu = c(0.5, 0.95)), list(alternative = "equivalence", mu = c(0.6, 0.95)))) {
    expect_identical(do.call(power.roc.test, c(list(one, power = 0.8), args))$ncases, NA_real_)
    expect_identical(do.call(power.roc.test, c(list(one, power = 0.8, sig.level = NULL), args))$sig.level, NA_real_)
  }
  # A negative variance of the difference (partially paired curves): NaN
  response <- rep(0:1, each = 8)
  x1 <- c(2.287, -1.197, -0.694, -0.412, -0.971, -0.947, 0.748, NA, 1.153, NA, 1.357, 3.717, NA, NA, NA, NA)
  x2 <- c(2.019, NA, NA, -0.116, NA, NA, NA, -0.533, 1.535, 3.245, NA, 3.894, 2.987, 1.241, 2.635, 1.683)
  r1 <- roc(response, x1, quiet = TRUE)
  r2 <- roc(response, x2, quiet = TRUE)
  expect_identical(power.roc.test(r1, r2, paired = TRUE, alternative = "equivalence", mu = 0.3, power = 0.8)$ncases, NaN)
  expect_identical(power.roc.test(r1, r2, paired = TRUE, alternative = "equivalence", mu = 0.3, power = 0.8, sig.level = NULL)$sig.level, NaN)
})

test_that("power.roc.test of two expected AUCs", {
  # Obuchowski and McClish (1997), Formula 2 with Equation 4 at B = 1, and
  # the AUC of the first curve for both under the null hypothesis
  v <- function(theta, kappa) {
    A <- sqrt(2) * qnorm(theta)
    exp(-A^2 / 2) / (32 * pi) * ((5 * A^2 + 8) + (A^2 + 8) / kappa)
  }
  n <- ((qnorm(0.975) * sqrt(2 * v(0.825, 2)) + qnorm(0.8) * sqrt(v(0.825, 2) + v(0.9, 2))) / 0.075)^2
  power <- power.roc.test(auc1 = 0.825, auc2 = 0.9, power = 0.8, kappa = 2)
  expect_equal(power$ncases, n)
  expect_equal(power$ncontrols, 2 * n)
  expect_output(print(power), "Obuchowski's method for two ROC curves")
  expect_identical(power$alternative, "two.sided")
  expect_identical(names(power), names(power.roc.test(r.s100b, r.ndka, power = 0.8, paired = FALSE, method = "obuchowski")))
  # As the binormal parameters of unpaired curves with B = 1
  parslist <- list(A1 = sqrt(2) * qnorm(0.825), B1 = 1, A2 = sqrt(2) * qnorm(0.9), B2 = 1, rn = 0, ra = 0, delta = 0.075)
  expect_equal(power$ncases, power.roc.test(parslist, power = 0.8, kappa = 2)$ncases)
  for (method in c("obuchowski", "hanley.mcneil.exp")) {
    p <- power.roc.test(0.825, 0.9, ncases = 200, ncontrols = 400, method = method)$power
    expect_equal(power.roc.test(0.825, 0.9, ncases = 200, ncontrols = 400, power = p, sig.level = NULL, method = method)$sig.level, 0.05)
  }
})

test_that("power.roc.test takes the superseded 'auc' as 'auc1'", {
  expect_identical(power.roc.test(auc = 0.8, ncases = 30), power.roc.test(auc1 = 0.8, ncases = 30))
})

test_that("power.roc.test refuses expected AUCs it cannot use", {
  skip_on_cran()
  expect_error(power.roc.test(auc2 = 0.9, power = 0.8), "'auc1' must be provided with 'auc2'.", fixed = TRUE)
  expect_error(power.roc.test(auc = 0.8, auc1 = 0.8, power = 0.8), "'auc' and 'auc1' cannot both be given.", fixed = TRUE)
  # not arguments of the method of a curve
  for (method in c("obuchowski", "hanley.mcneil.exp")) {
    expect_error(power.roc.test(r.s100b, auc2 = 0.9, method = method))
  }
  expect_error(power.roc.test(auc1 = 0.8, auc2 = auc(r.s100b, partial.auc = c(1, 0.9)), power = 0.8), "Power calculation for two ROC curves is only available for the full AUC.", fixed = TRUE)
})

test_that("power.roc.test computes the sample size of tests of expected sensitivities", {
  # One test against a value: 153 cases in Hajian-Tilaki (2014, p. 197),
  # computed with rounded quantiles
  res <- power.roc.test(sensitivity1 = 0.8, mu = 0.7, power = 0.8)
  expect_equal(res$ncases, (qnorm(0.975) * sqrt(0.7 * 0.3) + qnorm(0.8) * sqrt(0.8 * 0.2))^2 / 0.1^2)
  expect_equal(ceiling(res$ncases), 153)
  expect_null(res$ncontrols)
  expect_equal(res[c("sensitivity", "mu", "sig.level", "power", "alternative")], list(sensitivity = 0.8, mu = 0.7, sig.level = 0.05, power = 0.8, alternative = "two.sided"))
  # Two unpaired tests: 293 in Hajian-Tilaki (2014, p. 197), as power.prop.test
  res <- power.roc.test(sensitivity1 = 0.7, sensitivity2 = 0.8, power = 0.8)
  expect_equal(round(res$ncases), 293)
  expect_equal(res$ncases, power.prop.test(p1 = 0.7, p2 = 0.8, power = 0.8)$n, tolerance = 1e-6)
  expect_match(res$note, "ncases is the number for *each* test", fixed = TRUE)
  # Two paired tests: Table 1 of Connor (1987, p. 209), one-sided tests
  connor <- data.frame(
    delta = rep(c(0.4, 0.5), each = 4), psi = rep(c(0.5, 0.6), each = 4), alpha = rep(c(0.05, 0.05, 0.1, 0.1), 2),
    power = rep(c(0.9, 0.95), 4), n = c(22.82, 28.15, 17.10, 21.76, 16.53, 20.20, 12.27, 15.46)
  )
  for (i in seq_len(nrow(connor))) {
    res <- power.roc.test(
      sensitivity1 = 0.9, sensitivity2 = 0.9 - connor$delta[i], disagreement = connor$psi[i],
      sig.level = connor$alpha[i], power = connor$power[i], alternative = "one.sided"
    )
    expect_equal(res$ncases, connor$n[i], tolerance = 0.002)
  }
  # His example (p. 210): 254 and 296 pairs
  n <- function(psi) power.roc.test(sensitivity1 = 0.8, sensitivity2 = 0.7, disagreement = psi, power = 0.9, alternative = "one.sided")$ncases
  expect_equal(ceiling(c(n(0.3), n(0.35))), c(254, 296))
  # Specificities give the number of controls
  res <- power.roc.test(specificity1 = 0.8, specificity2 = 0.7, disagreement = 0.3, power = 0.9, alternative = "one.sided")
  expect_equal(res$ncontrols, n(0.3))
  expect_null(res$ncases)
  expect_equal(res[c("specificity1", "specificity2", "disagreement")], list(specificity1 = 0.8, specificity2 = 0.7, disagreement = 0.3))
})

test_that("power.roc.test solves the power and the level of tests of expected sensitivities", {
  calls <- list(
    list(sensitivity1 = 0.8, mu = 0.7),
    list(specificity1 = 0.7, specificity2 = 0.8),
    list(sensitivity1 = 0.8, sensitivity2 = 0.7, disagreement = 0.1, alternative = "one.sided")
  )
  for (call in calls) {
    n <- do.call(power.roc.test, c(call, list(power = 0.85, sig.level = 0.01)))
    n <- c(n$ncases, n$ncontrols)
    given <- stats::setNames(list(n), if (is.null(call$sensitivity1)) "ncontrols" else "ncases")
    expect_equal(do.call(power.roc.test, c(call, given, list(sig.level = 0.01)))$power, 0.85)
    expect_equal(do.call(power.roc.test, c(call, given, list(power = 0.85, sig.level = NULL)))$sig.level, 0.01)
  }
})

test_that("power.roc.test computes the sample size of the confidence interval of a sensitivity", {
  # Example of Buderer (1996, p. 899), computed with z = 1.96
  res <- power.roc.test(sensitivity1 = 0.9, width = 0.1, prevalence = 0.2)
  expect_equal(res$ncases, 34.57, tolerance = 2e-4)
  expect_equal(res$n, 172.872, tolerance = 2e-4)
  expect_null(res$power)
  res <- power.roc.test(specificity1 = 0.85, width = 0.1, prevalence = 0.2)
  expect_equal(res$ncontrols, 48.98, tolerance = 2e-4)
  expect_equal(res$n, 61.23, tolerance = 2e-4)
  # The width is solved from the sample size
  expect_equal(power.roc.test(sensitivity1 = 0.9, ncases = res$ncontrols * 9 / 12.75, width = NULL)$width, 0.1)
  # One-sided interval, and another level
  expect_equal(power.roc.test(sensitivity1 = 0.9, width = 0.1, sig.level = 0.1, alternative = "one.sided")$ncases, qnorm(0.9)^2 * 9)
  # The prevalence also gives the total of a test
  expect_equal(power.roc.test(sensitivity1 = 0.8, mu = 0.7, power = 0.8, prevalence = 0.25)$n, 4 * power.roc.test(sensitivity1 = 0.8, mu = 0.7, power = 0.8)$ncases)
})

test_that("power.roc.test computes the sample size of the confidence interval of an expected AUC", {
  # Example of Obuchowski and Bullen (2018, p. 13): 56 cases and 56 controls
  res <- power.roc.test(auc1 = 0.7, width = 0.1)
  expect_equal(ceiling(c(res$ncases, res$ncontrols)), c(56, 56))
  expect_equal(res[c("auc", "width", "sig.level", "alternative")], list(auc = 0.7, width = 0.1, sig.level = 0.05, alternative = "two.sided"))
  expect_null(res$power)
  # Example of Zhou et al. (2011, p. 198): 46 cases
  expect_equal(ceiling(power.roc.test(auc1 = 0.8, width = 0.1)$ncases), 46)
  # Hanley and McNeil's variance with 2 controls per case (Zhou et al., 2011, Eq. 6.4, p. 197)
  res <- power.roc.test(auc1 = 0.8, width = 0.05, kappa = 2, method = "hanley.mcneil.exp", sig.level = 0.1)
  expect_equal(res$ncases, qnorm(0.95)^2 * (0.8 / 1.2 / 2 + 2 * 0.8^2 / 1.8 - 0.8^2 * 1.5) / 0.05^2)
  expect_equal(res$ncontrols, 2 * res$ncases)
  # The width is solved from the sample size
  expect_equal(power.roc.test(auc1 = 0.8, width = NULL, ncases = res$ncases, kappa = 2, method = "hanley.mcneil.exp", sig.level = 0.1)$width, 0.05)
  expect_equal(power.roc.test(auc1 = 0.8, width = NULL, ncases = res$ncases, ncontrols = res$ncontrols, method = "hanley.mcneil.exp", sig.level = 0.1)$width, 0.05)
  # One-sided interval
  expect_equal(power.roc.test(auc1 = 0.8, width = 0.1, sig.level = 0.025, alternative = "one.sided")$ncases, power.roc.test(auc1 = 0.8, width = 0.1)$ncases)
  # Superseded name
  expect_equal(power.roc.test(auc = 0.8, width = 0.1), power.roc.test(auc1 = 0.8, width = 0.1))
})

test_that("power.roc.test computes the sample size of the confidence interval of the AUC of a ROC curve", {
  # The width with the cases and controls of the curve is that of confint
  ci <- confint(auc(r.s100b), method = "delong", scale = "auc")
  half <- (ci$upper - ci$lower) / 2
  res <- power.roc.test(r.s100b, width = NULL)
  expect_equal(res[c("ncases", "ncontrols", "width")], list(ncases = 41, ncontrols = 72, width = half))
  expect_match(res$method, "DeLong variance", fixed = TRUE)
  # and the sample size for this width, that of the curve
  expect_equal(power.roc.test(r.s100b, width = half)[c("ncases", "ncontrols")], list(ncases = 41, ncontrols = 72))
  expect_equal(power.roc.test(auc(r.s100b), width = half / 2)$ncases, 4 * 41)
  # 'width' is on the scale of the curve, the result in fractions
  expect_equal(power.roc.test(r.s100b.percent, width = 100 * half)[c("ncases", "width")], list(ncases = 41, width = half))
  # Planned numbers, and another ratio of controls to cases
  res <- power.roc.test(r.s100b, width = 0.05, kappa = 1)
  expect_equal(res$ncontrols, res$ncases)
  expect_equal(power.roc.test(r.s100b, width = NULL, ncases = res$ncases, kappa = 1)$width, 0.05)
  expect_equal(power.roc.test(r.s100b, width = NULL, ncases = res$ncases, ncontrols = res$ncontrols)$width, 0.05)
  # The methods without a ROC curve use its AUC only
  for (method in c("obuchowski", "hanley.mcneil.exp")) {
    expected <- power.roc.test(auc1 = as.numeric(auc(r.s100b)), width = 0.05, kappa = 72 / 41, method = method)
    expect_equal(power.roc.test(r.s100b, width = 0.05, method = method)[c("ncases", "ncontrols", "width", "method")], expected[c("ncases", "ncontrols", "width", "method")])
    expect_equal(power.roc.test(r.s100b.percent, width = NULL, ncases = expected$ncases, method = method)$width, 0.05)
    # 'kappa' is not that of the curve
    expect_equal(power.roc.test(r.s100b, width = NULL, kappa = 1, method = method), power.roc.test(r.s100b, width = NULL, method = method))
  }
})

test_that("power.roc.test computes the sample size of the confidence interval of partial AUCs and smoothed curves", {
  skip_on_cran()
  pauc <- auc(r.s100b, partial.auc = c(1, 0.9))
  set.seed(42)
  se <- sqrt(var(pauc, boot.n = 10))
  set.seed(42)
  res <- power.roc.test(pauc, width = NULL, boot.n = 10)
  expect_equal(res$width, qnorm(0.975) * se)
  expect_match(res$method, "bootstrap variance", fixed = TRUE)
  smoothed <- smooth(r.s100b, method = "binormal")
  res <- power.roc.test(smoothed, width = NULL)
  expect_equal(res$width, qnorm(0.975) * sqrt(var(smoothed)))
  expect_match(res$method, "maximum-likelihood variance", fixed = TRUE)
  expect_warning(res <- power.roc.test(smoothed, width = 0.05, kappa = 1), "'kappa' cannot be taken into account", fixed = TRUE)
})

test_that("power.roc.test checks the arguments of the confidence interval of an AUC", {
  skip_on_cran()
  one <- "'width' is only available for one ROC curve."
  expect_error(power.roc.test(auc1 = 0.8, auc2 = 0.7, width = 0.1), one, fixed = TRUE)
  expect_error(power.roc.test(r.s100b, r.ndka, width = 0.1), one, fixed = TRUE)
  expect_error(power.roc.test(r.s100b, width = 0.1, alternative = "equivalence"), "alternative = \"equivalence\" is not available with 'width'.", fixed = TRUE)
  expect_error(power.roc.test(r.s100b, width = 0.1, mu = 0.7), "'mu' and 'power' must be NULL with 'width'.", fixed = TRUE)
  expect_error(power.roc.test(ncases = 50, width = 0.1), "'auc1' must be provided with 'width'.", fixed = TRUE)
  expect_error(power.roc.test(auc1 = 1.1, width = 0.1), "'auc1' must be a single number ranging from 0 to 1", fixed = TRUE)
  expect_error(power.roc.test(auc = 1.1, width = 0.1), "'auc' must be a single number ranging from 0 to 1", fixed = TRUE)
  expect_error(power.roc.test(auc1 = 0.8, width = NULL), "Exactly one of 'ncases' (or 'ncontrols') and 'width' must be NULL.", fixed = TRUE)
  expect_error(power.roc.test(auc1 = 0.8, width = 0.1, kappa = NULL), "'kappa' must be provided.", fixed = TRUE)
  expect_error(power.roc.test(auc1 = 0.8, width = NULL, ncases = 50, kappa = NULL), "'ncontrols' and 'ncases' (or one of these with 'kappa') must be provided.", fixed = TRUE)
  # The error names power.roc.test
  error <- expect_error(power.roc.test(auc(r.s100b, partial.auc = c(1, 0.9)), width = 0.01, method = "obuchowski"), "Power calculation for one ROC curve is only available for the full AUC.", fixed = TRUE)
  expect_identical(as.character(conditionCall(error)[[1]]), "power.roc.test.roc")
  # Both with and without a curve
  for (args in list(list(auc1 = 0.8), list(r.s100b))) {
    test <- function(...) do.call(power.roc.test, c(args, list(...)))
    expect_error(test(width = 0.1, power = 0.8), "'mu' and 'power' must be NULL with 'width'.", fixed = TRUE)
    expect_error(test(width = 0.1, sig.level = NULL), "'sig.level' must be provided with 'width'.", fixed = TRUE)
    expect_error(test(width = 0.1, ncases = 50), "Exactly one of 'ncases' (or 'ncontrols') and 'width' must be NULL.", fixed = TRUE)
    for (width in list(0, -0.1, c(0.1, 0.2), "a")) {
      expect_error(test(width = width), "'width' must be a single positive number", fixed = TRUE)
    }
    # A one-sided interval of level below 0.5 has no width
    expect_identical(test(width = 0.1, sig.level = 0.9, alternative = "one.sided")$ncases, NaN)
  }
})

test_that("power.roc.test takes sensitivities and specificities from ROC curves at thresholds", {
  se <- coords(r.s100b, 0.2, input = "threshold", ret = "sensitivity")[[1]]
  sp <- coords(r.s100b, 0.2, input = "threshold", ret = "specificity")[[1]]
  # One curve: the power with its cases, or the sample size
  res <- power.roc.test(r.s100b, thresholds = 0.2, mu = 0.5)
  expect_equal(res[c("ncases", "sensitivity")], list(ncases = 41, sensitivity = se))
  expect_equal(res$power, power.roc.test(sensitivity1 = se, mu = 0.5, ncases = 41)$power)
  expect_equal(power.roc.test(r.s100b, thresholds = 0.2, mu = 0.5, power = 0.9)$ncases, power.roc.test(sensitivity1 = se, mu = 0.5, power = 0.9)$ncases)
  expect_equal(power.roc.test(r.s100b, thresholds = 0.2, mu = 0.5, ncases = 100)$power, power.roc.test(sensitivity1 = se, mu = 0.5, ncases = 100)$power)
  expect_equal(power.roc.test(r.s100b, thresholds = 0.2, mu = 0.5, power = 0.9, sig.level = NULL)$sig.level, power.roc.test(sensitivity1 = se, mu = 0.5, ncases = 41, power = 0.9, sig.level = NULL)$sig.level)
  res <- power.roc.test(r.s100b, thresholds = 0.2, rate = "specificity", mu = 0.5)
  expect_equal(res[c("ncontrols", "specificity")], list(ncontrols = 72, specificity = sp))
  # Its auc object is taken as the curve
  expect_equal(power.roc.test(auc(r.s100b), thresholds = 0.2, mu = 0.5)$power, power.roc.test(r.s100b, thresholds = 0.2, mu = 0.5)$power)
  # Confidence interval
  expect_equal(power.roc.test(r.s100b, thresholds = 0.2, width = 0.05, prevalence = 0.3)[c("ncases", "n")], power.roc.test(sensitivity1 = se, width = 0.05, prevalence = 0.3)[c("ncases", "n")])
  expect_equal(power.roc.test(r.s100b, thresholds = 0.2, width = NULL)$width, qnorm(0.975) * sqrt(se * (1 - se) / 41))
  # 'mu' and 'width' are on the scale of the curve, the result in fractions
  expect_equal(power.roc.test(r.s100b.percent, thresholds = 0.2, mu = 50)[c("sensitivity", "mu", "power")], power.roc.test(r.s100b, thresholds = 0.2, mu = 0.5)[c("sensitivity", "mu", "power")])
  expect_equal(power.roc.test(r.s100b.percent, thresholds = 0.2, width = 5)[c("ncases", "width")], power.roc.test(r.s100b, thresholds = 0.2, width = 0.05)[c("ncases", "width")])
  # A direction ">"
  r.reversed <- roc(aSAH$outcome, -aSAH$s100b, quiet = TRUE)
  expect_equal(power.roc.test(r.reversed, thresholds = -0.2, mu = 0.5)$sensitivity, se)
})

test_that("power.roc.test gives the power of McNemar's test of two paired ROC curves at thresholds", {
  cases <- aSAH$outcome == "Poor"
  positive <- cbind(aSAH$s100b >= 0.2, as.integer(aSAH$wfns) >= 3, aSAH$ndka >= 12)
  expect_message(res <- power.roc.test(r.s100b, r.wfns, thresholds = list(0.2, "3")), "Setting paired: TRUE")
  expect_equal(res$ncases, 41)
  expect_equal(c(res$sensitivity1, res$sensitivity2), unname(colMeans(positive[cases, 1:2])))
  expect_equal(res$sensitivity2, coords(r.wfns, "3", input = "threshold", ret = "sensitivity")[[1]])
  expect_equal(res$disagreement, mean(positive[cases, 1] != positive[cases, 2]))
  expect_equal(res$power, power.roc.test(sensitivity1 = res$sensitivity1, sensitivity2 = res$sensitivity2, disagreement = res$disagreement, ncases = 41)$power)
  expect_match(res$method, "McNemar's test for two paired sensitivities", fixed = TRUE)
  # Specificities, and the sample size
  res <- power.roc.test(r.s100b, r.ndka, thresholds = c(0.2, 12), rate = "specificity", power = 0.8, paired = TRUE)
  expect_equal(c(res$specificity1, res$specificity2, res$disagreement), c(unname(colMeans(!positive[!cases, c(1, 3)])), mean(positive[!cases, 1] != positive[!cases, 3])))
  expect_equal(res$ncontrols, power.roc.test(specificity1 = res$specificity1, specificity2 = res$specificity2, disagreement = res$disagreement, power = 0.8)$ncontrols)
  # Unpaired curves: the test of two proportions
  res <- power.roc.test(r.s100b, r.ndka, thresholds = c(0.2, 12), paired = FALSE)
  expect_null(res$disagreement)
  expect_equal(res$power, power.roc.test(sensitivity1 = res$sensitivity1, sensitivity2 = res$sensitivity2, ncases = 41)$power)
  # Partially paired curves are compared on the patients in both
  ndka <- aSAH$ndka
  ndka[c(1, 2, 5, 20)] <- NA
  both <- !is.na(ndka)
  res <- power.roc.test(r.s100b, roc(aSAH$outcome, ndka, quiet = TRUE), thresholds = c(0.2, 12), paired = TRUE)
  expect_equal(res$ncases, sum(cases & both))
  expect_equal(c(res$sensitivity1, res$sensitivity2), unname(colMeans(positive[cases & both, c(1, 3)])))
  expect_equal(res$disagreement, mean(positive[cases & both, 1] != positive[cases & both, 3]))
})

test_that("power.roc.test checks the arguments of sensitivities and specificities", {
  skip_on_cran()
  expect_error(power.roc.test(sensitivity1 = 0.8, power = 0.8), "'mu' (the sensitivity under the null hypothesis) or 'width' must be provided for one sensitivity.", fixed = TRUE)
  expect_error(power.roc.test(sensitivity1 = 0.8, mu = 0.7), "Exactly one of 'ncases', 'power' and 'sig.level' must be NULL.", fixed = TRUE)
  expect_error(power.roc.test(specificity1 = 0.8, mu = 0.7, ncontrols = 10, power = 0.8), "Exactly one of 'ncontrols', 'power' and 'sig.level' must be NULL.", fixed = TRUE)
  expect_error(power.roc.test(sensitivity2 = 0.8, power = 0.8), "'sensitivity1' must be provided with 'sensitivity2'.", fixed = TRUE)
  expect_error(power.roc.test(sensitivity1 = 0.8, specificity1 = 0.7, power = 0.8), "Sensitivities and specificities cannot both be given", fixed = TRUE)
  for (value in list(-0.1, 1.1, c(0.5, 0.6), "a", NA)) {
    expect_error(power.roc.test(power = 0.8, sensitivity1 = value, mu = 0.7), "'sensitivity1' must be a single number ranging from 0 to 1", fixed = TRUE)
    expect_error(power.roc.test(specificity1 = 0.7, specificity2 = value, power = 0.8), "'specificity2' must be a single number ranging from 0 to 1", fixed = TRUE)
    expect_error(power.roc.test(sensitivity1 = 0.8, mu = value, power = 0.8), "'mu' must be a single sensitivity.", fixed = TRUE)
    expect_error(power.roc.test(sensitivity1 = 0.8, width = 0.1, prevalence = value), "'prevalence' must be a single number between 0 and 1.", fixed = TRUE)
  }
  expect_error(power.roc.test(sensitivity1 = 0.8, mu = 0.7, ncases = 0), "'ncases' must be a single positive number", fixed = TRUE)
  expect_error(power.roc.test(sensitivity1 = 0.8, mu = 0.7, power = 0.8, kappa = 2), "'kappa' cannot be given with 'sensitivity1'.", fixed = TRUE)
  expect_error(power.roc.test(sensitivity1 = 0.8, mu = 0.7, power = 0.8, ncontrols = 50), "'ncontrols' cannot be given with 'sensitivity1'.", fixed = TRUE)
  expect_error(power.roc.test(specificity1 = 0.8, mu = 0.7, power = 0.8, ncases = 50, method = "obuchowski"), "'method', 'ncases' cannot be given with 'specificity1'.", fixed = TRUE)
  expect_error(power.roc.test(auc1 = 0.8, sensitivity1 = 0.8, mu = 0.7, power = 0.8), "'auc1' cannot be given with 'sensitivity1'.", fixed = TRUE)
  expect_error(power.roc.test(auc1 = 0.8, power = 0.8, disagreement = 0.1, prevalence = 0.2), "'disagreement', 'prevalence' can only be given with sensitivities or specificities.", fixed = TRUE)
  expect_error(power.roc.test(auc1 = 0.8, auc2 = 0.7, power = 0.8, disagreement = 0.2), "'disagreement' can only be given with sensitivities or specificities.", fixed = TRUE)
  # Two tests
  expect_error(power.roc.test(sensitivity1 = 0.8, sensitivity2 = 0.7, mu = 0.05, power = 0.8), "'mu' is not supported with two sensitivities.", fixed = TRUE)
  expect_error(power.roc.test(sensitivity1 = 0.8, sensitivity2 = 0.7, width = 0.1), "'width' is only available for one sensitivity.", fixed = TRUE)
  expect_error(power.roc.test(sensitivity1 = 0.8, mu = 0.7, disagreement = 0.2, power = 0.8), "'disagreement' needs two sensitivities.", fixed = TRUE)
  expect_error(power.roc.test(specificity1 = 0.8, width = 0.1, disagreement = 0.2), "'disagreement' needs two specificities.", fixed = TRUE)
  # Arguments that nothing takes
  expect_warning(res <- power.roc.test(sensitivity1 = 0.8, mu = 0.7, power = 0.8, thresholds = 0.2, boot.n = 10), "The following arguments were ignored: thresholds, boot.n", fixed = TRUE)
  expect_equal(res$ncases, power.roc.test(sensitivity1 = 0.8, mu = 0.7, power = 0.8)$ncases)
  # A disagreement that the sensitivities cannot have (Connor, 1987, p. 209)
  for (psi in list(0.05, 0.51, 1:2 / 10, "a")) {
    expect_error(power.roc.test(sensitivity1 = 0.8, sensitivity2 = 0.7, disagreement = psi, power = 0.8), "'disagreement' must be a single number ranging from 0.1 to 0.5 for these sensitivities.", fixed = TRUE)
  }
  expect_equal(ceiling(power.roc.test(sensitivity1 = 0.8, sensitivity2 = 0.7, disagreement = 0.1, power = 0.8)$ncases), 77)
  expect_silent(power.roc.test(specificity1 = 0.2, specificity2 = 0.1, disagreement = 0.3, power = 0.8))
  # Confidence interval
  expect_error(power.roc.test(sensitivity1 = 0.8, width = 0.1, mu = 0.7), "'mu' and 'power' must be NULL with 'width'.", fixed = TRUE)
  expect_error(power.roc.test(sensitivity1 = 0.8, width = 0.1, power = 0.8), "'mu' and 'power' must be NULL with 'width'.", fixed = TRUE)
  expect_error(power.roc.test(sensitivity1 = 0.8, width = 0.1, sig.level = NULL), "'sig.level' must be provided with 'width'.", fixed = TRUE)
  expect_error(power.roc.test(sensitivity1 = 0.8, width = 0.1, ncases = 50), "Exactly one of 'ncases' and 'width' must be NULL.", fixed = TRUE)
  expect_error(power.roc.test(sensitivity1 = 0.8, width = NULL), "Exactly one of 'ncases' and 'width' must be NULL.", fixed = TRUE)
  for (width in list(0, -0.1, c(0.1, 0.2), "a")) {
    expect_error(power.roc.test(sensitivity1 = 0.8, width = width), "'width' must be a single positive number", fixed = TRUE)
  }
  # A one-sided interval of level below 0.5 has no width
  expect_identical(power.roc.test(sensitivity1 = 0.8, ncases = 10, width = NULL, sig.level = 0.9, alternative = "one.sided")$width, NaN)
  expect_identical(power.roc.test(sensitivity1 = 0.8, width = 0.1, sig.level = 0.9, alternative = "one.sided")$ncases, NaN)
})

test_that("power.roc.test checks the arguments of ROC curves at thresholds", {
  skip_on_cran()
  expect_error(power.roc.test(r.s100b, rate = "specificity", width = 0.1, prevalence = 0.2), "'rate', 'prevalence' can only be given with 'thresholds'.", fixed = TRUE)
  expect_error(power.roc.test(r.s100b, thresholds = 0.2, rate = "auc"))
  expect_error(power.roc.test(r.s100b, thresholds = 0.2, mu = 0.5, kappa = 1, method = "delong", ncontrols = 50), "'kappa', 'method', 'ncontrols' cannot be given for the sensitivity at 'thresholds'.", fixed = TRUE)
  expect_error(power.roc.test(r.s100b, thresholds = 0.2, rate = "specificity", mu = 0.5, ncases = 50), "'ncases' cannot be given for the specificity at 'thresholds'.", fixed = TRUE)
  expect_error(power.roc.test(r.s100b, thresholds = 0.2, mu = c(0.1, 0.5), alternative = "equivalence"), "alternative = \"equivalence\" is not available with 'thresholds'.", fixed = TRUE)
  expect_error(power.roc.test(r.s100b, thresholds = 0.2), "'mu' (the sensitivity under the null hypothesis) or 'width' must be provided for one sensitivity.", fixed = TRUE)
  expect_error(power.roc.test(r.s100b, thresholds = 0.2, mu = 0.5, paired = TRUE), "'roc2' is missing for paired test", fixed = TRUE)
  expect_error(power.roc.test(r.s100b, "a", thresholds = c(0.2, 12)), "'roc2' must be an object of class 'roc' or 'smooth.roc'.", fixed = TRUE)
  expect_error(power.roc.test(smooth(r.s100b), thresholds = 0.2, mu = 0.5), "'thresholds' are not available for smoothed ROC curves.", fixed = TRUE)
  expect_error(power.roc.test(r.s100b, smooth(r.ndka), thresholds = c(0.2, 12)), "'thresholds' are not available for smoothed ROC curves.", fixed = TRUE)
  # One threshold for each curve, of the type of its predictor
  expect_error(power.roc.test(r.s100b, thresholds = c(0.2, 0.3), mu = 0.5), "'thresholds' must give one threshold for each ROC curve.", fixed = TRUE)
  expect_error(power.roc.test(r.s100b, r.ndka, thresholds = 0.2, paired = TRUE), "'thresholds' must give one threshold for each ROC curve.", fixed = TRUE)
  for (threshold in list("best", NA, NA_real_, c(0.2, 0.3))) {
    expect_error(power.roc.test(r.s100b, thresholds = list(threshold), mu = 0.5), "The threshold of roc1 must be a single number.", fixed = TRUE)
  }
  expect_error(power.roc.test(r.s100b, r.wfns, thresholds = c(0.2, 3), paired = TRUE), "The threshold of roc2 must be a single level of its ordered predictor, as character or ordered.", fixed = TRUE)
  expect_error(power.roc.test(r.wfns, thresholds = "6", mu = 0.5), "Unknown threshold level(s): 6.", fixed = TRUE)
  expect_error(power.roc.test(r.wfns, thresholds = NA_character_, mu = 0.5), "The threshold of roc1 must be a single level of its ordered predictor, as character or ordered.", fixed = TRUE)
  # Arguments that nothing takes
  expect_warning(res <- power.roc.test(r.s100b, r.ndka, thresholds = c(0.2, 12), paired = TRUE, disagreement = 0.1), "The following arguments were ignored: disagreement", fixed = TRUE)
  expect_equal(res$disagreement, power.roc.test(r.s100b, r.ndka, thresholds = c(0.2, 12), paired = TRUE)$disagreement)
  # Unpaired curves of different sizes have no common number of cases
  expect_equal(
    power.roc.test(u.s100b, u.ndka, thresholds = c(0.2, 12), paired = FALSE, ncases = 30)$power,
    power.roc.test(sensitivity1 = coords(u.s100b, 0.2, input = "threshold")$sensitivity, sensitivity2 = coords(u.ndka, 12, input = "threshold")$sensitivity, ncases = 30)$power
  )
  expect_silent(power.roc.test(u.s100b, u.ndka, thresholds = c(0.2, 12), paired = FALSE, power = 0.8))
  # Weighted curves are refused, as for the AUC
  weighted <- roc(aSAH$outcome, aSAH$ndka, weights = rep(1:2, length.out = nrow(aSAH)), quiet = TRUE)
  expect_error(power.roc.test(r.s100b, weighted, thresholds = c(0.2, 12)), "power.roc.test is not supported for ROC curves with observation weights.", fixed = TRUE)
})

test_that("power.roc.test of unpaired sensitivities with different numbers for the two tests", {
  # Obuchowski (1998), Eq. 4.3, p. 378: n2 = n n1 / (2 n1 - n)
  n <- power.roc.test(sensitivity1 = 0.7, sensitivity2 = 0.8, power = 0.8)$ncases
  res <- power.roc.test(sensitivity1 = 0.7, sensitivity2 = 0.8, power = 0.8, ncases = c(400, NA))
  expect_equal(res$ncases, c(400, n * 400 / (2 * 400 - n)))
  expect_equal(res$ncases[2], 231.3521, tolerance = 1e-6)
  expect_null(res$note)
  expect_equal(power.roc.test(sensitivity1 = 0.7, sensitivity2 = 0.8, power = 0.8, ncases = c(NA, 400))$ncases, rev(res$ncases))
  # The power and the level of given numbers
  expect_equal(power.roc.test(sensitivity1 = 0.7, sensitivity2 = 0.8, ncases = res$ncases)$power, 0.8)
  expect_equal(power.roc.test(sensitivity1 = 0.7, sensitivity2 = 0.8, ncases = res$ncases, power = 0.8, sig.level = NULL)$sig.level, 0.05)
  expect_equal(
    power.roc.test(specificity1 = 0.7, specificity2 = 0.8, ncontrols = c(300, 300))$power,
    power.roc.test(specificity1 = 0.7, specificity2 = 0.8, ncontrols = 300)$power
  )
  expect_equal(power.roc.test(sensitivity1 = 0.7, sensitivity2 = 0.8, ncases = c(Inf, 300))$power, power.roc.test(sensitivity1 = 0.7, sensitivity2 = 0.8, ncases = 600)$power)
  # The patients of each test
  expect_equal(power.roc.test(sensitivity1 = 0.7, sensitivity2 = 0.8, ncases = c(400, 200), prevalence = 0.2)$n, c(2000, 1000))
  # Unpaired curves are compared with their own numbers
  res <- power.roc.test(u.s100b, u.ndka, thresholds = c(0.2, 12), paired = FALSE)
  se <- c(coords(u.s100b, 0.2, input = "threshold")$sensitivity, coords(u.ndka, 12, input = "threshold")$sensitivity)
  expect_identical(res$ncases, c(length(u.s100b$cases), length(u.ndka$cases)))
  expect_equal(res$power, power.roc.test(sensitivity1 = se[1], sensitivity2 = se[2], ncases = res$ncases)$power)
  expect_equal(
    power.roc.test(u.s100b, u.ndka, thresholds = c(0.2, 12), paired = FALSE, ncases = c(100, NA), power = 0.8)$ncases,
    power.roc.test(sensitivity1 = se[1], sensitivity2 = se[2], ncases = c(100, NA), power = 0.8)$ncases
  )
})

test_that("power.roc.test checks the numbers of unpaired sensitivities", {
  skip_on_cran()
  # A number too small for any number of the other test
  n <- power.roc.test(sensitivity1 = 0.7, sensitivity2 = 0.8, power = 0.8)$ncases
  expect_identical(power.roc.test(sensitivity1 = 0.7, sensitivity2 = 0.8, power = 0.8, ncases = c(100, NA))$ncases, c(100, NaN))
  expect_equal(power.roc.test(sensitivity1 = 0.7, sensitivity2 = 0.8, power = 0.8, ncases = c(NA, n / 2))$ncases, c(Inf, n / 2))
  expect_equal(power.roc.test(sensitivity1 = 0.7, sensitivity2 = 0.8, power = 0.8, ncases = c(Inf, NA))$ncases, c(Inf, n / 2))
  msg <- "'ncases' must be one positive number, or two for unpaired tests, of which one can be NA."
  for (ncases in list(c(NA, NA), c(100, 0), c(100, 200, 300), "a", c("a", "b"), NA)) {
    expect_error(power.roc.test(sensitivity1 = 0.7, sensitivity2 = 0.8, ncases = ncases, power = 0.8), msg, fixed = TRUE)
  }
  expect_error(power.roc.test(sensitivity1 = 0.7, sensitivity2 = 0.8, ncases = c(100, NA)), "Exactly one of 'ncases', 'power' and 'sig.level' must be NULL.", fixed = TRUE)
  # One number only for one test, or paired tests
  msg <- "'ncases' must be a single positive number"
  expect_error(power.roc.test(sensitivity1 = 0.7, mu = 0.5, ncases = c(100, 200)), msg, fixed = TRUE)
  expect_error(power.roc.test(sensitivity1 = 0.7, width = NULL, ncases = c(100, 200)), msg, fixed = TRUE)
  expect_error(power.roc.test(sensitivity1 = 0.7, sensitivity2 = 0.8, disagreement = 0.3, ncases = c(100, 200)), msg, fixed = TRUE)
  expect_error(power.roc.test(r.s100b, thresholds = 0.2, mu = 0.5, ncases = "a"), msg, fixed = TRUE)
  expect_error(power.roc.test(r.s100b, r.ndka, thresholds = c(0.2, 12), paired = TRUE, ncases = c(10, 20)), msg, fixed = TRUE)
})
