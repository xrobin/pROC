library(pROC)

context("multiclass-delong")

# Xu (2024), Algorithm 1, written as in the paper: the structural components
# of each ordered pair of classes (i, j), on the column of i, stacked by class
xu_covariance <- function(response, scores1, scores2 = scores1) {
  classes <- levels(response)
  kernel <- function(x, y) (x > y) + (x == y) / 2
  components <- function(scores) {
    M <- lapply(classes, function(class) matrix(0, 0, sum(response == class)))
    names(M) <- classes
    for (i in classes) {
      for (j in setdiff(classes, i)) {
        phi <- outer(scores[response == i, i], scores[response == j, i], kernel)
        M[[i]] <- rbind(M[[i]], rowMeans(phi) - mean(phi))
        M[[j]] <- rbind(M[[j]], colMeans(phi) - mean(phi))
      }
    }
    M
  }
  M1 <- components(scores1)
  M2 <- components(scores2)
  pairs <- length(classes) * (length(classes) - 1)
  sum(sapply(classes, function(class) {
    n <- sum(response == class)
    sum(M1[[class]] %*% t(M2[[class]])) / (n - 1) / pairs^2 / n
  }))
}

mc.scores2 <- (mc.scores^2 + 0.3 * abs(matrix(cos(1:180), 60)))[, c("c", "a", "b")]
mc.ovo2 <- multiclass.roc(mc.response, mc.scores2)

test_that("the DeLong variance of a multiclass AUC is that of Xu (2024)", {
  expect_equal(var(mc.ovo), xu_covariance(mc.response, mc.scores))
  expect_equal(var(mc.ovo, method = "delong"), xu_covariance(mc.response, mc.scores))
  expect_equal(var(auc(mc.ovo)), xu_covariance(mc.response, mc.scores))
  expect_equal(var(mc.ovo2), xu_covariance(mc.response, mc.scores2))
  expect_message(covariance <- cov(mc.ovo, mc.ovo2), "Setting paired: TRUE")
  expect_equal(covariance, xu_covariance(mc.response, mc.scores, mc.scores2))
  expect_equal(cov(mc.ovo2, mc.ovo, paired = TRUE), covariance)
  expect_equal(cov(mc.ovo, mc.ovo, paired = TRUE), var(mc.ovo))
  # with ties, and classes of different sizes in another order
  response <- factor(rep(c("x", "y", "z", "t"), c(8, 5, 12, 6)), levels = c("x", "y", "z", "t"))
  scores <- sapply(c(x = 1, y = 2, z = 3, t = 4), function(k) round(sin(seq_len(31) * k) + (as.integer(response) == k), 1))
  expect_equal(var(multiclass.roc(response, scores[, c("t", "y", "x", "z")])), xu_covariance(response, scores))
})

test_that("with two classes it is the DeLong variance of the ROC curve", {
  two <- mc.response != "c"
  response <- droplevels(mc.response[two])
  p1 <- plogis(mc.marker[two] - 1.5)
  p2 <- plogis(4 * mc.scores[two, "b"])
  mc1 <- multiclass.roc(response, cbind(a = 1 - p1, b = p1))
  mc2 <- multiclass.roc(response, cbind(a = 1 - p2, b = p2))
  roc1 <- roc(response, p1, direction = "<", quiet = TRUE)
  roc2 <- roc(response, p2, direction = "<", quiet = TRUE)
  expect_equal(as.numeric(mc1$auc), as.numeric(roc1$auc))
  expect_equal(var(mc1), var(roc1))
  expect_equal(as.numeric(ci(mc1, scale = "auc")), as.numeric(ci(roc1, scale = "auc")))
  expect_equal(as.numeric(ci(mc1, scale = "logit")), as.numeric(ci(roc1, scale = "logit")))
  expect_equal(
    as.numeric(ci(mc1, conf.level = 0.9, sides = "lower", scale = "auc")),
    as.numeric(ci(roc1, conf.level = 0.9, sides = "lower", scale = "auc"))
  )
  expect_equal(cov(mc1, mc2, paired = TRUE), cov(roc1, roc2, paired = TRUE))
  ht.mc <- roc.test(mc1, mc2, paired = TRUE)
  ht.roc <- roc.test(roc1, roc2, paired = TRUE)
  expect_equal(ht.mc$statistic, ht.roc$statistic)
  expect_equal(ht.mc$p.value, ht.roc$p.value)
  expect_equal(ht.mc$conf.int, ht.roc$conf.int)
  ht.mc <- roc.test(mc1, mc2, paired = FALSE, alternative = "less")
  ht.roc <- roc.test(roc1, roc2, paired = FALSE, alternative = "less")
  expect_equal(ht.mc$statistic, ht.roc$statistic)
  expect_equal(ht.mc$p.value, ht.roc$p.value)
  expect_equal(ht.mc$conf.int, ht.roc$conf.int)
})

test_that("ci.auc and roc.test of a multiclass curve use the DeLong variance", {
  skip_on_cran()
  ci.mc <- ci(mc.ovo)
  expect_s3_class(ci.mc, "ci.auc")
  expect_equal(attr(ci.mc, "method"), "delong")
  expect_equal(attr(ci.mc, "scale"), "auc")
  ci.logit <- ci(mc.ovo, scale = "logit")
  expect_equal(attr(ci.logit, "scale"), "logit")
  expect_equal(as.numeric(ci.logit), plogis(qlogis(as.numeric(mc.ovo$auc)) + qnorm(c(.025, .5, .975)) * sqrt(var(mc.ovo)) / (as.numeric(mc.ovo$auc) * (1 - as.numeric(mc.ovo$auc)))))
  expect_warning(ci.boot <- ci(mc.ovo, method = "bootstrap", scale = "logit", boot.n = 20), "'scale' is ignored with the bootstrap method.", fixed = TRUE)
  expect_null(attr(ci.boot, "scale"))
  # boot.n is not used
  expect_equal(as.numeric(ci(mc.ovo, boot.n = -1)), as.numeric(ci.mc))
  se <- sqrt(xu_covariance(mc.response, mc.scores))
  expect_equal(as.numeric(ci.mc), as.numeric(mc.ovo$auc) + qnorm(c(.025, .5, .975)) * se)
  expect_output(print(ci.mc), "95% CI: 0.8671-0.9667 (DeLong)", fixed = TRUE)
  expect_equal(as.numeric(ci(mc.ovo, sides = "upper")), c(0, as.numeric(mc.ovo$auc), as.numeric(mc.ovo$auc) + qnorm(.95) * se))

  ht <- roc.test(mc.ovo, mc.ovo2, paired = TRUE)
  expect_s3_class(ht, "htest")
  expect_equal(ht$method, "DeLong's test for two correlated multiclass ROC curves")
  expect_null(ht$parameter)
  d <- as.numeric(mc.ovo$auc) - as.numeric(mc.ovo2$auc)
  sig <- sqrt(var(mc.ovo) + var(mc.ovo2) - 2 * cov(mc.ovo, mc.ovo2, paired = TRUE))
  expect_equal(ht$statistic, c(Z = d / sig))
  expect_equal(ht$p.value, 2 * pnorm(-abs(d / sig)))
  expect_equal(as.numeric(ht$conf.int), d + qnorm(c(.025, .975)) * sig)
  expect_equal(ht$estimate, c("AUC of roc1" = as.numeric(mc.ovo$auc), "AUC of roc2" = as.numeric(mc.ovo2$auc)))

  ht <- roc.test(mc.ovo, mc.ovo2, paired = FALSE)
  expect_equal(ht$method, "DeLong's test for two multiclass ROC curves")
  expect_equal(ht$statistic, c(D = d / sqrt(var(mc.ovo) + var(mc.ovo2))))
})

test_that("the DeLong variance of a multiclass AUC in percent is scaled", {
  percent <- multiclass.roc(mc.response, mc.scores, percent = TRUE)
  percent2 <- multiclass.roc(mc.response, mc.scores2, percent = TRUE)
  expect_equal(var(percent), var(mc.ovo) * 100^2)
  expect_equal(cov(percent, percent2, paired = TRUE), cov(mc.ovo, mc.ovo2, paired = TRUE) * 100^2)
  expect_equal(as.numeric(ci(percent)), as.numeric(ci(mc.ovo)) * 100)
  ht <- roc.test(percent, percent2, paired = TRUE)
  ht.fraction <- roc.test(mc.ovo, mc.ovo2, paired = TRUE)
  expect_equal(ht$statistic, ht.fraction$statistic)
  expect_equal(as.numeric(ht$conf.int), as.numeric(ht.fraction$conf.int) * 100)
})

test_that("cov of multiclass curves that differ only in their scale does not warn", {
  skip_on_cran()
  percent2 <- multiclass.roc(mc.response, mc.scores2, percent = TRUE)
  expect_no_warning(expect_equal(cov(mc.ovo, percent2, paired = TRUE), cov(mc.ovo, mc.ovo2, paired = TRUE) * 100))
})

test_that("roc.test of multiclass curves on different scales tests on fractions", {
  skip_on_cran()
  # The estimates on the scale of their curve, the CI and mu on the scale of roc1
  percent <- multiclass.roc(mc.response, mc.scores, percent = TRUE)
  ht <- roc.test(percent, mc.ovo2, paired = TRUE, alternative = "equivalence", mu = 10)
  ht.fraction <- roc.test(mc.ovo, mc.ovo2, paired = TRUE, alternative = "equivalence", mu = 0.1)
  expect_equal(ht$statistic, ht.fraction$statistic)
  expect_equal(ht$p.value, ht.fraction$p.value)
  expect_equal(ht$estimate, ht.fraction$estimate * c(100, 1))
  expect_equal(as.numeric(ht$conf.int), as.numeric(ht.fraction$conf.int) * 100)
  expect_equal(ht$null.value, ht.fraction$null.value * 100)
  ht <- roc.test(mc.ovo, multiclass.roc(mc.response, mc.scores2, percent = TRUE), paired = TRUE)
  expect_equal(ht$statistic, roc.test(mc.ovo, mc.ovo2, paired = TRUE)$statistic)
  expect_equal(ht$conf.int, roc.test(mc.ovo, mc.ovo2, paired = TRUE)$conf.int)
})

test_that("the bootstrap is the method where the DeLong variance does not apply", {
  skip_on_cran()
  scores.na <- mc.scores
  scores.na[7, "b"] <- NA
  others <- list(
    mc.ovr, mc.uv.ovo, mc.uv.ovr,
    auc(mc.ovo, average = "weighted"), auc(mc.ovo, partial.auc = c(1, .8)),
    multiclass.roc(mc.response, mc.scores, weights = mc.weights),
    multiclass.roc(mc.response, scores.na)
  )
  for (mc in others) {
    expect_equal(attr(ci(mc, boot.n = 20), "method"), "bootstrap")
    expect_error(ci(mc, method = "delong"), "DeLong's method is not supported for multiclass AUCs other than", fixed = TRUE)
    expect_error(var(mc, method = "delong"), "DeLong's method is not supported for multiclass AUCs other than", fixed = TRUE)
    expect_error(roc.test(mc.ovo, mc, method = "delong", paired = FALSE), "DeLong's method is not supported for multiclass AUCs other than", fixed = TRUE)
  }
  expect_equal(roc.test(mc.ovo, mc.uv.ovo, boot.n = 20, paired = TRUE)$method, "Bootstrap test for two correlated multiclass ROC curves")
  expect_error(cov(mc.ovo, mc.ovr, method = "delong", paired = TRUE), "DeLong's method is not supported for multiclass AUCs other than", fixed = TRUE)
  expect_error(ci(mc.ovo, method = "obuchowski"), "'arg' should be one of")
  # the bootstrap can be asked for
  expect_equal(attr(ci(mc.ovo, method = "bootstrap", boot.n = 20), "method"), "bootstrap")
  expect_equal(roc.test(mc.ovo, mc.ovo2, method = "bootstrap", boot.n = 20, paired = TRUE)$method, "Bootstrap test for two correlated multiclass ROC curves")
})

test_that("curves paired on the observations they share have a DeLong variance", {
  scores.na <- mc.scores
  scores.na[7, ] <- NA
  ht <- roc.test(multiclass.roc(mc.response, scores.na), mc.ovo2, paired = TRUE, paired.na.action = na.omit)
  expect_equal(ht$method, "DeLong's test for two correlated multiclass ROC curves")
  expect_equal(ht$statistic, roc.test(multiclass.roc(mc.response[-7], mc.scores[-7, ]), multiclass.roc(mc.response[-7], mc.scores2[-7, ]), paired = TRUE)$statistic)
})

test_that("a class with a single observation has no DeLong variance", {
  single <- multiclass.roc(mc.response[-(2:20)], mc.scores[-(2:20), ])
  expect_identical(var(single), NA_real_)
  for (scale in c("auc", "logit")) {
    for (sides in c("two.sided", "lower", "upper")) {
      expect_equal(as.numeric(ci(single, scale = scale, sides = sides)), rep(NA_real_, 3))
    }
  }
  expect_true(is.na(roc.test(single, single, paired = TRUE)$p.value))
})

test_that("partially paired multiclass curves are compared on all their observations", {
  # Two classes with complementary columns: M is the AUC of the ROC curve
  x1 <- replace(aSAH$s100b, c(3, 50, 60), NA)
  x2 <- replace(aSAH$ndka, c(10, 50, 90), NA)
  mv <- function(x) multiclass.roc(aSAH$outcome, data.frame(Good = -x, Poor = x), quiet = TRUE)
  m1 <- mv(x1)
  m2 <- mv(x2)
  case <- aSAH$outcome == "Poor"
  zg <- zhou_gatsonis(x1, x2, case)
  expect_equal(cov(m1, m2), zg$S[1, 2])
  res <- roc.test(m1, m2)
  expect_identical(res$method, "DeLong's test for two correlated multiclass ROC curves")
  expect_equal(unname(res$statistic), (zg$theta[1] - zg$theta[2]) / sqrt(sum(zg$S * c(1, -1, -1, 1))))
  # the bootstrap resamples the patients of either curve
  set.seed(42) # for the exact values
  boot <- cov(m1, m2, method = "bootstrap", boot.n = 10)
  set.seed(42)
  resampled <- bootstrap_partially_paired(x1, x2, case, 10)
  expect_equal(boot, cov(resampled[1, ], resampled[2, ]))
  # paired.na.action = na.omit: the patients in both curves
  ok <- !is.na(x1) & !is.na(x2)
  q <- function(x) multiclass.roc(aSAH$outcome[ok], data.frame(Good = -x[ok], Poor = x[ok]), quiet = TRUE)
  expect_equal(cov(m1, m2, paired.na.action = na.omit), cov(q(x1), q(x2)))
  expect_equal(roc.test(m1, m2, paired.na.action = na.omit)$statistic, roc.test(q(x1), q(x2))$statistic)
})

test_that("paired.na.action of multiclass curves", {
  skip_on_cran()
  m1 <- multiclass.roc(aSAH$gos6, replace(aSAH$s100b, 1:3, NA), levels = c(3, 4, 5), quiet = TRUE)
  m2 <- multiclass.roc(aSAH$gos6, replace(aSAH$ndka, 4:6, NA), levels = c(3, 4, 5), quiet = TRUE)
  expect_error(roc.test(m1, m2, paired.na.action = na.fail), "missing values")
  expect_error(cov(m1, m2, paired.na.action = "no such function"), "'paired.na.action' must be NULL, a function", fixed = TRUE)
  # ignored for unpaired curves
  expect_equal(cov(m1, m2, paired = FALSE, paired.na.action = na.fail), 0)
  # the bootstrap of univariate curves with partial pairing
  set.seed(42)
  expect_true(is.finite(roc.test(m1, m2, boot.n = 10)$statistic))
})

test_that("a paired.na.action that keeps the patients of one multiclass curve", {
  skip_on_cran()
  p1 <- replace(mc.scores, cbind(rep(c(3, 10, 20, 33, 50), 3), rep(1:3, each = 5)), NA)
  p2 <- replace(mc.scores2, cbind(rep(c(5, 10, 40, 41), 3), rep(1:3, each = 4)), NA)
  m1 <- multiclass.roc(mc.response, p1)
  m2 <- multiclass.roc(mc.response, p2)
  # the patients of roc1: as roc2 without those roc1 lacks
  keep1 <- function(d) d[!is.na(d[[2]]), , drop = FALSE]
  m2.of.m1 <- multiclass.roc(mc.response, replace(p2, cbind(rep(c(3, 20, 33, 50), 3), rep(1:3, each = 4)), NA))
  expect_equal(cov(m1, m2, paired.na.action = keep1), cov(m1, m2.of.m1))
  expect_equal(roc.test(m1, m2, paired.na.action = keep1)$statistic, roc.test(m1, m2.of.m1)$statistic)
  set.seed(42) # for the exact values
  a <- cov(m1, m2, method = "bootstrap", boot.n = 10, paired.na.action = keep1)
  set.seed(42)
  expect_equal(a, cov(m1, m2.of.m1, method = "bootstrap", boot.n = 10))
})

test_that("partially paired multiclass curves with a variance of the difference below zero give NaN", {
  skip_on_cran()
  y <- factor(rep(c("a", "b", "c"), each = 6))
  p1 <- matrix(c(
    NA, 0.118, 0.223, 0.188, NA, 0.722, 0.437, 0.865, 0.049, NA, 0.9, NA, 0.839, NA, 0.174, 0.498, 0.243, NA,
    NA, 0.707, 0.43, 0.81, NA, 0.137, 0.673, 0.186, 0.141, NA, 0.135, NA, 0.941, NA, 0.949, 0.726, 0.426, NA,
    NA, 0.861, 0.749, 0.926, NA, 0.71, 0.74, 0.125, 0.838, NA, 0.846, NA, 0.816, NA, 0.879, 0.318, 0.785, NA
  ), ncol = 3, dimnames = list(NULL, c("a", "b", "c")))
  p2 <- matrix(c(
    0.083, NA, NA, 0.23, 0.053, 0.795, 0.398, NA, NA, 0.275, 0.957, 0.658, 0.841, 0.682, 0.177, NA, NA, 0.825,
    0.762, NA, NA, 0.858, 0.204, 0.053, 0.7, NA, NA, 0.31, 0.05, 0.125, 0.962, 0.796, 0.981, NA, NA, 0.858,
    0.56, NA, NA, 0.928, 0.597, 0.664, 0.714, NA, NA, 0.773, 0.872, 0.567, 0.864, 0.401, 0.894, NA, NA, 0.439
  ), ncol = 3, dimnames = list(NULL, c("a", "b", "c")))
  m1 <- multiclass.roc(y, p1, quiet = TRUE)
  m2 <- multiclass.roc(y, p2, quiet = TRUE)
  expect_lt(var(m1) + var(m2) - 2 * cov(m1, m2), 0)
  expect_no_warning(res <- roc.test(m1, m2))
  expect_true(is.nan(res$statistic))
})

test_that("roc.test of multiclass curves tests against mu", {
  # each observation rescaled: another ranking of the observations
  mc.ovo2 <- multiclass.roc(mc.response, mc.scores * (1 + abs(sin(seq_len(60)))))
  test0 <- roc.test(mc.ovo, mc.ovo2, method = "delong", paired = TRUE)
  test <- roc.test(mc.ovo, mc.ovo2, method = "delong", paired = TRUE, alternative = "equivalence", mu = 0.1)
  d <- unname(test$estimate[1] - test$estimate[2])
  se <- d / unname(test0$statistic)
  p <- c(pnorm(-(d + 0.1) / se), pnorm((d - 0.1) / se))
  expect_equal(test$p.value, max(p))
  expect_identical(test$null.value, c("difference in AUC" = -0.1, "difference in AUC" = 0.1))
  expect_identical(test$conf.int, test0$conf.int)
})
