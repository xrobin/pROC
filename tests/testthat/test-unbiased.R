# The unbiased variance of the AUC (Tcheuko, Gallas and Samuelson, 2016)

# The R code of Tcheuko et al. (2016, sect. 8, pp. 94-95), as published: the
# AUC of cases y and controls x and its unbiased variance; with y0 and x0,
# the difference of two paired AUCs and its unbiased variance
tcheuko_auc_var <- function(y, x, y0 = NA, x0 = NA, DeLong = FALSE) {
  k <- function(x, y) (sign(y - x) + 1) / 2
  m <- length(y)
  n <- length(x)
  X <- outer(x, y, k)
  if (length(y) == length(y0) && length(x) == length(x0)) X <- X - outer(x0, y0, k)
  MSA <- m * var(rowMeans(X))
  MSB <- n * var(colMeans(X))
  MST <- var(as.vector(X))
  ev <- ifelse(DeLong, 0, ((n * m - 1) * MST - (n - 1) * MSA - (m - 1) * MSB) / ((n - 1) * (m - 1)))
  c(mean(X), (MSA + MSB - ev) / (m * n))
}

test_that("var(method = 'unbiased') is the estimate of Tcheuko et al.", {
  expect_equal(var(r.s100b, method = "unbiased"), tcheuko_auc_var(r.s100b$cases, r.s100b$controls)[2])
  expect_equal(var(r.s100b, method = "unbiased"), 0.0026454051624469758)
  # ties, ordered predictor
  expect_equal(var(r.wfns, method = "unbiased"), tcheuko_auc_var(as.numeric(r.wfns$cases), as.numeric(r.wfns$controls))[2])
  expect_equal(var(r.ndka.percent, method = "unbiased"), tcheuko_auc_var(r.ndka$cases, r.ndka$controls)[2] * 100^2)
  expect_equal(var(auc(r.s100b), method = "unbiased"), var(r.s100b, method = "unbiased"))
  # their DeLong estimate is pROC's
  expect_equal(var(r.s100b), tcheuko_auc_var(r.s100b$cases, r.s100b$controls, DeLong = TRUE)[2])
})

test_that("the unbiased variance handles direction '>' and more cases than controls", {
  controls <- c(0.3, -1.2, 0.8, 1.1, 0.8)
  cases <- c(-0.5, -2.1, -0.9, 0.8, -1.4, -0.2, -1.7, -2.4, 0.1)
  r <- roc(controls = controls, cases = cases, direction = ">", quiet = TRUE)
  expect_equal(var(r, method = "unbiased"), tcheuko_auc_var(-cases, -controls)[2])
})

test_that("the unbiased covariance of paired curves with more cases than controls", {
  controls <- c(0.3, -1.2, 0.8, 1.1, 0.8)
  cases <- c(-0.5, 2.1, 0.9, 0.8, 1.4, -0.2, 1.7, 2.4, 0.1)
  response <- rep(0:1, c(5, 9))
  r1 <- roc(response, c(controls, cases), direction = "<", quiet = TRUE)
  r2 <- roc(response, c(controls, cases)^2, direction = "<", quiet = TRUE)
  difference <- tcheuko_auc_var(cases, controls, cases^2, controls^2)
  expect_equal(var(r1, method = "unbiased") + var(r2, method = "unbiased") - 2 * cov(r1, r2, method = "unbiased"), difference[2])
})

test_that("cov and roc.test use the unbiased variance of the difference of paired AUCs", {
  difference <- tcheuko_auc_var(r.s100b$cases, r.s100b$controls, r.ndka$cases, r.ndka$controls)
  v1 <- var(r.s100b, method = "unbiased")
  v2 <- var(r.ndka, method = "unbiased")
  covariance <- cov(r.s100b, r.ndka, method = "unbiased", paired = TRUE)
  expect_equal(v1 + v2 - 2 * covariance, difference[2])
  expect_equal(cov(list(r.s100b, r.ndka), method = "unbiased", paired = TRUE), matrix(c(v1, covariance, covariance, v2), 2))
  test <- roc.test(r.s100b, r.ndka, method = "unbiased", paired = TRUE)
  expect_equal(unname(test$statistic), difference[1] / sqrt(difference[2]))
  expect_named(test$statistic, "Z")
  expect_equal(test$p.value, roc.test(list(r.s100b, r.ndka), method = "unbiased", paired = TRUE)$p.value)
  expect_equal(test$conf.int[1:2], difference[1] + c(-1, 1) * qnorm(0.975) * sqrt(difference[2]))
  # unpaired: the sum of the variances
  test <- roc.test(r.s100b, r.ndka, method = "unbiased", paired = FALSE)
  expect_equal(unname(test$statistic), difference[1] / sqrt(v1 + v2))
  expect_named(test$statistic, "D")
  # unpaired lists: the variances only
  test.list <- roc.test(list(r.s100b, r.ndka), method = "unbiased", paired = FALSE)
  expect_equal(test.list$statistic, test$statistic)
  expect_equal(cov(list(r.s100b, r.ndka), method = "unbiased", paired = FALSE), diag(c(v1, v2)))
  # identical curves: no difference
  expect_equal(roc.test(r.s100b, r.s100b, method = "unbiased", paired = TRUE)$p.value, 1)
})

test_that("roc.test of one curve and of three curves with the unbiased variance", {
  test <- roc.test(r.s100b, method = "unbiased")
  expect_equal(unname(test$statistic), (as.numeric(r.s100b$auc) - 0.5) / sqrt(var(r.s100b, method = "unbiased")))
  rocs <- list(r.s100b, r.ndka, r.wfns)
  test <- roc.test(rocs, method = "unbiased", paired = TRUE)
  # DeLong et al. (1988), Eq. 5 (p. 841), with the unbiased covariance matrix
  L <- rbind(c(1, -1, 0), c(0, 1, -1))
  d <- L %*% vapply(rocs, function(r) as.numeric(r$auc), numeric(1))
  S <- cov(rocs, method = "unbiased", paired = TRUE)
  expect_equal(unname(test$parameter), 2)
  expect_equal(unname(test$statistic), drop(t(d) %*% solve(L %*% S %*% t(L), d)))
})

test_that("confint(method = 'unbiased') is the normal interval of the unbiased variance", {
  ci <- confint(r.s100b, method = "unbiased")
  expect_equal(c(ci$lower, ci$upper), as.numeric(r.s100b$auc) + c(-1, 1) * qnorm(0.975) * sqrt(var(r.s100b, method = "unbiased")))
  expect_equal(confint(auc(r.s100b.percent), method = "unbiased")$lower, ci$lower * 100)
  expect_output(print(ci), "unbiased variance")
})

test_that("the unbiased variance is NA with a single control, and 0 for a perfect curve", {
  skip_on_cran()
  expect_true(is.na(var(roc(controls = 3, cases = c(2, 4, 5), quiet = TRUE), method = "unbiased")))
  expect_warning(v <- var(roc(controls = 1:3, cases = 4:6, quiet = TRUE), method = "unbiased"), "AUC == 1")
  expect_equal(v, 0)
})

test_that("method = 'unbiased' refuses partial AUCs, smoothed curves, weights and partial pairing", {
  skip_on_cran()
  expect_error(var(auc(r.s100b, partial.auc = c(1, 0.9)), method = "unbiased"), "partial AUC")
  expect_error(confint(auc(r.s100b, partial.auc = c(1, 0.9)), method = "unbiased"), "partial AUC")
  expect_error(var(smooth(r.s100b), method = "unbiased"), "smoothed ROCs")
  expect_error(confint(smooth(r.s100b), "auc", method = "unbiased"), "smoothed ROCs")
  expect_error(roc.test(smooth(r.s100b), method = "unbiased"), "smoothed ROCs")
  weighted <- roc(aSAH$outcome, aSAH$s100b, weights = rep(1:2, length.out = nrow(aSAH)), quiet = TRUE)
  expect_error(var(weighted, method = "unbiased"), "The unbiased method is not supported for ROC curves with observation weights")
  expect_error(confint(weighted, method = "unbiased"), "observation weights")
  x1 <- aSAH$s100b
  x2 <- aSAH$ndka
  x1[c(3, 50)] <- NA
  x2[c(10, 90)] <- NA
  r1 <- roc(aSAH$outcome, x1, quiet = TRUE)
  r2 <- roc(aSAH$outcome, x2, quiet = TRUE)
  expect_error(cov(r1, r2, method = "unbiased", paired = TRUE, paired.na.action = na.pass), "partially paired")
  expect_error(roc.test(r1, r2, method = "unbiased", paired = TRUE, paired.na.action = na.pass), "partially paired")
  expect_error(roc.test(list(r1, r2), method = "unbiased", paired = TRUE, paired.na.action = na.pass), "partially paired")
  # a negative variance of the difference: no statistic, also at the observed difference
  response <- c(0, 0, 0, 0, 0, 1, 1)
  s1 <- roc(response, c(5, 5, 1, 2, 3, 6, 2), direction = "<", quiet = TRUE)
  s2 <- roc(response, c(4, 6, 4, 3, 2, 6, 2), direction = "<", quiet = TRUE)
  expect_true(is.nan(roc.test(s1, s2, method = "unbiased", paired = TRUE)$p.value))
  observed <- as.numeric(s1$auc) - as.numeric(s2$auc)
  expect_true(is.nan(roc.test(s1, s2, method = "unbiased", paired = TRUE, mu = observed)$p.value))
  expect_true(is.nan(roc.test(list(s1, s2), method = "unbiased", paired = TRUE, mu = observed)$p.value))
  # the patients of both curves
  ok <- !is.na(x1) & !is.na(x2)
  expect_equal(
    cov(r1, r2, method = "unbiased", paired = TRUE, paired.na.action = na.omit),
    cov(roc(aSAH$outcome[ok], x1[ok], quiet = TRUE), roc(aSAH$outcome[ok], x2[ok], quiet = TRUE), method = "unbiased", paired = TRUE)
  )
  # by default (paired.na.action = NULL), with a message
  expect_message(
    expect_equal(cov(r1, r2, method = "un", paired = TRUE), cov(r1, r2, method = "unbiased", paired = TRUE, paired.na.action = na.omit)),
    "Setting paired.na.action: na.omit (109 of 113 patients in every curve)",
    fixed = TRUE
  )
  ht <- roc.test(r1, r2, method = "unbiased", paired = TRUE, paired.na.action = na.omit)
  expect_message(expect_equal(roc.test(r1, r2, method = "unbiased", paired = TRUE)$p.value, ht$p.value), "Setting paired.na.action")
  expect_message(expect_equal(roc.test(list(r1, r2), method = "unbiased", paired = TRUE)$p.value, ht$p.value), "Setting paired.na.action")
  expect_message(expect_equal(cov(list(r1, r2), method = "unbiased", paired = TRUE)[1, 2], cov(r1, r2, method = "unbiased", paired = TRUE, paired.na.action = na.omit)), "Setting paired.na.action")
  # nothing removed: no message
  expect_no_message(cov(r.s100b, r.ndka, method = "unbiased", paired = TRUE))
  # the other methods keep every patient
  expect_equal(cov(r1, r2, paired = TRUE), cov(r1, r2, paired = TRUE, paired.na.action = na.pass))
  r.reversed <- roc(aSAH$outcome, -aSAH$ndka, direction = ">", quiet = TRUE)
  expect_warning(roc.test(r.s100b, r.reversed, method = "unbiased", paired = TRUE), "The unbiased method should not be applied")
})
