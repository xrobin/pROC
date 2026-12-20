# Hanley JA, McNeil BJ (1982) Radiology 143:29-36: Table I, rated CT images
hm.table1 <- roc(
  controls = rep(1:5, c(33, 6, 6, 11, 2)), cases = rep(1:5, c(3, 2, 2, 11, 33)),
  quiet = TRUE
)
# A curve with AUC 'theta' and n cases and n controls: every case above
# theta * n controls
hm_curve <- function(theta, n) {
  roc(controls = seq_len(n), cases = rep(theta * n + 0.5, n), quiet = TRUE)
}
# Formula 1, and Equation 2 for Q1 and Q2
hm_formula1 <- function(theta, Q1, Q2, nA, nN) {
  (theta * (1 - theta) + (nA - 1) * (Q1 - theta^2) + (nN - 1) * (Q2 - theta^2)) / (nA * nN)
}
hm_formula1_exp <- function(theta, nA, nN) {
  hm_formula1(theta, theta / (2 - theta), 2 * theta^2 / (1 + theta), nA, nN)
}

test_that("var with method = 'hanley.mcneil' is that of Table II", {
  # The totals of rows 5 to 7 of Table II (p. 31)
  W <- 2642 / (58 * 51)
  Q2 <- (142612 + 2 / 3) / (51 * 58^2)
  Q1 <- (123432 + 2 / 3) / (58 * 51^2)
  expect_equal(var(hm.table1, method = "hanley.mcneil"), hm_formula1(W, Q1, Q2, 51, 58))
  expect_equal(round(sqrt(var(hm.table1, method = "hanley.mcneil")), 3), 0.032)
})

test_that("var with method = 'hanley.mcneil.exp' gives the SEs of section V", {
  # theta = 0.85: SE of 4.37% with 40 cases and controls, 3.56% with 60 (p. 33)
  expect_equal(round(sqrt(var(hm_curve(0.85, 40), method = "hanley.mcneil.exp")), 4), 0.0437)
  expect_equal(round(sqrt(var(hm_curve(0.85, 60), method = "hanley.mcneil.exp")), 4), 0.0356)
  expect_equal(var(r.s100b, method = "hanley.mcneil.exp"), hm_formula1_exp(as.numeric(r.s100b$auc), 41, 72))
})

test_that("Hanley and McNeil's variance is on the scale of the curve", {
  for (method in c("hanley.mcneil", "hanley.mcneil.exp")) {
    expect_equal(var(r.s100b.percent, method = method), var(r.s100b, method = method) * 100^2)
    expect_equal(var(auc(r.s100b), method = method), var(r.s100b, method = method))
  }
})

test_that("confint and roc.test of one curve use Hanley and McNeil's SE", {
  for (method in c("hanley.mcneil", "hanley.mcneil.exp")) {
    se <- sqrt(var(r.s100b, method = method))
    auc <- as.numeric(r.s100b$auc)
    ci <- confint(r.s100b, method = method)
    expect_equal(c(ci$lower, ci$upper), auc + qnorm(c(0.025, 0.975)) * se)
    expect_equal(attr(ci, "method"), method)
    test <- roc.test(r.s100b, method = method)
    expect_equal(unname(test$statistic), (auc - 0.5) / se)
    expect_equal(as.numeric(test$conf.int), c(ci$lower, ci$upper))
  }
})

test_that("roc.test of two unpaired curves with Hanley and McNeil's SEs", {
  for (method in c("hanley.mcneil", "hanley.mcneil.exp")) {
    test <- roc.test(r.s100b, r.ndka, method = method, paired = FALSE)
    expect_equal(
      unname(test$statistic),
      (as.numeric(r.s100b$auc) - as.numeric(r.ndka$auc)) /
        sqrt(var(r.s100b, method = method) + var(r.ndka, method = method))
    )
    expect_equal(cov(r.s100b, r.ndka, method = method, paired = FALSE), 0)
  }
})

test_that("power.roc.test with method = 'hanley.mcneil.exp' gives Table III", {
  # Equation 3 (p. 35): theta1 = 0.825, theta2 = 0.900, 80% power, one-sided
  # 5% test: 176 cases and 176 controls for each curve
  V <- function(theta) theta / (2 - theta) + 2 * theta^2 / (1 + theta) - 2 * theta^2
  n <- ((qnorm(0.95) * sqrt(2 * V(0.825)) + qnorm(0.8) * sqrt(V(0.825) + V(0.9))) / 0.075)^2
  power <- power.roc.test(hm_curve(0.825, 40), hm_curve(0.9, 40),
    paired = FALSE,
    method = "hanley.mcneil.exp", power = 0.8, alternative = "one.sided"
  )
  expect_equal(power$ncases, n)
  expect_equal(power$ncontrols, n)
  expect_equal(floor(n), 176)
  # From the expected AUCs alone, as binormal parameters
  parslist <- list(A1 = sqrt(2) * qnorm(0.825), B1 = 1, A2 = sqrt(2) * qnorm(0.9), B2 = 1, rn = 0, ra = 0, delta = 0.075)
  power <- power.roc.test(parslist, method = "hanley.mcneil.exp", power = 0.8, alternative = "one.sided")
  expect_equal(power$ncases, n)
  expect_equal(power$ncontrols, n)
  expect_output(print(power), "Hanley and McNeil's method with the exponential model for two ROC curves")
})

test_that("power.roc.test of one AUC with method = 'hanley.mcneil.exp'", {
  # n_cases * var for large samples: (Q2 - theta^2) + (Q1 - theta^2) / kappa
  v <- function(theta, kappa) (2 * theta^2 / (1 + theta) - theta^2) + (theta / (2 - theta) - theta^2) / kappa
  power <- power.roc.test(auc = 0.8, ncases = 30, ncontrols = 60, method = "hanley.mcneil.exp")
  zbeta <- (sqrt(30) * 0.3 - qnorm(0.975) * sqrt(v(0.5, 2))) / sqrt(v(0.8, 2))
  expect_equal(power$power, pnorm(zbeta))
  # The null variance is that of the Mann-Whitney statistic
  expect_equal(v(0.5, 2), (1 + 1 / 2) / 12)
  expect_equal(
    power.roc.test(r.s100b, method = "hanley.mcneil.exp")$power,
    power.roc.test(auc = as.numeric(r.s100b$auc), ncases = 41, ncontrols = 72, method = "hanley.mcneil.exp")$power
  )
})

test_that("Hanley and McNeil's methods print their name", {
  expect_output(print(confint(r.s100b, method = "hanley.mcneil")), "Hanley and McNeil")
  expect_output(print(confint(r.s100b, method = "hanley.mcneil.exp")), "Hanley and McNeil, exponential model")
  expect_output(print(power.roc.test(r.s100b, method = "hanley.mcneil")), "Hanley and McNeil's test for one ROC curve")
})

test_that("Table II counts every tie of the data", {
  skip_on_cran()
  # Q1 and Q2 by brute force over the triplets of observations: two tied
  # with the third count 1/3, one 1/2 (Table II, rows 6 and 7)
  brute <- function(roc) {
    x <- as.numeric(roc$cases)
    y <- as.numeric(roc$controls)
    if (roc$direction == ">") {
      x <- -x
      y <- -y
    }
    s <- outer(x, y, function(a, b) (a > b) + (a == b) / 2)
    triplet <- function(a, b, c) {
      ifelse(a > c & b > c, 1, ifelse((a > c & b == c) | (a == c & b > c), 1 / 2, ifelse(a == c & b == c, 1 / 3, 0)))
    }
    Q1 <- mean(vapply(y, function(c) mean(outer(x, x, triplet, c = c)), numeric(1)))
    Q2 <- mean(vapply(x, function(c) mean(outer(-y, -y, triplet, c = -c)), numeric(1)))
    hm_formula1(mean(s), Q1, Q2, length(x), length(y))
  }
  for (roc in list(r.wfns, r.s100b, r.ndka, hm.table1, roc(aSAH$outcome, -aSAH$s100b, quiet = TRUE))) {
    expect_equal(var(roc, method = "hanley.mcneil"), brute(roc))
  }
  # The direction of the curve
  expect_equal(var(roc(aSAH$outcome, -as.numeric(aSAH$wfns), quiet = TRUE), method = "hanley.mcneil"), var(r.wfns, method = "hanley.mcneil"))
})

test_that("Hanley and McNeil's variance is computed in doubles", {
  skip_on_cran()
  # 1e5 controls in two tied blocks: products of counts beyond the integers
  r <- roc(controls = rep(1:2, each = 50000), cases = rep(2:3, each = 20), quiet = TRUE)
  theta <- (20 * 75000 + 20 * 1e5) / (40 * 1e5)
  Q1 <- (50000 * 40^2 + 50000 * (20^2 + 20 * 20 + 20^2 / 3)) / (1e5 * 40^2)
  Q2 <- (20 * (50000^2 + 50000 * 50000 + 50000^2 / 3) + 20 * 1e5^2) / (40 * 1e5^2)
  expect_equal(var(r, method = "hanley.mcneil"), hm_formula1(theta, Q1, Q2, 40, 1e5))
  expect_equal(var(r, method = "hanley.mcneil.exp"), hm_formula1_exp(theta, 40, 1e5))
  big <- roc(controls = seq_len(5e4), cases = seq_len(5e4) + 1e4, quiet = TRUE)
  expect_false(is.na(var(big, method = "hanley.mcneil")))
  expect_false(is.na(var(big, method = "hanley.mcneil.exp")))
})

test_that("Hanley and McNeil's methods refuse what Formula 1 does not cover", {
  skip_on_cran()
  for (method in c("hanley.mcneil", "hanley.mcneil.exp")) {
    expect_error(var(smooth(r.s100b), method = method), "smoothed")
    expect_error(var(auc(r.s100b, partial.auc = c(0.9, 0.99)), method = method), "partial AUC")
    expect_error(confint(auc(r.s100b, partial.auc = c(1, 0.9)), method = method), "partial AUC")
    expect_error(confint(smooth(r.s100b), "auc", method = method), "smoothed")
    weighted <- roc(aSAH$outcome, aSAH$s100b, weights = rep(2, nrow(aSAH)), quiet = TRUE)
    expect_error(var(weighted, method = method), "weights")
    expect_error(roc.test(r.s100b, r.ndka, method = method, paired = TRUE), "paired")
    expect_error(cov(r.s100b, r.ndka, method = method, paired = TRUE), "paired")
    expect_error(power.roc.test(r.s100b, r.ndka, method = method, paired = TRUE, power = 0.8), "paired")
    expect_error(roc.test(smooth(r.s100b), smooth(r.ndka), method = method, paired = FALSE), "smoothed")
  }
  expect_error(power.roc.test(r.s100b, r.ndka, method = "hanley.mcneil.exp", paired = FALSE, power = 0.8, mu = 0.1), "mu")
  expect_error(power.roc.test(auc = 0.8, ncases = 30, ncontrols = 30, method = "hanley.mcneil"), "requires a ROC curve")
  # an abbreviation is ambiguous, as with a curve
  expect_error(power.roc.test(auc = 0.8, ncases = 30, ncontrols = 30, method = "hanley"), "should be one of")
  expect_error(power.roc.test(r.s100b, method = "hanley"), "should be one of")
  parslist <- list(A1 = 1.3, B1 = 1, A2 = 1.8, B2 = 1, rn = 0, ra = 0, delta = 0.075)
  expect_error(power.roc.test(parslist, power = 0.8, method = "hanley.mcneil"), "requires a ROC curve")
  expect_error(power.roc.test(modifyList(parslist, list(rn = 0.5)), power = 0.8, method = "hanley.mcneil.exp"), "unpaired")
  expect_error(power.roc.test(c(parslist, FPR11 = 0, FPR12 = 0.2, FPR21 = 0, FPR22 = 0.2), power = 0.8, method = "hanley.mcneil.exp"), "partial AUC")
  expect_warning(power.roc.test(r.s100b, method = "hanley.mcneil", kappa = 2, power = 0.9), "kappa")
})
