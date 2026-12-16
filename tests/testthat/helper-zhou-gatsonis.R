# AUCs and covariance matrix S of two partially paired curves, from their
# predictors x1 and x2 (NA where a curve lacks the patient) and 'case'
# (logical), with controls < cases: Zhou and Gatsonis (1996), pp. 1688-1690,
# computed from the definitions. Also the parts of the covariance, for the
# power: xi10 and xi01, and the numbers of cases m and controls n in each
# curve (m1, m2) and in both (m12).
zhou_gatsonis <- function(x1, x2, case) {
  psi <- function(x, y) (x > y) + 0.5 * (x == y)
  place <- function(x) {
    x <- as.numeric(x)
    v10 <- v01 <- rep(NA_real_, length(x))
    cases <- case & !is.na(x)
    controls <- !case & !is.na(x)
    P <- outer(x[cases], x[controls], psi)
    v10[cases] <- rowMeans(P)
    v01[controls] <- colMeans(P)
    list(theta = mean(P), v10 = v10, v01 = v01, m = sum(cases), n = sum(controls))
  }
  p1 <- place(x1)
  p2 <- place(x2)
  both <- !is.na(x1) & !is.na(x2)
  m12 <- sum(both & case)
  n12 <- sum(both & !case)
  xi10 <- sum(((p1$v10 - p1$theta) * (p2$v10 - p2$theta))[both & case]) / (m12 - 1)
  xi01 <- sum(((p1$v01 - p1$theta) * (p2$v01 - p2$theta))[both & !case]) / (n12 - 1)
  variance <- function(p) var(p$v10, na.rm = TRUE) / p$m + var(p$v01, na.rm = TRUE) / p$n
  covariance <- m12 / (p1$m * p2$m) * xi10 + n12 / (p1$n * p2$n) * xi01
  list(
    theta = c(p1$theta, p2$theta),
    S = matrix(c(variance(p1), covariance, covariance, variance(p2)), 2),
    var10 = c(var(p1$v10, na.rm = TRUE), var(p2$v10, na.rm = TRUE)),
    var01 = c(var(p1$v01, na.rm = TRUE), var(p2$v01, na.rm = TRUE)),
    xi10 = xi10, xi01 = xi01,
    m = c(p1$m, p2$m), n = c(p1$n, p2$n), m12 = m12, n12 = n12
  )
}

# The two-sided p-value of the paired DeLong test from zhou_gatsonis()
zhou_gatsonis_p <- function(zg) {
  z <- (zg$theta[1] - zg$theta[2]) / sqrt(sum(zg$S * c(1, -1, -1, 1)))
  2 * pnorm(-abs(z))
}

# The AUCs of the bootstrap of two partially paired curves (as
# zhou_gatsonis()), resampling the patients: a row per curve, a column per
# replicate, drawn as pROC draws them. Stratified: the controls, then the
# cases, in the order of the data. Otherwise: the patients of the first curve
# in the order of the data, then the controls and the cases of the second
# curve only.
bootstrap_partially_paired <- function(x1, x2, case, boot.n, stratified = TRUE) {
  auc <- function(x, rows) {
    x <- as.numeric(x[rows])
    cases <- x[case[rows] & !is.na(x)]
    controls <- x[!case[rows] & !is.na(x)]
    mean(outer(cases, controls, function(a, b) (a > b) + 0.5 * (a == b)))
  }
  present <- !is.na(x1) | !is.na(x2)
  control.rows <- which(!case & present)
  case.rows <- which(case & present)
  patients <- c(which(!is.na(x1)), which(!case & is.na(x1) & present), which(case & is.na(x1) & present))
  replicate(boot.n, {
    rows <- if (stratified) {
      c(
        control.rows[sample.int(length(control.rows), replace = TRUE)],
        case.rows[sample.int(length(case.rows), replace = TRUE)]
      )
    } else {
      patients[sample.int(length(patients), replace = TRUE)]
    }
    c(auc(x1, rows), auc(x2, rows))
  })
}
