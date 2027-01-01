library(pROC)
data(aSAH)

# Expected information n p' p'^T / p of the categories, with the
# derivatives p' of their probabilities 'probs(theta)' by central differences
numerical_information <- function(probs, theta, n) {
  h <- 1e-6
  jacobian <- vapply(seq_along(theta), function(i) {
    e <- replace(numeric(length(theta)), i, h)
    (probs(theta + e) - probs(theta - e)) / (2 * h)
  }, numeric(length(n)))
  crossprod(jacobian * sqrt(n / probs(theta)))
}

s.s100b <- smooth(r.s100b)

# The data of binormal_paired_loglik: the paired tables k and l, and the
# unpaired observations of each curve (none by default)
paired_data <- function(k, l, unpaired = list(list(controls = 0 * k[, 1], cases = 0 * k[, 1]), list(controls = 0 * k[1, ], cases = 0 * k[1, ]))) {
  list(controls = k, cases = l, unpaired = unpaired)
}

test_that("the ML variance of a binormal fit is O&M Eq. 6 with the inverse expected information", {
  fit <- s.s100b$binormal
  k <- fit$categories$controls
  l <- fit$categories$cases
  probs <- function(theta) unlist(pROC:::binormal_probs(theta[1], theta[2], theta[-(1:2)]))
  info <- numerical_information(probs, c(fit$a, fit$b, fit$cutpoints), rep(c(sum(k), sum(l)), each = length(k)))
  # gradient of the AUC pnorm(a / sqrt(1 + b^2)) in a and b
  gradient <- c(
    dnorm(fit$a / sqrt(1 + fit$b^2)) / sqrt(1 + fit$b^2),
    -dnorm(fit$a / sqrt(1 + fit$b^2)) * fit$a * fit$b / (1 + fit$b^2)^1.5,
    numeric(length(fit$cutpoints))
  )
  expect_equal(var(s.s100b), drop(gradient %*% solve(info, gradient)), tolerance = 1e-6)
  expect_equal(var(s.s100b), 0.0026694004298121847)
})

test_that("vcov of a binormal fit is the (a, b) block of the inverse expected information", {
  fit <- s.s100b$binormal
  k <- fit$categories$controls
  l <- fit$categories$cases
  probs <- function(theta) unlist(pROC:::binormal_probs(theta[1], theta[2], theta[-(1:2)]))
  info <- numerical_information(probs, c(fit$a, fit$b, fit$cutpoints), rep(c(sum(k), sum(l)), each = length(k)))
  expect_identical(coef(s.s100b), c(a = fit$a, b = fit$b))
  expect_identical(dimnames(vcov(s.s100b)), list(c("a", "b"), c("a", "b")))
  expect_equal(unname(vcov(s.s100b)), solve(info)[1:2, 1:2], tolerance = 1e-6)
  expect_equal(unname(vcov(s.s100b)), matrix(c(0.03800122, 0.00687215, 0.00687215, 0.01266863), 2), tolerance = 1e-6)
  # the scale of the curve does not change the parameters
  s.percent <- smooth(r.s100b.percent)
  expect_equal(coef(s.percent), coef(s.s100b))
  expect_equal(vcov(s.percent), vcov(s.s100b))
})

test_that("ci of the parameters of a binormal fit is the Wald interval of D&A pp. 493-494", {
  ci <- ci(s.s100b, of = "parameters")
  se <- sqrt(diag(vcov(s.s100b)))
  expect_s3_class(ci, c("ci.parameters", "ci"))
  expect_identical(attr(ci, "method"), "ml")
  expect_identical(attr(ci, "conf.level"), 0.95)
  expect_identical(dimnames(ci), list(c("a", "b"), c("2.5%", "50%", "97.5%")))
  # as the other CIs
  expect_identical(colnames(ci), colnames(ci.se(r.s100b, boot.n = 2, progress = "none")))
  expect_identical(ci[, "50%"], coef(s.s100b))
  expect_equal(ci[, "2.5%"], coef(s.s100b) - qnorm(0.975) * se)
  expect_equal(ci[, "97.5%"], coef(s.s100b) + qnorm(0.975) * se)
  expect_equal(unname(ci[, c("2.5%", "97.5%")]), unname(confint.default(s.s100b)))
  expect_equal(unname(ci(s.s100b, of = "parameters", conf.level = 0.9)[, "95%"]), unname(coef(s.s100b) + qnorm(0.95) * se))
  # one-sided
  lower <- ci(s.s100b, of = "parameters", conf.level = 0.9, sides = "lower")
  expect_equal(lower[, "10%"], coef(s.s100b) - qnorm(0.9) * se)
  expect_identical(unname(lower[, "100%"]), c(Inf, Inf))
  upper <- ci(s.s100b, of = "parameters", conf.level = 0.9, sides = "upper")
  expect_identical(unname(upper[, "0%"]), c(-Inf, 0))
  expect_equal(upper[, "90%"], coef(s.s100b) + qnorm(0.9) * se)
  expect_equal(ci(smooth(r.s100b.percent), of = "parameters")[, ], ci[, ])
  # b > 0: its interval is bounded at 0
  r <- roc(rep(0:1, each = 10), c(rep(1, 5), rep(2, 3), rep(3, 2), rep(1, 2), rep(2, 3), rep(3, 5)), quiet = TRUE)
  s <- smooth(r)
  wide <- ci(s, of = "parameters")
  expect_lt(coef(s)[["b"]] - qnorm(0.975) * sqrt(vcov(s)[2, 2]), 0)
  expect_identical(wide["b", "2.5%"], 0)
  expect_lt(wide["a", "2.5%"], 0)
  expect_equal(wide["b", "97.5%"], coef(s)[["b"]] + qnorm(0.975) * sqrt(vcov(s)[2, 2]))
  expect_error(ci(s.s100b, of = "parameters", conf.level = 2), "'conf.level' must be a single number within the interval [0,1].", fixed = TRUE)
  expect_output(print(ci), "95% CI (maximum likelihood):", fixed = TRUE)
  expect_output(print(ci), "a 0.3570 0.7391 1.1210", fixed = TRUE)
  expect_output(print(lower), "90% one-sided CI (maximum likelihood):", fixed = TRUE)
  # arithmetic drops the attributes
  expect_identical(attributes(ci * 2), list(dim = c(2L, 3L), dimnames = dimnames(ci)))
})

test_that("the ML variance of a binormal fit is NA where the information is singular", {
  skip_on_cran()
  singular <- function(info) pROC:::binormal_singular(info)
  expect_false(singular(diag(c(1, 1e-5))))
  expect_true(singular(diag(c(1, 1e-7))))
  # not positive definite, or not finite
  expect_true(singular(matrix(c(1, 2, 2, 1), 2)))
  expect_true(singular(matrix(0, 2, 2)))
  expect_true(singular(matrix(c(1, NaN, NaN, 1), 2)))
  expect_true(singular(matrix(c(Inf, 0, 0, 1), 2)))
  # One point inside the unit square, (0.002, 0.999), and two on its
  # borders that only the tails of the curve reach: the log-likelihood is
  # flat along the curves through the point (eigenvalue ratio below 1e-10)
  k <- c(1, 1000, 2, 0)
  l <- c(0, 10, 10000, 7)
  response <- rep(0:1, c(sum(k), sum(l)))
  x <- c(rep(1:4, k), rep(1:4, l))
  s <- smooth(roc(response, x, direction = "<", quiet = TRUE))
  msg <- "The ML variance of the binormal fit is undefined: the log-likelihood is flat in one direction."
  expect_warning(v <- var(s), msg, fixed = TRUE)
  expect_true(is.na(v))
  expect_warning(v <- vcov(s), msg, fixed = TRUE)
  expect_identical(v, matrix(NA_real_, 2, 2, dimnames = list(c("a", "b"), c("a", "b"))))
  for (scale in c("auc", "logit")) {
    expect_warning(ci <- confint(s, "auc", scale = scale), msg, fixed = TRUE)
    expect_true(all(is.na(c(ci$lower, ci$upper))))
  }
  expect_warning(ci <- confint(s, "auc", scale = "logit", sides = "upper"), msg, fixed = TRUE)
  expect_identical(ci$lower, 0)
  expect_true(is.na(ci$upper))
  expect_warning(ci <- confint(s, "parameters"), msg, fixed = TRUE)
  expect_true(all(is.na(c(ci$lower, ci$upper))))
  # the tests have no statistic either: of the curve against itself (no
  # difference), against another curve, and of a list of curves
  s.other <- smooth(roc(response, c(rep(1:4, c(100, 600, 200, 103)), rep(1:4, c(1000, 3000, 3000, 3017))), direction = "<", quiet = TRUE))
  for (method in c("ml", "metz.kronman")) {
    for (s2 in list(s, s.other)) {
      for (paired in c(FALSE, TRUE)) {
        expect_warning(t <- roc.test(s, s2, method = method, paired = paired), msg, fixed = TRUE)
        expect_true(is.na(t$statistic), info = paste(method, paired))
        expect_true(is.na(t$p.value), info = paste(method, paired))
      }
    }
    expect_warning(t <- roc.test(list(s, s.other, smooth(r.s100b)), method = method), msg, fixed = TRUE)
    expect_true(is.na(t$p.value), info = method)
  }
  expect_warning(t <- roc.test(s, method = "metz.kronman"), msg, fixed = TRUE)
  expect_true(is.na(t$p.value))
  expect_warning(v <- cov(s, s.other, method = "ml"), msg, fixed = TRUE)
  expect_true(is.na(v))
  # power.roc.test warns once: by cov, not again by the pair
  expect_identical(capture_warnings(p <- power.roc.test(s, s.other, method = "ml")), msg)
  expect_true(is.na(p$power))
})

test_that("the ML variance of a binormal fit warns where the information is nearly singular", {
  skip_on_cran()
  expect_true(pROC:::binormal_singular(diag(c(1, 1e-5)), pROC:::tolerance_nearly_singular))
  expect_false(pROC:::binormal_singular(diag(c(1, 1e-3)), pROC:::tolerance_nearly_singular))
  # An eigenvalue ratio of 1.5e-5, whatever the start of the fit
  response <- rep(0:1, c(333, 516))
  x <- c(rep(1:4, c(2, 326, 2, 3)), rep(1:4, c(3, 2, 508, 3)))
  s <- smooth(roc(response, x, direction = "<", quiet = TRUE))
  msg <- "The ML variance of the binormal fit is unreliable: the log-likelihood is nearly flat in one direction."
  expect_warning(v <- var(s), msg, fixed = TRUE)
  expect_true(is.finite(v) && v > 0)
  expect_warning(v <- vcov(s), msg, fixed = TRUE)
  expect_true(all(is.finite(v)) && all(diag(v) > 0))
  expect_warning(ci <- confint(s, "auc"), msg, fixed = TRUE)
  expect_true(ci$lower < ci$upper)
  # the test warns too, once, and has a statistic
  s.other <- smooth(roc(response, c(rep(1:4, c(100, 150, 50, 33)), rep(1:4, c(50, 150, 150, 166))), direction = "<", quiet = TRUE))
  expect_identical(capture_warnings(t <- roc.test(s, s.other, method = "ml", paired = FALSE)), msg)
  expect_true(is.finite(t$statistic))
  # not a fit with a well conditioned information
  expect_no_warning(vcov(s.other))
})

test_that("the expected information of a binormal fit does not overflow with a tiny probability", {
  # the first category of the cases has a probability of 2e-307, and
  # n / p overflowed: the variance was NaN
  s <- smooth(roc(controls = rep(1:4, c(7, 1000, 100, 100)), cases = rep(1:4, c(0, 3, 1000, 100)), direction = "<", quiet = TRUE))
  expect_lt(min(pROC:::binormal_probs(s$binormal$a, s$binormal$b, s$binormal$cutpoints)$cases), 1e-300)
  expect_equal(var(s), 7.03568748506993e-05, tolerance = 1e-6)
  expect_equal(unname(vcov(s)), matrix(c(1.57263017404, 1.23048595871, 1.23048595871, 1.09683542384), 2), tolerance = 1e-6)
})

test_that("the parameters are refused for curves without a binormal or proper fit", {
  skip_on_cran()
  msg <- "Parameters are only available for curves smoothed with method=\"binormal\" or \"proper\"."
  s.density <- smooth(r.s100b, method = "density")
  # NULL as coef.default
  expect_null(coef(s.density))
  expect_error(vcov(s.density), msg, fixed = TRUE)
  expect_error(ci(s.density, of = "parameters"), msg, fixed = TRUE)
  expect_error(ci(s.s100b, of = "parameters", method = "bootstrap"), "The CI of the parameters is only available with method=\"ml\".", fixed = TRUE)
  expect_identical(ci(s.s100b, of = "parameters", method = "m")[, ], ci(s.s100b, of = "parameters")[, ])
  expect_error(ci(r.s100b, of = "parameters"), "'arg' should be one of", fixed = TRUE)
})

test_that("a curve built by roc from numeric densities has no parameters", {
  expect_null(coef(roc(density.controls = dnorm(seq(-3, 3, .1)), density.cases = dnorm(seq(-3, 3, .1), 1))))
})

test_that("curves hold a CI of the parameters", {
  x <- roc(aSAH$outcome, aSAH$s100b, smooth = TRUE, ci = TRUE, of = "parameters", quiet = TRUE)
  expect_identical(x$ci[, ], ci(s.s100b, of = "parameters")[, ])
  expect_identical(ci(outcome ~ s100b, aSAH, smooth = TRUE, of = "parameters", quiet = TRUE)[, ], x$ci[, ])
  expect_output(print(x), "a 0.3570 0.7391 1.1210", fixed = TRUE)
  # the plot has no CI shape or bars
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_no_warning(plot(x))
  usr <- par("usr")
  plot(s.s100b)
  expect_identical(usr, par("usr"))
  # percent curves
  x.percent <- roc(aSAH$outcome, aSAH$s100b, percent = TRUE, smooth = TRUE, ci = TRUE, of = "parameters", quiet = TRUE)
  expect_equal(var(x.percent), var(s.s100b) * 100^2)
  # the paired curves of are.paired
  d <- aSAH
  d$s100b[1:3] <- NA
  d$ndka[4:6] <- NA
  x1 <- roc(d$outcome, d$s100b, smooth = TRUE, ci = TRUE, of = "parameters", quiet = TRUE)
  x2 <- roc(d$outcome, d$ndka, smooth = TRUE, quiet = TRUE)
  paired <- are.paired(x1, x2, return.paired.rocs = TRUE, reuse.ci = TRUE)
  roc1 <- attr(paired, "roc1")
  expect_s3_class(roc1$ci, "ci.parameters")
  expect_identical(roc1$ci[, ], ci(roc1, of = "parameters")[, ])
})

test_that("var and ci.auc of binormal and proper fits default to the ML method", {
  expect_identical(var(s.s100b), var(s.s100b, method = "ml"))
  expect_identical(var(s.s100b), var(auc(s.s100b)))
  ci <- ci.auc(s.s100b)
  expect_identical(attr(ci, "method"), "ml")
  expect_identical(ci, ci(s.s100b))
  expect_identical(ci, ci.auc(s.s100b, method = "ml"))
  # Wald interval around the AUC
  expect_identical(attr(ci, "scale"), "auc")
  expect_equal(as.numeric(ci), as.numeric(auc(s.s100b)) + c(-1, 0, 1) * qnorm(0.975) * sqrt(var(s.s100b)))
  expect_equal(as.numeric(ci.auc(s.s100b, conf.level = 0.9)), as.numeric(auc(s.s100b)) + c(-1, 0, 1) * qnorm(0.95) * sqrt(var(s.s100b)))
  expect_output(print(ci), "95% CI: 0.632-0.8345 (maximum likelihood)", fixed = TRUE)
  # normal interval on the logit scale (Pepe 2003, p. 107)
  logit_ci <- function(auc, se, z) plogis(qlogis(auc) + c(-1, 0, 1) * z * se / (auc * (1 - auc)))
  ci.logit <- ci.auc(s.s100b, scale = "logit")
  expect_identical(attr(ci.logit, "scale"), "logit")
  expect_equal(as.numeric(ci.logit), logit_ci(as.numeric(auc(s.s100b)), sqrt(var(s.s100b)), qnorm(0.975)))
  expect_equal(as.numeric(ci.auc(s.s100b, conf.level = 0.9, scale = "logit")), logit_ci(as.numeric(auc(s.s100b)), sqrt(var(s.s100b)), qnorm(0.95)))
  expect_output(print(ci.logit), "95% CI: 0.6209-0.8219 (maximum likelihood, logit scale)", fixed = TRUE)
  expect_equal(as.numeric(ci(s.s100b, scale = "logit")), as.numeric(ci.logit))
  expect_equal(as.numeric(roc(aSAH$outcome, aSAH$s100b, smooth = TRUE, ci = TRUE, scale = "logit", quiet = TRUE)$ci), as.numeric(ci.logit))
  # from the shortcuts
  for (shortcut in list(
    ci.auc(aSAH$outcome, aSAH$s100b, smooth = TRUE, quiet = TRUE),
    roc(aSAH$outcome, aSAH$s100b, smooth = TRUE, ci = TRUE, quiet = TRUE)$ci
  )) {
    expect_identical(as.numeric(shortcut), as.numeric(ci))
    expect_identical(attr(shortcut, "method"), "ml")
  }
})

test_that("ML var and ci.auc of percent curves are rescaled", {
  s <- smooth(r.s100b.percent)
  expect_equal(var(s), var(s.s100b) * 100^2)
  expect_equal(as.numeric(ci.auc(s)), as.numeric(ci.auc(s.s100b)) * 100)
  expect_equal(as.numeric(ci.auc(s, scale = "logit")), as.numeric(ci.auc(s.s100b, scale = "logit")) * 100)
})

test_that("the ML method is refused where it does not apply", {
  skip_on_cran()
  msg <- "The ML method is only supported for curves smoothed with method=\"binormal\", and for the full AUC of curves smoothed with method=\"proper\". Use method=\"bootstrap\" instead."
  expect_error(var(r.s100b, method = "ml"), msg, fixed = TRUE)
  expect_error(ci.auc(r.s100b, method = "ml"), msg, fixed = TRUE)
  expect_error(ci(r.s100b, method = "ml"), msg, fixed = TRUE)
  expect_error(roc.test(r.s100b, r.ndka, method = "ml"), msg, fixed = TRUE)
  expect_error(confint(auc(r.s100b, partial.auc = c(1, 0.8)), method = "ml"), msg, fixed = TRUE)
  # other smoothings
  s.density <- smooth(r.s100b, method = "density")
  expect_error(var(s.density, method = "ml"), msg, fixed = TRUE)
  expect_error(ci.auc(s.density, method = "ml"), msg, fixed = TRUE)
  expect_identical(attr(ci.auc(s.density, boot.n = 2, progress = "none"), "method"), "bootstrap")
  # partial AUC of proper curves
  skip_if_not_installed("mvtnorm")
  pauc1 <- auc(proper.s100b, partial.auc = c(1, 0.8))
  pauc2 <- auc(proper.ndka, partial.auc = c(1, 0.8))
  expect_error(var(pauc1, method = "ml"), msg, fixed = TRUE)
  expect_error(confint(pauc1, method = "ml"), msg, fixed = TRUE)
  expect_error(roc.test(pauc1, method = "ml"), msg, fixed = TRUE)
  expect_error(roc.test(pauc1, pauc2, method = "ml", paired = FALSE), msg, fixed = TRUE)
  expect_error(roc.test(list(pauc1, pauc2), method = "ml", paired = FALSE), msg, fixed = TRUE)
  expect_error(power.roc.test(pauc1, method = "ml"), msg, fixed = TRUE)
})

test_that("unpaired roc.test of binormal fits defaults to the ML method", {
  skip_on_cran()
  male <- aSAH$gender == "Male"
  s1 <- smooth(roc(aSAH$outcome[male], aSAH$s100b[male], quiet = TRUE))
  s2 <- smooth(roc(aSAH$outcome[!male], aSAH$s100b[!male], quiet = TRUE))
  t <- roc.test(s1, s2)
  expect_identical(t$method, "Wald test for two binormal ROC curves")
  z <- (as.numeric(auc(s1)) - as.numeric(auc(s2))) / sqrt(var(s1) + var(s2))
  expect_identical(t$statistic, c(Z = z))
  expect_equal(t$p.value, 2 * pnorm(-abs(z)))
  expect_equal(roc.test(s1, s2, alternative = "greater")$p.value, pnorm(-z))
  expect_equal(roc.test(s1, s2, alternative = "less")$p.value, pnorm(z))
  # CI of the difference, two- and one-sided as for DeLong
  d <- as.numeric(auc(s1)) - as.numeric(auc(s2))
  se <- sqrt(var(s1) + var(s2))
  expect_equal(as.numeric(t$conf.int), d + c(-1, 1) * qnorm(0.975) * se)
  expect_identical(attr(t$conf.int, "conf.level"), 0.95)
  expect_equal(as.numeric(roc.test(s1, s2, conf.level = 0.9)$conf.int), d + c(-1, 1) * qnorm(0.95) * se)
  expect_equal(as.numeric(roc.test(s1, s2, alternative = "greater")$conf.int), c(d - qnorm(0.95) * se, Inf))
  expect_equal(as.numeric(roc.test(s1, s2, alternative = "less")$conf.int), c(-Inf, d + qnorm(0.95) * se))
  expect_error(roc.test(s1, s2, conf.level = 2), "conf.level must be between 0 and 1.", fixed = TRUE)
  expect_identical(roc.test(s1, s2, method = "ml")[c("statistic", "p.value", "method")], t[c("statistic", "p.value", "method")])
  expect_identical(t$roc1$binormal, s1$binormal)
  expect_identical(t$roc2$binormal, s2$binormal)
  expect_identical(unname(t$estimate), c(as.numeric(auc(s1)), as.numeric(auc(s2))))
  # Percent curves
  s1.percent <- smooth(roc(aSAH$outcome[male], aSAH$s100b[male], percent = TRUE, quiet = TRUE))
  s2.percent <- smooth(roc(aSAH$outcome[!male], aSAH$s100b[!male], percent = TRUE, quiet = TRUE))
  expect_equal(roc.test(s1.percent, s2.percent)$statistic, t$statistic)
  expect_equal(roc.test(s1.percent, s2.percent)$conf.int, t$conf.int * 100)
  # One curve not smoothed: bootstrap, and ML is refused
  r2 <- roc(aSAH$outcome[!male], aSAH$s100b[!male], quiet = TRUE)
  expect_warning(
    expect_error(roc.test(s1, r2, method = "ml"), "The ML method is only supported", fixed = TRUE),
    "Different smoothing parameters in the ROC curves.",
    fixed = TRUE
  )
})

s.ndka <- smooth(r.ndka)
s.wfns <- smooth(r.wfns)

test_that("the bivariate normal distribution function matches mvtnorm", {
  skip_if_not_installed("mvtnorm")
  h <- c(-2, -0.5, 0, 0.7, 1.5)
  k <- c(-1.9, -0.52, 0.1, 0.7, 3)
  for (rho in c(0, 0.3, -0.6, 0.9, 0.98, -0.98, 0.999)) {
    expected <- outer(h, k, Vectorize(function(h, k) {
      mvtnorm::pmvnorm(upper = c(h, k), corr = matrix(c(1, rho, rho, 1), 2), algorithm = mvtnorm::TVPACK())[1]
    }))
    expect_equal(pROC:::binormal_pbivnorm(h, k, rho), expected, tolerance = 1e-14)
  }
})

test_that("the paired binormal fit maximizes the likelihood of MHR Eq. 1, with the expected information", {
  skip_on_cran()
  # s100b x wfns: 31 x 5 categories
  categories <- lapply(list(r.s100b, r.wfns), function(roc) pROC:::binormal_categories(roc)$category)
  I <- length(s.s100b$binormal$cutpoints) + 1
  J <- length(s.wfns$binormal$cutpoints) + 1
  k <- unclass(table(factor(categories[[1]]$controls, 1:I), factor(categories[[2]]$controls, 1:J)))
  l <- unclass(table(factor(categories[[1]]$cases, 1:I), factor(categories[[2]]$cases, 1:J)))
  data <- paired_data(k, l)
  fit <- pROC:::binormal_paired_fit(r.s100b, r.wfns, s.s100b$binormal, s.wfns$binormal, pROC:::roc_utils_pair(list(r.s100b, r.wfns), na.pass))
  # the fit of each curve alone is in the parameter space, with a lower likelihood
  start <- c(s.s100b$binormal$a, s.s100b$binormal$b, s.wfns$binormal$a, s.wfns$binormal$b, 0.5, 0.5, s.s100b$binormal$cutpoints, s.wfns$binormal$cutpoints)
  expect_lt(pROC:::binormal_paired_loglik(start, data), fit$logLik)
  theta <- pROC:::binormal_paired_scoring(start, data)$theta
  expect_equal(theta[1:6], unname(c(fit$a[1], fit$b[1], fit$a[2], fit$b[2], fit$rho)), tolerance = 1e-6)
  # the score is the gradient of the log-likelihood, null at the maximum
  d <- pROC:::binormal_paired_derivatives(start, data)
  h <- 1e-6
  gradient <- vapply(seq_along(start), function(i) {
    e <- replace(numeric(length(start)), i, h)
    (pROC:::binormal_paired_loglik(start + e, data) - pROC:::binormal_paired_loglik(start - e, data)) / (2 * h)
  }, numeric(1))
  expect_equal(d$score, gradient, tolerance = 1e-6)
  expect_lt(max(abs(pROC:::binormal_paired_derivatives(theta, data)$score)), 1e-3)
  # the expected information, from the probabilities of all the cells
  probs <- function(theta) {
    g <- pROC:::binormal_paired_groups(theta, I, J)
    c(
      pROC:::binormal_paired_cells(g$controls$s, g$controls$v, g$controls$rho, FALSE),
      pROC:::binormal_paired_cells(g$cases$s, g$cases$v, g$cases$rho, FALSE)
    )
  }
  expect_equal(d$info, numerical_information(probs, start, rep(c(sum(k), sum(l)), each = I * J)), tolerance = 1e-6)
  # cells of the distribution function (Z&C Eq. 23)
  skip_if_not_installed("mvtnorm")
  cells <- pROC:::binormal_paired_cells(c(-0.5, 0.3, 1), c(-0.3, 0.4), 0.4, FALSE)
  expect_equal(dim(cells), c(4, 3))
  expect_equal(sum(cells), 1)
  expect_equal(
    cells[3, 2],
    mvtnorm::pmvnorm(lower = c(0.3, -0.3), upper = c(1, 0.4), corr = matrix(c(1, 0.4, 0.4, 1), 2), algorithm = mvtnorm::Miwa())[1],
    tolerance = 1e-8
  )
})

test_that("the paired binormal fit of independent predictors is the fit of each curve", {
  # every combination of the categories of the two predictors
  grid <- function(n1, n2) expand.grid(x = rep(seq_along(n1), n1), y = rep(seq_along(n2), n2))
  d <- rbind(cbind(grid(c(6, 4, 2, 1), c(5, 3, 2, 2)), outcome = 0), cbind(grid(c(1, 3, 4, 5), c(2, 2, 3, 6)), outcome = 1))
  s1 <- smooth(roc(d$outcome, d$x, quiet = TRUE))
  s2 <- smooth(roc(d$outcome, d$y, quiet = TRUE))
  fit <- pROC:::binormal_paired_fit(attr(s1, "roc"), attr(s2, "roc"), s1$binormal, s2$binormal, pROC:::roc_utils_pair(list(attr(s1, "roc"), attr(s2, "roc")), na.pass))
  expect_equal(fit$rho, c(controls = 0, cases = 0))
  expect_equal(fit$a, unname(c(s1$binormal$a, s2$binormal$a)))
  expect_equal(fit$b, unname(c(s1$binormal$b, s2$binormal$b)))
  expect_equal(fit$auc, c(as.numeric(auc(s1)), as.numeric(auc(s2))))
  expect_equal(fit$vcov, diag(c(var(s1), var(s2))))
  expect_equal(cov(s1, s2, method = "ml", paired = TRUE), 0)
})

test_that("the partially paired binormal fit maximizes the likelihood of MHR Eq. 3, with the expected information", {
  skip_slow()
  s100b <- aSAH$s100b
  ndka <- aSAH$ndka
  s100b[seq(1, 113, 7)] <- NA
  ndka[seq(3, 113, 9)] <- NA
  r1 <- roc(aSAH$outcome, s100b, quiet = TRUE)
  r2 <- roc(aSAH$outcome, ndka, quiet = TRUE)
  s1 <- smooth(r1)
  s2 <- smooth(r2)
  I <- length(s1$binormal$cutpoints) + 1
  J <- length(s2$binormal$cutpoints) + 1
  # the categories of each curve, from all its observations: that of a
  # control or case with the same value
  categories <- function(roc, x) {
    category <- pROC:::binormal_categories(roc)$category
    c(category$controls, category$cases)[match(x, c(roc$controls, roc$cases))]
  }
  category1 <- factor(categories(r1, s100b), 1:I)
  category2 <- factor(categories(r2, ndka), 1:J)
  control <- aSAH$outcome == "Good"
  only1 <- !is.na(ndka) | is.na(s100b)
  only2 <- !is.na(s100b) | is.na(ndka)
  data <- paired_data(
    unclass(table(category1[control], category2[control])), unclass(table(category1[!control], category2[!control])),
    list(
      list(controls = as.vector(table(category1[control & !only1])), cases = as.vector(table(category1[!control & !only1]))),
      list(controls = as.vector(table(category2[control & !only2])), cases = as.vector(table(category2[!control & !only2])))
    )
  )
  # 84 paired observations, 12 of s100b only and 16 of ndka only
  expect_equal(sum(data$controls, data$cases), 84)
  expect_equal(vapply(data$unpaired, function(u) sum(u$controls, u$cases), numeric(1)), c(12, 16))
  fit <- pROC:::binormal_paired_fit(r1, r2, s1$binormal, s2$binormal, pROC:::roc_utils_pair(list(r1, r2), na.pass))
  start <- c(s1$binormal$a, s1$binormal$b, s2$binormal$a, s2$binormal$b, 0.3, 0.3, s1$binormal$cutpoints, s2$binormal$cutpoints)
  expect_lt(pROC:::binormal_paired_loglik(start, data), fit$logLik)
  # from another start, the same maximum
  theta <- pROC:::binormal_paired_scoring(start, data)$theta
  expect_equal(theta[1:6], unname(c(fit$a[1], fit$b[1], fit$a[2], fit$b[2], fit$rho)), tolerance = 1e-5)
  # the score is the gradient of the log-likelihood, null at the maximum
  d <- pROC:::binormal_paired_derivatives(start, data)
  h <- 1e-6
  gradient <- vapply(seq_along(start), function(i) {
    e <- replace(numeric(length(start)), i, h)
    (pROC:::binormal_paired_loglik(start + e, data) - pROC:::binormal_paired_loglik(start - e, data)) / (2 * h)
  }, numeric(1))
  expect_equal(d$score, gradient, tolerance = 1e-6)
  expect_lt(max(abs(pROC:::binormal_paired_derivatives(theta, data)$score)), 1e-3)
  # the expected information, from the probabilities of the paired cells
  # and of the categories of each curve (the margins, MHR Eq. 2)
  probs <- function(theta) {
    g <- pROC:::binormal_paired_groups(theta, I, J)
    c(
      pROC:::binormal_paired_cells(g$controls$s, g$controls$v, g$controls$rho, FALSE),
      pROC:::binormal_paired_cells(g$cases$s, g$cases$v, g$cases$rho, FALSE),
      unlist(pROC:::binormal_probs(theta[1], theta[2], g$t)),
      unlist(pROC:::binormal_probs(theta[3], theta[4], g$u))
    )
  }
  n <- c(rep(c(sum(data$controls), sum(data$cases)), each = I * J), unlist(lapply(seq_along(data$unpaired), function(i) {
    rep(c(sum(data$unpaired[[i]]$controls), sum(data$unpaired[[i]]$cases)), each = c(I, J)[i])
  })))
  expect_equal(d$info, numerical_information(probs, start, n), tolerance = 1e-6)
})

test_that("the partially paired binormal fit of independent predictors is the fit of each curve", {
  # every combination of the categories of the two predictors, and
  # observations of one predictor only, in the same proportions: the fit of
  # each curve to all its observations fits the paired ones as well
  grid <- function(n1, n2) expand.grid(x = rep(seq_along(n1), n1), y = rep(seq_along(n2), n2))
  only <- function(n, predictor, outcome) {
    d <- data.frame(x = NA, y = NA, outcome = outcome)[rep(1, sum(n)), ]
    d[[predictor]] <- rep(seq_along(n), n)
    d
  }
  d <- rbind(
    cbind(grid(c(6, 4, 2, 1), c(5, 3, 2, 2)), outcome = 0), cbind(grid(c(1, 3, 4, 5), c(2, 2, 3, 6)), outcome = 1),
    only(c(6, 4, 2, 1), "x", 0), only(c(1, 3, 4, 5), "x", 1), only(2 * c(5, 3, 2, 2), "y", 0), only(2 * c(2, 2, 3, 6), "y", 1)
  )
  s1 <- smooth(roc(d$outcome, d$x, quiet = TRUE))
  s2 <- smooth(roc(d$outcome, d$y, quiet = TRUE))
  fit <- pROC:::binormal_paired_fit(attr(s1, "roc"), attr(s2, "roc"), s1$binormal, s2$binormal, pROC:::roc_utils_pair(list(attr(s1, "roc"), attr(s2, "roc")), na.pass))
  expect_equal(fit$rho, c(controls = 0, cases = 0))
  expect_equal(fit$a, unname(c(s1$binormal$a, s2$binormal$a)))
  expect_equal(fit$b, unname(c(s1$binormal$b, s2$binormal$b)))
  expect_equal(fit$vcov, diag(c(var(s1), var(s2))))
  expect_equal(cov(s1, s2, method = "ml"), 0)
  expect_message(t <- roc.test(s1, s2, method = "ml"), "Setting paired: TRUE")
  expect_equal(unname(t$estimate), c(as.numeric(auc(s1)), as.numeric(auc(s2))))
  expect_equal(unname(t$statistic), unname(roc.test(s1, s2, method = "ml", paired = FALSE)$statistic))
})

test_that("paired roc.test and cov of binormal fits use the unpaired observations of curves with different missing values", {
  skip_on_cran()
  s100b <- aSAH$s100b
  ndka <- aSAH$ndka
  s100b[seq(1, 113, 7)] <- NA
  ndka[seq(3, 113, 9)] <- NA
  s1 <- smooth(roc(aSAH$outcome, s100b, quiet = TRUE))
  s2 <- smooth(roc(aSAH$outcome, ndka, quiet = TRUE))
  fit <- pROC:::binormal_paired_fit(attr(s1, "roc"), attr(s2, "roc"), s1$binormal, s2$binormal, pROC:::roc_utils_pair(list(attr(s1, "roc"), attr(s2, "roc")), na.pass))
  expect_message(t <- roc.test(s1, s2), "Setting paired: TRUE")
  expect_identical(t$method, "Wald test for two correlated binormal ROC curves")
  expect_identical(unname(t$estimate), fit$auc)
  # pinned within the convergence of the fit
  expect_equal(unname(t$estimate), c(0.7219282, 0.6091849), tolerance = 1e-5)
  expect_equal(t$statistic, c(Z = 1.280447), tolerance = 1e-5)
  # the returned curves have all their observations
  expect_length(c(attr(t$roc1, "roc")$controls, attr(t$roc1, "roc")$cases), 96)
  expect_identical(cov(s1, s2), fit$vcov[1, 2])
  expect_equal(cov(s1, s2), -0.0005440315, tolerance = 1e-5)
  # a predictor in the other direction
  t.minus <- roc.test(smooth(roc(aSAH$outcome, -s100b, quiet = TRUE)), s2)
  expect_equal(t.minus[c("estimate", "statistic")], t[c("estimate", "statistic")])
  # an ordered predictor, and in the other direction (levels reversed)
  wfns <- aSAH$wfns
  wfns[seq(5, 113, 6)] <- NA
  t.wfns <- roc.test(s1, smooth(roc(aSAH$outcome, wfns, quiet = TRUE)))
  expect_equal(unname(t.wfns$estimate), c(0.7365730, 0.8169758), tolerance = 1e-5)
  expect_equal(t.wfns$statistic, c(Z = -1.696968), tolerance = 1e-5)
  wfns.reversed <- factor(wfns, levels = rev(levels(wfns)), ordered = TRUE)
  t.reversed <- roc.test(s1, smooth(roc(aSAH$outcome, wfns.reversed, quiet = TRUE)))
  expect_equal(t.reversed[c("estimate", "statistic")], t.wfns[c("estimate", "statistic")])
  # the same observations, from 'controls' and 'cases'
  control <- aSAH$outcome == "Good"
  c1 <- smooth(roc(controls = s100b[control], cases = s100b[!control], quiet = TRUE))
  c2 <- smooth(roc(controls = ndka[control], cases = ndka[!control], quiet = TRUE))
  expect_equal(roc.test(c1, c2, paired = TRUE)[c("estimate", "statistic")], t[c("estimate", "statistic")])
})

test_that("paired roc.test and cov of binormal fits default to the ML method", {
  t <- roc.test(s.s100b, s.ndka)
  expect_identical(roc.test(s.s100b, s.ndka, method = "ml")[c("statistic", "p.value", "method")], t[c("statistic", "p.value", "method")])
  expect_identical(t$method, "Wald test for two correlated binormal ROC curves")
  fit <- pROC:::binormal_paired_fit(r.s100b, r.ndka, s.s100b$binormal, s.ndka$binormal, pROC:::roc_utils_pair(list(r.s100b, r.ndka), na.pass))
  # the AUCs of the paired fit, close to those of each curve
  expect_identical(unname(t$estimate), unname(fit$auc))
  expect_identical(names(t$estimate), c("Smoothed AUC of roc1", "Smoothed AUC of roc2"))
  expect_equal(unname(t$estimate), c(0.7339509, 0.6031217), tolerance = 1e-6)
  expect_equal(unname(t$estimate), c(as.numeric(auc(s.s100b)), as.numeric(auc(s.ndka))), tolerance = 1e-2)
  expect_equal(fit$rho, c(controls = -0.05011, cases = -0.28171), tolerance = 1e-4)
  d <- fit$auc[[1]] - fit$auc[[2]]
  se <- sqrt(fit$vcov[1, 1] + fit$vcov[2, 2] - 2 * fit$vcov[1, 2])
  expect_equal(t$statistic, c(Z = d / se))
  expect_equal(t$statistic, c(Z = 1.58822), tolerance = 1e-5)
  expect_equal(t$p.value, 2 * pnorm(-abs(d / se)))
  expect_equal(as.numeric(t$conf.int), d + c(-1, 1) * qnorm(0.975) * se)
  expect_equal(as.numeric(roc.test(s.s100b, s.ndka, method = "ml", alternative = "greater")$conf.int), c(d - qnorm(0.95) * se, Inf))
  expect_identical(t$roc1$binormal, s.s100b$binormal)
  # cov
  expect_identical(cov(s.s100b, s.ndka), fit$vcov[1, 2])
  expect_identical(cov(s.s100b, s.ndka, method = "ml"), fit$vcov[1, 2])
  expect_equal(cov(s.s100b, s.ndka, method = "ml"), -0.0005672716, tolerance = 1e-6)
  expect_equal(cov(s.ndka, s.s100b, method = "ml"), cov(s.s100b, s.ndka, method = "ml"))
  # an ordered predictor
  expect_equal(roc.test(s.s100b, s.wfns, method = "ml")$statistic, c(Z = -2.345684), tolerance = 1e-5)
  expect_equal(cov(s.s100b, s.wfns, method = "ml"), 0.001022163, tolerance = 1e-6)
  # Percent curves, and a predictor in the other direction
  s1.percent <- smooth(r.s100b.percent)
  s2.percent <- smooth(roc(aSAH$outcome, -aSAH$ndka, percent = TRUE, quiet = TRUE))
  t.percent <- roc.test(s1.percent, s2.percent, method = "ml")
  expect_equal(t.percent$statistic, t$statistic)
  expect_equal(t.percent$estimate, t$estimate * 100)
  expect_equal(t.percent$conf.int, t$conf.int * 100)
  expect_equal(cov(s1.percent, s2.percent, method = "ml"), fit$vcov[1, 2] * 100^2)
  # A list of two paired curves is the two-curve test
  t.list <- roc.test(list(s.s100b, s.ndka))
  expect_identical(t.list$method, "Wald test for 2 correlated binormal ROC curves")
  for (field in c("statistic", "p.value", "conf.int", "estimate")) {
    expect_equal(t.list[[field]], t[[field]])
  }
  expect_equal(cov(list(s.s100b, s.ndka)), fit$vcov)
  expect_equal(cov(list(s1.percent, s2.percent)), fit$vcov * 100^2)
  # Lists of more than two paired curves, and proper curves, keep the bootstrap
  three <- list(s.s100b, s.ndka, s.wfns)
  expect_identical(roc.test(three, boot.n = 2, progress = "none")$method, "Bootstrap test for 3 correlated ROC curves")
  expect_error(cov(three, method = "ml"), "The ML method is not supported for more than two paired ROC curves.", fixed = TRUE)
  # The bootstrap on request
  expect_identical(roc.test(s.s100b, s.ndka, method = "bootstrap", boot.n = 2, progress = "none")$method, "Bootstrap test for two correlated ROC curves")
  # and the user can say that the curves are unpaired
  expect_identical(roc.test(s.s100b, s.ndka, paired = FALSE)$method, "Wald test for two binormal ROC curves")
  expect_identical(roc.test(s.s100b, s.ndka, paired = FALSE, method = "ml")$method, "Wald test for two binormal ROC curves")
})

test_that("the paired ML method is refused where it does not apply", {
  skip_on_cran()
  message <- "The ML method is only supported for paired ROC curves smoothed with method=\"binormal\"."
  expect_error(cov(r.s100b, r.ndka, method = "ml"), "The ML method is only supported for curves smoothed", fixed = TRUE)
  skip_if_not_installed("mvtnorm")
  proper <- list(proper.s100b, proper.ndka)
  expect_error(roc.test(proper[[1]], proper[[2]], method = "ml"), message, fixed = TRUE)
  expect_error(cov(proper[[1]], proper[[2]], method = "ml"), message, fixed = TRUE)
  expect_error(roc.test(proper, method = "ml"), message, fixed = TRUE)
})

test_that("no method is selected for paired proper curves", {
  skip_if_not_installed("mvtnorm")
  proper <- list(proper.s100b, proper.ndka)
  message <- "No method is selected automatically for paired ROC curves smoothed with method=\"proper\": the bootstrap would take very long. Test the curves as unpaired with paired=FALSE, or smooth them with method=\"binormal\"."
  expect_error(roc.test(proper[[1]], proper[[2]]), message, fixed = TRUE)
  expect_error(cov(proper[[1]], proper[[2]]), message, fixed = TRUE)
  expect_error(roc.test(proper), message, fixed = TRUE)
  expect_error(cov(proper), message, fixed = TRUE)
  # one proper curve, and partial AUCs
  expect_warning(expect_error(roc.test(proper[[1]], s.ndka), message, fixed = TRUE), "Different smoothing parameters", fixed = TRUE)
  expect_error(roc.test(auc(proper[[1]], partial.auc = c(1, 0.9)), auc(proper[[2]], partial.auc = c(1, 0.9))), message, fixed = TRUE)
  skip_slow()
  # the options of the message
  expect_identical(roc.test(proper[[1]], proper[[2]], method = "bootstrap", boot.n = 2, progress = "none")$method, "Bootstrap test for two correlated ROC curves")
  expect_identical(roc.test(proper[[1]], proper[[2]], paired = FALSE)$method, "Wald test for two binormal ROC curves")
  expect_identical(cov(proper[[1]], proper[[2]], paired = FALSE), 0)
})

test_that("the paired ML fit is at the bound of a correlation that has no maximum", {
  skip_on_cran()
  # No two controls are ordered differently by x and y: the likelihood
  # increases up to a correlation of 1.
  tables <- list(
    controls = rbind(c(8, 0, 0), c(4, 0, 0), c(4, 3, 1)),
    cases = rbind(c(1, 0, 0, 0), c(8, 0, 0, 0), c(15, 5, 0, 2), c(3, 1, 1, 4))
  )
  d <- do.call(rbind, lapply(names(tables), function(group) {
    counts <- tables[[group]]
    data.frame(outcome = group, x = rep(row(counts), counts), y = rep(col(counts), counts))
  }))
  s1 <- smooth(roc(d$outcome, ordered(d$x), levels = c("controls", "cases"), direction = "<"))
  s2 <- smooth(roc(d$outcome, ordered(d$y), levels = c("controls", "cases"), direction = "<"))
  messages <- c(
    "The paired binormal fit is at its limit, with a correlation of 0.9999 (controls).",
    "The ML method can be misleading with highly correlated ROC curves and few controls or cases."
  )
  expect_identical(capture_warnings(t <- roc.test(s1, s2, method = "ml")), messages)
  # CORROC2 prints AREA(X)= 0.8102, AREA(Y)= 0.5481, STD DEV 0.0640 and
  # 0.1578, CORRELATION 0.1992, and a statistic of 1.6584 with a
  # two-tailed p-level of 0.0972
  expect_equal(unname(t$estimate), c(0.8102, 0.5481), tolerance = 1e-3)
  expect_equal(t$statistic, c(Z = 1.6584), tolerance = 5e-3)
  expect_equal(t$p.value, 0.0972, tolerance = 2e-2)
  skip_slow()
  expect_identical(capture_warnings(covariance <- cov(s1, s2, method = "ml")), messages)
  expect_equal(covariance, 0.1992 * 0.0640 * 0.1578, tolerance = 5e-3)
  # The same values in both predictors, some of them missing in one: the
  # correlations of 1 are outside the parameter space, and at the bound
  # the cut-points of the two separate fits leave no probability to some
  # of the observed cells.
  z <- aSAH$s100b
  z[seq(2, 113, by = 7)] <- NA
  expect_identical(
    capture_warnings(t <- roc.test(s.s100b, smooth(roc(aSAH$outcome, z, quiet = TRUE)), method = "ml")),
    c("The paired binormal fit is at its limit, with a correlation of 0.9999 (controls) and 0.9999 (cases).", messages[2])
  )
  # one curve, close to that of all the observations
  expect_equal(unname(t$estimate), rep(as.numeric(auc(s.s100b)), 2), tolerance = 0.05)
  expect_lt(abs(t$statistic), 0.1)
})

test_that("the paired ML method warns about high correlations with few observations (MHR p. 118)", {
  n <- 30
  d <- data.frame(
    outcome = rep(0:1, each = n),
    x = c(qnorm(ppoints(n)), 1.5 + 1.2 * qnorm(ppoints(n))),
    y = c(qnorm(ppoints(n)) + 0.25 * cos(seq_len(n) * 2.3), 1.3 + 1.2 * qnorm(ppoints(n)) + 0.25 * sin(seq_len(n) * 1.7))
  )
  s1 <- smooth(roc(d$outcome, d$x, quiet = TRUE))
  s2 <- smooth(roc(d$outcome, d$y, quiet = TRUE))
  message <- "The ML method can be misleading with highly correlated ROC curves and few controls or cases."
  expect_warning(t <- roc.test(s1, s2, method = "ml"), message, fixed = TRUE)
  expect_equal(t$statistic, c(Z = 3.441475), tolerance = 1e-5)
  expect_warning(cov(s1, s2, method = "ml"), message, fixed = TRUE)
  # once, as roc.test and cov
  expect_identical(capture_warnings(power.roc.test(s1, s2, paired = TRUE)), message)
  skip_slow()
  # M_n and M_p count the controls and cases of each predictor, paired or
  # not (MHR pp. 113-114): 50 per curve warn, not 51
  unpaired <- function(m) {
    z <- qnorm(ppoints(m))
    data.frame(outcome = rep(0:1, each = m, times = 2), x = c(z, 1.5 + 1.2 * z, rep(NA, 2 * m)), y = c(rep(NA, 2 * m), z + 0.1, 1.3 + 1.2 * z))
  }
  for (m in 20:21) {
    partial <- rbind(d, unpaired(m))
    s1 <- smooth(roc(partial$outcome, partial$x, quiet = TRUE))
    s2 <- smooth(roc(partial$outcome, partial$y, quiet = TRUE))
    expect_length(attr(s1, "roc")$controls, n + m)
    if (m == 20) {
      expect_warning(fit <- pROC:::binormal_paired_fit(attr(s1, "roc"), attr(s2, "roc"), s1$binormal, s2$binormal, pROC:::roc_utils_pair(list(attr(s1, "roc"), attr(s2, "roc")), na.pass)), message, fixed = TRUE)
    } else {
      expect_no_warning(fit <- pROC:::binormal_paired_fit(attr(s1, "roc"), attr(s2, "roc"), s1$binormal, s2$binormal, pROC:::roc_utils_pair(list(attr(s1, "roc"), attr(s2, "roc")), na.pass)))
    }
    expect_gt(min(fit$rho), 0.98)
  }
})

# Probabilities of the categories of the proper binormal model at theta = c(da, c, cut-points)
proper_probs <- function(theta) {
  range <- pROC:::proper_binormal_range(theta[1], theta[2])
  v <- c(range[1], theta[-(1:2)], range[2])
  c(
    pROC:::proper_binormal_probs(pROC:::proper_binormal_args(v, theta[1], theta[2], 1 - theta[2], -1)),
    pROC:::proper_binormal_probs(pROC:::proper_binormal_args(v, theta[1], theta[2], 1 + theta[2], 1))
  )
}
proper_auc_gradient <- function(da, c, n) {
  h <- 1e-6
  c(
    (pROC:::proper_binormal_auc(da + h, c) - pROC:::proper_binormal_auc(da - h, c)) / (2 * h),
    (pROC:::proper_binormal_auc(da, c + h) - pROC:::proper_binormal_auc(da, c - h)) / (2 * h),
    numeric(n - 2)
  )
}

test_that("the ML variance of a proper fit uses the inverse expected information", {
  skip_on_cran()
  skip_if_not_installed("mvtnorm")
  s <- smooth(r.wfns, method = "proper")
  fit <- s$proper
  k <- fit$categories$controls
  l <- fit$categories$cases
  theta <- c(fit$da, fit$c, fit$cutpoints)
  info <- pROC:::proper_binormal_information(fit$da, fit$c, fit$cutpoints, k, l)
  expect_equal(info, numerical_information(proper_probs, theta, rep(c(sum(k), sum(l)), each = length(k))), tolerance = 1e-6)
  gradient <- proper_auc_gradient(fit$da, fit$c, length(theta))
  expect_equal(var(s), drop(gradient %*% solve(info, gradient)), tolerance = 1e-8)
  expect_identical(attr(ci.auc(s), "method"), "ml")
})

test_that("vcov and ci of the parameters of a proper fit (P&M pp. 820-821)", {
  skip_on_cran()
  skip_if_not_installed("mvtnorm")
  s <- smooth(r.wfns, method = "proper")
  fit <- s$proper
  k <- fit$categories$controls
  l <- fit$categories$cases
  info <- numerical_information(proper_probs, c(fit$da, fit$c, fit$cutpoints), rep(c(sum(k), sum(l)), each = length(k)))
  expect_identical(coef(s), c(da = fit$da, c = fit$c))
  expect_identical(dimnames(vcov(s)), list(c("da", "c"), c("da", "c")))
  expect_equal(unname(vcov(s)), solve(info)[1:2, 1:2], tolerance = 1e-6)
  ci <- ci(s, of = "parameters")
  se <- sqrt(diag(vcov(s)))
  expect_identical(dimnames(ci), list(c("da", "c"), c("2.5%", "50%", "97.5%")))
  expect_equal(ci[, "2.5%"], coef(s) - qnorm(0.975) * se)
  expect_equal(ci[, "97.5%"], coef(s) + qnorm(0.975) * se)
  # bounded to da >= 0 and |c| < 1
  upper <- ci(s, of = "parameters", sides = "upper")
  expect_identical(unname(upper[, "0%"]), c(0, -1))
  lower <- ci(s, of = "parameters", sides = "lower")
  expect_identical(unname(lower[, "100%"]), c(Inf, 1))
  s.ndka <- proper.ndka
  expect_lt(coef(s.ndka)[["da"]] - qnorm(0.975) * sqrt(vcov(s.ndka)[1, 1]), 0)
  expect_identical(ci(s.ndka, of = "parameters")["da", "2.5%"], 0)
  # conf.level = 1: the whole range
  expect_identical(unname(ci(s, of = "parameters", conf.level = 1)[, c(1, 3)]), cbind(c(0, -1), c(Inf, 1)))
})

test_that("the parameters of a proper fit have no variance where the information is singular (P&M p. 821)", {
  skip_on_cran()
  skip_if_not_installed("mvtnorm")
  msg <- "The variance of the parameters of the proper binormal fit is undefined: the log-likelihood is flat in one direction, as when d_a is close to 0."
  # da close to 0: the log-likelihood is flat in a direction that moves da
  s <- proper.s100b
  fit <- s$proper
  e <- eigen(pROC:::proper_binormal_information(fit$da, fit$c, fit$cutpoints, fit$categories$controls, fit$categories$cases), symmetric = TRUE)
  n <- length(e$values)
  expect_lt(e$values[n], 1e-6 * e$values[n - 1])
  expect_warning(v <- vcov(s), msg, fixed = TRUE)
  expect_identical(unname(v), matrix(NA_real_, 2, 2))
  expect_warning(ci <- ci(s, of = "parameters"), msg, fixed = TRUE)
  expect_identical(unname(ci[, c("2.5%", "97.5%")]), matrix(NA_real_, 2, 2))
  expect_identical(ci[, "50%"], coef(s))
  # the variance of the AUC leaves that direction out
  expect_no_warning(var(s))
  # a single point: two categories, three parameters
  expect_warning(s.point <- smooth(roc(controls = c(1, 1, 1, 2, 2), cases = c(1, 2, 2, 2, 2), quiet = TRUE), method = "proper"), "single point")
  expect_warning(v <- vcov(s.point), "The variance of the parameters of the proper binormal fit is undefined for a curve through a single point.", fixed = TRUE)
  expect_identical(unname(v), matrix(NA_real_, 2, 2))
  # perfect performance: no maximum
  expect_warning(s.perfect <- smooth(roc(controls = c(1, 2, 3), cases = c(4, 5, 6), quiet = TRUE), method = "proper"), "Perfect performance")
  expect_identical(coef(s.perfect), c(da = 0, c = 1))
  expect_warning(v <- vcov(s.perfect), "The variance of the parameters of the proper binormal fit is undefined at the limit of perfect performance.", fixed = TRUE)
  expect_identical(unname(v), matrix(NA_real_, 2, 2))
})

test_that("the parameters of a proper fit at the chance line warn as var (P&M p. 828)", {
  skip_if_not_installed("mvtnorm")
  msg <- "The ML variance of a proper curve with AUC == 0.5 is unstable and can be misleading."
  s <- smooth(roc(rep(0:1, each = 20), rep(rep(1:4, each = 5), 2), quiet = TRUE), method = "proper")
  expect_identical(coef(s), c(da = 0, c = 0))
  expect_warning(v <- vcov(s), msg, fixed = TRUE)
  expect_true(all(is.finite(v)))
  expect_warning(ci <- ci(s, of = "parameters"), msg, fixed = TRUE)
  expect_identical(ci["da", "2.5%"], 0)
  # a single point on the chance line: NA, without the warning about unstable values
  s.point <- smooth(roc(c(0, 0, 0, 0, 1, 1, 1, 1), c(1, 1, 2, 2, 1, 1, 2, 2), quiet = TRUE), method = "proper")
  expect_identical(coef(s.point), c(da = 0, c = 0))
  expect_warning(v <- vcov(s.point), "The variance of the parameters of the proper binormal fit is undefined for a curve through a single point.", fixed = TRUE)
  expect_identical(unname(v), matrix(NA_real_, 2, 2))
})

test_that("the columns of the CI of the parameters are named as the other CIs", {
  old <- options(digits = 3)
  on.exit(options(old))
  for (sides in c("two.sided", "lower", "upper")) {
    expect_identical(
      colnames(ci(s.s100b, of = "parameters", conf.level = 0.999, sides = sides)),
      colnames(ci.se(r.s100b, conf.level = 0.999, sides = sides, boot.n = 2, progress = "none"))
    )
  }
})

test_that("the CI of the parameters stays in their range, and is NA without a variance", {
  skip_on_cran()
  # conf.level = 0, one-sided: qnorm(0) is -Inf on the bounded side
  upper <- ci(s.s100b, of = "parameters", conf.level = 0, sides = "upper")
  expect_identical(unname(upper["b", c(1, 3)]), c(0, 0))
  expect_identical(unname(upper["a", c(1, 3)]), c(-Inf, -Inf))
  skip_if_not_installed("mvtnorm")
  lower <- ci(smooth(r.wfns, method = "proper"), of = "parameters", conf.level = 0, sides = "lower")
  expect_identical(unname(lower["c", c(1, 3)]), c(1, 1))
  # one-sided where vcov is NA: both bounds NA
  s <- proper.s100b
  for (sides in c("lower", "upper")) {
    expect_warning(ci <- ci(s, of = "parameters", sides = sides), "undefined", fixed = TRUE)
    expect_identical(unname(ci[, c(1, 3)]), matrix(NA_real_, 2, 2))
  }
})

test_that("smooth re-uses a CI of the parameters", {
  x <- roc(aSAH$outcome, aSAH$s100b, smooth = TRUE, ci = TRUE, of = "parameters", quiet = TRUE)
  expect_identical(smooth(x, reuse.ci = TRUE)$ci[, ], x$ci[, ])
  expect_error(smooth(x, method = "density", reuse.ci = TRUE), "Parameters are only available", fixed = TRUE)
  skip_if_not_installed("mvtnorm")
  x.wfns <- roc(aSAH$outcome, aSAH$wfns, smooth = TRUE, ci = TRUE, of = "parameters", quiet = TRUE)
  proper <- smooth(x.wfns, method = "proper", reuse.ci = TRUE)
  expect_s3_class(proper$ci, "ci.parameters")
  expect_identical(proper$ci[, ], ci(proper, of = "parameters")[, ])
})

test_that("the proper ML variance of a single point leaves out the singular direction, with a warning", {
  skip_on_cran()
  skip_if_not_installed("mvtnorm")
  # two categories, three parameters: the information is singular
  expect_warning(
    s <- smooth(roc(controls = c(1, 1, 1, 2, 2), cases = c(1, 2, 2, 2, 2), quiet = TRUE), method = "proper"),
    "A proper curve through a single point is arbitrary: the symmetric one (c = 0) is returned.",
    fixed = TRUE
  )
  fit <- s$proper
  e <- eigen(pROC:::proper_binormal_information(fit$da, fit$c, fit$cutpoints, fit$categories$controls, fit$categories$cases), symmetric = TRUE)
  expect_lt(e$values[3], 1e-6 * e$values[2])
  gradient <- proper_auc_gradient(fit$da, fit$c, 3)
  msg <- "The ML variance of a proper curve through a single point is unreliable and can be misleading."
  expect_warning(v <- var(s), msg, fixed = TRUE)
  expect_equal(v, sum(crossprod(e$vectors[, 1:2], gradient)^2 / e$values[1:2]))
  expect_true(is.finite(v) && v > 0)
  expect_warning(ci.auc(s), msg, fixed = TRUE)
  # two points determine the curve: no warning
  r2 <- roc(controls = c(1, 1, 1, 2, 2, 3), cases = c(1, 2, 2, 3, 3, 3), quiet = TRUE)
  expect_no_warning(s2 <- smooth(r2, method = "proper"))
  expect_no_warning(var(s2))
})

test_that("the proper ML variance of perfect performance is 0", {
  skip_on_cran()
  skip_if_not_installed("mvtnorm")
  expect_warning(s <- smooth(roc(controls = c(1, 2, 3), cases = c(4, 5, 6), quiet = TRUE), method = "proper"), "Perfect performance")
  expect_warning(expect_identical(var(s), 0), "var() of a ROC curve with AUC == 1 is always 0 and can be misleading.", fixed = TRUE)
  expect_warning(ci <- ci.auc(s), "ci.auc() of a ROC curve with AUC == 1 is always 1-1 and can be misleading.", fixed = TRUE)
  expect_identical(as.numeric(ci), c(1, 1, 1))
})

test_that("unpaired roc.test of two perfect proper fits has Z = 0", {
  skip_on_cran()
  skip_if_not_installed("mvtnorm")
  expect_warning(s1 <- smooth(roc(controls = c(1, 2, 3), cases = c(4, 5, 6), quiet = TRUE), method = "proper"), "Perfect performance")
  expect_warning(s2 <- smooth(roc(controls = c(1, 2), cases = c(4, 5, 6, 7), quiet = TRUE), method = "proper"), "Perfect performance")
  expect_warning(t <- roc.test(s1, s2), "roc.test() of two ROC curves with AUC == 1 has always p.value = 1 and can be misleading.", fixed = TRUE)
  expect_identical(t$statistic, c(Z = 0))
  expect_identical(t$p.value, 1)
})

test_that("unpaired roc.test of proper fits defaults to the ML method", {
  skip_on_cran()
  skip_if_not_installed("mvtnorm")
  male <- aSAH$gender == "Male"
  s1 <- smooth(roc(aSAH$outcome[male], aSAH$wfns[male], quiet = TRUE), method = "proper")
  s2 <- smooth(roc(aSAH$outcome[!male], aSAH$wfns[!male], quiet = TRUE), method = "proper")
  t <- roc.test(s1, s2)
  expect_identical(t$method, "Wald test for two binormal ROC curves")
  expect_identical(t$statistic, c(Z = (as.numeric(auc(s1)) - as.numeric(auc(s2))) / sqrt(var(s1) + var(s2))))
})

test_that("the proper ML variance warns at the chance line", {
  skip_on_cran()
  skip_if_not_installed("mvtnorm")
  # empirical AUC below 0.5: the fit is the chance line
  s <- smooth(roc(controls = c(2, 4, 6, 8), cases = c(1, 3, 5, 7), direction = "<", quiet = TRUE), method = "proper")
  msg <- "The ML variance of a proper curve with AUC == 0.5 is unstable and can be misleading."
  expect_warning(v <- var(s), msg, fixed = TRUE)
  expect_true(is.finite(v))
  expect_warning(ci.auc(s), msg, fixed = TRUE)
  # not at a binormal fit of the same data, nor at a proper fit above the chance line
  expect_no_warning(var(smooth(roc(controls = c(2, 4, 6, 8), cases = c(1, 3, 5, 7), direction = "<", quiet = TRUE))))
  expect_no_warning(var(smooth(r.wfns, method = "proper")))
})

test_that("the ML variance of a proper fit warns where the information is nearly singular", {
  skip_on_cran()
  skip_if_not_installed("mvtnorm")
  # The likelihood of this table is nearly flat along a ridge, and where
  # the fit stops on it depends on the platform: take the fit of x86_64
  # Linux. There, the smallest eigenvalue of the information is 1.6e-5
  # times the next one: its direction is kept, and doubles the standard
  # error
  r <- roc(controls = rep(1:3, c(22, 8, 0)), cases = rep(1:3, c(4, 15, 21)), direction = "<", quiet = TRUE)
  s <- smooth(r, method = "proper")
  s$proper[c("da", "c", "cutpoints")] <- list(1.20133, -0.716167, c(0.138369, 2.700797))
  e <- pROC:::proper_binormal_eigen(s$proper)
  expect_false(e$singular)
  expect_true(e$nearly.singular)
  msg <- "The ML variance of the proper binormal fit is unreliable: the log-likelihood is nearly flat in one direction."
  expect_identical(capture_warnings(v <- var(s)), msg)
  expect_true(is.finite(v) && v > var(r))
  expect_identical(capture_warnings(v <- vcov(s)), msg)
  expect_true(all(is.finite(v)))
  expect_identical(capture_warnings(ci <- confint(s, "auc")), msg)
  expect_true(ci$lower < ci$upper)
  # not where the direction is left out, nor in a well conditioned fit
  expect_false(pROC:::proper_binormal_eigen(proper.s100b$proper)$nearly.singular)
  expect_no_warning(var(proper.s100b))
})

test_that("a single point on or below the chance line gives the chance line, without the single-point warnings", {
  skip_if_not_installed("mvtnorm")
  # the point (FPF 0.6, TPF 0.4) is below the diagonal: the chance line is the only fit
  r <- roc(controls = rep(0:1, c(20, 30)), cases = rep(0:1, c(30, 20)), direction = "<", quiet = TRUE)
  expect_no_warning(s <- smooth(r, method = "proper"))
  expect_identical(s$proper[c("da", "c")], list(da = 0, c = 0))
  # only the chance-line warning, not the single-point one
  expect_identical(capture_warnings(var(s)), "The ML variance of a proper curve with AUC == 0.5 is unstable and can be misleading.")
})

test_that("Metz and Kronman's test is their chi-square with the inverse expected information", {
  skip_on_cran()
  male <- aSAH$gender == "Male"
  s1 <- smooth(roc(aSAH$outcome[male], aSAH$s100b[male], quiet = TRUE))
  s2 <- smooth(roc(aSAH$outcome[!male], aSAH$s100b[!male], quiet = TRUE))
  t <- roc.test(s1, s2, method = "metz.kronman")
  # variance-covariance matrix of (a, b) of each fit
  vcov <- function(fit) {
    k <- fit$categories$controls
    l <- fit$categories$cases
    probs <- function(theta) unlist(pROC:::binormal_probs(theta[1], theta[2], theta[-(1:2)]))
    info <- numerical_information(probs, c(fit$a, fit$b, fit$cutpoints), rep(c(sum(k), sum(l)), each = length(k)))
    solve(info)[1:2, 1:2]
  }
  d <- c(s1$binormal$a - s2$binormal$a, s1$binormal$b - s2$binormal$b)
  expect_equal(t$statistic, c("X-squared" = drop(d %*% solve(vcov(s1$binormal) + vcov(s2$binormal), d))), tolerance = 1e-6)
  expect_equal(t$statistic, c("X-squared" = 2.8538554887053009))
  expect_identical(t$parameter, c(df = 2))
  expect_equal(t$p.value, exp(-t$statistic[[1]] / 2))
  expect_identical(t$method, "Metz and Kronman's test for two binormal ROC curves")
  expect_identical(t$null.value, c("difference in binormal a and b" = 0))
  expect_identical(t$estimate, c(
    "a of roc1" = s1$binormal$a, "b of roc1" = s1$binormal$b,
    "a of roc2" = s2$binormal$a, "b of roc2" = s2$binormal$b
  ))
  expect_null(t$conf.int)
  expect_identical(t$roc1$binormal, s1$binormal)
  expect_identical(t$roc2$binormal, s2$binormal)
  # a and b have no scale
  s1.percent <- smooth(roc(aSAH$outcome[male], aSAH$s100b[male], percent = TRUE, quiet = TRUE))
  s2.percent <- smooth(roc(aSAH$outcome[!male], aSAH$s100b[!male], percent = TRUE, quiet = TRUE))
  expect_equal(roc.test(s1.percent, s2.percent, method = "metz.kronman")$statistic, t$statistic)
  # never selected automatically
  expect_identical(roc.test(s1, s2)$method, "Wald test for two binormal ROC curves")
  # "b" still abbreviates "bootstrap", as in pROC 1.19.1
  expect_identical(roc.test(s1, s2, method = "b", boot.n = 2, progress = "none")$method, "Bootstrap test for two ROC curves")
})

test_that("Metz and Kronman's test detects crossing curves with the same AUC", {
  # rating data with the expected counts of two binormal curves of equal AUC
  ratings <- function(a, b, n = 200) {
    p <- pROC:::binormal_probs(a, b, c(-0.5, 0.25, 1, 1.75))
    roc(
      controls = rep(1:5, round(n * p$controls)), cases = rep(1:5, round(n * p$cases)),
      direction = "<", quiet = TRUE
    )
  }
  s1 <- smooth(ratings(1.2, 0.5))
  s2 <- smooth(ratings(1.2 / sqrt(1 + 0.5^2) * sqrt(1 + 1.5^2), 1.5))
  expect_gt(roc.test(s1, s2, paired = FALSE, method = "ml")$p.value, 0.5)
  expect_lt(roc.test(s1, s2, paired = FALSE, method = "metz.kronman")$p.value, 1e-3)
})

test_that("Metz and Kronman's test is refused where it does not apply", {
  skip_on_cran()
  male <- aSAH$gender == "Male"
  s1 <- smooth(roc(aSAH$outcome[male], aSAH$s100b[male], quiet = TRUE))
  s2 <- smooth(roc(aSAH$outcome[!male], aSAH$s100b[!male], quiet = TRUE))
  binormal <- "Metz and Kronman's test is only supported for curves smoothed with method=\"binormal\"."
  # an empirical curve
  r2 <- roc(aSAH$outcome[!male], aSAH$s100b[!male], quiet = TRUE)
  expect_warning(
    expect_error(roc.test(s1, r2, method = "metz.kronman"), binormal, fixed = TRUE),
    "Different smoothing parameters in the ROC curves.",
    fixed = TRUE
  )
  expect_error(roc.test(r.s100b, r.ndka, method = "metz.kronman", paired = FALSE), binormal, fixed = TRUE)
  # another smoothing
  expect_warning(
    expect_error(roc.test(s1, smooth(r2, method = "density"), method = "metz.kronman"), binormal, fixed = TRUE),
    "Different smoothing parameters in the ROC curves.",
    fixed = TRUE
  )
  # partial AUC and one-sided alternatives
  expect_error(
    roc.test(auc(s1, partial.auc = c(1, 0.9)), auc(s2, partial.auc = c(1, 0.9)), method = "metz.kronman"),
    "Metz and Kronman's test is not supported for partial AUC.",
    fixed = TRUE
  )
  expect_error(roc.test(s1, s2, method = "metz.kronman", alternative = "less"), "Only two-sided tests are available for Metz and Kronman's test.", fixed = TRUE)
  # proper curves
  skip_if_not_installed("mvtnorm")
  p1 <- smooth(roc(aSAH$outcome[male], aSAH$s100b[male], quiet = TRUE), method = "proper")
  p2 <- smooth(roc(aSAH$outcome[!male], aSAH$s100b[!male], quiet = TRUE), method = "proper")
  expect_error(roc.test(p1, p2, method = "metz.kronman"), binormal, fixed = TRUE)
})

test_that("Metz and Kronman's test of two paired curves is the bivariate chi-square test of CORROC2", {
  quintiles <- function(x) ordered(as.integer(cut(x, quantile(x, 0:5 / 5), include.lowest = TRUE)))
  s1 <- smooth(roc(aSAH$outcome, quintiles(aSAH$s100b), direction = "<", quiet = TRUE))
  s2 <- smooth(roc(aSAH$outcome, quintiles(aSAH$ndka), direction = "<", quiet = TRUE))
  expect_message(t <- roc.test(s1, s2, method = "metz.kronman"), "Setting paired: TRUE")
  # the output of CORROC2 (Metz, January 1994) on these data
  expect_equal(t$statistic, c("X-squared" = 1.1177), tolerance = 1e-4)
  expect_equal(t$p.value[[1]], 0.5719, tolerance = 1e-4)
  expect_equal(t$estimate, c("a of roc1" = 0.7781, "b of roc1" = 0.7990, "a of roc2" = 0.5146, "b of roc2" = 0.9168), tolerance = 1e-4)
  fit <- pROC:::binormal_paired_fit(attr(s1, "roc"), attr(s2, "roc"), s1$binormal, s2$binormal, pROC:::roc_utils_pair(list(attr(s1, "roc"), attr(s2, "roc")), na.pass))
  # CORROC2 prints 4 decimals
  expect_lt(max(abs(fit$vcov.parameters - matrix(c(
    0.0481, 0.0158, -0.0094, 0.0020,
    0.0158, 0.0319, 0.0012, 0.0019,
    -0.0094, 0.0012, 0.0443, 0.0102,
    0.0020, 0.0019, 0.0102, 0.0366
  ), 4))), 1e-4)
  expect_identical(t$parameter, c(df = 2))
  expect_identical(t$method, "Metz and Kronman's test for two correlated binormal ROC curves")
  expect_identical(t$null.value, c("difference in binormal a and b" = 0))
  expect_null(t$conf.int)
  # a list of two paired curves
  two <- roc.test(list(s1, s2), method = "metz.kronman")
  expect_equal(two[c("statistic", "p.value", "estimate")], list(statistic = t$statistic, p.value = t$p.value[[1]], estimate = t$estimate))
  expect_identical(two$method, "Metz and Kronman's test for 2 correlated binormal ROC curves")
  skip_on_cran()
  # the order of the curves does not matter
  expect_equal(roc.test(s2, s1, method = "metz.kronman")$statistic, t$statistic)
  # paired = FALSE is the test of independent curves
  unpaired <- roc.test(s1, s2, method = "metz.kronman", paired = FALSE)
  d <- coef(s1) - coef(s2)
  expect_equal(unpaired$statistic, c("X-squared" = drop(d %*% solve(vcov(s1) + vcov(s2), d))))
  expect_identical(unpaired$method, "Metz and Kronman's test for two binormal ROC curves")
})

test_that("Metz and Kronman's test of independent predictors is the same paired or not", {
  skip_on_cran()
  # every combination of the categories of the two predictors
  grid <- function(n1, n2) expand.grid(x = rep(seq_along(n1), n1), y = rep(seq_along(n2), n2))
  d <- rbind(cbind(grid(c(6, 4, 2, 1), c(5, 3, 2, 2)), outcome = 0), cbind(grid(c(1, 3, 4, 5), c(2, 2, 3, 6)), outcome = 1))
  s1 <- smooth(roc(d$outcome, d$x, quiet = TRUE))
  s2 <- smooth(roc(d$outcome, d$y, quiet = TRUE))
  paired <- roc.test(s1, s2, method = "metz.kronman", paired = TRUE)
  unpaired <- roc.test(s1, s2, method = "metz.kronman", paired = FALSE)
  expect_equal(paired[c("statistic", "p.value", "estimate")], unpaired[c("statistic", "p.value", "estimate")])
})

test_that("Metz and Kronman's test of paired curves uses all the observations of partially paired curves", {
  skip_on_cran()
  s100b <- aSAH$s100b
  ndka <- aSAH$ndka
  s100b[seq(1, 113, 7)] <- NA
  ndka[seq(3, 113, 9)] <- NA
  s1 <- smooth(roc(aSAH$outcome, s100b, quiet = TRUE))
  s2 <- smooth(roc(aSAH$outcome, ndka, quiet = TRUE))
  t <- roc.test(s1, s2, method = "metz.kronman")
  fit <- pROC:::binormal_paired_fit(attr(s1, "roc"), attr(s2, "roc"), s1$binormal, s2$binormal, pROC:::roc_utils_pair(list(attr(s1, "roc"), attr(s2, "roc")), na.pass))
  expect_identical(unname(t$estimate), c(fit$a[1], fit$b[1], fit$a[2], fit$b[2]))
  # the delta method from vcov.parameters gives the variances of the ML test
  gradient <- function(a, b) dnorm(a / sqrt(1 + b^2)) * c(1 / sqrt(1 + b^2), -a * b / (1 + b^2)^1.5)
  g <- cbind(c(gradient(fit$a[1], fit$b[1]), 0, 0), c(0, 0, gradient(fit$a[2], fit$b[2])))
  expect_equal(t(g) %*% fit$vcov.parameters %*% g, fit$vcov)
  # pinned within the convergence of the fit
  expect_equal(t$statistic, c("X-squared" = 4.868296), tolerance = 1e-5)
  expect_equal(roc.test(list(s1, s2), method = "metz.kronman")$statistic, t$statistic)
  # only the patients in both curves
  complete <- !is.na(s100b) & !is.na(ndka)
  c1 <- smooth(roc(aSAH$outcome[complete], s100b[complete], quiet = TRUE))
  c2 <- smooth(roc(aSAH$outcome[complete], ndka[complete], quiet = TRUE))
  expect_equal(roc.test(s1, s2, method = "metz.kronman", paired.na.action = na.omit)$statistic, roc.test(c1, c2, method = "metz.kronman")$statistic)
  # a and b have no scale, and do not depend on the direction
  p1 <- smooth(roc(aSAH$outcome, s100b, percent = TRUE, quiet = TRUE))
  p2 <- smooth(roc(aSAH$outcome, -ndka, percent = TRUE, quiet = TRUE))
  expect_equal(roc.test(p1, p2, method = "metz.kronman")[c("statistic", "estimate")], t[c("statistic", "estimate")])
  # the superseded method that builds the curves
  from.data <- roc.test(aSAH$outcome, aSAH$s100b, aSAH$ndka, smooth = TRUE, method = "metz.kronman", quiet = TRUE)
  expect_equal(from.data$statistic, roc.test(s.s100b, s.ndka, method = "metz.kronman")$statistic)
})

test_that("Metz and Kronman's test of one curve is their Eq. 2", {
  male <- aSAH$gender == "Male"
  s1 <- smooth(roc(aSAH$outcome[male], aSAH$s100b[male], quiet = TRUE))
  t <- roc.test(s1, method = "metz.kronman")
  d <- c(s1$binormal$a, s1$binormal$b - 1)
  expect_equal(t$statistic, c("X-squared" = drop(d %*% solve(vcov(s1), d))))
  expect_equal(t$statistic, c("X-squared" = 10.634943395168717))
  expect_identical(t$parameter, c(df = 2))
  expect_equal(t$p.value, exp(-t$statistic[[1]] / 2))
  expect_identical(t$method, "Metz and Kronman's test for one binormal ROC curve")
  expect_identical(t$null.value, c(a = 0, b = 1))
  expect_identical(t$estimate, c(a = s1$binormal$a, b = s1$binormal$b))
  expect_identical(t$alternative, "two.sided")
  expect_null(t$conf.int)
  expect_identical(t$roc1$binormal, s1$binormal)
  expect_identical(t$data.name, "s1")
  # a and b have no scale
  s1.percent <- smooth(roc(aSAH$outcome[male], aSAH$s100b[male], percent = TRUE, quiet = TRUE))
  expect_equal(roc.test(s1.percent, method = "metz.kronman")$statistic, t$statistic)
  # the same from the superseded methods that build the curve
  from.data <- roc.test(aSAH$outcome[male], aSAH$s100b[male], smooth = TRUE, method = "metz.kronman", quiet = TRUE)
  expect_equal(from.data$statistic, t$statistic)
  expect_equal(roc.test(outcome ~ s100b, aSAH[male, ], smooth = TRUE, method = "metz.kronman", quiet = TRUE)$statistic, t$statistic)
  # an auc object
  expect_equal(roc.test(auc(s1), method = "metz.kronman")$statistic, t$statistic)
  # the deprecated 'parallel' warns, as with the other methods
  expect_warning(roc.test(s1, method = "metz.kronman", parallel = TRUE), "'parallel' is deprecated and ignored; use 'cl' instead.", fixed = TRUE)
  # never selected automatically
  expect_identical(roc.test(s1)$method, "Wald test for one binormal ROC curve")
})

test_that("Metz and Kronman's test of one curve tests the chance line, not the AUC", {
  # rating data with the expected counts of a binormal curve
  ratings <- function(a, b, n = 400) {
    p <- pROC:::binormal_probs(a, b, c(-1, -0.25, 0.25, 1))
    roc(
      controls = rep(1:5, round(n * p$controls)), cases = rep(1:5, round(n * p$cases)),
      direction = "<", quiet = TRUE
    )
  }
  # the chance line
  expect_gt(roc.test(smooth(ratings(0, 1)), method = "metz.kronman")$p.value, 0.99)
  # an AUC of 0.5 with b != 1
  s <- smooth(ratings(0, 0.5))
  expect_gt(roc.test(s, method = "ml")$p.value, 0.5)
  expect_lt(roc.test(s, method = "metz.kronman")$p.value, 1e-3)
})

test_that("Metz and Kronman's test of one curve is refused where it does not apply", {
  skip_on_cran()
  binormal <- "Metz and Kronman's test is only supported for curves smoothed with method=\"binormal\"."
  expect_error(roc.test(r.s100b, method = "metz.kronman"), binormal, fixed = TRUE)
  expect_error(roc.test(smooth(r.s100b, method = "density"), method = "metz.kronman"), binormal, fixed = TRUE)
  expect_error(
    roc.test(auc(s.s100b, partial.auc = c(1, 0.9)), method = "metz.kronman"),
    "Metz and Kronman's test is not supported for partial AUC.",
    fixed = TRUE
  )
  expect_error(roc.test(s.s100b, method = "metz.kronman", alternative = "greater"), "Only two-sided tests are available for Metz and Kronman's test.", fixed = TRUE)
  expect_error(roc.test(s.s100b, method = "metz.kronman", paired = TRUE), "'roc2' is missing for paired test", fixed = TRUE)
  # the other tests of two curves still need two
  expect_error(roc.test(r.s100b, method = "venkatraman"), "method=\"venkatraman\" requires two ROC curves.", fixed = TRUE)
})

test_that("Metz and Kronman's test of a list of curves is their Eq. 8", {
  male <- aSAH$gender == "Male"
  s1 <- smooth(roc(aSAH$outcome[male], aSAH$s100b[male], quiet = TRUE))
  s2 <- smooth(roc(aSAH$outcome[!male], aSAH$s100b[!male], quiet = TRUE))
  curves <- list(male = s1, s2, s.ndka)
  t <- roc.test(curves, method = "metz.kronman", paired = FALSE)
  # Eq. 8: the deviations from the weighted average of the parameters
  theta <- lapply(curves, coef)
  inverses <- lapply(curves, function(curve) solve(vcov(curve)))
  theta0 <- solve(Reduce(`+`, inverses), Reduce(`+`, Map(`%*%`, inverses, theta)))
  eq8 <- sum(mapply(function(theta, inverse) crossprod(theta - theta0, inverse %*% (theta - theta0)), theta, inverses))
  expect_equal(t$statistic, c("X-squared" = eq8))
  expect_equal(t$statistic, c("X-squared" = 9.760510977086))
  expect_equal(t$parameter, c(df = 4))
  expect_equal(t$p.value, pchisq(eq8, 4, lower.tail = FALSE))
  expect_identical(t$method, "Metz and Kronman's test for 3 binormal ROC curves")
  expect_identical(t$estimate, stats::setNames(
    unlist(lapply(theta, unname)),
    c("a of male", "b of male", "a of roc2", "b of roc2", "a of roc3", "b of roc3")
  ))
  expect_null(t$null.value)
  expect_null(t$conf.int)
  expect_identical(t$data.name, "curves")
  # the order of the curves does not matter
  expect_equal(roc.test(curves[3:1], method = "metz.kronman", paired = FALSE)$statistic, t$statistic)
  # two curves: Eq. 5
  two <- roc.test(list(s1, s2), method = "metz.kronman")
  expect_equal(two$statistic, roc.test(s1, s2, method = "metz.kronman")$statistic)
  expect_equal(two$parameter, c(df = 2))
  # a and b have no scale, and auc objects are their curves
  s1.percent <- smooth(roc(aSAH$outcome[male], aSAH$s100b[male], percent = TRUE, quiet = TRUE))
  expect_equal(roc.test(list(s1.percent, auc(s2), s.ndka), method = "metz.kronman", paired = FALSE)$statistic, t$statistic)
  # identical curves
  same <- roc.test(list(s1, s1, s1), method = "metz.kronman", paired = FALSE)
  expect_identical(same$statistic, c("X-squared" = 0))
  expect_identical(same$p.value, 1)
  # never selected automatically
  expect_identical(roc.test(curves, paired = FALSE)$method, "Wald test for 3 binormal ROC curves")
})

test_that("Metz and Kronman's test of a list of curves tests contrasts of a and b together", {
  skip_on_cran()
  male <- aSAH$gender == "Male"
  s1 <- smooth(roc(aSAH$outcome[male], aSAH$s100b[male], quiet = TRUE))
  s2 <- smooth(roc(aSAH$outcome[!male], aSAH$s100b[!male], quiet = TRUE))
  curves <- list(s1, s2, s.ndka)
  # a pairwise contrast is the test of the two curves
  pair <- roc.test(curves, contrast = c(1, -1, 0), method = "metz.kronman", paired = FALSE)
  expect_equal(pair$statistic, roc.test(s1, s2, method = "metz.kronman")$statistic)
  expect_equal(pair$parameter, c(df = 2))
  expect_equal(pair$p.value, roc.test(s1, s2, method = "metz.kronman")$p.value)
  expect_identical(pair$contrast, matrix(c(1, -1, 0), nrow = 1))
  # the statistic of Eq. 10: C' Wc^-1 C, with C the contrast of (a, b) and
  # Wc the sum of the ci^2 Si
  contrast <- c(0.5, 0.5, -1)
  C <- Reduce(`+`, Map(`*`, contrast, lapply(curves, coef)))
  Wc <- Reduce(`+`, Map(`*`, contrast^2, lapply(curves, vcov)))
  t <- roc.test(curves, contrast = contrast, method = "metz.kronman", paired = FALSE)
  expect_equal(t$statistic, c("X-squared" = drop(C %*% solve(Wc, C))))
  expect_equal(t$parameter, c(df = 2))
  # it does not depend on the scale of the contrast
  expect_equal(roc.test(curves, contrast = 4 * contrast, method = "metz.kronman", paired = FALSE)$statistic, t$statistic)
  # contrasts that span all the differences: the overall test
  overall <- roc.test(curves, method = "metz.kronman", paired = FALSE)
  spanning <- roc.test(curves, contrast = rbind(c(1, -1, 0), contrast), method = "metz.kronman", paired = FALSE)
  expect_equal(spanning$statistic, overall$statistic)
  expect_equal(spanning$parameter, c(df = 4))
  # redundant contrasts add no degree of freedom
  redundant <- roc.test(curves, contrast = rbind(c(1, -1, 0), c(-2, 2, 0)), method = "metz.kronman", paired = FALSE)
  expect_equal(redundant$statistic, pair$statistic)
  expect_equal(redundant$parameter, c(df = 2))
})

test_that("Metz and Kronman's test of a list of curves is refused where it does not apply", {
  skip_on_cran()
  male <- aSAH$gender == "Male"
  s1 <- smooth(roc(aSAH$outcome[male], aSAH$s100b[male], quiet = TRUE))
  s2 <- smooth(roc(aSAH$outcome[!male], aSAH$s100b[!male], quiet = TRUE))
  binormal <- "Metz and Kronman's test is only supported for curves smoothed with method=\"binormal\"."
  expect_warning(
    expect_error(roc.test(list(s1, s2, r.ndka), method = "metz.kronman", paired = FALSE), binormal, fixed = TRUE),
    "Different smoothing parameters in the ROC curves.",
    fixed = TRUE
  )
  expect_error(roc.test(list(r.s100b, r.ndka, r.wfns), method = "metz.kronman", paired = FALSE), binormal, fixed = TRUE)
  # more than two paired curves, as detected or requested
  paired <- "Metz and Kronman's test is not supported for more than two paired ROC curves."
  expect_error(roc.test(list(s.s100b, s.ndka, s.wfns), method = "metz.kronman"), paired, fixed = TRUE)
  expect_error(roc.test(list(s.s100b, s.ndka, s.wfns), method = "metz.kronman", paired = TRUE), paired, fixed = TRUE)
  expect_error(
    roc.test(lapply(list(s1, s2, s.ndka), auc, partial.auc = c(1, 0.9)), method = "metz.kronman", paired = FALSE),
    "Metz and Kronman's test is not supported for partial AUC.",
    fixed = TRUE
  )
  one.sided <- "Only two-sided tests are available for Metz and Kronman's test."
  expect_error(roc.test(list(s1, s2, s.ndka), method = "metz.kronman", paired = FALSE, alternative = "less"), one.sided, fixed = TRUE)
  expect_error(roc.test(list(s1, s2, s.ndka), contrast = c(1, -1, 0), method = "metz.kronman", paired = FALSE, alternative = "less"), one.sided, fixed = TRUE)
  # not in cov
  expect_error(
    cov(list(s1, s2), method = "metz.kronman"),
    "Only method = \"delong\", \"bootstrap\", \"ml\" and \"unbiased\" are available for a list of ROC curves.",
    fixed = TRUE
  )
})

test_that("the ML test at a fixed specificity is the TPF test of CORROC2", {
  quintiles <- function(x) ordered(as.integer(cut(x, quantile(x, 0:5 / 5), include.lowest = TRUE)))
  s1 <- smooth(roc(aSAH$outcome, quintiles(aSAH$s100b), direction = "<", quiet = TRUE))
  s2 <- smooth(roc(aSAH$outcome, quintiles(aSAH$ndka), direction = "<", quiet = TRUE))
  expect_message(t <- roc.test(s1, s2, method = "ml", specificity = 0.9), "Setting paired: TRUE")
  # the output of CORROC2 (Metz, January 1994) on these data at FPF = 0.1,
  # which prints 4 decimals (its statistic has the opposite sign)
  expect_equal(t$statistic, c(Z = 1.0403), tolerance = 1e-4)
  expect_equal(round(t$p.value, 4), 0.2982)
  expect_identical(t$method, "Wald specificity test for two correlated binormal ROC curves")
  expect_identical(t$null.value, c("difference in sensitivity at 0.9 specificity" = 0))
  # the sensitivities of the bivariate fit
  fit <- pROC:::binormal_paired_fit(attr(s1, "roc"), attr(s2, "roc"), s1$binormal, s2$binormal, pROC:::roc_utils_pair(list(attr(s1, "roc"), attr(s2, "roc")), na.pass))
  expect_equal(t$estimate, c(
    "sensitivity of roc1 at 0.9 specificity" = pnorm(fit$a[1] + fit$b[1] * qnorm(0.1)),
    "sensitivity of roc2 at 0.9 specificity" = pnorm(fit$a[2] + fit$b[2] * qnorm(0.1))
  ))
  expect_null(t$conf.int)
  expect_null(t$parameter)
  expect_identical(t$roc1$binormal, s1$binormal)
  skip_on_cran()
  # the order of the curves and the alternative
  expect_equal(roc.test(s2, s1, method = "ml", specificity = 0.9)$statistic, -t$statistic)
  expect_equal(roc.test(s1, s2, method = "ml", specificity = 0.9, alternative = "greater")$p.value, pnorm(-t$statistic[[1]]))
  expect_equal(roc.test(s1, s2, method = "ml", specificity = 0.9, alternative = "less")$p.value, pnorm(t$statistic[[1]]))
  # auc objects, and curves in percent with the specificity on their scale
  expect_equal(roc.test(auc(s1), auc(s2), method = "ml", specificity = 0.9)[c("statistic", "estimate")], t[c("statistic", "estimate")])
  p1 <- smooth(roc(aSAH$outcome, quintiles(aSAH$s100b), direction = "<", percent = TRUE, quiet = TRUE))
  p2 <- smooth(roc(aSAH$outcome, quintiles(aSAH$ndka), direction = "<", percent = TRUE, quiet = TRUE))
  percent <- roc.test(p1, p2, method = "ml", specificity = 90)
  expect_equal(percent$statistic, t$statistic)
  expect_equal(unname(percent$estimate), unname(t$estimate) * 100)
  expect_identical(names(percent$estimate), sprintf("sensitivity of roc%d at 90 specificity", 1:2))
  # a single number in a matrix, as the bootstrap test takes it
  expect_identical(roc.test(s1, s2, method = "ml", specificity = matrix(0.9))$statistic, t$statistic)
  # the default method of a test at a specificity, as of the AUC; the other
  # methods of the AUC do not read it
  expect_identical(roc.test(s1, s2, specificity = 0.9)[c("statistic", "p.value", "method")], t[c("statistic", "p.value", "method")])
  expect_identical(roc.test(s1, s2, method = NULL, specificity = 0.9)$statistic, t$statistic)
  expect_identical(roc.test(s1, s2, method = "metz.kronman", specificity = 0.9)$method, "Metz and Kronman's test for two correlated binormal ROC curves")
})

test_that("the ML test at a fixed specificity reproduces the paired example of McNeil and Hanley (1984)", {
  skip_on_cran()
  # Table 4 (p. 145): the ratings of the nondiseased and diseased patients
  # without (rows, 5 to 1) and with (columns, 1 to 5) history
  nondiseased <- rbind(c(0, 1, 0, 0, 0), c(5, 4, 1, 1, 0), c(3, 1, 1, 0, 0), c(1, 3, 0, 1, 0), c(31, 0, 0, 1, 0))
  diseased <- rbind(c(0, 0, 0, 2, 24), c(0, 0, 0, 3, 2), c(0, 0, 2, 0, 0), c(0, 0, 0, 0, 0), c(0, 1, 0, 1, 0))
  patients <- function(counts, outcome) {
    data.frame(without = rep(6 - row(counts), counts), with = rep(col(counts), counts), outcome = outcome)
  }
  ratings <- rbind(patients(nondiseased, 0), patients(diseased, 1))
  s1 <- smooth(roc(ratings$outcome, ratings$with, direction = "<", quiet = TRUE))
  s2 <- smooth(roc(ratings$outcome, ratings$without, direction = "<", quiet = TRUE))
  # the correlation of the cases is above 0.9
  expect_warning(
    t <- roc.test(s1, s2, method = "ml", specificity = 0.9, paired = TRUE),
    "The ML method can be misleading with highly correlated ROC curves and few controls or cases.",
    fixed = TRUE
  )
  # pp. 145-146: Z1 - Z2 = -0.90 (with the sign of their deviates) and
  # SE = 0.40, "the critical ratio is -0.90/0.40, or 2.25", from sensitivities
  # of 97.44% and 85.31% (from deviates rounded to 2 decimals)
  expect_equal(unname(t$estimate), c(0.9744, 0.8531), tolerance = 5e-3)
  d <- qnorm(t$estimate[[1]]) - qnorm(t$estimate[[2]])
  expect_equal(d, 0.90, tolerance = 5e-3)
  expect_equal(d / t$statistic[[1]], 0.40, tolerance = 0.01)
  expect_equal(t$statistic, c(Z = 2.25), tolerance = 0.01)
  # their Eq. 5 on the parameters and covariances they print, at Z_FP = 1.28
  a <- c(3.60, 1.80)
  b <- c(1.29, 0.59)
  vcov <- matrix(c(
    1.2288, 0.6495, 0.1712, 0.0757,
    0.6495, 0.4043, 0.0542, 0.0378,
    0.1712, 0.0542, 0.1552, 0.0681,
    0.0757, 0.0378, 0.0681, 0.0533
  ), 4)
  point <- pROC:::binormal_deviate(a, b, "se", pnorm(1.28))
  expect_equal(-point$deviate, c(-1.95, -1.05), tolerance = 5e-3)
  contrast <- as.vector(t(point$gradient * c(1, -1)))
  expect_equal(sum(contrast * (vcov %*% contrast)), 0.1630, tolerance = 1e-3)
})

test_that("the ML test at a fixed specificity of unpaired curves is Eq. 4 of McNeil and Hanley (1984)", {
  male <- aSAH$gender == "Male"
  s1 <- smooth(roc(aSAH$outcome[male], aSAH$s100b[male], quiet = TRUE))
  s2 <- smooth(roc(aSAH$outcome[!male], aSAH$s100b[!male], quiet = TRUE))
  t <- roc.test(s1, s2, method = "ml", specificity = 0.8)
  # Eqs. 2 and 3, with z the lower-tail deviate of the FPF
  z <- qnorm(0.2)
  deviate <- function(s) coef(s)[["a"]] + coef(s)[["b"]] * z
  variance <- function(s) vcov(s)["a", "a"] + z^2 * vcov(s)["b", "b"] + 2 * z * vcov(s)["a", "b"]
  expect_equal(t$statistic, c(Z = (deviate(s1) - deviate(s2)) / sqrt(variance(s1) + variance(s2))))
  expect_equal(t$statistic, c(Z = 0.107598558606), tolerance = 1e-6)
  expect_equal(t$p.value, 2 * pnorm(-abs(t$statistic[[1]])))
  expect_identical(t$method, "Wald specificity test for two binormal ROC curves")
  expect_equal(t$estimate, c(
    "sensitivity of roc1 at 0.8 specificity" = pnorm(deviate(s1)),
    "sensitivity of roc2 at 0.8 specificity" = pnorm(deviate(s2))
  ))
  # the sensitivities of the curves
  expect_equal(unname(t$estimate[1]), coords(s1, 0.8, input = "specificity", ret = "sensitivity")[[1]], tolerance = 1e-3)
  skip_on_cran()
  # paired curves tested as unpaired
  u <- roc.test(s.s100b, s.ndka, method = "ml", specificity = 0.8, paired = FALSE)
  expect_equal(u$statistic, c(Z = (deviate(s.s100b) - deviate(s.ndka)) / sqrt(variance(s.s100b) + variance(s.ndka))))
  # the ends of the curves do not differ, as in the bootstrap test
  end <- roc.test(s1, s2, method = "ml", specificity = 1)
  expect_identical(end[c("statistic", "p.value")], list(statistic = c(Z = 0), p.value = 1))
  expect_identical(unname(end$estimate), c(0, 0))
  expect_identical(roc.test(s.s100b, s.ndka, method = "ml", sensitivity = 0, paired = TRUE)$statistic, c(Z = 0))
  # the superseded method that builds the curves
  from.data <- roc.test(aSAH$outcome, aSAH$s100b, aSAH$ndka, smooth = TRUE, method = "ml", specificity = 0.8, quiet = TRUE)
  expect_equal(from.data$statistic, roc.test(s.s100b, s.ndka, method = "ml", specificity = 0.8)$statistic)
})

test_that("the ML test at a fixed sensitivity compares the specificities with the variance of Ma and Hall (1993)", {
  male <- aSAH$gender == "Male"
  s1 <- smooth(roc(aSAH$outcome[male], aSAH$s100b[male], quiet = TRUE))
  s2 <- smooth(roc(aSAH$outcome[!male], aSAH$s100b[!male], quiet = TRUE))
  t <- roc.test(s1, s2, method = "ml", sensitivity = 0.7)
  # Eq. 8' (p. 194): the curve with parameters (a / b, 1 / b) and their
  # covariance matrix
  y <- qnorm(0.7)
  deviate <- function(s) (coef(s)[["a"]] - y) / coef(s)[["b"]]
  variance <- function(s) {
    a <- coef(s)[["a"]]
    b <- coef(s)[["b"]]
    v <- vcov(s)
    var.a <- v["a", "a"] / b^2 - 2 * a * v["a", "b"] / b^3 + a^2 * v["b", "b"] / b^4
    cov.ab <- a * v["b", "b"] / b^4 - v["a", "b"] / b^3
    var.b <- v["b", "b"] / b^4
    var.a - 2 * y * cov.ab + y^2 * var.b
  }
  expect_equal(t$statistic, c(Z = (deviate(s1) - deviate(s2)) / sqrt(variance(s1) + variance(s2))))
  expect_equal(t$statistic, c(Z = 0.601354015445), tolerance = 1e-6)
  expect_identical(t$method, "Wald sensitivity test for two binormal ROC curves")
  expect_identical(t$null.value, c("difference in specificity at 0.7 sensitivity" = 0))
  expect_equal(t$estimate, c(
    "specificity of roc1 at 0.7 sensitivity" = pnorm(deviate(s1)),
    "specificity of roc2 at 0.7 sensitivity" = pnorm(deviate(s2))
  ))
  expect_equal(unname(t$estimate[1]), coords(s1, 0.7, input = "sensitivity", ret = "specificity")[[1]], tolerance = 1e-3)
  expect_null(t$conf.int)
  skip_on_cran()
  # Paired: the specificity at a fixed sensitivity is the sensitivity at
  # that specificity of the curves of the controls against the cases
  mirror <- function(x) smooth(roc(aSAH$outcome, x, levels = c("Poor", "Good"), direction = ">"))
  expect_message(paired <- roc.test(s.s100b, s.ndka, method = "ml", sensitivity = 0.7), "Setting paired: TRUE")
  mirrored <- roc.test(mirror(aSAH$s100b), mirror(aSAH$ndka), method = "ml", specificity = 0.7, paired = TRUE)
  expect_identical(paired$method, "Wald sensitivity test for two correlated binormal ROC curves")
  expect_equal(paired$statistic, mirrored$statistic, tolerance = 1e-5)
  expect_equal(unname(paired$estimate), unname(mirrored$estimate), tolerance = 1e-5)
  expect_equal(roc.test(s.s100b, s.ndka, method = "ml", sensitivity = 0.7, alternative = "less")$p.value, pnorm(paired$statistic[[1]]))
})

test_that("the ML test at a fixed specificity uses all the observations of partially paired curves", {
  skip_on_cran()
  s100b <- aSAH$s100b
  ndka <- aSAH$ndka
  s100b[seq(1, 113, 7)] <- NA
  ndka[seq(3, 113, 9)] <- NA
  s1 <- smooth(roc(aSAH$outcome, s100b, quiet = TRUE))
  s2 <- smooth(roc(aSAH$outcome, ndka, quiet = TRUE))
  t <- roc.test(s1, s2, method = "ml", specificity = 0.9)
  fit <- pROC:::binormal_paired_fit(attr(s1, "roc"), attr(s2, "roc"), s1$binormal, s2$binormal, pROC:::roc_utils_pair(list(attr(s1, "roc"), attr(s2, "roc")), na.pass))
  z <- qnorm(0.1)
  contrast <- c(1, z, -1, -z)
  d <- sum(contrast * c(fit$a[1], fit$b[1], fit$a[2], fit$b[2]))
  expect_equal(t$statistic, c(Z = d / sqrt(sum(contrast * (fit$vcov.parameters %*% contrast)))))
  expect_identical(t$method, "Wald specificity test for two correlated binormal ROC curves")
  # only the patients in both curves
  complete <- !is.na(s100b) & !is.na(ndka)
  c1 <- smooth(roc(aSAH$outcome[complete], s100b[complete], quiet = TRUE))
  c2 <- smooth(roc(aSAH$outcome[complete], ndka[complete], quiet = TRUE))
  expect_equal(
    roc.test(s1, s2, method = "ml", specificity = 0.9, paired.na.action = na.omit)$statistic,
    roc.test(c1, c2, method = "ml", specificity = 0.9)$statistic
  )
})

test_that("the ML test at a fixed specificity or sensitivity is refused where it does not apply", {
  skip_on_cran()
  both <- "Only one of 'sensitivity' and 'specificity' can be given."
  expect_error(roc.test(s.s100b, s.ndka, method = "ml", specificity = 0.9, sensitivity = 0.9), both, fixed = TRUE)
  expect_error(roc.test(s.s100b, method = "ml", specificity = 0.9, sensitivity = 0.9), both, fixed = TRUE)
  expect_error(roc.test(s.s100b, s.ndka, specificity = 0.9, sensitivity = 0.9), both, fixed = TRUE)
  # two curves only
  expect_error(roc.test(s.s100b, method = "ml", specificity = 0.9), "The test at a fixed specificity requires two ROC curves.", fixed = TRUE)
  expect_error(roc.test(s.s100b, method = "ml", sensitivity = 0.9), "The test at a fixed sensitivity requires two ROC curves.", fixed = TRUE)
  expect_error(roc.test(s.s100b, sensitivity = 0.9), "The test at a fixed sensitivity requires two ROC curves.", fixed = TRUE)
  # curves smoothed by maximum likelihood only
  binormal <- "The ML test at a fixed specificity is only supported for curves smoothed with method=\"binormal\" or \"proper\". Use method=\"specificity\" instead."
  expect_error(roc.test(r.s100b, r.ndka, method = "ml", specificity = 0.9), binormal, fixed = TRUE)
  expect_warning(
    expect_error(roc.test(s.s100b, r.ndka, method = "ml", specificity = 0.9), binormal, fixed = TRUE),
    "Different smoothing parameters in the ROC curves.",
    fixed = TRUE
  )
  expect_error(
    roc.test(r.s100b, r.ndka, method = "ml", sensitivity = 0.9),
    "The ML test at a fixed sensitivity is only supported for curves smoothed with method=\"binormal\" or \"proper\". Use method=\"sensitivity\" instead.",
    fixed = TRUE
  )
  # no null value to set
  mu <- "'mu' is not supported with the ML test at a fixed specificity."
  expect_error(roc.test(s.s100b, s.ndka, method = "ml", specificity = 0.9, mu = 0.1), mu, fixed = TRUE)
  expect_error(roc.test(s.s100b, s.ndka, method = "ml", specificity = 0.9, mu = 0.1, alternative = "equivalence"), mu, fixed = TRUE)
  # the specificity is on the scale of the curves
  s.ndka.percent <- smooth(r.ndka.percent)
  expect_error(
    roc.test(s.s100b, s.ndka.percent, method = "ml", specificity = 0.9),
    "The ML test at a fixed specificity requires two ROC curves on the same scale (both with or both without percent = TRUE).",
    fixed = TRUE
  )
  range <- "Argument 'specificity' must be between 0 and 1."
  expect_error(roc.test(s.s100b, s.ndka, method = "ml", specificity = 90), range, fixed = TRUE)
  expect_error(roc.test(s.s100b, s.ndka, method = "ml", specificity = -0.1), range, fixed = TRUE)
  expect_error(
    roc.test(smooth(r.s100b.percent), s.ndka.percent, method = "ml", sensitivity = 101),
    "Argument 'sensitivity' must be between 0 and 100.",
    fixed = TRUE
  )
  # a single number, checked before the curves are paired
  number <- "Argument 'specificity' must be numeric of length 1 for a specificity test."
  expect_no_message(expect_error(roc.test(s.s100b, s.ndka, method = "ml", specificity = c(0.8, 0.9)), number, fixed = TRUE))
  expect_error(roc.test(s.s100b, s.ndka, method = "ml", specificity = "0.9"), number, fixed = TRUE)
  expect_error(roc.test(s.s100b, s.ndka, method = "ml", specificity = NA_real_), number, fixed = TRUE)
  expect_error(roc.test(s.s100b, method = "ml", sensitivity = TRUE), "Argument 'sensitivity' must be numeric of length 1 for a sensitivity test.", fixed = TRUE)
})

test_that("the ML test at a fixed specificity or sensitivity compares unpaired proper curves", {
  skip_on_cran()
  skip_if_not_installed("mvtnorm")
  ratings <- function(controls, cases) roc(controls = rep(1:5, controls), cases = rep(1:5, cases), direction = "<")
  r1 <- ratings(c(33, 6, 6, 11, 2), c(3, 2, 2, 11, 33))
  r2 <- ratings(c(25, 10, 8, 10, 5), c(6, 4, 5, 12, 24))
  p1 <- smooth(r1, method = "proper")
  p2 <- smooth(r2, method = "proper")
  # the deviates and the standard errors of the ML intervals of confint
  deviates <- function(s, ...) {
    ci <- confint(s, ..., method = "ml")
    z <- qnorm(c(ci$lower, ci$upper))
    c(z = mean(z), sd = diff(z) / (2 * qnorm(0.975)))
  }
  z <- function(d1, d2) c(Z = (d1[["z"]] - d2[["z"]]) / sqrt(d1[["sd"]]^2 + d2[["sd"]]^2))
  d1 <- deviates(p1, "se", specificities = 0.9)
  d2 <- deviates(p2, "se", specificities = 0.9)
  t <- roc.test(p1, p2, method = "ml", specificity = 0.9, paired = FALSE)
  expect_equal(t$statistic, z(d1, d2))
  expect_equal(t$statistic, c(Z = 2.220625), tolerance = 1e-5)
  expect_equal(t$p.value, 2 * pnorm(-t$statistic[[1]]))
  expect_equal(unname(t$estimate), pnorm(c(d1[["z"]], d2[["z"]])))
  expect_equal(unname(t$estimate[1]), coords(p1, 0.9, input = "specificity", ret = "sensitivity")[[1]], tolerance = 1e-4)
  expect_identical(t$method, "Wald specificity test for two binormal ROC curves")
  expect_identical(names(t$estimate), sprintf("sensitivity of roc%d at 0.9 specificity", 1:2))
  expect_null(t$conf.int)
  # the specificities at a fixed sensitivity
  t <- roc.test(p1, p2, method = "ml", sensitivity = 0.8, paired = FALSE)
  expect_equal(t$statistic, z(deviates(p1, "sp", sensitivities = 0.8), deviates(p2, "sp", sensitivities = 0.8)))
  expect_equal(t$statistic, c(Z = 2.167856), tolerance = 1e-5)
  expect_identical(names(t$estimate), sprintf("specificity of roc%d at 0.8 sensitivity", 1:2))
  # a proper and a binormal curve
  expect_warning(
    t <- roc.test(p1, smooth(r2), method = "ml", specificity = 0.9, paired = FALSE),
    "Different smoothing parameters in the ROC curves.",
    fixed = TRUE
  )
  expect_equal(t$statistic, z(d1, deviates(smooth(r2), "se", specificities = 0.9)))
  # paired proper curves have no ML fit, and no bootstrap is suggested
  expect_error(
    roc.test(p1, p2, method = "ml", specificity = 0.9, paired = TRUE),
    "The ML test at a fixed specificity is not supported for paired ROC curves smoothed with method=\"proper\". Test the curves as unpaired with paired=FALSE, or smooth them with method=\"binormal\".",
    fixed = TRUE
  )
  expect_warning(
    e <- tryCatch(roc.test(p1, r2, method = "ml", sensitivity = 0.8, paired = FALSE), error = identity),
    "Different smoothing parameters in the ROC curves.",
    fixed = TRUE
  )
  expect_identical(conditionMessage(e), "The ML test at a fixed sensitivity is only supported for curves smoothed with method=\"binormal\" or \"proper\".")
  # without a method: the ML test, and no bootstrap of a proper curve
  expect_identical(
    roc.test(p1, p2, sensitivity = 0.8, paired = FALSE)$statistic,
    roc.test(p1, p2, method = "ml", sensitivity = 0.8, paired = FALSE)$statistic
  )
  expect_warning(
    expect_error(roc.test(p1, r2, sensitivity = 0.8, paired = FALSE), conditionMessage(e), fixed = TRUE),
    "Different smoothing parameters in the ROC curves.",
    fixed = TRUE
  )
  # the limit of perfect performance has a sensitivity of 1, without a
  # variance: no test against another curve
  expect_warning(perfect <- smooth(ratings(c(20, 20, 0, 0, 0), c(0, 0, 0, 20, 20)), method = "proper"), "Perfect performance", fixed = TRUE)
  expect_warning(
    t <- roc.test(perfect, p2, method = "ml", specificity = 0.9, paired = FALSE),
    "The ML test at a fixed specificity is undefined: the sensitivity of one of the curves is 0 or 1, without variance.",
    fixed = TRUE
  )
  expect_identical(t$statistic, c(Z = NaN))
  expect_identical(t$estimate[[1]], 1)
  # and no difference between two such curves, as for their AUC
  expect_warning(
    t <- roc.test(perfect, perfect, method = "ml", specificity = 0.9, paired = FALSE),
    "roc.test() of two ROC curves with AUC == 1 has always p.value = 1 and can be misleading.",
    fixed = TRUE
  )
  expect_identical(t[c("statistic", "p.value")], list(statistic = c(Z = 0), p.value = 1))
  # a flat log-likelihood (s100b), as for the intervals of confint
  skip_slow()
  expect_warning(
    t <- roc.test(proper.s100b, proper.ndka, method = "ml", specificity = 0.9, paired = FALSE),
    "The ML variance of the sensitivities and specificities can be too small: the log-likelihood of the proper binormal fit is flat in one direction, as when d_a is close to 0.",
    fixed = TRUE
  )
  expect_equal(t$statistic, c(Z = 2.316669), tolerance = 1e-4)
})

# Partial AUC of binormal curves

test_that("the ML variance and CIs of a partial AUC are those of Zhou et al. (2011), Case Study 3", {
  # Table 4.6, p. 117; a and b p. 123; partial AUC and its CIs pp. 132-133
  s <- smooth(roc(controls = rep(1:5, c(38, 25, 15, 19, 4)), cases = rep(1:5, c(1, 2, 3, 14, 42)), direction = "<", quiet = TRUE))
  expect_equal(round(coef(s), 4), c(a = 1.9070, b = 0.8217))
  pauc <- auc(s, partial.auc = c(1, 0.9))
  expect_equal(as.numeric(pauc), 0.06721, tolerance = 1e-3)
  se <- sqrt(var(pauc))
  expect_equal(se, 0.008392, tolerance = 1e-4)
  ci <- confint(pauc)
  expect_identical(attr(ci, "method"), "ml")
  expect_equal(round(c(ci$lower, ci$upper), 4), c(0.0508, 0.0837))
  # on the logit scale, the interval of the partial area index pAUC / max
  # (Eqs. 4.67-4.69, p. 131). The example prints a logit of 0.7717 for the
  # index 0.6721: it is 0.7177, hence not its bounds.
  logit.se <- 0.1 * se / (pauc * (0.1 - pauc))
  expect_equal(as.numeric(logit.se), 0.38079, tolerance = 2e-3)
  ci <- confint(pauc, scale = "logit")
  expect_equal(c(ci$lower, ci$upper), 0.1 * plogis(qlogis(as.numeric(pauc) / 0.1) + c(-1, 1) * qnorm(0.975) * as.numeric(logit.se)))
})

test_that("the delta method of two binormal partial AUCs gives the example of McClish (1989), p. 195", {
  skip_on_cran()
  spec <- auc(s.s100b, partial.auc = c(1, 0.9))
  a <- c(3.60, 1.80)
  b <- c(1.29, 0.59)
  vcov <- matrix(c(
    1.2288, 0.6495, 0.1712, 0.0757,
    0.6495, 0.4043, 0.0542, 0.0378,
    0.1712, 0.0542, 0.1552, 0.0681,
    0.0757, 0.0378, 0.0681, 0.0533
  ), 4)
  gradient <- cbind(
    c(pROC:::binormal_auc_gradient(a[1], b[1], spec), 0, 0),
    c(0, 0, pROC:::binormal_auc_gradient(a[2], b[2], spec))
  )
  S <- t(gradient) %*% vcov %*% gradient
  theta <- c(pROC:::binormal_auc(a[1], b[1], spec), pROC:::binormal_auc(a[2], b[2], spec))
  expect_equal(theta, c(0.0883537, 0.0774144), tolerance = 5e-3)
  expect_equal(diag(S), c(0.0000669, 0.0000718), tolerance = 5e-3)
  expect_equal(round((theta[1] - theta[2]) / sqrt(S[1, 1] + S[2, 2] - 2 * S[1, 2]), 2), 1.24)
})

test_that("the derivatives of a binormal partial AUC in sensitivity are those of Jiang et al. (1996)", {
  skip_on_cran()
  # the partial area indexes of the ROC curves of Fig. 1 (p. 747)
  curves <- list(
    list(a = 4.7017, b = 3.2410, index = c(0.817, 0.852)),
    list(a = 1.6857, b = 1.5049, index = c(0.484, 0.606)),
    list(a = 1.2766, b = 0.6061, index = c(0.261, 0.523))
  )
  tpf <- c(0.9, 0.75)
  for (curve in curves) {
    a <- curve$a
    b <- curve$b
    for (i in 1:2) {
      spec <- auc(s.s100b, partial.auc = c(1, tpf[i]), partial.auc.focus = "sensitivity")
      width <- 1 - tpf[i]
      expect_equal(pROC:::binormal_auc(a, b, spec) / width, curve$index[i], tolerance = 3e-3)
      # Eqs. 7a-7c (pp. 746-747)
      lambda <- sqrt(1 + b^2) / b * qnorm(tpf[i]) - a / (b * sqrt(1 + b^2))
      e <- exp(-a^2 / (2 * (1 + b^2)))
      da <- e / (width * sqrt(2 * pi * (1 + b^2))) * (1 - pnorm(lambda))
      db <- e * exp(-lambda^2 / 2) / (2 * pi * (1 + b^2) * width) -
        a * b * e / (sqrt(2 * pi) * (1 + b^2)^(3 / 2) * width) * (1 - pnorm(lambda))
      expect_equal(pROC:::binormal_auc_gradient(a, b, spec), width * c(da, db))
    }
  }
})

test_that("the derivatives of a binormal partial AUC are the differences of auc()", {
  skip_on_cran()
  h <- 1e-5
  for (parameters in list(c(1.2, 0.8), c(0.7, 1.4), c(3, 0.3), c(-0.5, 1))) {
    a <- parameters[1]
    b <- parameters[2]
    for (focus in c("specificity", "sensitivity")) {
      for (correct in c(FALSE, TRUE)) {
        for (bounds in list(c(1, 0.8), c(0.9, 0.7), c(0.3, 0), c(1, 0))) {
          for (percent in c(FALSE, TRUE)) {
            scale <- if (percent) 100 else 1
            s <- if (percent) smooth(r.s100b.percent) else s.s100b
            area <- function(a, b) {
              s$binormal[c("a", "b")] <- list(a, b)
              auc(s, bounds * scale, focus, correct, allow.invalid.partial.auc.correct = TRUE)
            }
            differences <- as.numeric(c(area(a + h, b) - area(a - h, b), area(a, b + h) - area(a, b - h))) / (2 * h * scale)
            spec <- area(a, b)
            expect_equal(pROC:::binormal_auc(a, b, spec), as.numeric(spec) / scale)
            expect_equal(pROC:::binormal_auc_gradient(a, b, spec), differences, tolerance = 1e-7)
          }
        }
      }
    }
  }
})

test_that("var and confint of a binormal partial AUC default to the ML method", {
  skip_on_cran()
  s.percent <- smooth(r.s100b.percent)
  for (focus in c("specificity", "sensitivity")) {
    pauc <- auc(s.s100b, partial.auc = c(0.95, 0.75), partial.auc.focus = focus)
    gradient <- pROC:::binormal_auc_gradient(coef(s.s100b)[["a"]], coef(s.s100b)[["b"]], pauc)
    v <- drop(gradient %*% vcov(s.s100b) %*% gradient)
    expect_equal(var(pauc), v)
    expect_identical(var(pauc, method = "ml"), var(pauc))
    ci <- confint(pauc)
    expect_identical(attr(ci, "method"), "ml")
    expect_equal(c(ci$lower, ci$upper), as.numeric(pauc) + c(-1, 1) * qnorm(0.975) * sqrt(v))
    expect_equal(as.numeric(ci.auc(pauc)), c(ci$lower, as.numeric(pauc), ci$upper))
    # McClish: a linear function of the partial AUC, of 0.5 on the diagonal
    # and 1 at its maximum, and so are the bounds on both scales
    corrected <- auc(s.s100b, partial.auc = c(0.95, 0.75), partial.auc.focus = focus, partial.auc.correct = TRUE)
    min <- 0.2 * (0.05 + 0.25) / 2
    expect_equal(var(corrected), v / (2 * (0.2 - min))^2)
    for (scale in c("auc", "logit")) {
      ci <- confint(pauc, scale = scale)
      ci.corrected <- confint(corrected, scale = scale)
      expect_equal(c(ci.corrected$lower, ci.corrected$upper), (1 + (c(ci$lower, ci$upper) - min) / (0.2 - min)) / 2)
    }
    # percent
    percent <- auc(s.percent, partial.auc = c(95, 75), partial.auc.focus = focus)
    expect_equal(var(percent), v * 100^2)
    ci.percent <- confint(percent, scale = "logit")
    expect_equal(c(ci.percent$lower, ci.percent$upper), 100 * c(ci$lower, ci$upper))
  }
  # the whole range is the full AUC
  expect_equal(var(auc(s.s100b, partial.auc = c(1, 0))), var(s.s100b))
  expect_equal(var(auc(s.s100b, partial.auc = c(1, 0), partial.auc.focus = "sensitivity")), var(s.s100b))
  # the bootstrap on request
  expect_identical(attr(confint(pauc, method = "bootstrap", boot.n = 2, progress = "none"), "method"), "bootstrap")
})

test_that("the ML CI of a partial AUC is within the range of the partial AUC", {
  skip_on_cran()
  # an area close to its maximum
  s <- smooth(roc(controls = c(1:9, 14), cases = c(8, 11:20), direction = "<", quiet = TRUE))
  for (correct in c(FALSE, TRUE)) {
    pauc <- auc(s, partial.auc = c(0.5, 0.3), partial.auc.correct = correct)
    max <- if (correct) 1 else 0.2
    low <- if (correct) (1 - 0.12 / 0.08) / 2 else 0
    expect_gt(as.numeric(pauc) + qnorm(0.975) * sqrt(var(pauc)), max)
    expect_equal(confint(pauc)$upper, max)
    expect_lt(confint(pauc, scale = "logit")$upper, max)
    for (scale in c("auc", "logit")) {
      expect_equal(confint(pauc, sides = "lower", scale = scale)$upper, max)
      expect_equal(confint(pauc, sides = "upper", scale = scale)$lower, low)
    }
  }
  # an integrated area can round to its maximum, or just beyond: no lower bound
  # on the logit scale, as for other values at their limit
  for (area in c(0.3, 0.3 + 2^-54)) {
    expect_equal(pROC:::roc_utils_logit_ci(area, 1e-18, 0.95, "two.sided", c(0, 0.3)), c(NaN, 0.3, 0.3))
    expect_equal(pROC:::roc_utils_logit_ci(area, 1e-18, 0.95, "upper", c(0, 0.3)), c(0, 0.3, 0.3))
    expect_equal(pROC:::roc_utils_logit_ci(area, 1e-18, 0.5, "lower", c(0, 0.3)), c(0.3, 0.3, 0.3))
  }
  s$binormal[c("a", "b")] <- list(3, 0.4)
  pauc <- auc(s, partial.auc = c(0.3, 0), partial.auc.focus = "sensitivity")
  expect_equal(confint(pauc, scale = "logit")$upper, 0.3)
})

test_that("roc.test of binormal partial AUCs defaults to the ML method", {
  s.ndka <- smooth(r.ndka)
  p1 <- auc(s.s100b, partial.auc = c(1, 0.8))
  p2 <- auc(s.ndka, partial.auc = c(1, 0.8))
  # paired: Jiang et al. (1996), Eqs. 8-10 (p. 747), with the parameters of
  # the paired fit
  expect_message(t <- roc.test(p1, p2), "Setting paired: TRUE")
  expect_identical(t$method, "Wald test for two correlated binormal ROC curves")
  # pinned within the convergence of the fit
  expect_equal(t$statistic, c(Z = 2.264318), tolerance = 1e-5)
  expect_equal(unname(t$estimate), c(0.08843246, 0.04019867), tolerance = 1e-5)

  skip_on_cran()
  fit <- pROC:::binormal_paired_fit(r.s100b, r.ndka, s.s100b$binormal, s.ndka$binormal, pROC:::roc_utils_pair(list(r.s100b, r.ndka), na.pass))
  check_paired <- function(t, p1, p2, cov) {
    gradient <- cbind(
      c(pROC:::binormal_auc_gradient(fit$a[1], fit$b[1], p1), 0, 0),
      c(0, 0, pROC:::binormal_auc_gradient(fit$a[2], fit$b[2], p2))
    )
    S <- t(gradient) %*% fit$vcov.parameters %*% gradient
    theta <- c(pROC:::binormal_auc(fit$a[1], fit$b[1], p1), pROC:::binormal_auc(fit$a[2], fit$b[2], p2))
    expect_equal(unname(t$estimate), theta)
    se <- sqrt(S[1, 1] + S[2, 2] - 2 * S[1, 2])
    expect_equal(t$statistic, c(Z = (theta[1] - theta[2]) / se))
    expect_equal(as.numeric(t$conf.int), theta[1] - theta[2] + c(-1, 1) * qnorm(0.975) * se)
    expect_equal(cov, S[1, 2])
    S
  }
  S <- check_paired(t, p1, p2, cov(p1, p2))
  expect_identical(cov(p1, p2, method = "ml"), cov(p1, p2))
  # a list of two curves is the two-curve test
  t.list <- roc.test(list(p1, p2))
  expect_identical(t.list$method, "Wald test for 2 correlated binormal ROC curves")
  for (field in c("statistic", "p.value", "conf.int")) {
    expect_equal(t.list[[field]], t[[field]])
  }
  expect_equal(unname(t.list$estimate), unname(t$estimate))
  expect_equal(unname(cov(list(p1, p2))), S)

  skip_slow()
  # corrected, in sensitivity
  q1 <- auc(s.s100b, partial.auc = c(1, 0.7), partial.auc.focus = "sensitivity", partial.auc.correct = TRUE)
  q2 <- auc(s.ndka, partial.auc = c(1, 0.7), partial.auc.focus = "sensitivity", partial.auc.correct = TRUE)
  check_paired(roc.test(q1, q2), q1, q2, cov(q1, q2))
  # a partial and a full AUC
  expect_warning(t.mixed <- roc.test(p1, s.ndka), "Different AUC specifications")
  expect_warning(cov.mixed <- cov(p1, s.ndka), "Different AUC specifications")
  check_paired(t.mixed, p1, auc(s.ndka), cov.mixed)
  # percent, for one of the curves
  p2.percent <- auc(smooth(r.ndka.percent), partial.auc = c(100, 80))
  t.percent <- roc.test(p1, p2.percent)
  expect_equal(t.percent$statistic, t$statistic)
  expect_equal(unname(t.percent$estimate), unname(t$estimate) * c(1, 100))
  expect_equal(cov(p1, p2.percent), S[1, 2] * 100)
  expect_equal(unname(cov(list(p1, p2.percent))), S * c(1, 100, 100, 100^2))
  # unpaired: the sum of the variances
  z <- (as.numeric(p1) - as.numeric(p2)) / sqrt(var(p1) + var(p2))
  t.unpaired <- roc.test(p1, p2, paired = FALSE)
  expect_identical(t.unpaired$method, "Wald test for two binormal ROC curves")
  expect_equal(t.unpaired$statistic, c(Z = z))
  expect_equal(roc.test(list(p1, p2), paired = FALSE)$statistic, c(Z = z))
  # one curve, against the area under the diagonal
  t.one <- roc.test(p1)
  expect_identical(t.one$method, "Wald test for one binormal ROC curve")
  expect_equal(t.one$statistic, c(Z = (as.numeric(p1) - 0.02) / sqrt(var(p1))))
  # more than two paired curves, and an empirical curve, keep the bootstrap
  three <- list(p1, p2, auc(smooth(r.wfns), partial.auc = c(1, 0.8)))
  expect_identical(roc.test(three, boot.n = 2, progress = "none")$method, "Bootstrap test for 3 correlated ROC curves")
  empirical <- auc(r.ndka, partial.auc = c(1, 0.8))
  expect_warning(t.empirical <- roc.test(p1, empirical, boot.n = 2, progress = "none"), "Different smoothing parameters")
  expect_identical(t.empirical$method, "Bootstrap test for two correlated ROC curves")
})

test_that("the ML test of partial AUCs uses all the observations of partially paired curves", {
  skip_on_cran()
  s1 <- smooth(roc(aSAH$outcome, replace(aSAH$s100b, seq(1, 113, 7), NA), quiet = TRUE))
  s2 <- smooth(roc(aSAH$outcome, replace(aSAH$ndka, seq(3, 113, 9), NA), quiet = TRUE))
  p1 <- auc(s1, partial.auc = c(1, 0.8))
  p2 <- auc(s2, partial.auc = c(1, 0.8))
  fit <- pROC:::binormal_paired_fit(attr(s1, "roc"), attr(s2, "roc"), s1$binormal, s2$binormal, pROC:::roc_utils_pair(list(attr(s1, "roc"), attr(s2, "roc")), na.pass), p1, p2)
  t <- roc.test(p1, p2, paired = TRUE)
  expect_equal(unname(t$estimate), fit$auc)
  expect_equal(t$statistic, c(Z = (fit$auc[1] - fit$auc[2]) / sqrt(sum(fit$vcov * c(1, -1, -1, 1)))))
  expect_equal(cov(p1, p2, paired = TRUE), fit$vcov[1, 2])
  expect_equal(unname(roc.test(list(p1, p2), paired = TRUE)$statistic), unname(t$statistic))
})

test_that("power.roc.test of binormal partial AUCs is the power of the ML test", {
  skip_on_cran()
  p1 <- auc(s.s100b, partial.auc = c(1, 0.8))
  p2 <- auc(smooth(r.ndka), partial.auc = c(1, 0.8))
  power <- function(z) pnorm(abs(z) - qnorm(0.975))
  for (paired in c(TRUE, FALSE)) {
    t <- roc.test(p1, p2, paired = paired)
    expected <- power(t$statistic[[1]])
    p <- power.roc.test(p1, p2, paired = paired)
    expect_equal(p$power, expected)
    expect_match(p$method, "Wald test")
    expect_equal(as.numeric(c(p$auc1, p$auc2)), unname(t$estimate))
    expect_equal(power.roc.test(p1, p2, paired = paired, method = "ml")$power, expected)
    # the sample size for the power of this one
    expect_equal(power.roc.test(p1, p2, paired = paired, power = expected)$ncases, 41)
  }
  p <- power.roc.test(p1)
  expect_equal(p$power, power(roc.test(p1)$statistic[[1]]))
  expect_match(p$method, "Wald test")
  expect_equal(power.roc.test(p1, method = "ml")$power, p$power)
})

test_that("the ML method of undefined and null partial AUCs has no error", {
  skip_on_cran()
  # corrected partial AUCs below the diagonal
  s1 <- smooth(roc(aSAH$outcome, aSAH$s100b, direction = ">", quiet = TRUE))
  s2 <- smooth(roc(aSAH$outcome, aSAH$ndka, direction = ">", quiet = TRUE))
  undefined <- lapply(list(s1, s2), function(s) {
    expect_warning(pauc <- auc(s, partial.auc = c(1, 0.8), partial.auc.correct = TRUE), "Partial AUC correction not defined")
    pauc
  })
  expect_true(all(is.na(unlist(undefined))))
  for (scale in c("auc", "logit")) {
    ci <- confint(undefined[[1]], scale = scale)
    expect_true(is.na(ci$lower) && is.na(ci$upper))
    expect_equal(confint(undefined[[1]], sides = "lower", scale = scale)$upper, 1)
  }
  for (paired in c(TRUE, FALSE)) {
    for (t in list(roc.test(undefined[[1]], undefined[[2]], paired = paired), roc.test(undefined, paired = paired))) {
      expect_true(all(is.na(c(t$statistic, t$p.value, t$estimate))))
    }
  }
  # no area
  null <- lapply(list(s.s100b, smooth(r.ndka)), auc, partial.auc = c(0.8, 0.8))
  expect_equal(var(null[[1]]), 0)
  expect_equal(unlist(confint(null[[1]], scale = "logit")[c("lower", "upper")]), c(lower = 0, upper = 0))
  for (paired in c(TRUE, FALSE)) {
    for (t in list(roc.test(null[[1]], null[[2]], paired = paired), roc.test(null, paired = paired))) {
      expect_equal(t$p.value, 1)
    }
  }
})
