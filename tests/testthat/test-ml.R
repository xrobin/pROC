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

test_that("the parameters are refused for curves without a binormal or proper fit", {
  msg <- "Parameters are only available for curves smoothed with method=\"binormal\" or \"proper\" by pROC 1.20 or later."
  s.density <- smooth(r.s100b, method = "density")
  # NULL as coef.default
  expect_null(coef(s.density))
  expect_error(vcov(s.density), msg, fixed = TRUE)
  expect_error(ci(s.density, of = "parameters"), msg, fixed = TRUE)
  # curves smoothed by pROC 1.19 hold the least-squares a and b, without their variance
  s.legacy <- s.s100b
  s.legacy$binormal <- NULL
  s.legacy$model <- lm(sp ~ se, data.frame(sp = c(1, 0.5, -0.2), se = c(-1, 0.3, 1)))
  expect_identical(coef(s.legacy), pROC:::binormal_ls_params(s.legacy$model))
  expect_error(vcov(s.legacy), msg, fixed = TRUE)
  expect_error(ci(s.legacy, of = "parameters"), msg, fixed = TRUE)
  expect_error(ci(s.s100b, of = "parameters", method = "bootstrap"), "'arg' should be", fixed = TRUE)
  # empirical curves and curves of densities have no parameters
  expect_null(coef(r.s100b))
  expect_null(coef(roc(density.controls = dnorm(seq(-3, 3, .1)), density.cases = dnorm(seq(-3, 3, .1), 1))))
  expect_error(ci(r.s100b, of = "parameters"), "'arg' should be one of", fixed = TRUE)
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
  msg <- "The ML method is only supported for the full AUC of curves smoothed with method=\"binormal\" or \"proper\". Use method=\"bootstrap\" instead."
  expect_error(var(r.s100b, method = "ml"), msg, fixed = TRUE)
  expect_error(ci.auc(r.s100b, method = "ml"), msg, fixed = TRUE)
  expect_error(ci(r.s100b, method = "ml"), msg, fixed = TRUE)
  expect_error(roc.test(r.s100b, r.ndka, method = "ml"), msg, fixed = TRUE)
  # partial AUC: bootstrap by default
  s.partial <- smooth(r.s100b.partial)
  expect_error(var(s.partial, method = "ml"), msg, fixed = TRUE)
  expect_error(ci.auc(s.partial, method = "ml"), msg, fixed = TRUE)
  expect_identical(attr(ci.auc(s.partial, boot.n = 2, progress = "none"), "method"), "bootstrap")
  # other smoothings
  s.density <- smooth(r.s100b, method = "density")
  expect_error(var(s.density, method = "ml"), msg, fixed = TRUE)
  expect_error(ci.auc(s.density, method = "ml"), msg, fixed = TRUE)
  expect_identical(attr(ci.auc(s.density, boot.n = 2, progress = "none"), "method"), "bootstrap")
})

test_that("binormal curves smoothed by pROC 1.19 keep the bootstrap", {
  # they hold the least-squares model, not the fit
  legacy <- function(s) {
    s$binormal <- NULL
    s$model <- lm(sp ~ se, data.frame(sp = c(1, 0.5, -0.2), se = c(-1, 0.3, 1)))
    s
  }
  s <- legacy(s.s100b)
  expect_identical(attr(ci.auc(s, boot.n = 2, progress = "none"), "method"), "bootstrap")
  expect_error(var(s, method = "ml"), "The ML method is only supported", fixed = TRUE)
  male <- aSAH$gender == "Male"
  s1 <- legacy(smooth(roc(aSAH$outcome[male], aSAH$s100b[male], quiet = TRUE)))
  s2 <- smooth(roc(aSAH$outcome[!male], aSAH$s100b[!male], quiet = TRUE))
  expect_identical(roc.test(s1, s2, boot.n = 2, progress = "none")$method, "Bootstrap test for two ROC curves")
  expect_error(roc.test(s1, s2, method = "ml"), "The ML method is only supported", fixed = TRUE)
})

test_that("unpaired roc.test of binormal fits defaults to the ML method", {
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
    "Different smoothing parameters in the ROC curves.", fixed = TRUE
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
  # s100b x wfns: 31 x 5 categories
  categories <- lapply(list(r.s100b, r.wfns), function(roc) pROC:::binormal_categories(roc)$category)
  I <- length(s.s100b$binormal$cutpoints) + 1
  J <- length(s.wfns$binormal$cutpoints) + 1
  k <- unclass(table(factor(categories[[1]]$controls, 1:I), factor(categories[[2]]$controls, 1:J)))
  l <- unclass(table(factor(categories[[1]]$cases, 1:I), factor(categories[[2]]$cases, 1:J)))
  fit <- pROC:::binormal_paired_fit(r.s100b, r.wfns, s.s100b$binormal, s.wfns$binormal)
  # the fit of each curve alone is in the parameter space, with a lower likelihood
  start <- c(s.s100b$binormal$a, s.s100b$binormal$b, s.wfns$binormal$a, s.wfns$binormal$b, 0.5, 0.5, s.s100b$binormal$cutpoints, s.wfns$binormal$cutpoints)
  expect_lt(pROC:::binormal_paired_loglik(start, k, l), fit$logLik)
  theta <- pROC:::binormal_paired_scoring(start, k, l)$theta
  expect_equal(theta[1:6], unname(c(fit$a[1], fit$b[1], fit$a[2], fit$b[2], fit$rho)), tolerance = 1e-6)
  # the score is the gradient of the log-likelihood, null at the maximum
  d <- pROC:::binormal_paired_derivatives(start, k, l)
  h <- 1e-6
  gradient <- vapply(seq_along(start), function(i) {
    e <- replace(numeric(length(start)), i, h)
    (pROC:::binormal_paired_loglik(start + e, k, l) - pROC:::binormal_paired_loglik(start - e, k, l)) / (2 * h)
  }, numeric(1))
  expect_equal(d$score, gradient, tolerance = 1e-6)
  expect_lt(max(abs(pROC:::binormal_paired_derivatives(theta, k, l)$score)), 1e-3)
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
  fit <- pROC:::binormal_paired_fit(attr(s1, "roc"), attr(s2, "roc"), s1$binormal, s2$binormal)
  expect_equal(fit$rho, c(controls = 0, cases = 0))
  expect_equal(fit$a, unname(c(s1$binormal$a, s2$binormal$a)))
  expect_equal(fit$b, unname(c(s1$binormal$b, s2$binormal$b)))
  expect_equal(fit$auc, c(as.numeric(auc(s1)), as.numeric(auc(s2))))
  expect_equal(fit$vcov, diag(c(var(s1), var(s2))))
  expect_equal(cov(s1, s2, method = "ml", paired = TRUE), 0)
})

test_that("paired roc.test and cov of binormal fits default to the ML method", {
  t <- roc.test(s.s100b, s.ndka)
  expect_identical(roc.test(s.s100b, s.ndka, method = "ml")[c("statistic", "p.value", "method")], t[c("statistic", "p.value", "method")])
  expect_identical(t$method, "Wald test for two correlated binormal ROC curves")
  fit <- pROC:::binormal_paired_fit(r.s100b, r.ndka, s.s100b$binormal, s.ndka$binormal)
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
  message <- "The ML method is only supported for paired ROC curves smoothed with method=\"binormal\". Use method=\"bootstrap\" instead."
  expect_error(cov(r.s100b, r.ndka, method = "ml"), "The ML method is only supported for the full AUC of curves smoothed", fixed = TRUE)
  expect_error(roc.test(smooth(r.s100b.partial1), smooth(r.ndka.partial1), method = "ml"), "The ML method is only supported for the full AUC", fixed = TRUE)
  skip_if_not_installed("mvtnorm")
  proper <- list(smooth(r.s100b, method = "proper"), smooth(r.ndka, method = "proper"))
  expect_error(roc.test(proper[[1]], proper[[2]], method = "ml"), message, fixed = TRUE)
  expect_error(cov(proper[[1]], proper[[2]], method = "ml"), message, fixed = TRUE)
  expect_error(roc.test(proper, method = "ml"), message, fixed = TRUE)
})

test_that("no method is selected for paired proper curves", {
  skip_if_not_installed("mvtnorm")
  proper <- list(smooth(r.s100b, method = "proper"), smooth(r.ndka, method = "proper"))
  message <- "No method is selected automatically for paired ROC curves smoothed with method=\"proper\": the bootstrap would take very long. Choose method=\"bootstrap\", test the curves as unpaired with paired=FALSE, or smooth them with method=\"binormal\"."
  expect_error(roc.test(proper[[1]], proper[[2]]), message, fixed = TRUE)
  expect_error(cov(proper[[1]], proper[[2]]), message, fixed = TRUE)
  expect_error(roc.test(proper), message, fixed = TRUE)
  expect_error(cov(proper), message, fixed = TRUE)
  # one proper curve, and partial AUCs
  expect_warning(expect_error(roc.test(proper[[1]], s.ndka), message, fixed = TRUE), "Different smoothing parameters", fixed = TRUE)
  expect_error(roc.test(auc(proper[[1]], partial.auc = c(1, 0.9)), auc(proper[[2]], partial.auc = c(1, 0.9))), message, fixed = TRUE)
  # the options of the message
  expect_identical(roc.test(proper[[1]], proper[[2]], method = "bootstrap", boot.n = 2, progress = "none")$method, "Bootstrap test for two correlated ROC curves")
  expect_identical(roc.test(proper[[1]], proper[[2]], paired = FALSE)$method, "Wald test for two binormal ROC curves")
  expect_identical(cov(proper[[1]], proper[[2]], paired = FALSE), 0)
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
  s.ndka <- smooth(r.ndka, method = "proper")
  expect_lt(coef(s.ndka)[["da"]] - qnorm(0.975) * sqrt(vcov(s.ndka)[1, 1]), 0)
  expect_identical(ci(s.ndka, of = "parameters")["da", "2.5%"], 0)
  # conf.level = 1: the whole range
  expect_identical(unname(ci(s, of = "parameters", conf.level = 1)[, c(1, 3)]), cbind(c(0, -1), c(Inf, 1)))
})

test_that("the parameters of a proper fit have no variance where the information is singular (P&M p. 821)", {
  skip_if_not_installed("mvtnorm")
  msg <- "The variance of the parameters of the proper binormal fit is undefined: the log-likelihood is flat in one direction."
  # da close to 0: the log-likelihood is flat in a direction that moves da
  s <- smooth(r.s100b, method = "proper")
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
  expect_warning(v <- vcov(s.point), msg, fixed = TRUE)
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
})

test_that("the columns of the CI of the parameters do not depend on the digits option", {
  old <- options(digits = 3)
  on.exit(options(old))
  ci <- ci(s.s100b, of = "parameters", conf.level = 0.999)
  expect_identical(colnames(ci), c("0.05%", "50%", "99.95%"))
  expect_identical(colnames(ci), colnames(ci.se(r.s100b, conf.level = 0.999, boot.n = 2, progress = "none")))
})

test_that("the proper ML variance of a single point leaves out the singular direction, with a warning", {
  skip_if_not_installed("mvtnorm")
  # two categories, three parameters: the information is singular
  expect_warning(
    s <- smooth(roc(controls = c(1, 1, 1, 2, 2), cases = c(1, 2, 2, 2, 2), quiet = TRUE), method = "proper"),
    "A proper curve through a single point is arbitrary: the symmetric one (c = 0) is returned.", fixed = TRUE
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
  skip_if_not_installed("mvtnorm")
  expect_warning(s <- smooth(roc(controls = c(1, 2, 3), cases = c(4, 5, 6), quiet = TRUE), method = "proper"), "Perfect performance")
  expect_warning(expect_identical(var(s), 0), "var() of a ROC curve with AUC == 1 is always 0 and can be misleading.", fixed = TRUE)
  expect_warning(ci <- ci.auc(s), "ci.auc() of a ROC curve with AUC == 1 is always 1-1 and can be misleading.", fixed = TRUE)
  expect_identical(as.numeric(ci), c(1, 1, 1))
})

test_that("unpaired roc.test of two perfect proper fits has Z = 0", {
  skip_if_not_installed("mvtnorm")
  expect_warning(s1 <- smooth(roc(controls = c(1, 2, 3), cases = c(4, 5, 6), quiet = TRUE), method = "proper"), "Perfect performance")
  expect_warning(s2 <- smooth(roc(controls = c(1, 2), cases = c(4, 5, 6, 7), quiet = TRUE), method = "proper"), "Perfect performance")
  expect_warning(t <- roc.test(s1, s2), "roc.test() of two ROC curves with AUC == 1 has always p.value = 1 and can be misleading.", fixed = TRUE)
  expect_identical(t$statistic, c(Z = 0))
  expect_identical(t$p.value, 1)
})

test_that("unpaired roc.test of proper fits defaults to the ML method", {
  skip_if_not_installed("mvtnorm")
  male <- aSAH$gender == "Male"
  s1 <- smooth(roc(aSAH$outcome[male], aSAH$wfns[male], quiet = TRUE), method = "proper")
  s2 <- smooth(roc(aSAH$outcome[!male], aSAH$wfns[!male], quiet = TRUE), method = "proper")
  t <- roc.test(s1, s2)
  expect_identical(t$method, "Wald test for two binormal ROC curves")
  expect_identical(t$statistic, c(Z = (as.numeric(auc(s1)) - as.numeric(auc(s2))) / sqrt(var(s1) + var(s2))))
})

test_that("the proper ML variance warns at the chance line", {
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

test_that("a single point on or below the chance line gives the chance line, without the single-point warnings", {
  skip_if_not_installed("mvtnorm")
  # the point (FPF 0.6, TPF 0.4) is below the diagonal: the chance line is the only fit
  r <- roc(controls = rep(0:1, c(20, 30)), cases = rep(0:1, c(30, 20)), direction = "<", quiet = TRUE)
  expect_no_warning(s <- smooth(r, method = "proper"))
  expect_identical(s$proper[c("da", "c")], list(da = 0, c = 0))
  # only the chance-line warning, not the single-point one
  expect_identical(capture_warnings(var(s)), "The ML variance of a proper curve with AUC == 0.5 is unstable and can be misleading.")
})
