library(pROC)
data(aSAH)

# The Gaussian kernel density of x at 'at', with the bandwidth of density()
kernel_density <- function(x, at) {
  bw <- bw.nrd0(x)
  vapply(at, function(value) mean(dnorm((value - x) / bw)) / bw, numeric(1))
}

test_that("confint has the asymptotic CI of the sensitivity at a specificity (Pepe 2003, Eq. 5.2)", {
  sp <- c(0.5, 0.8, 0.9)
  x <- confint(r.ndka, "se", specificities = sp, method = "asymptotic")
  expect_s3_class(x, c("confint.roc", "data.frame"), exact = TRUE)
  expect_identical(x$input, rep("specificity", 3))
  expect_identical(x$x, sp)
  expect_identical(x$parm, rep("sensitivity", 3))
  expect_identical(attr(x, "method"), "asymptotic")
  expect_identical(attr(x, "scale"), "auc")
  expect_null(attr(x, "boot.n"))
  expect_identical(capture.output(print(x))[1], "95% CI (asymptotic):")

  # ROC(t) (1 - ROC(t)) / n_D + LR^2 t (1 - t) / n_Dbar, with the likelihood
  # ratio of kernel densities at the quantile of the controls
  cases <- r.ndka$cases
  controls <- r.ndka$controls
  se <- coords(r.ndka, sp, input = "specificity", ret = "sensitivity")$sensitivity
  threshold <- quantile(controls, sp, names = FALSE)
  lr <- kernel_density(cases, threshold) / kernel_density(controls, threshold)
  sd <- sqrt(se * (1 - se) / length(cases) + lr^2 * sp * (1 - sp) / length(controls))
  expect_equal(x$lower, se - qnorm(0.975) * sd)
  expect_equal(x$upper, se + qnorm(0.975) * sd)
  expect_equal(round(sd, 4), c(0.0804, 0.1016, 0.0819))
  # the densities are those of density()
  d.cases <- density(cases, n = 2^14)
  d.controls <- density(controls, n = 2^14)
  expect_equal(lr, approx(d.cases$x, d.cases$y, threshold)$y / approx(d.controls$x, d.controls$y, threshold)$y, tolerance = 1e-3)

  # on the logit scale (p. 102)
  logit <- confint(r.ndka, "se", specificities = sp, method = "asymptotic", scale = "logit", level = 0.9)
  half <- qnorm(0.95) * sd / (se * (1 - se))
  expect_equal(logit$lower, plogis(qlogis(se) - half))
  expect_equal(logit$upper, plogis(qlogis(se) + half))
  expect_identical(attr(logit, "scale"), "logit")
  expect_identical(capture.output(print(logit))[1], "90% CI (asymptotic, logit scale):")
})

test_that("the asymptotic CI of the specificity at a sensitivity exchanges the classes (Pepe 2003, Eq. 5.3)", {
  se <- c(0.5, 0.8, 0.9)
  x <- confint(r.ndka, "sp", sensitivities = se, method = "asymptotic")
  expect_identical(x$input, rep("sensitivity", 3))
  expect_identical(x$parm, rep("specificity", 3))
  cases <- r.ndka$cases
  controls <- r.ndka$controls
  sp <- coords(r.ndka, se, input = "sensitivity", ret = "specificity")$specificity
  threshold <- quantile(cases, 1 - se, names = FALSE)
  lr <- kernel_density(cases, threshold) / kernel_density(controls, threshold)
  sd <- sqrt(sp * (1 - sp) / length(controls) + se * (1 - se) / length(cases) / lr^2)
  expect_equal(x$lower, pmax(sp - qnorm(0.975) * sd, 0))
  expect_equal(x$upper, pmin(sp + qnorm(0.975) * sd, 1))
  # the sensitivity of the curve of the controls against the cases
  exchanged <- roc(controls = cases, cases = controls, direction = ">")
  y <- confint(exchanged, "se", specificities = se, method = "asymptotic")
  expect_equal(x$lower, y$lower)
  expect_equal(x$upper, y$upper)
})

test_that("the asymptotic CI depends on the scale of the predictor, not on its unit or direction", {
  skip_on_cran()
  sp <- c(0.5, 0.8, 0.9)
  x <- confint(r.ndka, "se", specificities = sp, method = "asymptotic", scale = "logit")
  bounds <- function(x) cbind(x$lower, x$upper)
  linear <- roc(aSAH$outcome, 3 + 2 * aSAH$ndka, quiet = TRUE)
  expect_equal(bounds(confint(linear, "se", specificities = sp, method = "asymptotic", scale = "logit")), bounds(x))
  reversed <- roc(aSAH$outcome, -aSAH$ndka, quiet = TRUE)
  expect_identical(reversed$direction, ">")
  expect_equal(bounds(confint(reversed, "se", specificities = sp, method = "asymptotic", scale = "logit")), bounds(x))
  expect_equal(
    bounds(confint(reversed, "sp", sensitivities = sp, method = "asymptotic")),
    bounds(confint(r.ndka, "sp", sensitivities = sp, method = "asymptotic"))
  )
  # the same curve, another interval
  logged <- roc(aSAH$outcome, log(aSAH$ndka), quiet = TRUE)
  expect_identical(logged$sensitivities, r.ndka$sensitivities)
  expect_false(isTRUE(all.equal(bounds(confint(logged, "se", specificities = sp, method = "asymptotic", scale = "logit")), bounds(x))))
})

test_that("asymptotic CIs with percent, sides, levels and of an auc", {
  skip_on_cran()
  sp <- c(0.5, 0.8, 0.9)
  x <- confint(r.s100b, "se", specificities = sp, method = "asymptotic")
  percent <- confint(r.s100b.percent, "se", specificities = sp * 100, method = "asymptotic")
  expect_identical(percent$x, sp * 100)
  expect_equal(percent$lower, x$lower * 100)
  expect_equal(percent$upper, x$upper * 100)
  # one-sided bounds are those of the two-sided interval of the level
  lower <- confint(r.s100b, "se", specificities = sp, method = "asymptotic", sides = "lower", level = 0.975)
  expect_equal(lower$lower, x$lower)
  expect_identical(lower$upper, rep(1, 3))
  upper <- confint(r.s100b.percent, "sp", sensitivities = 50, method = "asymptotic", sides = "upper", level = 0.975)
  expect_equal(upper$upper, confint(r.s100b.percent, "sp", sensitivities = 50, method = "asymptotic")$upper)
  expect_identical(upper$lower, 0)
  expect_identical(capture.output(print(upper))[1], "97.5% one-sided CI (asymptotic):")
  # the default points, across the range of a partial AUC
  partial <- confint(auc(r.s100b, partial.auc = c(1, 0.8)), "se", method = "asymptotic")
  expect_equal(partial$x, seq(0.8, 1, 0.02))
  expect_equal(partial$lower[c(1, 6)], x$lower[2:3])
  expect_equal(confint(r.s100b, "sp", method = "asymptotic")$x, seq(0, 1, 0.1))
  # 'method' is matched partially
  expect_identical(attr(confint(r.s100b, "se", specificities = 0.9, method = "asym"), "method"), "asymptotic")
  # level 0 and 1
  expect_identical(unlist(confint(r.s100b, "se", specificities = 0.9, method = "asymptotic", level = 1)[c("lower", "upper")], use.names = FALSE), c(0, 1))
  null <- confint(r.s100b, "se", specificities = 0.9, method = "asymptotic", level = 0, scale = "logit")
  expect_identical(null$lower, null$upper)
})

test_that("asymptotic CIs at the ends of the curve and of degenerate curves", {
  skip_on_cran()
  # a fixed rate of 0 or 1 has no threshold variance: the binomial variance remains
  x <- confint(r.s100b, "se", specificities = c(0, 1), method = "asymptotic")
  se <- coords(r.s100b, 1, input = "specificity", ret = "sensitivity")$sensitivity
  half <- qnorm(0.975) * sqrt(se * (1 - se) / length(r.s100b$cases))
  expect_equal(c(x$lower, x$upper), c(1, se - half, 1, se + half))
  # a sensitivity of 1 with a variance has no logit: only its bound at 1
  overlap <- roc(controls = 1:10, cases = 8:17, quiet = TRUE)
  expect_identical(coords(overlap, 0.5, input = "specificity", ret = "sensitivity")$sensitivity, 1)
  x <- confint(overlap, "se", specificities = 0.5, method = "asymptotic", scale = "logit")
  expect_identical(c(x$lower, x$upper), c(NaN, 1))
  x <- confint(overlap, "se", specificities = 0.5, method = "asymptotic")
  expect_lt(x$lower, 1)
  expect_identical(x$upper, 1)
  # NA points
  x <- confint(r.s100b, "se", specificities = c(0.9, NA), method = "asymptotic")
  expect_identical(is.na(x$lower), c(FALSE, TRUE))
  expect_identical(is.na(x$upper), c(FALSE, TRUE))
  # a single case has no density
  single <- roc(controls = 1:10, cases = 5, quiet = TRUE)
  x <- confint(single, "se", specificities = c(0, 0.5, 1), method = "asymptotic")
  expect_identical(x$lower, c(1, NA, 0))
  expect_identical(x$upper, c(1, NA, 0))
  x <- confint(single, "sp", sensitivities = 0.5, method = "asymptotic")
  expect_identical(c(x$lower, x$upper), c(NA_real_, NA_real_))
  # a perfect curve has intervals: no warning that they are null
  perfect <- roc(controls = 1:10, cases = 11:20, quiet = TRUE)
  expect_no_warning(x <- confint(perfect, "se", specificities = 0.5, method = "asymptotic"))
  expect_identical(x$upper, 1)
  expect_gt(x$lower, 0.99)
  expect_lt(x$lower, 1)
})

test_that("asymptotic CIs are refused where they are not available", {
  skip_on_cran()
  only <- "method = \"asymptotic\" is only available for the confidence intervals of \"se\" and \"sp\" of curves that are not smoothed."
  expect_error(confint(r.s100b, method = "asymptotic"), only, fixed = TRUE)
  expect_error(confint(r.s100b, "thresholds", method = "asymptotic"), only, fixed = TRUE)
  expect_error(confint(r.s100b, "coords", x = 0.9, input = "specificity", method = "asymptotic"), only, fixed = TRUE)
  expect_error(confint(smooth(r.s100b), "se", method = "asymptotic"), only, fixed = TRUE)
  expect_error(
    confint(r.wfns, "se", method = "asymptotic"),
    "method = \"asymptotic\" is not supported for ROC curves of an ordered predictor.",
    fixed = TRUE
  )
  weighted <- roc(aSAH$outcome, aSAH$s100b, weights = rep(1:2, length.out = nrow(aSAH)), quiet = TRUE)
  expect_error(
    confint(weighted, "sp", method = "asymptotic"),
    "method = \"asymptotic\" is not supported for ROC curves with observation weights.",
    fixed = TRUE
  )
  # the points
  expect_error(
    confint(r.s100b, "se", specificities = 1.1, method = "asymptotic"),
    "'specificities' must be numbers within the interval [0,1].",
    fixed = TRUE
  )
  expect_error(
    confint(r.s100b.percent, "sp", sensitivities = "all", method = "asymptotic"),
    "'sensitivities' must be numbers within the interval [0,100].",
    fixed = TRUE
  )
  expect_error(confint(r.s100b, "se", method = "asymptotic", scale = "probit"), "'arg' should be one of")
  # the other methods of se and sp
  expect_error(
    confint(r.s100b, "sp", method = "wilson"),
    "method = \"wilson\" is only available for the confidence intervals of \"thresholds\" and \"coords\" of curves that are not smoothed.",
    fixed = TRUE
  )
  # the bootstrap and the ML method of a smoothed curve have no scale
  set.seed(42)
  expect_warning(
    confint(r.s100b, "se", specificities = 0.9, scale = "logit", boot.n = 10, progress = "none"),
    "'scale' is ignored with the bootstrap method.",
    fixed = TRUE
  )
  expect_warning(
    confint(smooth(r.s100b), "sp", sensitivities = 0.9, scale = "logit"),
    "'scale' is ignored with the ML method for the confidence intervals of 'sp'.",
    fixed = TRUE
  )
})
