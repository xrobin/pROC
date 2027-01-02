library(pROC)
data(aSAH)

context("smooth")

# Define some density functions

unif.density <- function(x, n, from, to, bw, kernel, ...) {
  smooth.x <- seq(from = from, to = to, length.out = n)
  smooth.y <- dunif(smooth.x, min = min(x), max = max(x))
  return(smooth.y)
}

norm.density <- function(x, n, from, to, bw, kernel, ...) {
  smooth.x <- seq(from = from, to = to, length.out = n)
  smooth.y <- dnorm(smooth.x, mean = mean(x), sd = sd(x))
  return(smooth.y)
}

lnorm.density <- function(x, n, from, to, bw, kernel, ...) {
  smooth.x <- seq(from = from, to = to, length.out = n)
  smooth.y <- dlnorm(smooth.x, meanlog = mean(x), sdlog = sd(x))
  return(smooth.y)
}

test_that("We fall back to the standard smooth", {
  tukey <- smooth(c(4, 1, 3, 6, 6, 4, 1, 6, 2, 4, 2))
  expect_is(tukey, "tukeysmooth")
  expect_equal(as.numeric(tukey), c(3, 3, 3, 3, 4, 4, 4, 4, 2, 2, 2))
})

test_that("smooth with a density function works", {
  smoothed <- smooth(r.ndka, method = "density", density = unif.density, n = 10)
  expect_is(smoothed, "smooth.roc")
  expect_equal(smoothed$sensitivities, c(1, 1, 1, 0.875, 0.75, 0.625, 0.5, 0.375, 0.25, 0.125, 0, 0))
  expect_equal(smoothed$specificities, c(0, 0, 0, 1, 1, 1, 1, 1, 1, 1, 1, 1))
  expect_equal(as.numeric(smoothed$auc), 0.9375)
})

test_that("smooth with two density functions works", {
  smoothed <- smooth(r.ndka, method = "density", density.controls = norm.density, density.cases = lnorm.density, n = 10)
  expect_is(smoothed, "smooth.roc")
  expect_equal(smoothed$sensitivities, c(
    1, 1, 1, 0.635948942024884, 0.460070154191559, 0.344004532431686,
    0.25735248652959, 0.188201024566009, 0.130658598389315, 0.0813814489619488,
    0.0382893349015216, 0
  ))
  expect_equal(smoothed$specificities, c(0, 0, 0.832138478872629, 0.99999996787709, 1, 1, 1, 1, 1, 1, 1, 1))
  expect_equal(as.numeric(smoothed$auc), 0.9694449)
})


test_that("smooth with fitdistr works", {
  testthat::skip_if_not_installed("MASS")
  smoothed <- smooth(r.ndka, method = "fitdistr", n = 10)
  expect_is(smoothed, "smooth.roc")
  expect_equal(smoothed$sensitivities, c(
    1, 0.818181818181818, 0.683063106156167, 0.636363636363636,
    0.629229378820631, 0.591536044948605, 0.555151655671379, 0.51056251520327,
    0.454545454545455, 0.272727272727273, 0.0909090909090908, 0
  ))
  expect_equal(smoothed$specificities, c(
    0, 0.000240703151138483, 0.090909090909091, 0.24225342148073,
    0.272727272727273, 0.454545454545455, 0.636363636363636, 0.818181818181818,
    0.946312019857331, 0.999975065500302, 0.999999999999993, 1
  ))
  expect_equal(as.numeric(smoothed$auc), 0.580858400167636)
})

test_that("smooth with fitdistr different densities works", {
  testthat::skip_if_not_installed("MASS")
  smoothed <- smooth(r.ndka, method = "fitdistr", density.controls = "normal", density.cases = "lognormal", n = 10)
  expect_is(smoothed, "smooth.roc")
  expect_equal(smoothed$sensitivities, c(
    1, 1, 0.832447986812911, 0.818181818181818, 0.636363636363636,
    0.580641313705266, 0.454545454545455, 0.405633021041487, 0.272727272727273,
    0.267512440925326, 0.0909090909090908, 0
  ))
  expect_equal(smoothed$specificities, c(
    0, 0.090909090909091, 0.272727272727273, 0.281542026457948,
    0.407900467583373, 0.454545454545455, 0.579603793209369, 0.636363636363636,
    0.81102519760261, 0.818181818181818, 0.994940831852285, 1
  ))
  expect_equal(as.numeric(smoothed$auc), 0.567273983384952)
})

test_that("smooth with fitdistr with a density function works", {
  testthat::skip_if_not_installed("MASS")
  smoothed <- smooth(r.ndka,
    method = "fitdistr", n = 10,
    density.controls = dnorm, start.controls = list(mean = 10, sd = 10),
    density.cases = dlnorm, start = list(meanlog = 2.7, sdlog = .822)
  )
  expect_is(smoothed, "smooth.roc")
  expect_equal(smoothed$sensitivities, c(
    1, 1, 0.174065542189585, 0.0241224212514905, 0.00565553823693818,
    0.00176442417351747, 0.000654789746505889, 0.000269910020195159,
    0.000116630962648119, 4.8942161699917e-05, 1.65438472509127e-05,
    0
  ))
  expect_equal(smoothed$specificities, c(
    0, 0, 0.961730914432089, 0.999999997253745, 1, 1, 1, 1, 1,
    1, 1, 1
  ))
  expect_equal(as.numeric(smoothed$auc), 0.568359799581078)
})

test_that("logcondens smoothing respects direction", {
  testthat::skip_if_not_installed("logcondens")
  controls <- c(-1.2, -0.8, -0.5, -0.3, 0, 0.1, 0.4, 0.6, 0.9, 1.3)
  cases <- c(0.2, 0.5, 0.7, 1.0, 1.1, 1.4, 1.8, 2.1, 2.5)
  r.lt <- roc(controls = controls, cases = cases, direction = "<", quiet = TRUE)
  # Same values with direction ">": the point reflection of the "<" curve
  r.gt <- roc(controls = controls, cases = cases, direction = ">", quiet = TRUE)
  # Negated values with direction ">": the same curve as r.lt
  r.neg <- roc(controls = -controls, cases = -cases, direction = ">", quiet = TRUE)
  for (method in c("logcondens", "logcondens.smooth")) {
    s.lt <- smooth(r.lt, method = method, n = 10)
    s.gt <- smooth(r.gt, method = method, n = 10)
    expect_identical(s.gt$specificities, s.lt$specificities)
    expect_identical(s.gt$sensitivities, 1 - rev(s.lt$sensitivities))
    expect_equal(as.numeric(s.gt$auc), 1 - as.numeric(s.lt$auc))
    expect_gt(as.numeric(smooth(r.neg, method = method, n = 10)$auc), 0.5)
  }
})

test_that("smooth with reuse.ci recomputes the CI on the smoothed curve", {
  skip_on_cran()
  set.seed(42)
  r <- r.s100b
  r$ci <- ci.auc(r, method = "bootstrap", boot.n = 10, conf.level = 0.9, progress = "none")
  s <- smooth(r, reuse.ci = TRUE)
  expect_is(s, "smooth.roc")
  expect_is(s$ci, "ci.auc")
  expect_equal(attr(s$ci, "conf.level"), 0.9)
  expect_equal(attr(s$ci, "boot.n"), 10)
  expect_true(s$ci[1] <= s$ci[3])

  r$ci <- ci.se(r, specificities = c(0.5, 0.9), boot.n = 10, progress = "none")
  s <- smooth(r, reuse.ci = TRUE)
  expect_is(s$ci, "ci.se")
  expect_equal(attr(s$ci, "specificities"), c(0.5, 0.9))
})

test_that("fitdistr smoothing works with the t distribution", {
  skip_if_not_installed("MASS")
  r <- roc(rep(0:1, each = 30), c(qt(ppoints(30), 5), qt(ppoints(30), 5) * 2 + 2), quiet = TRUE)
  # lower bounds keep optim() in the parameter space (s > 0, df >= 1): no NaNs produced
  s <- smooth(r, method = "fitdistr", density = "t", lower = c(-Inf, 0.001, 1))
  expect_s3_class(s, "smooth.roc")
  # The density is the location-scale t that MASS::fitdistr fits
  fit <- MASS::fitdistr(r$controls, "t", lower = c(-Inf, 0.001, 1))
  expect_equal(
    sum(log(pROC:::dt_location_scale(r$controls, fit$estimate[["m"]], fit$estimate[["s"]], fit$estimate[["df"]]))),
    fit$loglik
  )
  # The exact AUC of the two fitted distributions: P(case > control)
  e0 <- s$fit.controls$estimate
  e1 <- s$fit.cases$estimate
  exact <- integrate(function(x) {
    pROC:::dt_location_scale(x, e1[["m"]], e1[["s"]], e1[["df"]]) * pROC:::pt_location_scale(x, e0[["m"]], e0[["s"]], e0[["df"]])
  }, -Inf, Inf)$value
  expect_equal(as.numeric(s$auc), exact, tolerance = 1e-4)
})

test_that("fitdistr smoothing gives the ROC curve of the fitted distributions", {
  testthat::skip_if_not_installed("MASS")
  r <- roc(controls = c(-0.5, -0.2, 0, 0.1, 0.3, 0.6), cases = c(-2, 0.5, 1, 1.5, 3, 4.5), direction = "<", quiet = TRUE)
  s <- smooth(r, method = "fitdistr", n = 1000)
  m0 <- s$fit.controls$estimate
  m1 <- s$fit.cases$estimate
  # Binormal AUC of the fitted normal distributions
  expect_equal(as.numeric(s$auc), unname(pnorm((m1["mean"] - m0["mean"]) / sqrt(m0["sd"]^2 + m1["sd"]^2))), tolerance = 1e-5)
  expect_equal(
    coords(s, 0.5, input = "specificity", ret = "sensitivity")[1, 1],
    unname(1 - pnorm(m0["mean"], m1["mean"], m1["sd"])),
    tolerance = 1e-5
  )
  # Same with direction ">" on the negated predictor
  r2 <- roc(controls = -r$controls, cases = -r$cases, direction = ">", quiet = TRUE)
  expect_equal(as.numeric(smooth(r2, method = "fitdistr", n = 1000)$auc), as.numeric(s$auc), tolerance = 1e-6)
})

test_that("fitdistr smoothing with discrete distributions gives the ROC curve of the fitted distributions", {
  testthat::skip_if_not_installed("MASS")
  response <- rep(0:1, each = 8)
  counts <- c(1, 2, 2, 3, 3, 4, 5, 7, 3, 4, 5, 6, 6, 8, 9, 12)
  r <- roc(response, counts, quiet = TRUE)
  k <- 0:2000
  densfuns <- list(poisson = dpois, geometric = dgeom, "negative binomial" = dnbinom)
  for (density in names(densfuns)) {
    expect_silent(s <- smooth(r, method = "fitdistr", density = density))
    d.controls <- do.call(densfuns[[density]], c(list(k), as.list(s$fit.controls$estimate)))
    d.cases <- do.call(densfuns[[density]], c(list(k), as.list(s$fit.cases$estimate)))
    # P(case > control) + P(case = control) / 2 (Bamber, 1975, eq. 3)
    expected <- sum(d.cases * (cumsum(d.controls) - d.controls / 2))
    expect_equal(as.numeric(s$auc), expected, tolerance = 1e-6)
  }
  # The quantiles are integers: the curve goes through the vertices
  s <- smooth(r, method = "fitdistr", density = "poisson")
  lambda.controls <- s$fit.controls$estimate[["lambda"]]
  lambda.cases <- s$fit.cases$estimate[["lambda"]]
  t <- 2:6
  expect_equal(
    coords(s, ppois(t, lambda.controls), input = "specificity", ret = "sensitivity")$sensitivity,
    1 - ppois(t, lambda.cases)
  )
})

test_that("fitdistr smoothing with discrete distributions requires counts", {
  testthat::skip_if_not_installed("MASS")
  response <- rep(0:1, each = 8)
  counts <- c(1, 2, 2, 3, 3, 4, 5, 7, 3, 4, 5, 6, 6, 8, 9, 12)
  for (density in c("poisson", "geometric", "negative binomial")) {
    msg <- sprintf("Density \"%s\" requires non-negative integer (count) values.", density)
    expect_error(smooth(r.ndka, method = "fitdistr", density = density), msg, fixed = TRUE)
    expect_error(smooth(roc(response, counts - 2, quiet = TRUE), method = "fitdistr", density = density), msg, fixed = TRUE)
  }
  # Only the class with a discrete density must be counts
  r <- roc(response, counts, quiet = TRUE)
  s <- smooth(r, method = "fitdistr", density.controls = "poisson", density.cases = "normal")
  expect_s3_class(s, "smooth.roc")
  expect_equal(as.numeric(s$auc), 0.8394853, tolerance = 1e-6)
  r2 <- roc(response, c(counts[1:8], counts[9:16] + 0.5), quiet = TRUE)
  expect_s3_class(smooth(r2, method = "fitdistr", density.controls = "poisson", density.cases = "normal"), "smooth.roc")
})

test_that("fitdistr smoothing matches the density names in any case, as MASS::fitdistr", {
  testthat::skip_if_not_installed("MASS")
  response <- rep(0:1, each = 8)
  counts <- c(1, 2, 2, 3, 3, 4, 5, 7, 3, 4, 5, 6, 6, 8, 9, 12)
  r <- roc(response, counts, quiet = TRUE)
  for (density in c("Poisson", "Normal", "Log-normal")) {
    expect_identical(
      smooth(r, method = "fitdistr", density = density)[c("sensitivities", "specificities")],
      smooth(r, method = "fitdistr", density = tolower(density))[c("sensitivities", "specificities")]
    )
  }
  expect_identical(
    as.numeric(smooth(r, method = "fitdistr", density.controls = "POISSON", density.cases = "Normal")$auc),
    as.numeric(smooth(r, method = "fitdistr", density.controls = "poisson", density.cases = "normal")$auc)
  )
  # pROC's own partial matching is kept
  expect_identical(
    smooth(r, method = "fitdistr", density = "Pois")$sensitivities,
    smooth(r, method = "fitdistr", density = "poisson")$sensitivities
  )
})

test_that("fitdistr smoothing of ndka with a lognormal density is unchanged", {
  testthat::skip_if_not_installed("MASS")
  s <- smooth(r.ndka, method = "fitdistr", density = "lognormal")
  expect_equal(as.numeric(s$auc), 0.606443698904361, tolerance = 1e-12)
  expect_equal(s$sensitivities[c(100, 256, 400)], c(0.820662768031189, 0.578947368421053, 0.317298380377812), tolerance = 1e-12)
})

test_that("binormal smoothing of degenerate data is not smoothable", {
  skip_on_cran()
  msg <- "ROC curve not smoothable (degenerate data)."
  # lm() returns a slope of exactly 0 here: this failed with "missing value
  # where TRUE/FALSE needed"
  expect_error(smooth(roc(controls = c(1, 1, 1, 3, 3, 3), cases = c(1, 2, 3, 3, 3, 3), quiet = TRUE)), msg, fixed = TRUE)
  # The points with 0 < se < 1 and 0 < sp < 1 all have sensitivity 0.75
  expect_error(smooth(roc(controls = c(1, 2, 3, 4), cases = c(0, 10, 11, 12), quiet = TRUE)), msg, fixed = TRUE)
  # A single point inside the unit square, the others on the left border
  # only, or on the top border only
  expect_error(smooth(roc(controls = rep(1:4, c(10, 5, 0, 0)), cases = rep(1:4, c(3, 6, 4, 7)), direction = "<", quiet = TRUE)), msg, fixed = TRUE)
  expect_error(smooth(roc(controls = rep(1:4, c(3, 6, 4, 7)), cases = rep(1:4, c(0, 0, 5, 10)), direction = "<", quiet = TRUE)), msg, fixed = TRUE)
  # A single point (two categories)
  expect_error(
    smooth(roc(controls = rep(1:2, c(10, 5)), cases = rep(1:2, c(4, 12)), direction = "<", quiet = TRUE)),
    "ROC curve not smoothable (not enough points).",
    fixed = TRUE
  )
  # Curves with more than one specificity and sensitivity are smoothed
  expect_equal(as.numeric(smooth(r.s100b)$auc), 0.73326529350349867, tolerance = 1e-10)
  expect_equal(as.numeric(smooth(r.wfns)$auc), 0.84524540402164394, tolerance = 1e-10)
})

test_that("degenerate data are those with all their points on one horizontal or vertical binormal curve", {
  skip_on_cran()
  degenerate <- function(k, l) pROC:::binormal_degenerate(k, l)
  # horizontal at TPF 0.85: (1/3, 0.85), with (0, 0.55) and (0, 0.35) on the
  # left border below it; and with (1, 0.9) on the right border above it
  expect_true(degenerate(c(10, 5, 0, 0), c(3, 6, 4, 7)))
  expect_true(degenerate(c(0, 10, 5, 0, 0), c(2, 1, 6, 4, 7)))
  # vertical at FPF 0.85 (the same counts, controls and cases exchanged)
  expect_true(degenerate(c(3, 6, 4, 7), c(10, 5, 0, 0)))
  # horizontal between the TPF of the points of the left and right borders
  expect_true(degenerate(c(0, 5, 0), c(2, 3, 4)))
  # perfect and perverse performance
  expect_true(degenerate(c(5, 3, 0), c(0, 2, 6)))
  expect_true(degenerate(c(0, 2, 6), c(5, 3, 0)))
  # a point of the top border off the horizontal curve of the others
  expect_false(degenerate(c(6, 56, 7, 0), c(0, 8, 4, 33)))
  # points inside the unit square with one sensitivity, 0.7, and (0.8, 1)
  expect_false(degenerate(c(2, 3, 3, 2), c(0, 3, 0, 7)))
  expect_false(degenerate(c(30, 10, 15), c(9, 7, 35)))
})

test_that("binormal smoothing fits points inside the unit square without a least-squares line", {
  # A single one, (0.101, 0.822), with (0.913, 1) on the top border and
  # (0, 0.733) on the left one
  r <- roc(controls = rep(1:5, c(6, 56, 7, 0, 0)), cases = rep(1:5, c(0, 8, 4, 6, 27)), direction = "<", quiet = TRUE)
  s <- smooth(r)
  expect_equal(s$binormal[c("a", "b", "logLik")], list(a = 1.655191939532812, b = 0.447319233484128, logLik = -78.028745585759324), tolerance = 1e-8)
  # Two with one sensitivity, (0.2, 0.7) and (0.5, 0.7), with (0.8, 1) on
  # the top border
  r <- roc(controls = rep(1:4, c(2, 3, 3, 2)), cases = rep(1:4, c(0, 3, 0, 7)), direction = "<", quiet = TRUE)
  s2 <- smooth(r)
  expect_equal(s2$binormal[c("a", "b", "logLik")], list(a = 1.0291433863335866, b = 0.7989038333679384, logLik = -22.4909001908779018), tolerance = 1e-8)
  # no other start reaches a higher likelihood
  for (fit in list(s$binormal, s2$binormal)) {
    for (start in list(c(a = 0, b = 1), c(a = 2, b = 0.5), c(a = 1, b = 2))) {
      expect_lte(pROC:::binormal_fit(fit$categories$controls, fit$categories$cases, start)$logLik, fit$logLik + 1e-8)
    }
  }
})

test_that("binormal smoothing fits a point inside the unit square with one on each of two borders", {
  skip_on_cran()
  # (0.25, 0.25), with (0.25, 1) on the top border and (0, 0.25) on the
  # left one: no horizontal or vertical curve has the three
  expected <- list(a = 3.7877845083681687, b = 3.2635196216529314, logLik = -7.7784352331494739)
  s <- smooth(roc(controls = c(1, 2, 3, 10), cases = c(5, 6, 7, 11), quiet = TRUE))
  expect_equal(s$binormal[c("a", "b", "logLik")], expected, tolerance = 1e-6)
  expect_equal(as.numeric(s$auc), 0.86643929212892257, tolerance = 1e-6)
  s <- smooth(roc(controls = c(1, 2, 3, 10), cases = c(5, 6, 7, 11), quiet = TRUE, percent = TRUE))
  expect_equal(s$binormal[c("a", "b", "logLik")], expected, tolerance = 1e-6)
  expect_equal(as.numeric(s$auc), 86.643929212892257, tolerance = 1e-6)
  # the data of issue #152
  m <- glm(am ~ wt + hp, data = mtcars, family = "binomial")
  s <- smooth(roc(mtcars$am, predict(m, type = "response"), quiet = TRUE))
  expect_equal(s$binormal$categories, data.frame(controls = c(18L, 0L, 1L, 0L), cases = c(0L, 4L, 0L, 9L)))
  expect_equal(s$binormal[c("a", "b", "logLik")], list(a = 7.5956323366084924, b = 3.3688874286319179, logLik = -16.1377015537686432), tolerance = 1e-6)
  expect_equal(as.numeric(s$auc), 0.98466888964718668, tolerance = 1e-6)
})

test_that("binormal smoothing fits sensitivities closer than the rank tolerance of lm()", {
  # The categories of 3 controls and 3e7 cases, too large to build here:
  # the sensitivities of the points differ by 1 / 3e7
  k <- c(0, 1, 0, 1, 0, 1, 0)
  l <- c(4.8e6, 0, 1, 0, 1, 0, 3e7 - 4.8e6 - 2)
  df <- data.frame(sp = qnorm(cumsum(k)[-7] / 3), se = qnorm(1 - cumsum(l)[-7] / 3e7))
  start <- pROC:::binormal_ls(df[is.finite(df$sp) & is.finite(df$se), ])
  expect_true(all(is.finite(start)) && start[["b"]] > 0)
  expect_true(pROC:::binormal_fit(k, l, start)$converged)
})

test_that("binormal smoothing is the maximum-likelihood fit of the binormal model", {
  # Dorfman & Alf (1969): a and b of qnorm(TPF) = a + b * qnorm(FPF), on the
  # categories of the curve
  s <- smooth(r.s100b)
  expect_equal(s$binormal[c("a", "b", "logLik")], list(a = 0.73906609299356718, b = 0.63920584509939726, logLik = -338.209434577705), tolerance = 1e-10)
  expect_identical(nrow(s$binormal$categories), length(s$binormal$cutpoints) + 1L)
  # no other start reaches a higher likelihood
  k <- s$binormal$categories$controls
  l <- s$binormal$categories$cases
  for (start in list(c(a = 0, b = 1), c(a = 2, b = 0.5), c(a = 1, b = 2))) {
    expect_lte(pROC:::binormal_fit(k, l, start)$logLik, s$binormal$logLik + 1e-8)
  }
  expect_equal(as.numeric(auc(s)), pnorm(s$binormal$a / sqrt(1 + s$binormal$b^2)))
  # the curve is qnorm(TPF) = a + b * qnorm(FPF)
  inside <- s$sensitivities > 0 & s$sensitivities < 1 & s$specificities > 0 & s$specificities < 1
  expect_equal(qnorm(s$sensitivities[inside]), s$binormal$a + s$binormal$b * qnorm(1 - s$specificities[inside]))
  # the same fit in percent and with the reversed direction
  expect_equal(smooth(r.s100b.percent)$binormal, s$binormal)
  expect_equal(smooth(roc(aSAH$outcome, -aSAH$s100b, quiet = TRUE, direction = ">"))$binormal, s$binormal)
  expect_output(print(s), "Smoothing: binormal \\(a: 0.7391; b: 0.6392\\)")
})

test_that("the binormal fit of three categories is the closed form of Grey and Morgan (1972)", {
  # Grey & Morgan, p. 135: with three categories the model is saturated, and
  # the maximum is where Phi(z_j) and Phi(b z_j - a) are the cumulative
  # proportions of the controls and of the cases. Their examples.
  for (counts in list(
    list(k = c(30, 10, 15), l = c(9, 7, 35)),
    list(k = c(25, 17, 5), l = c(2, 18, 30)),
    list(k = c(18, 7, 3), l = c(2, 10, 16))
  )) {
    z <- qnorm(cumsum(counts$k)[1:2] / sum(counts$k))
    w <- qnorm(cumsum(counts$l)[1:2] / sum(counts$l))
    b <- diff(w) / diff(z)
    r <- roc(controls = rep(1:3, counts$k), cases = rep(1:3, counts$l), direction = "<", quiet = TRUE)
    s <- smooth(r)
    expect_equal(s$binormal[c("a", "b", "cutpoints")], list(a = b * z[1] - w[1], b = b, cutpoints = z), tolerance = 1e-8)
  }
})

test_that("the binormal fit reaches the maximum with large b and sparse categories", {
  skip_on_cran()
  # Datasets where the fit stopped short of the maximum likelihood, given
  # by their category counts; the maxima are those of ordinal::clm
  fits <- list(
    # an empty category of probability 0 made the expected information NaN
    list(k = c(10, 0, 1, 0, 12), l = c(0, 1, 0, 99, 0), a = -6.680023, b = 63.566489, logLik = -28.922276),
    # unhalved Newton steps lowered the log-likelihood with |logLik| ~ 1000
    list(k = c(11, 0, 1, 0, 1, 0, 1, 0, 5), l = c(0, 152, 0, 428, 0, 419, 0, 1, 0), a = 7.137103, b = 17.89492, logLik = -1061.204691),
    list(k = c(17, 0, 1, 0, 1), l = c(0, 570, 0, 430, 0), a = 31.887283, b = 22.331741, logLik = -700.22617)
  )
  for (fit in fits) {
    # distinct values inside each category: the same categories (truth
    # runs), and a curve with points inside the runs, as continuous data
    values <- function(counts) unlist(lapply(seq_along(counts), function(j) j + seq_len(counts[j]) / (counts[j] + 1)))
    r <- roc(controls = values(fit$k), cases = values(fit$l), direction = "<", quiet = TRUE)
    expect_no_warning(s <- smooth(r))
    expect_equal(s$binormal[c("a", "b", "logLik")], fit[c("a", "b", "logLik")], tolerance = 1e-6)
  }
})

test_that("the tridiagonal solve of the binormal fit solves the system for each column", {
  t.diag <- c(4, 5, 6, 7)
  t.off <- c(1, 2, 3)
  m <- diag(t.diag)
  m[cbind(1:3, 2:4)] <- m[cbind(2:4, 1:3)] <- t.off
  y <- cbind(c(1, 2, 3, 4), c(0, 1, 0, -1), y = c(5, 6, 7, 8))
  x <- pROC:::binormal_tridiagonal_solve(t.diag, t.off, y)
  expect_equal(x, solve(m, y))
  expect_identical(dimnames(x), dimnames(y))
  # the system given is not modified
  expect_identical(y[, "y"], c(5, 6, 7, 8))
  # a single cut-point has no off-diagonal
  expect_identical(pROC:::binormal_tridiagonal_solve(2, numeric(0), matrix(c(1, 2, 3), 1)), matrix(c(0.5, 1, 1.5), 1))
})

test_that("the binormal fit starts from cut-points far from 0", {
  # With b ~ 0.015, the cut-point below the last 3 of the 1007 cases is
  # beyond 300, at the start as in the fit
  r <- roc(controls = rep(1:3, c(3, 3000, 1)), cases = rep(1:4, c(3, 1, 1000, 3)), quiet = TRUE)
  expect_no_warning(s <- smooth(r))
  expect_equal(s$binormal[c("a", "b")], list(a = 2.7045486, b = 0.014728183), tolerance = 1e-7)
  expect_equal(s$binormal$cutpoints, c(-3.0906280, 3.4032969, 370.35230), tolerance = 1e-7)
})

test_that("the starting cut-points of the binormal fit are the ML cut-points of each dichotomy", {
  n.controls <- 7
  n.cases <- 34
  # no control below the first cut-point, all the cases below the last one
  k.below <- c(0, 3, 5, 5)
  l.below <- c(4, 4, 14, 34)
  loglik <- function(t, k, l, a, b) {
    k * pnorm(t, log.p = TRUE) + (n.controls - k) * pnorm(t, lower.tail = FALSE, log.p = TRUE) +
      l * pnorm(b * t - a, log.p = TRUE) + (n.cases - l) * pnorm(b * t - a, lower.tail = FALSE, log.p = TRUE)
  }
  # the last two starts have cut-points below -100 and -1e5
  for (start in list(c(a = 1.5, b = 0.8), c(a = 0.3, b = 25), c(a = -0.42, b = 0.01), c(a = -0.42, b = 1e-5))) {
    a <- start[["a"]]
    b <- start[["b"]]
    z <- pROC:::binormal_start_cutpoints(k.below, l.below, a, b, n.controls, n.cases)
    expect_false(is.unsorted(z, strictly = TRUE))
    for (i in seq_along(z)) {
      h <- 1e-6 * max(1, abs(z[i]))
      expect_gt(loglik(z[i], k.below[i], l.below[i], a, b), loglik(z[i] - h, k.below[i], l.below[i], a, b))
      expect_gt(loglik(z[i], k.below[i], l.below[i], a, b), loglik(z[i] + h, k.below[i], l.below[i], a, b))
    }
  }
  # roots less than a double apart stay in order
  z <- pROC:::binormal_start_cutpoints(c(384105, 384105, 384106, 384106), c(19999, 20000, 20000, 20001), 714665800, 455134150, 407833, 22497)
  expect_false(is.unsorted(z, strictly = TRUE))
})

test_that("the binormal fit converges where Newton steps of the observed information are not ascent directions", {
  r <- roc(controls = rep(c(1, 3, 4, 5), c(22, 2, 1, 13)), cases = rep(2:4, c(96, 2417, 487)), quiet = TRUE)
  s <- smooth(r)
  expect_equal(s$binormal[c("a", "b", "logLik")], list(a = 12.138173, b = 40.957494, logLik = -1774.9012647), tolerance = 1e-5)
})

test_that("the binormal fit converges from the ML cut-points where it did not from the pooled proportions", {
  r <- roc(
    controls = rep(c(-9, -7, -4, 0, 7, 9, 10, 11, 12, 15, 16), c(1, 1, 3, 1, 1, 3, 3, 2, 2, 2, 1)),
    cases = rep(-4:6, c(10, 42, 113, 205, 234, 196, 133, 46, 19, 1, 1)), quiet = TRUE
  )
  s <- smooth(r)
  # the maximum, after more Newton steps: the likelihood is nearly flat there
  expect_equal(s$binormal[c("a", "b", "logLik")], list(a = 26.0580179, b = 42.2576651, logLik = -1141.2364841), tolerance = 1e-6)
})

test_that("the binormal fit starts again from a = b = 1 where it fails from the least-squares line", {
  skip_on_cran()
  r <- roc(
    controls = c(seq(0, 1, length.out = 7498), seq(2, 3, length.out = 4665), 5),
    cases = c(1.5, seq(4, 4.5, length.out = 829), seq(6, 7, length.out = 457)), direction = "<", quiet = TRUE
  )
  expect_equal(unname(coef(smooth(r))), c(6.29108, 1.030373), tolerance = 1e-5)
})

test_that("binormal smoothing of ordered predictors does not depend on unused levels", {
  resp <- c(0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1, 1, 1)
  lv <- c("a", "b", "c", "d", "e")
  pred <- c("a", "a", "b", "b", "c", "c", "d", "e", "b", "c", "c", "d", "d", "e", "e", "e")
  o <- roc(resp, factor(pred, levels = lv, ordered = TRUE), quiet = TRUE)
  oe <- roc(resp, factor(pred, levels = c("a", "b", "bc", "c", "d", "e"), ordered = TRUE), quiet = TRUE)
  rn <- roc(resp, as.integer(factor(pred, levels = lv)), quiet = TRUE)
  expect_equal(smooth(oe)$binormal, smooth(o)$binormal)
  expect_equal(smooth(o)$binormal, smooth(rn)$binormal)
})

test_that("fitdistr smoothing with a density function accepts other ... arguments", {
  testthat::skip_if_not_installed("MASS")
  response <- rep(0:1, each = 6)
  predictor <- c(0.5, 1.1, 1.6, 2.0, 2.4, 3.1, 1.9, 2.8, 3.5, 4.2, 5.0, 6.3)
  r <- roc(response, predictor, quiet = TRUE)
  # location-scale t density with a fixed df: only m and s are fitted
  # abs(s): optim() may try a negative scale, which would give NaNs
  dens <- function(x, m, s, df = 30) dt((x - m) / abs(s), df) / abs(s)
  expected <- smooth(r, method = "fitdistr", density = dens, start = list(m = 2, s = 1), df = 5)
  # with an optim() argument for fitdistr (maxit = 500 is the default)
  s <- smooth(r,
    method = "fitdistr", density = dens, start = list(m = 2, s = 1), df = 5,
    control = list(maxit = 500)
  )
  expect_equal(s$sensitivities, expected$sensitivities)
  expect_equal(s$specificities, expected$specificities)
  # with an auc argument forwarded by roc()
  r2 <- roc(response, predictor,
    quiet = TRUE, smooth = TRUE, smooth.method = "fitdistr",
    density = dens, start = list(m = 2, s = 1), df = 5, partial.auc = c(1, .8)
  )
  expect_equal(as.numeric(r2$auc), as.numeric(auc(expected, partial.auc = c(1, .8))))
})

test_that("fitdistr smoothing of a single case gives an NA curve", {
  testthat::skip_if_not_installed("MASS")
  # fitdistr estimates an NA sd for a single observation, as in 1.19.1
  r <- roc(controls = c(0.5, 0.5, 0.5, 1.5), cases = 2.5, quiet = TRUE)
  for (density in c("normal", "lognormal")) {
    s <- smooth(r, method = "fitdistr", density = density)
    expect_true(anyNA(s$sensitivities))
    expect_true(is.na(s$auc))
  }
  # Also for a single control, and one observation in each class (not an AUC of 0.5)
  for (r in list(roc(controls = 1, cases = 2, quiet = TRUE), roc(controls = 1, cases = c(2, 3, 4), quiet = TRUE))) {
    for (density in c("normal", "lognormal")) {
      s <- smooth(r, method = "fitdistr", density = density)
      expect_true(anyNA(s$sensitivities))
      expect_true(is.na(s$auc))
    }
  }
  # Constant classes have an sd of 0, not NA
  expect_equal(as.numeric(smooth(roc(controls = c(1, 1, 1), cases = c(2, 2, 2), quiet = TRUE), method = "fitdistr")$auc), 1)
  set.seed(1)
  r <- roc(controls = c(1, 1, 1), cases = rnorm(20, 3), quiet = TRUE)
  expect_equal(as.numeric(smooth(r, method = "fitdistr")$auc), 0.994585999818758, tolerance = 1e-12)
})

test_that("missing, infinite or all-zero density values give a NA/NaN AUC", {
  skip_on_cran()
  x <- seq(-4, 6, length.out = 200)
  dc <- dnorm(x)
  dk <- dnorm(x, 1.5)
  aucs <- function(d) {
    c(
      roc(density.controls = dc, density.cases = d)$auc,
      roc(density.controls = dc, density.cases = d, direction = "<")$auc,
      smooth(r.s100b, method = "density", density.controls = dc, density.cases = d)$auc,
      smooth(r.s100b, method = "density", density.controls = d, density.cases = dk)$auc
    )
  }
  expect_true(all(is.na(aucs(c(NA, dc[-1])))))
  # An all-negative density becomes all zero
  for (d in list(c(NaN, dc[-1]), c(Inf, dc[-1]), 0 * dc, -dc)) {
    expect_true(all(is.nan(aucs(d))))
  }
  # -Inf is a negative value: it becomes 0
  expect_identical(aucs(c(-Inf, dc[-1])), aucs(c(0, dc[-1])))
  expect_equal(aucs(c(-Inf, dc[-1])), c(0.5, 0.5, 0.5, 0.8555), tolerance = 1e-4)
})

test_that("negative density values are set to 0, as density() does", {
  d1 <- dnorm(seq(-3, 3, length.out = 512))
  d2 <- dnorm(seq(-2, 4, length.out = 512))
  with.value <- function(v) {
    d <- d2
    d[100] <- v
    d
  }
  ref <- roc(density.controls = d1, density.cases = with.value(0))
  # 1.19.1's AUC for the rounding-sized values
  for (v in c(-1e-17, -1e-14, -1e-12, -0.05)) {
    r <- roc(density.controls = d1, density.cases = with.value(v))
    expect_identical(r$direction, ref$direction)
    expect_identical(r$sensitivities, ref$sensitivities)
    expect_identical(r$specificities, ref$specificities)
    expect_identical(as.numeric(r$auc), as.numeric(ref$auc))
  }
  expect_equal(as.numeric(ref$auc), 0.7547, tolerance = 1e-4)
  # Also through smooth()
  s <- smooth(r.s100b, method = "density", density.controls = d1, density.cases = with.value(-1e-14))
  s.ref <- smooth(r.s100b, method = "density", density.controls = d1, density.cases = with.value(0))
  expect_identical(s$sensitivities, s.ref$sensitivities)
  expect_identical(s$specificities, s.ref$specificities)
})

test_that("smooth with reuse.ci stops on a stored CI of thresholds", {
  skip_on_cran()
  set.seed(42)
  r <- r.s100b
  r$ci <- ci.thresholds(r, thresholds = 0.5, boot.n = 2)
  expect_error(smooth(r, reuse.ci = TRUE), "no thresholds")
  # the default ret of x = "best" has the threshold
  r$ci <- ci.coords(r, "best", best.policy = "random", boot.n = 2, progress = "none")
  expect_error(smooth(r, reuse.ci = TRUE), "no thresholds")
  r$ci <- ci.coords(r, "best", ret = "threshold", best.policy = "random", boot.n = 2, progress = "none")
  expect_error(smooth(r, reuse.ci = TRUE), "no thresholds")
  r$ci <- ci.coords(r, 0.2, input = "threshold", ret = c("se", "sp"), boot.n = 2, progress = "none")
  expect_error(smooth(r, reuse.ci = TRUE), "no thresholds")
  # other inputs are still recomputed
  r$ci <- ci.coords(r, 0.9, input = "specificity", ret = "se", boot.n = 2, progress = "none")
  s <- smooth(r, reuse.ci = TRUE)
  expect_s3_class(s$ci, "ci.coords")
})

test_that("smooth with reuse.ci recomputes a stored ci.coords of the best point", {
  set.seed(42)
  r <- r.s100b
  # x = "best": the default input = "threshold" is irrelevant
  r$ci <- ci.coords(r, "best", ret = c("specificity", "sensitivity"), best.policy = "random", boot.n = 2, progress = "none")
  expect_identical(attr(r$ci, "input"), "threshold")
  expect_no_warning(s <- smooth(r, reuse.ci = TRUE))
  expect_s3_class(s$ci, "ci.coords")
  expect_identical(attr(s$ci, "x"), "best")
  expect_identical(names(s$ci), c("specificity", "sensitivity"))
})

test_that("logcondens smoothing of a class with a single value is not smoothable", {
  skip_on_cran()
  skip_if_not_installed("logcondens")
  one <- roc(controls = 1, cases = c(2, 3, 4), quiet = TRUE)
  flat <- roc(controls = c(1, 2, 3), cases = c(4, 4, 4), quiet = TRUE)
  msg <- "ROC curve not smoothable (logcondens needs at least two distinct values in each class)."
  for (r in list(one, flat)) {
    expect_error(smooth(r, method = "logcondens"), msg, fixed = TRUE)
    expect_error(smooth(r, method = "logcondens.smooth"), msg, fixed = TRUE)
  }
})

test_that("roc(smooth = TRUE) records the name of a fitdistr density function", {
  testthat::skip_if_not_installed("MASS")
  st <- list(meanlog = -2, sdlog = 1)
  # lower keeps sdlog > 0 in optim(): no NaNs produced
  s <- roc(aSAH$outcome, aSAH$s100b,
    smooth = TRUE, smooth.method = "fitdistr",
    density = dlnorm, start.controls = st, start.cases = st, lower = c(-Inf, 0.001), quiet = TRUE
  )
  expect_identical(s$fit.controls$densfun, "dlnorm")
  expect_identical(s$fit.cases$densfun, "dlnorm")
  s <- roc(outcome ~ s100b,
    data = aSAH,
    smooth = TRUE, smooth.method = "fitdistr",
    density = dlnorm, start.controls = st, start.cases = st, lower = c(-Inf, 0.001), quiet = TRUE
  )
  expect_true(any(grepl("fitting dlnorm distribution for controls", capture.output(print(s)))))
})

test_that("fitdistr smoothing of a constant class is not smoothable", {
  skip_on_cran()
  skip_if_not_installed("MASS")
  flat <- roc(controls = c(1, 1, 1), cases = c(2, 3, 4), quiet = TRUE)
  msg <- "ROC curve not smoothable (fitdistr could not estimate the distribution parameters)."
  # optim() tries a negative scale on the constant class: dlogis() gives NaNs
  expect_warning(expect_error(smooth(flat, method = "fitdistr", density = "logistic"), msg, fixed = TRUE), "NaNs produced")
  expect_error(smooth(flat, method = "fitdistr", density = "weibull"), msg, fixed = TRUE)
  # Errors unrelated to a constant class are kept
  expect_error(smooth(r.s100b, method = "fitdistr", density = dnorm), "'start' must be a named list")
})

test_that("fitdistr smoothing rejects fixed parameters of closed-form densities", {
  skip_on_cran()
  skip_if_not_installed("MASS")
  # fitdistr estimates all the parameters of these densities, ignoring the fixed ones
  expect_error(smooth(r.s100b, method = "fitdistr", density = "normal", mean = 0.2), "'mean' cannot be held fixed with density \"normal\"")
  expect_error(smooth(r.s100b, method = "fitdistr", density.controls = "normal", density.cases = "lognormal", sdlog = 1), "'sdlog' cannot be held fixed with density \"lognormal\"")
  expect_error(smooth(r.s100b, method = "fitdistr", density = "exponential", rate = 2), "'rate' cannot be held fixed with density \"exponential\"")
  # Parameters held fixed by fitdistr are still accepted
  # (lower: optim() warns that Nelder-Mead is unreliable in one dimension)
  s <- smooth(r.s100b, method = "fitdistr", density = dnorm, start = list(sd = 0.1), mean = 0.2, lower = 0.001)
  expect_named(s$fit.controls$estimate, "sd")
  s <- smooth(r.s100b, method = "fitdistr", density = "weibull", shape = 2, lower = 0.001)
  expect_named(s$fit.controls$estimate, "scale")
})

test_that("roc(smooth=TRUE, smooth.method='fitdistr') does not pass auc arguments to fitdistr", {
  set.seed(42)
  testthat::skip_if_not_installed("MASS")
  response <- rep(0:1, each = 6)
  predictor <- c(0.5, 1.1, 1.6, 2.0, 2.4, 3.1, 1.9, 2.8, 3.5, 4.2, 5.0, 6.3)
  r <- roc(response, predictor, quiet = TRUE)
  expected <- auc(smooth(r, method = "fitdistr", density = "weibull"), partial.auc = c(1, .8))
  s <- roc(response, predictor,
    quiet = TRUE, smooth = TRUE, smooth.method = "fitdistr",
    density = "weibull", partial.auc = c(1, .8)
  )
  expect_is(s, "smooth.roc")
  expect_equal(as.numeric(s$auc), as.numeric(expected))
})

test_that("density smoothing passes only density arguments from roc() to density", {
  response <- rep(0:1, each = 10)
  predictor <- c(1, 2, 2.5, 3, 3.5, 4, 5, 5.5, 6, 8, 3, 4.5, 5, 6, 6.5, 7, 7.5, 8, 9, 10)
  r <- smooth(roc(response, predictor, quiet = TRUE), method = "density", adjust = 2)
  set.seed(42)
  expected <- ci.coords(r, x = 0.9, input = "specificity", ret = "se", boot.n = 3)
  # ci.coords' x must not reach density() as its data
  set.seed(42)
  obtained <- ci.coords(response, predictor, smooth = TRUE, smooth.method = "density", adjust = 2, x = 0.9, input = "specificity", ret = "se", boot.n = 3, quiet = TRUE)
  expect_equal(obtained$sensitivity, expected$sensitivity)
  set.seed(42)
  obtained <- roc(response, predictor, smooth = TRUE, smooth.method = "density", adjust = 2, ci = TRUE, of = "coords", x = 0.9, input = "specificity", ret = "se", boot.n = 3, quiet = TRUE)$ci
  expect_equal(obtained$sensitivity, expected$sensitivity)
  # same with a density function
  dens <- function(x, ...) stats::density(x, ...)
  s <- smooth(roc(response, predictor, quiet = TRUE), method = "density", density = dens, adjust = 2)
  s2 <- roc(response, predictor, quiet = TRUE, smooth = TRUE, smooth.method = "density", density = dens, adjust = 2, x = 0.9)
  expect_equal(s2$sensitivities, s$sensitivities)
  expect_equal(s$sensitivities, r$sensitivities)
})

test_that("density smoothing takes percent and direction from the curve", {
  s <- smooth(r.s100b, method = "density")
  for (obtained in list(
    smooth(r.s100b, method = "density", percent = TRUE),
    smooth(r.s100b, method = "density", direction = ">")
  )) {
    expect_identical(obtained$sensitivities, s$sensitivities)
    expect_identical(obtained$specificities, s$specificities)
  }
})

test_that("the graphical adj argument does not change density smoothing", {
  pdf(NULL)
  on.exit(dev.off())
  s <- roc(aSAH$outcome, aSAH$s100b, smooth = TRUE, smooth.method = "density", quiet = TRUE)
  s.adj <- roc(aSAH$outcome, aSAH$s100b, smooth = TRUE, smooth.method = "density", plot = TRUE, main = "S100b", adj = 0.5, quiet = TRUE)
  expect_equal(s.adj$sensitivities, s$sensitivities)
  expect_equal(as.numeric(s.adj$auc), as.numeric(s$auc))
  s.adj <- roc(aSAH$outcome, aSAH$s100b, smooth = TRUE, smooth.method = "density", plot = TRUE, main = "S100b", adj = 0, quiet = TRUE)
  expect_equal(as.numeric(s.adj$auc), as.numeric(s$auc))
  s.adj <- plot.roc(aSAH$outcome, aSAH$s100b, smooth = TRUE, smooth.method = "density", adj = 0.5, quiet = TRUE)
  expect_equal(as.numeric(s.adj$auc), as.numeric(s$auc))
})

test_that("roc(smooth = TRUE) forwards ... to smooth.roc as R matches arguments", {
  # Expected values are those of pROC 1.19.1, except sub= and adj=, which failed there
  pdf(NULL)
  on.exit(dev.off())
  y <- aSAH$outcome
  x <- aSAH$s100b
  r <- roc(y, x, quiet = TRUE)
  s <- roc(y, x, smooth = TRUE, smooth.method = "density", quiet = TRUE)
  expect_equal(as.numeric(s$auc), as.numeric(auc(smooth(r, method = "density"))))
  # sub is the plot subtitle, not subset (failed in 1.19.1)
  expect_equal(
    as.numeric(auc(roc(outcome ~ s100b, data = aSAH, plot = TRUE, sub = "All patients", quiet = TRUE))),
    as.numeric(r$auc)
  )
  # adj is the graphical parameter, not adjust (failed in 1.19.1: 'bw' is not positive)
  expect_equal(
    as.numeric(auc(roc(y, x, smooth = TRUE, smooth.method = "density", plot = TRUE, print.auc = TRUE, adj = 0, quiet = TRUE))),
    as.numeric(s$auc)
  )
  # kern partially matches the kernel of density smoothing
  expect_equal(
    as.numeric(auc(roc(y, x, smooth = TRUE, smooth.method = "density", kern = "rectangular", quiet = TRUE))),
    as.numeric(auc(smooth(r, method = "density", kernel = "rectangular")))
  )
  # method is not the smoothing method: use smooth.method
  expect_error(roc(y, x, smooth = TRUE, method = "density", quiet = TRUE), "matched by multiple actual arguments")
  # smooth() keeps R's partial matching: adj is adjust
  expect_equal(
    as.numeric(auc(smooth(r, method = "density", adj = 2))),
    as.numeric(auc(smooth(r, method = "density", adjust = 2)))
  )
  # control partially matches the controls of roc(): pass it to smooth()
  expect_error(
    roc(y, x, smooth = TRUE, smooth.method = "fitdistr", control = list(maxit = 100), quiet = TRUE),
    "incompatible with 'response/predictor'"
  )
})

test_that("smooth with reuse.ci keeps the best.method, best.weights and best.policy of a stored ci.coords", {
  set.seed(42)
  r <- r.s100b
  r$ci <- ci.coords(r, "best",
    input = "specificity", ret = c("specificity", "sensitivity"),
    best.method = "closest.topleft", best.weights = c(10, 0.1), best.policy = "random",
    boot.n = 2, progress = "none"
  )
  expect_identical(attr(r$ci, "best.method"), "closest.topleft")
  expect_identical(attr(r$ci, "best.weights"), c(10, 0.1))
  expect_identical(attr(r$ci, "best.policy"), "random")
  set.seed(1)
  s <- smooth(r, reuse.ci = TRUE)
  expect_identical(attr(s$ci, "best.method"), "closest.topleft")
  expect_identical(attr(s$ci, "best.weights"), c(10, 0.1))
  expect_identical(attr(s$ci, "best.policy"), "random")
  # same as the specification given directly on the smoothed curve
  set.seed(1)
  direct <- ci.coords(smooth(r), "best",
    ret = c("specificity", "sensitivity"),
    best.method = "closest.topleft", best.weights = c(10, 0.1), best.policy = "random",
    boot.n = 2, progress = "none"
  )
  expect_equal(s$ci$specificity, direct$specificity)
  expect_equal(s$ci$sensitivity, direct$sensitivity)
})

test_that("smoothing a smoothed curve keeps its AUC and CI", {
  skip_on_cran()
  r <- roc(aSAH$outcome, aSAH$s100b, partial.auc = c(1, .8), partial.auc.correct = TRUE, quiet = TRUE)
  # its stored curve has no AUC: the specification comes from the smoothed curve
  s <- roc(aSAH$outcome, aSAH$s100b, partial.auc = c(1, .8), partial.auc.correct = TRUE, smooth = TRUE, quiet = TRUE)
  smoothed.auc <- smooth(s, method = "density")$auc
  expected <- smooth(r, method = "density")$auc
  expect_equal(as.numeric(smoothed.auc), as.numeric(expected))
  spec <- c("partial.auc", "partial.auc.focus", "partial.auc.correct")
  expect_identical(attributes(smoothed.auc)[spec], attributes(expected)[spec])
  s$ci <- ci.sp(s, method = "bootstrap", boot.n = 10)
  expect_s3_class(smooth(s, method = "density", reuse.ci = TRUE)$ci, "ci.sp")
})

test_that("an ML CI is re-used only on a curve with an ML CI", {
  skip_on_cran()
  rs <- smooth(r.ndka)
  rs$ci <- ci(rs)
  expect_identical(attr(rs$ci, "method"), "ml")
  expect_error(smooth(rs, method = "density", reuse.ci = TRUE), "The ML method is only supported", fixed = TRUE)
  skip_if_not_installed("mvtnorm")
  expect_identical(attr(smooth(rs, method = "proper", reuse.ci = TRUE)$ci, "method"), "ml")
})
