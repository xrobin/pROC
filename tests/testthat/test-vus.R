data(aSAH)

test_that("vus is the mean of the ordering kernel over all the tuples", {
  by.class <- split(mc.marker, mc.response)
  expect_equal(as.numeric(vus(mc.ordered)), vus_brute_force(by.class))
  # ties count 1/2 and 1/6
  expect_equal(as.numeric(vus(multiclass.roc(c(1, 2, 3), c(1, 1, 2), direction = "<"))), 1 / 2)
  expect_equal(as.numeric(vus(multiclass.roc(c(1, 2, 3), c(1, 2, 2), direction = "<"))), 1 / 2)
  expect_equal(as.numeric(vus(multiclass.roc(c(1, 2, 3), c(1, 1, 1), direction = "<"))), 1 / 6)
  expect_equal(as.numeric(vus(multiclass.roc(c(1, 2, 3), c(1, 2, 3), direction = "<"))), 1)
  expect_equal(as.numeric(vus(multiclass.roc(c(1, 2, 3), c(1, 3, 2), direction = "<"))), 0)
})

test_that("vus follows the levels and the direction of the curve", {
  wfns <- as.numeric(aSAH$wfns)
  by.class <- split(wfns, aSAH$gos6)[c("5", "4", "3", "1")]
  increasing <- multiclass.roc(aSAH$gos6, wfns, levels = c(5, 4, 3, 1), direction = "<")
  expect_equal(as.numeric(vus(increasing)), vus_brute_force(by.class))
  decreasing <- multiclass.roc(aSAH$gos6, wfns, levels = c(1, 3, 4, 5), direction = ">")
  expect_equal(as.numeric(vus(decreasing)), vus_brute_force(by.class))
  # an ordered predictor is ranked by its levels
  ordered <- multiclass.roc(aSAH$gos6, aSAH$wfns, levels = c(5, 4, 3, 1), direction = "<")
  expect_equal(as.numeric(vus(ordered)), as.numeric(vus(increasing)))
  # missing values are not in the tuples
  marker <- replace(mc.marker, c(1, 30, 60), NA)
  expect_equal(
    as.numeric(vus(multiclass.roc(mc.response, marker, direction = "<"))),
    vus_brute_force(lapply(split(marker, mc.response), function(x) x[!is.na(x)]))
  )
})

test_that("vus of two classes is the AUC, with its DeLong variance and covariance", {
  two <- multiclass.roc(aSAH$outcome, aSAH$s100b, direction = "<")
  two.ndka <- multiclass.roc(aSAH$outcome, aSAH$ndka, direction = "<")
  expect_equal(as.numeric(vus(two)), as.numeric(auc(r.s100b)))
  expect_equal(var(vus(two)), var(r.s100b))
  expect_equal(cov(vus(two), vus(two.ndka), paired = TRUE), cov(r.s100b, r.ndka, paired = TRUE))
})

test_that("vus refuses the curves without an order of the classes", {
  expect_error(vus(mc.ovo), "single predictor")
  expect_error(vus(mc.uv.ovr), "versus")
  expect_error(vus(multiclass.roc(mc.response, mc.marker, direction = "<", weights = mc.weights)), "weights")
  mixed <- multiclass.roc(c(1, 1, 2, 2, 3, 3), c(1, 2, 3, 4, 1, 2), quiet = TRUE)
  expect_error(vus(mixed), "direction")
  expect_error(var(vus(mc.ordered), method = "obuchowski"), "should be one of")
  expect_error(cov(vus(mc.ordered), auc(mc.ordered)), "another 'vus' object")
  expect_error(roc.test(vus(mc.ordered), r.s100b), "another 'vus' object")
  expect_error(roc.test(r.s100b, vus(mc.ordered)), "'vus' object")
})

test_that("vus in percent", {
  percent <- multiclass.roc(mc.response, mc.marker, direction = "<", percent = TRUE)
  expect_equal(as.numeric(vus(percent)), 100 * as.numeric(vus(mc.ordered)))
  expect_equal(var(vus(percent)), 100^2 * var(vus(mc.ordered)))
  expect_equal(confint(vus(percent))$lower, 100 * confint(vus(mc.ordered))$lower)
  expect_warning(mixed <- cov(vus(percent), vus(mc.ordered2), paired = TRUE), "percent inconsistently")
  expect_equal(mixed, 100 * cov(vus(mc.ordered), vus(mc.ordered2), paired = TRUE))
})

test_that("print.vus shows the order of the classes and the chance level", {
  expect_output(print(vus(mc.ordered)), "Volume under the ROC surface: 0.5052 (a < b < c, chance level 0.1667)", fixed = TRUE)
  decreasing <- multiclass.roc(mc.response, -mc.marker, direction = ">", percent = TRUE)
  expect_output(print(vus(decreasing)), "Volume under the ROC surface: 50.52% (a > b > c, chance level 16.67%)", fixed = TRUE)
})

test_that("Ops and Math drop the attributes of a vus", {
  v <- vus(mc.ordered)
  expect_identical(v * 2, as.numeric(v) * 2)
  expect_identical(sqrt(v), sqrt(as.numeric(v)))
})

test_that("the placements of a vus average to it", {
  placements <- vus_placements(mc.ordered)
  expect_named(placements, c("a", "b", "c"))
  expect_equal(lengths(placements), c(a = 20L, b = 15L, c = 25L))
  for (placement in placements) {
    expect_equal(mean(placement), as.numeric(vus(mc.ordered)))
  }
  # the mean kernel of the tuples of the first observation of each class
  by.class <- split(mc.marker, mc.response)
  for (class in 1:3) {
    expect_equal(placements[[class]][1], vus_brute_force(replace(by.class, class, list(by.class[[class]][1]))))
  }
  expect_equal(var(vus(mc.ordered)), sum(vapply(placements, var, numeric(1)) / lengths(placements)))
})

test_that("confint.vus with the DeLong-type variance", {
  v <- vus(mc.ordered)
  ci <- confint(v)
  expect_s3_class(ci, "confint.roc")
  expect_equal(ci$parm, "vus")
  expect_equal(c(ci$lower, ci$upper), as.numeric(v) + c(-1, 1) * qnorm(0.975) * sqrt(var(v)))
  expect_identical(attr(ci, "method"), "delong")
  upper <- confint(v, sides = "upper", level = 0.9)
  expect_equal(c(upper$lower, upper$upper), c(0, as.numeric(v) + qnorm(0.9) * sqrt(var(v))))
  expect_error(confint(v, parm = "auc"), "'parm' must be")
  expect_error(confint(v, level = 2), "'level'")
  # a class with a single observation has no variance
  single <- vus(multiclass.roc(c(1, 2, 2, 3, 3), c(1, 2, 3, 3, 4), direction = "<"))
  expect_true(is.na(var(single)))
  expect_true(all(is.na(confint(single)[c("lower", "upper")])))
})

test_that("a perfect vus warns", {
  perfect <- vus(multiclass.roc(rep(1:3, each = 3), 1:9, direction = "<"))
  expect_equal(as.numeric(perfect), 1)
  expect_warning(expect_equal(var(perfect), 0), "VUS == 1")
  expect_warning(confint(perfect), "VUS == 1")
  expect_warning(roc.test(perfect, perfect, paired = TRUE), "VUS == 1")
})

test_that("roc.test of two vus", {
  v1 <- vus(mc.ordered)
  v2 <- vus(mc.ordered2)
  expect_true(are.paired(v1, v2))
  expect_false(are.paired(v1, auc(mc.ordered2)))
  expect_message(paired <- roc.test(v1, v2), "Setting paired: TRUE")
  d <- as.numeric(v1) - as.numeric(v2)
  sig <- sqrt(var(v1) + var(v2) - 2 * cov(v1, v2, paired = TRUE))
  expect_equal(unname(paired$statistic), d / sig)
  expect_equal(paired$p.value, 2 * pnorm(-abs(d / sig)))
  expect_equal(as.numeric(paired$conf.int), d + c(-1, 1) * qnorm(0.975) * sig)
  expect_equal(unname(paired$estimate), c(as.numeric(v1), as.numeric(v2)))
  expect_identical(paired$method, "DeLong's test for two correlated ROC surfaces")
  expect_silent(unpaired <- roc.test(v1, v2, paired = FALSE, alternative = "greater"))
  sig <- sqrt(var(v1) + var(v2))
  expect_equal(unname(unpaired$statistic), d / sig)
  expect_equal(unpaired$p.value, pnorm(-d / sig))
  expect_equal(unpaired$conf.int[2], Inf)
  expect_identical(unpaired$method, "DeLong's test for two ROC surfaces")
  expect_silent(expect_identical(cov(v1, v2, paired = FALSE), 0))
  # curves on different observations cannot be paired
  other <- vus(multiclass.roc(mc.response[-1], mc.marker2[-1], direction = "<"))
  expect_error(roc.test(v1, other, paired = TRUE), "unpaired")
  expect_message(expect_identical(cov(v1, other), 0), "Setting paired: FALSE")
})

test_that("roc.test of paired vus uses the observations they share", {
  marker <- replace(mc.marker, c(1, 30), NA)
  v1 <- vus(multiclass.roc(mc.response, marker, direction = "<"))
  v2 <- vus(mc.ordered2)
  shared <- roc.test(v1, v2, paired = TRUE)
  complete <- roc.test(
    vus(multiclass.roc(mc.response[-c(1, 30)], mc.marker[-c(1, 30)], direction = "<")),
    vus(multiclass.roc(mc.response[-c(1, 30)], mc.marker2[-c(1, 30)], direction = "<")),
    paired = TRUE
  )
  expect_equal(shared$statistic, complete$statistic)
  expect_equal(shared$estimate, complete$estimate)
})

test_that("roc.test of one vus against the chance level", {
  v <- vus(mc.ordered)
  test <- roc.test(v)
  expect_equal(test$null.value, c(VUS = 1 / 6))
  expect_equal(unname(test$statistic), (as.numeric(v) - 1 / 6) / sqrt(var(v)))
  expect_equal(as.numeric(test$conf.int), as.numeric(v) + c(-1, 1) * qnorm(0.975) * sqrt(var(v)))
  expect_identical(test$method, "DeLong's test for one ROC surface")
  expect_error(roc.test(v, paired = TRUE), "'roc2' is missing")
})

test_that("bootstrap of the vus", {
  v1 <- vus(mc.ordered)
  v2 <- vus(mc.ordered2)
  ci <- confint(v1, method = "bootstrap", boot.n = 20, progress = FALSE)
  expect_identical(attr(ci, "method"), "bootstrap")
  expect_true(0 <= ci$lower && ci$lower <= ci$upper && ci$upper <= 1)
  lower <- confint(v1, method = "bootstrap", boot.n = 20, sides = "lower", progress = FALSE)
  expect_identical(lower$upper, 1)
  expect_gte(var(v1, method = "bootstrap", boot.n = 20, progress = FALSE), 0)
  covariance <- cov(v1, v2, method = "bootstrap", boot.n = 20, boot.return = TRUE, paired = TRUE, progress = FALSE)
  expect_identical(dim(attr(covariance, "resampled.values")), c(2L, 20L))
  test <- roc.test(v1, v2, method = "bootstrap", boot.n = 20, paired = TRUE, progress = FALSE)
  expect_identical(test$method, "Bootstrap test for two correlated ROC surfaces")
  expect_equal(test$parameter, c(boot.n = 20, boot.stratified = 1))
  one <- roc.test(v1, method = "bootstrap", boot.n = 20, boot.stratified = FALSE, progress = FALSE)
  expect_identical(one$method, "Bootstrap test for one ROC surface")
  # the stratified resamples of each class: the VUS of a perfect marker stays 1
  perfect <- vus(multiclass.roc(rep(1:3, each = 3), 1:9, direction = "<"))
  expect_warning(ci <- confint(perfect, method = "bootstrap", boot.n = 20, progress = FALSE), "VUS == 1")
  expect_identical(c(ci$lower, ci$upper), c(1, 1))
})

test_that("the bootstrap of the vus matches its DeLong-type variance", {
  skip_slow()
  set.seed(42)
  v <- vus(mc.ordered)
  expect_equal(var(v, method = "bootstrap", progress = FALSE), var(v), tolerance = 0.15)
})
