library(pROC)
data(aSAH)

context("ci.aupr")

pr.perfect <- roc(c(0, 0, 0, 1, 1), 1:5, quiet = TRUE)

test_that("ci.aupr and ci.auprg return the bootstrap percentile CI", {
  set.seed(42) # for the exact values
  ci.pr <- ci.aupr(aupr(r.s100b), boot.n = 20)
  expect_equal(as.numeric(ci.pr), c(0.564370562185379, 0.701815504208398, 0.762340180803669))
  set.seed(42)
  ci.prg <- ci.auprg(auprg(r.s100b), boot.n = 20)
  expect_equal(as.numeric(ci.prg), c(0.308884096963642, 0.587956782082634, 0.728017976060875))
  set.seed(42)
  ci.unstratified <- ci.aupr(aupr(r.s100b), boot.n = 20, boot.stratified = FALSE)
  expect_equal(as.numeric(ci.unstratified), c(0.526170451329524, 0.690346754227725, 0.798015135188410))
})

test_that("ci.aupr and ci.auprg objects mirror ci.auc objects", {
  pr <- aupr(r.s100b)
  ci.pr <- ci.aupr(pr, boot.n = 10, conf.level = 0.9)
  expect_s3_class(ci.pr, c("ci.aupr", "ci"), exact = TRUE)
  expect_length(ci.pr, 3)
  expect_false(is.unsorted(as.numeric(ci.pr)))
  expect_identical(attr(ci.pr, "conf.level"), 0.9)
  expect_identical(attr(ci.pr, "sides"), "two.sided")
  expect_identical(attr(ci.pr, "method"), "bootstrap")
  expect_identical(attr(ci.pr, "boot.n"), 10)
  expect_true(attr(ci.pr, "boot.stratified"))
  expect_identical(attr(ci.pr, "aupr"), pr)
  prg <- auprg(r.s100b)
  ci.prg <- ci.auprg(prg, boot.n = 10, boot.stratified = FALSE)
  expect_s3_class(ci.prg, c("ci.auprg", "ci"), exact = TRUE)
  expect_false(is.unsorted(as.numeric(ci.prg)))
  expect_false(attr(ci.prg, "boot.stratified"))
  expect_identical(attr(ci.prg, "auprg"), prg)
})

test_that("ci dispatches on aupr and auprg objects, and the roc methods compute the area first", {
  set.seed(42)
  expected <- ci.aupr(aupr(r.s100b), boot.n = 10)
  set.seed(42)
  expect_identical(ci(aupr(r.s100b), boot.n = 10), expected)
  set.seed(42)
  expect_identical(ci.aupr(r.s100b, boot.n = 10), expected)
  set.seed(42)
  expected <- ci.auprg(auprg(r.s100b), boot.n = 10)
  set.seed(42)
  expect_identical(ci(auprg(r.s100b), boot.n = 10), expected)
  set.seed(42)
  expect_identical(ci.auprg(r.s100b, boot.n = 10), expected)
})

test_that("ci.aupr and ci.auprg have no method for the other objects", {
  skip_on_cran()
  expect_error(ci.aupr(auprg(r.s100b)), "no applicable method")
  expect_error(ci.auprg(aupr(r.s100b)), "no applicable method")
  expect_error(ci.aupr(auc(r.s100b)), "no applicable method")
  expect_error(ci.aupr(smooth(r.s100b)), "no applicable method")
})

test_that("ci.aupr, ci.auprg and var work with percent", {
  for (area in list(aupr, auprg)) {
    set.seed(42)
    fraction <- ci(area(r.s100b), boot.n = 10)
    set.seed(42)
    percent <- ci(area(r.s100b.percent), boot.n = 10)
    expect_equal(as.numeric(percent), as.numeric(fraction) * 100)
    set.seed(42)
    fraction <- var(area(r.s100b), boot.n = 10)
    set.seed(42)
    percent <- var(area(r.s100b.percent), boot.n = 10)
    expect_equal(percent, fraction * 100^2)
  }
})

test_that("ci.aupr and ci.auprg compute one-sided CIs", {
  lower <- ci(aupr(r.s100b), boot.n = 10, sides = "lower")
  expect_identical(attr(lower, "sides"), "lower")
  expect_identical(lower[[3]], 1)
  expect_identical(ci(aupr(r.s100b.percent), boot.n = 10, sides = "lower")[[3]], 100)
  expect_identical(ci(aupr(r.s100b), boot.n = 10, sides = "upper")[[1]], 0)
  expect_identical(ci(auprg(r.s100b), boot.n = 10, sides = "lower")[[3]], 1)
  expect_identical(ci(auprg(r.s100b.percent), boot.n = 10, sides = "lower")[[3]], 100)
  # An area under the PRG curve has no lower limit
  expect_identical(ci(auprg(r.s100b), boot.n = 10, sides = "upper")[[1]], -Inf)
  expect_error(ci(aupr(r.s100b), boot.n = 10, sides = "both"))
})

test_that("ci.aupr, ci.auprg and var of a perfect curve warn", {
  skip_on_cran()
  # Every stratified resample is perfect
  expect_warning(ci.pr <- ci(aupr(pr.perfect), boot.n = 10), "misleading")
  expect_equal(as.numeric(ci.pr), c(1, 1, 1))
  expect_warning(ci.prg <- ci(auprg(pr.perfect), boot.n = 10), "misleading")
  expect_equal(as.numeric(ci.prg), c(1, 1, 1))
  expect_warning(variance <- var(aupr(pr.perfect), boot.n = 10), "misleading")
  expect_equal(variance, 0)
  expect_warning(variance <- var(auprg(pr.perfect), boot.n = 10), "misleading")
  expect_equal(variance, 0)
})

test_that("ci.aupr, ci.auprg and var ignore the replicates without case or control", {
  skip_on_cran()
  ties <- roc(c(0, 0, 1, 0, 1), c(1, 2, 2, 3, 3), quiet = TRUE)
  set.seed(42) # for the exact number of replicates
  expect_warning(
    ci.pr <- ci(aupr(ties), boot.n = 20, boot.stratified = FALSE),
    "2 NA value(s) produced during bootstrap were ignored.",
    fixed = TRUE
  )
  expect_false(anyNA(ci.pr))
})

test_that("var returns the bootstrap variance of aupr and auprg", {
  set.seed(42) # for the exact values
  expect_equal(var(aupr(r.s100b), boot.n = 20), 0.00346440433550551)
  set.seed(42)
  expect_equal(var(auprg(r.s100b), boot.n = 20), 0.0163787024692118)
  variance <- var(aupr(r.s100b), boot.n = 10, boot.stratified = FALSE)
  expect_true(is.numeric(variance) && length(variance) == 1 && variance >= 0)
})

test_that("ci.aupr, ci.auprg and var work with weights", {
  skip_on_cran()
  weighted <- roc(aSAH$outcome, aSAH$s100b, weights = 1 + (seq_len(113) %% 4) / 2, quiet = TRUE)
  for (area in list(aupr(weighted), auprg(weighted))) {
    for (stratified in c(TRUE, FALSE)) {
      ci.area <- ci(area, boot.n = 10, boot.stratified = stratified)
      expect_false(is.unsorted(as.numeric(ci.area)))
      expect_true(var(area, boot.n = 10, boot.stratified = stratified) >= 0)
    }
  }
})

test_that("ci.aupr, ci.auprg and var validate their arguments", {
  skip_on_cran()
  pr <- aupr(r.s100b)
  expect_error(ci(pr, conf.level = 95), "conf.level")
  expect_error(ci(pr, boot.n = -1), "boot.n")
  expect_error(var(pr, boot.n = NA), "boot.n")
  # No replicate: no interval
  expect_identical(as.numeric(ci(pr, boot.n = 0)), rep(NA_real_, 3))
  # Only the bootstrap
  expect_silent(ci(pr, boot.n = 10, method = "bootstrap", progress = FALSE))
  expect_silent(var(pr, boot.n = 10, method = "boot", progress = FALSE))
  expect_error(ci(pr, boot.n = 10, method = "delong"), "Only method = \"bootstrap\" is available")
  expect_error(ci.auprg(r.s100b, boot.n = 10, method = "delong"), "Only method = \"bootstrap\" is available")
  expect_error(var(pr, method = "delong"), "Only method = \"bootstrap\" is available")
  expect_error(var(auprg(r.s100b), "obuchowski"), "Only method = \"bootstrap\" is available")
  # The arguments of the other methods are not accepted
  expect_warning(ci.auprg(r.s100b, boot.n = 10, partial.auc = c(1, .9)), "partial.auc")
  expect_warning(var(auprg(r.s100b), boot.n = 10, reuse.auc = FALSE), "reuse.auc")
})

test_that("ci.aupr and ci.auprg are not taken as an AUC", {
  skip_on_cran()
  expect_error(power.roc.test(ci(aupr(r.s100b), boot.n = 10), ncases = 41, ncontrols = 72), "no applicable method")
})

test_that("Ops and Math drop the attributes of ci.aupr and ci.auprg", {
  for (ci.area in list(ci(aupr(r.s100b), boot.n = 10), ci(auprg(r.s100b), boot.n = 10))) {
    values <- as.numeric(ci.area)
    expect_identical(as.numeric(ci.area * 2), values * 2)
    expect_null(attributes(unname(ci.area * 2)))
    expect_identical(as.numeric(-ci.area), -values)
    expect_identical(as.numeric(round(ci.area, 2)), round(values, 2))
    expect_null(attributes(unname(round(ci.area, 2))))
    expect_identical(as.numeric(ci.area - aupr(r.s100b)), values - as.numeric(aupr(r.s100b)))
  }
})

test_that("print works with ci.aupr and ci.auprg", {
  set.seed(42) # for the exact output
  expect_output(print(ci(aupr(r.s100b), boot.n = 20)), "95% CI: 0.5644-0.7623 (20 stratified bootstrap replicates)", fixed = TRUE)
  set.seed(42)
  expect_output(
    print(ci(auprg(r.s100b.percent), boot.n = 20, sides = "upper", boot.stratified = FALSE)),
    "95% one-sided CI: -Inf%-74.89% (20 non-stratified bootstrap replicates)",
    fixed = TRUE
  )
})
