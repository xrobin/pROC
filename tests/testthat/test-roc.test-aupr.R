library(pROC)
data(aSAH)

context("roc.test, cov and are.paired with aupr and auprg")

pr.s100b <- aupr(r.s100b)
pr.wfns <- aupr(r.wfns)
pr.ndka <- aupr(r.ndka)
prg.s100b <- auprg(r.s100b)
prg.wfns <- auprg(r.wfns)
prg.ndka <- auprg(r.ndka)

test_that("roc.test compares two aupr objects", {
  set.seed(42) # for the exact values
  expect_message(ht <- roc.test(pr.s100b, pr.wfns, boot.n = 20), "Setting paired: TRUE")
  expect_s3_class(ht, "htest")
  expect_identical(ht$method, "Bootstrap test for two correlated PR curves")
  expect_equal(ht$statistic, c(D = -0.4164558672409756))
  expect_equal(ht$p.value, 0.6770764550023189)
  expect_equal(as.numeric(ht$conf.int), c(-0.1249733949748205, 0.0811714518566618))
  expect_identical(attr(ht$conf.int, "conf.level"), 0.95)
  expect_equal(ht$estimate, c("AUPR of roc1" = 0.6868631283838, "AUPR of roc2" = 0.7087640999428))
  expect_identical(ht$null.value, c("difference in AUPR" = 0))
  expect_identical(ht$parameter, c(boot.n = 20, boot.stratified = 1))
  expect_identical(ht$alternative, "two.sided")
  expect_identical(ht$data.name, "pr.s100b and pr.wfns")
  expect_identical(ht$roc1, roc_utils_bare_curve(r.s100b))
  expect_identical(ht$roc2, roc_utils_bare_curve(r.wfns))
})

test_that("roc.test compares two auprg objects", {
  set.seed(42) # for the exact values
  expect_silent(ht <- roc.test(prg.s100b, prg.wfns, boot.n = 20, paired = FALSE, progress = FALSE))
  expect_identical(ht$method, "Bootstrap test for two PRG curves")
  expect_equal(ht$statistic, c(D = -1.4033306575286917))
  expect_equal(ht$p.value, 0.1605182602297811)
  expect_equal(as.numeric(ht$conf.int), c(-0.4271043681515480, 0.0706867969435615))
  expect_equal(ht$estimate, c("AUPRG of roc1" = 0.5678616990049, "AUPRG of roc2" = 0.7460704846089))
  expect_identical(ht$null.value, c("difference in AUPRG" = 0))
})

test_that("roc.test of aupr and auprg has one-sided alternatives", {
  less <- roc.test(pr.s100b, pr.wfns, boot.n = 10, paired = TRUE, alternative = "less", conf.level = 0.9)
  expect_identical(less$alternative, "less")
  expect_identical(less$conf.int[1], -Inf)
  expect_identical(attr(less$conf.int, "conf.level"), 0.9)
  greater <- roc.test(prg.s100b, prg.wfns, boot.n = 10, paired = TRUE, alternative = "greater")
  expect_identical(greater$conf.int[2], Inf)
})

test_that("roc.test tests one aupr or auprg object against the absence of discrimination", {
  set.seed(42) # for the exact values
  ht <- roc.test(pr.s100b, boot.n = 20)
  expect_identical(ht$method, "Bootstrap test for one PR curve")
  # The prevalence
  expect_equal(ht$null.value, c(AUPR = 41 / 113))
  expect_equal(ht$estimate, c(AUPR = 0.6868631283838))
  expect_equal(ht$statistic, c(D = 5.50519410578006))
  expect_equal(ht$p.value, 3.68761738014745e-08)
  expect_equal(as.numeric(ht$conf.int), c(0.571501234358581, 0.802225022408956))
  expect_identical(ht$data.name, "pr.s100b")
  expect_identical(ht$roc1, roc_utils_bare_curve(r.s100b))
  expect_null(ht$roc2)
  set.seed(42)
  ht <- roc.test(prg.ndka, boot.n = 20, alternative = "greater")
  expect_identical(ht$method, "Bootstrap test for one PRG curve")
  expect_identical(ht$null.value, c(AUPRG = 0))
  expect_equal(ht$statistic, c(D = 2.5389555598588931))
  expect_equal(ht$p.value, 0.00555919726218426)
  expect_equal(as.numeric(ht$conf.int), c(0.1034826432910356, Inf))
  # In percent, and with weights: the weighted share of the cases
  expect_equal(roc.test(aupr(r.s100b.percent), boot.n = 10)$null.value, c(AUPR = 100 * 41 / 113))
  weighted <- roc(aSAH$outcome, aSAH$s100b, weights = 1 + (seq_len(113) %% 4) / 2, quiet = TRUE)
  expect_equal(roc.test(aupr(weighted), boot.n = 10)$null.value, c(AUPR = 0.3620253164557))
  expect_error(roc.test(pr.s100b, paired = TRUE), "'roc2' is missing")
})

test_that("roc.test of aupr and auprg works with percent", {
  skip_on_cran()
  set.seed(42)
  fraction <- roc.test(pr.s100b, pr.wfns, boot.n = 10, paired = TRUE)
  set.seed(42)
  percent <- roc.test(aupr(r.s100b.percent), aupr(r.wfns.percent), boot.n = 10, paired = TRUE)
  expect_equal(percent$statistic, fraction$statistic)
  expect_equal(percent$estimate, fraction$estimate * 100)
  expect_equal(as.numeric(percent$conf.int), as.numeric(fraction$conf.int) * 100)
  # A percent and a fraction curve: the CI on the scale of roc1
  set.seed(42)
  expect_no_warning(mixed <- roc.test(pr.s100b, aupr(r.wfns.percent), boot.n = 10, paired = TRUE))
  expect_equal(mixed$statistic, fraction$statistic)
  expect_equal(mixed$estimate, fraction$estimate * c(1, 100))
  expect_equal(as.numeric(mixed$conf.int), as.numeric(fraction$conf.int))
})

test_that("roc.test of aupr pairs the curves on their common observations", {
  s100b.missing <- aSAH$s100b
  s100b.missing[c(3, 50)] <- NA
  r.missing <- roc(aSAH$outcome, s100b.missing, quiet = TRUE)
  ht <- roc.test(aupr(r.missing), pr.wfns, boot.n = 10, paired = TRUE)
  expect_identical(ht$method, "Bootstrap test for two correlated PR curves")
  expect_length(ht$roc2$response, 111)
  expect_equal(ht$estimate[[2]], as.numeric(aupr(roc(aSAH$outcome[-c(3, 50)], aSAH$wfns[-c(3, 50)], quiet = TRUE))))
})

test_that("cov of aupr and auprg is the bootstrap covariance", {
  set.seed(42) # for the exact values
  expect_message(covariance <- cov(pr.s100b, pr.wfns, boot.n = 20), "Setting paired: TRUE")
  expect_equal(covariance, 0.00129908722105725)
  # The paired resamples are those of var
  set.seed(42)
  covariance <- cov(prg.s100b, prg.s100b, boot.n = 20, paired = TRUE)
  set.seed(42)
  expect_equal(covariance, var(prg.s100b, boot.n = 20))
  # In percent
  set.seed(42)
  expect_equal(cov(aupr(r.s100b.percent), aupr(r.wfns.percent), boot.n = 20, paired = TRUE), 0.00129908722105725 * 100^2)
  # Unpaired
  expect_identical(cov(pr.s100b, pr.wfns, paired = FALSE), 0)
  # The resampled values
  covariance <- cov(pr.s100b, pr.wfns, boot.n = 10, paired = TRUE, boot.return = TRUE)
  expect_identical(dim(attr(covariance, "resampled.values")), c(2L, 10L))
})

test_that("roc.test and cov take a list of aupr or auprg objects", {
  skip_on_cran()
  # Two areas: the test of two areas
  set.seed(42)
  expect_message(ht <- roc.test(list(pr.s100b, pr.wfns), boot.n = 20), "Setting paired: TRUE")
  expect_identical(ht$method, "Bootstrap test for 2 correlated PR curves")
  expect_equal(ht$statistic, c(D = -0.4164558672409756))
  expect_equal(ht$p.value, 0.6770764550023189)
  expect_identical(names(ht$null.value), "contrast of AUPRs")
  expect_equal(ht$estimate, c("AUPR of roc1" = 0.6868631283838, "AUPR of roc2" = 0.7087640999428))
  # Three areas
  set.seed(42)
  ht <- roc.test(list(pr.s100b, pr.wfns, pr.ndka), boot.n = 20, paired = TRUE)
  expect_identical(ht$method, "Bootstrap test for 3 correlated PR curves")
  expect_equal(ht$statistic, c("X-squared" = 12.2102758919142))
  expect_equal(ht$parameter, c(df = 2, boot.n = 20, boot.stratified = 1))
  expect_equal(ht$p.value, 0.00223137353987668)
  ht <- roc.test(list(a = prg.s100b, b = prg.wfns, c = prg.ndka), contrast = c(1, -0.5, -0.5), boot.n = 10, paired = FALSE)
  expect_identical(ht$method, "Bootstrap test for 3 PRG curves")
  expect_identical(names(ht$null.value), "contrast of AUPRGs")
  expect_equal(ht$estimate, c("AUPRG of a" = 0.5678616990049, "AUPRG of b" = 0.7460704846089, "AUPRG of c" = 0.2938566877697))
  # Covariance matrix
  set.seed(42)
  S <- cov(list(prg.s100b, prg.wfns, prg.ndka), boot.n = 20, paired = TRUE)
  expect_identical(dim(S), c(3L, 3L))
  expect_equal(S[1, 1], 0.0163787024692118)
  expect_equal(S[1, 2], 0.0037330374642403)
  set.seed(42)
  expect_equal(cov(prg.s100b, prg.wfns, boot.n = 20, paired = TRUE), S[1, 2])
  S <- cov(list(prg.s100b, prg.wfns), boot.n = 10, paired = FALSE)
  expect_identical(S[1, 2], 0)
})

test_that("only the bootstrap compares aupr and auprg objects", {
  skip_on_cran()
  only <- "Only method = \"bootstrap\" is available"
  expect_error(roc.test(pr.s100b, pr.wfns, method = "delong"), only)
  expect_error(roc.test(prg.s100b, prg.wfns, method = "venkatraman"), only)
  expect_error(roc.test(pr.s100b, method = "ml"), only)
  expect_error(cov(pr.s100b, pr.wfns, method = "obuchowski"), only)
  expect_error(roc.test(list(pr.s100b, pr.wfns), method = "delong", paired = TRUE), only)
  expect_error(cov(list(prg.s100b, prg.wfns), method = "delong", paired = TRUE), only)
  expect_silent(roc.test(pr.s100b, pr.wfns, method = "bootstrap", boot.n = 10, paired = TRUE, progress = FALSE))
  expect_silent(cov(list(prg.s100b, prg.wfns), method = "boot", boot.n = 10, paired = TRUE, progress = FALSE))
  # The arguments of the other methods are not accepted
  expect_warning(roc.test(pr.s100b, pr.wfns, boot.n = 10, paired = TRUE, sensitivity = 0.9), "sensitivity")
  expect_warning(cov(pr.s100b, pr.wfns, boot.n = 10, paired = TRUE, reuse.auc = FALSE), "reuse.auc")
})

test_that("aupr, auprg and ROC curves are not compared with each other", {
  skip_on_cran()
  same <- "compares an 'aupr' object with another 'aupr' object"
  expect_error(roc.test(pr.s100b, prg.wfns), same)
  expect_error(roc.test(pr.s100b, r.wfns), same)
  expect_error(cov(pr.s100b, auc(r.wfns)), same)
  expect_error(roc.test(prg.s100b, pr.wfns), "compares an 'auprg' object with another 'auprg' object")
  expect_error(roc.test(r.s100b, pr.wfns), "'roc.test' cannot take an 'aupr' object for a ROC curve")
  expect_error(roc.test(auc(r.s100b), prg.wfns, paired = FALSE), "'roc.test' cannot take an 'auprg' object for a ROC curve")
  expect_error(cov(r.s100b, pr.wfns), "'cov' cannot take an 'aupr' object for a ROC curve")
  expect_error(cov(smooth(r.s100b), prg.wfns), "'cov' cannot take an 'auprg' object for a ROC curve")
  expect_error(cov(mc.uv.ovo, pr.wfns), "'cov' cannot take an 'aupr' object for a ROC curve")
  for (fun in c("auc", "ci.auc", "ci.se", "ci.sp", "ci.coords", "ci.thresholds")) {
    expect_error(get(fun)(pr.wfns), sprintf("'%s' cannot take an 'aupr' object for a ROC curve", fun), fixed = TRUE)
  }
  # without a response
  expect_equal(as.numeric(auc(controls = r.s100b$controls, cases = r.s100b$cases)), as.numeric(r.s100b$auc))
  expect_equal(as.numeric(ci.auc(controls = r.s100b$controls, cases = r.s100b$cases)), as.numeric(ci.auc(r.s100b)))
  expect_error(
    power.roc.test(ncontrols = 10, ncases = 10, auc = pr.wfns),
    "'power.roc.test' cannot take an 'aupr' object for a ROC curve"
  )
  same.class <- "can only be compared with objects of the same class"
  expect_error(roc.test(list(pr.s100b, prg.wfns)), same.class)
  expect_error(roc.test(list(r.s100b, pr.wfns)), same.class)
  expect_error(cov(list(pr.s100b, auc(r.wfns))), same.class)
})

test_that("roc.test and cov of aupr validate their arguments", {
  skip_on_cran()
  expect_error(roc.test(pr.s100b, pr.wfns, conf.level = 95, paired = TRUE), "conf.level")
  expect_error(roc.test(pr.s100b, pr.wfns, boot.n = -1, paired = TRUE), "boot.n")
  expect_error(roc.test(pr.s100b, pr.wfns, alternative = "both", paired = TRUE))
  unpaired <- aupr(roc(aSAH$outcome[1:100], aSAH$s100b[1:100], quiet = TRUE))
  expect_error(roc.test(unpaired, pr.wfns, paired = TRUE), "cannot be applied to unpaired ROC curves")
  expect_message(ht <- roc.test(unpaired, pr.wfns, boot.n = 10), "Setting paired: FALSE")
  expect_identical(ht$method, "Bootstrap test for two PR curves")
})

test_that("roc.test and cov of two perfect curves warn", {
  skip_on_cran()
  perfect <- aupr(roc(c(0, 0, 0, 1, 1), 1:5, quiet = TRUE))
  expect_warning(ht <- roc.test(perfect, perfect, boot.n = 10, paired = TRUE), "misleading")
  expect_identical(ht$p.value, 1)
  expect_warning(covariance <- cov(perfect, perfect, boot.n = 10, paired = TRUE), "misleading")
  expect_equal(covariance, 0)
})

test_that("are.paired works with aupr and auprg objects", {
  expect_true(are.paired(pr.s100b, pr.wfns))
  expect_true(are.paired(prg.s100b, pr.wfns))
  expect_true(are.paired(pr.s100b, r.wfns))
  expect_true(are.paired(r.s100b, prg.wfns))
  expect_true(are.paired(auc(r.s100b), prg.wfns))
  unpaired <- roc(aSAH$outcome[1:100], aSAH$s100b[1:100], quiet = TRUE)
  expect_false(are.paired(aupr(unpaired), pr.wfns))
  paired <- are.paired(pr.s100b, pr.wfns, return.paired.rocs = TRUE)
  expect_s3_class(attr(paired, "roc1"), "roc")
  expect_s3_class(attr(paired, "roc2"), "roc")
})

test_that("cov of aupr warns about areas on different scales, roc.test compares them on one scale", {
  skip_on_cran()
  inconsistent <- "use percent inconsistently"
  expect_no_warning(roc.test(aupr(r.s100b.percent), pr.wfns, boot.n = 10, paired = TRUE))
  expect_warning(cov(aupr(r.s100b.percent), pr.wfns, boot.n = 10, paired = TRUE), inconsistent)
  expect_no_warning(roc.test(list(aupr(r.s100b.percent), pr.wfns), boot.n = 10, paired = TRUE))
  expect_warning(cov(list(aupr(r.s100b.percent), pr.wfns), boot.n = 10, paired = TRUE), inconsistent)
})

test_that("roc.test and cov of aupr work with weights", {
  skip_on_cran()
  weights <- 1 + (seq_len(113) %% 4) / 2
  weighted.s100b <- aupr(roc(aSAH$outcome, aSAH$s100b, weights = weights, quiet = TRUE))
  weighted.wfns <- aupr(roc(aSAH$outcome, aSAH$wfns, weights = weights, quiet = TRUE))
  expect_message(ht <- roc.test(weighted.s100b, weighted.wfns, boot.n = 10), "Setting paired: TRUE")
  expect_equal(ht$estimate, c("AUPR of roc1" = 0.6862839853550, "AUPR of roc2" = 0.6785962101609))
  # Different weights: not paired
  expect_warning(ht <- roc.test(weighted.s100b, pr.wfns, boot.n = 10), "different observation weights")
  expect_identical(ht$method, "Bootstrap test for two PR curves")
  expect_error(cov(weighted.s100b, pr.wfns, paired = TRUE), "different observation weights")
})

test_that("roc.test of a list of aupr returns the bare curves, as for a pair", {
  t <- roc.test(list(aupr(r.s100b), aupr(r.wfns), aupr(r.ndka)), boot.n = 10)
  for (curve in t$rocs) {
    expect_null(curve$auc)
  }
})
