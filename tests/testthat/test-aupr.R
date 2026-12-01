library(pROC)
data(aSAH)

context("aupr")

r.wfns.swapped <- roc(aSAH$outcome, aSAH$wfns, levels = c("Poor", "Good"), quiet = TRUE)
r.ndka.wrong <- roc(aSAH$outcome, aSAH$ndka, direction = ">", quiet = TRUE)
# The two examples of the authors of the PRG curve (the second one as ranks)
prg.labels <- c(1, 1, 0, 0, 1, 0)
r.prg.example1 <- roc(prg.labels, c(0.8, 0.8, 0.6, 0.4, 0.4, 0.2), quiet = TRUE)
r.prg.example2 <- roc(prg.labels, c(5, 4, 4, 3, 2, 1), quiet = TRUE)
# 200 observations on 5 values
ties.labels <- rep(c(0, 1, 0, 0, 1, 0, 1, 0), 25)
r.ties <- roc(ties.labels, (seq_len(200) * 7) %% 4 + ties.labels * ((seq_len(200) %% 3) > 0), quiet = TRUE)
# 5 cases and 300 controls
r.rare <- roc(rep(c(1, 0), c(5, 300)), c(250, 300, 120, 290, 200, seq_len(300)), quiet = TRUE)
pr.weights <- 1 + (seq_len(113) %% 4) / 2

test_that("aupr is the continuous interpolation of PRROC", {
  # PRROC 1.4: pr.curve()$auc.integral
  expect_equal(as.numeric(aupr(r.wfns)), 0.7087640999428)
  expect_equal(as.numeric(aupr(r.s100b)), 0.6868631283838)
  expect_equal(as.numeric(aupr(r.ndka)), 0.4760086866506)
  expect_equal(as.numeric(aupr(r.wfns.swapped)), 0.8842018520062)
  expect_equal(as.numeric(aupr(r.ndka.wrong)), 0.3143709275809)
  expect_equal(as.numeric(aupr(r.prg.example1)), 0.8759021353138)
  expect_equal(as.numeric(aupr(r.prg.example2)), 0.7761219898462)
  expect_equal(as.numeric(aupr(r.ties)), 0.7261955031398)
  expect_equal(as.numeric(aupr(r.rare)), 0.1458407076754)
})

test_that("auprg is the area of the authors' prg.R", {
  # calc_auprg(create_prg_curve()) of https://github.com/meeliskull/prg
  expect_equal(as.numeric(auprg(r.wfns)), 0.7460704846089)
  expect_equal(as.numeric(auprg(r.s100b)), 0.5678616990049)
  expect_equal(as.numeric(auprg(r.ndka)), 0.2938566877697)
  expect_equal(as.numeric(auprg(r.wfns.swapped)), 0.5499432614295)
  expect_equal(as.numeric(auprg(r.ndka.wrong)), -0.2965096995700)
  expect_equal(as.numeric(auprg(r.prg.example1)), 0.7083333333333)
  expect_equal(as.numeric(auprg(r.prg.example2)), 0.375)
  expect_equal(as.numeric(auprg(r.ties)), 0.6444616915423)
  expect_equal(as.numeric(auprg(r.rare)), 0.9679917052469)
})

test_that("aupr and auprg of extreme curves", {
  perfect <- roc(c(0, 0, 0, 1, 1), 1:5, quiet = TRUE)
  expect_equal(as.numeric(aupr(perfect)), 1)
  expect_equal(as.numeric(auprg(perfect)), 1)
  worst <- roc(c(0, 0, 0, 1, 1), 1:5, direction = ">", quiet = TRUE)
  expect_equal(as.numeric(aupr(worst)), 0.2337615643508) # PRROC
  expect_equal(as.numeric(auprg(worst)), -0.75) # prg.R
})

test_that("aupr and auprg work with percent", {
  expect_equal(as.numeric(aupr(r.wfns.percent)), 70.87640999428)
  expect_equal(as.numeric(auprg(r.wfns.percent)), 74.60704846089)
  expect_equal(as.numeric(auprg(roc(aSAH$outcome, aSAH$ndka, direction = ">", percent = TRUE, quiet = TRUE))), -29.65096995700)
})

test_that("aupr and auprg ignore the partial AUC of the curve", {
  expect_equal(as.numeric(aupr(r.wfns.partial1)), as.numeric(aupr(r.wfns)))
  expect_equal(as.numeric(auprg(r.wfns.partial1)), as.numeric(auprg(r.wfns)))
  expect_equal(as.numeric(aupr(r.s100b.percent.partial2)), as.numeric(aupr(r.s100b.percent)))
  expect_equal(as.numeric(auprg(r.s100b.percent.partial2)), as.numeric(auprg(r.s100b.percent)))
})

test_that("aupr and auprg have no partial area", {
  expect_error(aupr(r.wfns, partial.auc = c(1, 0.9)), "unused argument")
  expect_error(auprg(r.wfns, partial.auc = c(1, 0.9)), "unused argument")
})

test_that("aupr and auprg work with weights", {
  # PRROC 1.4: pr.curve(x, x, weights.class0 = w * cases, weights.class1 = w * controls)
  r.wfns.weighted <- roc(aSAH$outcome, aSAH$wfns, weights = pr.weights, quiet = TRUE)
  r.s100b.weighted <- roc(aSAH$outcome, aSAH$s100b, weights = pr.weights, quiet = TRUE)
  expect_equal(as.numeric(aupr(r.wfns.weighted)), 0.6785962101609)
  expect_equal(as.numeric(aupr(r.s100b.weighted)), 0.6862839853550)
  # Whole-number weights, with zeros: the areas of the replicated observations
  counts <- rep(c(1, 2, 0, 3), length.out = 113)
  for (marker in c("wfns", "s100b", "ndka")) {
    weighted <- roc(aSAH$outcome, aSAH[[marker]], weights = counts, quiet = TRUE)
    replicated <- roc(rep(aSAH$outcome, counts), rep(aSAH[[marker]], counts), quiet = TRUE)
    expect_equal(as.numeric(aupr(weighted)), as.numeric(aupr(replicated)))
    expect_equal(as.numeric(auprg(weighted)), as.numeric(auprg(replicated)))
    # The areas do not depend on the scale of the weights
    halved <- roc(aSAH$outcome, aSAH[[marker]], weights = counts / 2, quiet = TRUE)
    expect_equal(as.numeric(aupr(halved)), as.numeric(aupr(replicated)))
    expect_equal(as.numeric(auprg(halved)), as.numeric(auprg(replicated)))
  }
})

test_that("aupr and auprg objects mirror auc objects", {
  pr <- aupr(r.wfns.percent)
  expect_s3_class(pr, "aupr", exact = TRUE)
  expect_true(is.numeric(pr))
  expect_false(inherits(pr, "auc"))
  expect_true(attr(pr, "percent"))
  expect_identical(attr(pr, "roc"), roc_utils_bare_curve(r.wfns.percent))
  prg <- auprg(r.wfns)
  expect_s3_class(prg, "auprg", exact = TRUE)
  expect_false(attr(prg, "percent"))
  expect_identical(attr(prg, "roc"), roc_utils_bare_curve(r.wfns))
})

test_that("aupr and auprg are not taken as an AUC", {
  expect_error(power.roc.test(aupr(r.wfns), ncases = 41, ncontrols = 72), "no applicable method")
  expect_error(power.roc.test(auprg(r.wfns), ncases = 41, ncontrols = 72), "no applicable method")
})

test_that("aupr and auprg work with curves built from cases and controls", {
  r <- roc(controls = aSAH$s100b[aSAH$outcome == "Good"], cases = aSAH$s100b[aSAH$outcome == "Poor"], quiet = TRUE)
  expect_equal(as.numeric(aupr(r)), as.numeric(aupr(r.s100b)))
  expect_equal(as.numeric(auprg(r)), as.numeric(auprg(r.s100b)))
  expect_output(print(aupr(r)), "Area under the PR curve: 0.6869 (prevalence 0.3628)", fixed = TRUE)
})

test_that("aupr and auprg work with an unused level of an ordered predictor", {
  unused <- factor(aSAH$wfns, levels = c(1, 2, "2.5", 3, 4, 5), ordered = TRUE)
  r <- roc(aSAH$outcome, unused, quiet = TRUE)
  expect_equal(as.numeric(aupr(r)), as.numeric(aupr(r.wfns)))
  expect_equal(as.numeric(auprg(r)), as.numeric(auprg(r.wfns)))
})

test_that("aupr does not depend on the scale of the weights", {
  for (scale in c(1e-200, 1e150)) {
    scaled <- roc(aSAH$outcome, aSAH$ndka, weights = rep(scale, 113), quiet = TRUE)
    expect_equal(as.numeric(aupr(scaled)), as.numeric(aupr(r.ndka)))
  }
})

test_that("aupr and auprg are NA without cases or controls", {
  # roc() refuses such data: only a modified curve has an empty class
  no.cases <- no.controls <- r.wfns
  no.cases$cases <- no.cases$cases[0]
  no.controls$controls <- no.controls$controls[0]
  expect_identical(as.numeric(aupr(no.cases)), NA_real_)
  expect_identical(as.numeric(aupr(no.controls)), NA_real_)
  expect_identical(as.numeric(auprg(no.cases)), NA_real_)
  expect_identical(as.numeric(auprg(no.controls)), NA_real_)
})

test_that("aupr and auprg have no method for smoothed and multiclass curves", {
  expect_error(aupr(smooth(r.s100b)), "no applicable method")
  expect_error(auprg(smooth(r.s100b)), "no applicable method")
  expect_error(aupr(multiclass.roc(mc.response, mc.marker, quiet = TRUE)), "no applicable method")
  expect_error(auprg(multiclass.roc(mc.response, mc.marker, quiet = TRUE)), "no applicable method")
})

test_that("Ops and Math drop the attributes of aupr and auprg", {
  pr <- aupr(r.wfns)
  prg <- auprg(r.wfns)
  expect_identical(pr * 2, as.numeric(pr) * 2)
  expect_identical(2 * prg, 2 * as.numeric(prg))
  expect_identical(-prg, -as.numeric(prg))
  expect_identical(pr - prg, as.numeric(pr) - as.numeric(prg))
  expect_identical(pr - auc(r.wfns), as.numeric(pr) - as.numeric(auc(r.wfns)))
  expect_identical(sqrt(pr), sqrt(as.numeric(pr)))
  expect_identical(round(prg, 2), round(as.numeric(prg), 2))
})

test_that("print shows the level of the cases and the prevalence", {
  expect_output(print(aupr(r.wfns)), "Area under the PR curve: 0.7088 (cases: 'Poor', prevalence 0.3628)", fixed = TRUE)
  expect_output(print(auprg(r.wfns)), "Area under the PRG curve: 0.7461 (cases: 'Poor', prevalence 0.3628)", fixed = TRUE)
  expect_output(print(aupr(r.wfns.swapped)), "Area under the PR curve: 0.8842 (cases: 'Good', prevalence 0.6372)", fixed = TRUE)
  expect_output(print(aupr(r.wfns.percent), digits = 3), "Area under the PR curve: 70.9% (cases: 'Poor', prevalence 36.3%)", fixed = TRUE)
  expect_output(
    print(auprg(roc(aSAH$outcome, aSAH$ndka, direction = ">", percent = TRUE, quiet = TRUE))),
    "Area under the PRG curve: -29.65% (cases: 'Poor', prevalence 36.28%)",
    fixed = TRUE
  )
  # With weights, the weighted share of the cases
  weighted <- roc(aSAH$outcome, aSAH$wfns, weights = pr.weights, quiet = TRUE)
  expect_output(print(aupr(weighted)), "Area under the PR curve: 0.6786 (cases: 'Poor', prevalence 0.362)", fixed = TRUE)
})

test_that("the aupr and auprg stored in a CI print and error clearly where a curve is needed", {
  pr <- attr(ci.aupr(r.s100b, boot.n = 10), "aupr")
  prg <- attr(ci.auprg(r.s100b, boot.n = 10), "auprg")
  expect_identical(capture.output(print(pr)), paste0("Area under the PR curve: ", signif(pr, 4)))
  expect_identical(capture.output(print(prg)), paste0("Area under the PRG curve: ", signif(prg, 4)))
  expect_error(ci(pr), "no ROC curve")
  expect_error(var(prg), "no ROC curve")
  expect_error(cov(pr, aupr(r.wfns)), "no ROC curve")
  expect_error(roc.test(aupr(r.wfns), pr), "no ROC curve")
  expect_error(roc.test(prg), "no ROC curve")
  expect_error(roc.test(list(pr, aupr(r.wfns))), "no ROC curve")
  expect_error(cov(list(pr, aupr(r.wfns))), "no ROC curve")
  pdf(NULL)
  on.exit(dev.off())
  expect_error(plot(pr), "no ROC curve")
})
