library(pROC)
data(aSAH)

context("roc.test")

# define variables shared among multiple tests here
roc.test_env <- environment()

test_that("roc.test works", {
  roc.test_env$t1 <- roc.test(r.wfns, r.s100b)
  roc.test_env$t2 <- roc.test(r.wfns, r.ndka)
  roc.test_env$t3 <- roc.test(r.ndka, r.s100b)
  expect_is(t1, "htest")
  expect_is(t2, "htest")
  expect_is(t3, "htest")
})


test_that("DeLong roc.test works when curves are identical", {
  t4 <- roc.test(r.wfns, r.wfns)
  expect_is(t4, "htest")
  expect_equal(t4$p.value, 1)
  expect_equal(t4$statistic, c(Z = 0))
})


test_that("roc.test statistic and p are as expected with defaults", {
  expect_equal(t1$statistic, c(Z = 2.20898359144091))
  expect_equal(t1$p.value, 0.0271757822291882)
  expect_equal(t1$conf.int[[1]], 0.0104061769564846)
  expect_equal(t1$conf.int[[2]], 0.174214419249478)
  expect_match(t1$method, "DeLong")
  expect_match(t1$method, "correlated")
  expect_identical(t1$alternative, "two.sided")
  expect_identical(attr(t1$conf.int, "conf.level"), 0.95)

  expect_equal(t2$statistic, c(Z = 2.79777591868904))
  expect_equal(t2$p.value, 0.00514557970691098)
  expect_equal(t2$conf.int[[1]], 0.0634011709339876)
  expect_equal(t2$conf.int[[2]], 0.3600405634833566)
  expect_match(t2$method, "DeLong")
  expect_match(t2$method, "correlated")
  expect_identical(t2$alternative, "two.sided")
  expect_identical(attr(t2$conf.int, "conf.level"), 0.95)

  expect_equal(t3$statistic, c(Z = -1.39077002573558))
  expect_equal(t3$p.value, 0.164295175223054)
  expect_equal(t3$conf.int[[1]], -0.2876917446341914)
  expect_equal(t3$conf.int[[2]], 0.0488706064228094)
  expect_match(t3$method, "DeLong")
  expect_match(t3$method, "correlated")
  expect_identical(t3$alternative, "two.sided")
  expect_identical(attr(t3$conf.int, "conf.level"), 0.95)
})

test_that("paired DeLong conf.int is on the percent scale of percent curves", {
  t1p <- roc.test(r.wfns.percent, r.s100b.percent)
  expect_equal(t1p$conf.int[1:2], t1$conf.int[1:2] * 100)
  expect_identical(attr(t1p$conf.int, "conf.level"), 0.95)
  expect_equal(t1p$statistic, t1$statistic)
})

test_that("roc.test of a percent and a fraction curve tests the difference of their AUCs", {
  skip_slow()
  # The estimates are on the scale of their curve, the CI on the scale of roc1.
  # No warning about the scales: the AUC specifications are compared on fractions
  expect_same_test <- function(mixed, fraction, scale) {
    expect_equal(mixed$statistic, fraction$statistic)
    expect_equal(mixed$p.value, fraction$p.value)
    expect_equal(unname(mixed$estimate), unname(fraction$estimate) * scale)
    expect_equal(as.numeric(mixed$conf.int), as.numeric(fraction$conf.int) * scale[1])
  }
  for (scale in list(c(100, 1), c(1, 100))) {
    rocs <- list(r.s100b, r.ndka, r.wfns)
    mixed.rocs <- list(
      if (scale[1] == 100) r.s100b.percent else r.s100b,
      if (scale[2] == 100) r.ndka.percent else r.ndka,
      r.wfns.percent
    )
    smoothed <- lapply(rocs[1:2], smooth)
    mixed.smoothed <- lapply(mixed.rocs[1:2], smooth)
    for (paired in c(TRUE, FALSE)) {
      set.seed(42)
      fraction <- roc.test(rocs[[1]], rocs[[2]], method = "bootstrap", boot.n = 20, paired = paired)
      set.seed(42)
      expect_no_warning(
        mixed <- roc.test(mixed.rocs[[1]], mixed.rocs[[2]], method = "bootstrap", boot.n = 20, paired = paired)
      )
      expect_same_test(mixed, fraction, scale)
      fraction <- roc.test(smoothed[[1]], smoothed[[2]], method = "ml", paired = paired)
      expect_no_warning(
        mixed <- roc.test(mixed.smoothed[[1]], mixed.smoothed[[2]], method = "ml", paired = paired)
      )
      expect_same_test(mixed, fraction, scale)
      expect_no_warning(
        mixed <- roc.test(mixed.smoothed, method = "ml", paired = paired)
      )
      expect_same_test(mixed, roc.test(smoothed, method = "ml", paired = paired), scale)
      if (!paired) {
        # Independent curves: their own AUCs
        expect_identical(unname(mixed$estimate), vapply(mixed.smoothed, function(curve) as.numeric(curve$auc), numeric(1)))
      }
      for (method in c("delong", "bootstrap")) {
        set.seed(42)
        fraction <- roc.test(rocs, contrast = c(1, -0.5, -0.5), method = method, boot.n = 20, paired = paired)
        set.seed(42)
        expect_no_warning(
          mixed <- roc.test(mixed.rocs, contrast = c(1, -0.5, -0.5), method = method, boot.n = 20, paired = paired)
        )
        expect_same_test(mixed, fraction, c(scale, 100))
      }
    }
  }
  # The partial AUC of each curve, on its own scale
  partial <- list(r.s100b.partial1, r.ndka.partial1)
  mixed.partial <- list(r.s100b.percent.partial1, r.ndka.partial1)
  set.seed(42)
  fraction <- roc.test(partial[[1]], partial[[2]], boot.n = 20)
  set.seed(42)
  expect_no_warning(mixed <- roc.test(mixed.partial[[1]], mixed.partial[[2]], boot.n = 20))
  expect_same_test(mixed, fraction, c(100, 1))
  set.seed(42)
  expect_no_warning(mixed <- roc.test(mixed.partial, boot.n = 20))
  expect_same_test(mixed, fraction, c(100, 1))
})

test_that("roc.test of a curve against itself on the other scale finds no difference", {
  skip_on_cran()
  # The percent curve (100 * k / n) is not 100 times the fraction curve in
  # floating point: the tests convert it from its observations
  r <- roc(aSAH$outcome, aSAH$age, quiet = TRUE)
  r.percent <- roc(aSAH$outcome, aSAH$age, percent = TRUE, quiet = TRUE)
  for (rocs in list(list(r, r.percent), list(r.percent, r))) {
    for (ht in list(
      roc.test(rocs[[1]], rocs[[2]], method = "bootstrap", boot.n = 20, paired = TRUE),
      roc.test(rocs, method = "bootstrap", boot.n = 20, paired = TRUE),
      roc.test(aupr(rocs[[1]]), aupr(rocs[[2]]), boot.n = 20, paired = TRUE),
      roc.test(smooth(rocs[[1]], method = "density"), smooth(rocs[[2]], method = "density"), boot.n = 20, paired = TRUE)
    )) {
      expect_identical(unname(ht$statistic), 0)
      expect_identical(ht$p.value, 1)
    }
  }
})

test_that("roc.test of an undefined corrected partial AUC is NA on percent curves too", {
  for (scale in c(1, 100)) {
    below <- roc(aSAH$outcome, aSAH$s100b, direction = ">", percent = scale == 100, quiet = TRUE)
    expect_warning(
      undefined <- auc(below, partial.auc = c(1, 0.8) * scale, partial.auc.correct = TRUE),
      "correction not defined"
    )
    defined <- auc(r.ndka, partial.auc = c(1, 0.8), partial.auc.correct = TRUE)
    for (ht in list(roc.test(undefined, defined, boot.n = 10), roc.test(list(undefined, defined), boot.n = 10))) {
      expect_identical(unname(ht$statistic), NA_real_)
      expect_identical(ht$p.value, NA_real_)
      expect_identical(as.numeric(ht$conf.int), c(NA_real_, NA_real_))
    }
  }
})

test_that("sensitivity and specificity tests find a level that is a point of a percent curve", {
  # 100 * k / n divided by 100 is not always k / n (here for 3 and 52 of the
  # 72 controls, 12 and 24 of the 41 cases): the curves are read on their scale
  for (k in c(3, 52)) {
    specificity <- 100 * k / 72
    expect_true(specificity %in% r.ndka.percent$specificities)
    t.sp <- roc.test(r.s100b.percent, r.ndka.percent, method = "specificity", specificity = specificity, boot.n = 2)
    expect_identical(unname(t.sp$estimate), c(
      coords(r.s100b.percent, specificity, input = "specificity", ret = "sensitivity")[1, 1],
      coords(r.ndka.percent, specificity, input = "specificity", ret = "sensitivity")[1, 1]
    ))
  }
  for (k in c(12, 24)) {
    sensitivity <- 100 * k / 41
    expect_true(sensitivity %in% r.ndka.percent$sensitivities)
    t.se <- roc.test(r.s100b.percent, r.ndka.percent, method = "sensitivity", sensitivity = sensitivity, boot.n = 2)
    expect_identical(unname(t.se$estimate), c(
      coords(r.s100b.percent, sensitivity, input = "sensitivity", ret = "specificity")[1, 1],
      coords(r.ndka.percent, sensitivity, input = "sensitivity", ret = "specificity")[1, 1]
    ))
  }
})

test_that("roc.test of sensitivity or specificity takes curves on the same scale", {
  set.seed(42)
  fraction <- roc.test(r.s100b, r.ndka, method = "specificity", specificity = 0.9, boot.n = 20)
  set.seed(42)
  percent <- roc.test(r.s100b.percent, r.ndka.percent, method = "specificity", specificity = 90, boot.n = 20)
  expect_equal(percent$statistic, fraction$statistic)
  expect_equal(unname(percent$estimate), unname(fraction$estimate) * 100)
  expect_equal(as.numeric(percent$conf.int), as.numeric(fraction$conf.int) * 100)
  expect_error(roc.test(r.s100b, r.ndka.percent, method = "specificity", specificity = 0.9, boot.n = 20), "same scale")
  expect_error(roc.test(r.s100b.percent, r.ndka, method = "sensitivity", sensitivity = 90, boot.n = 20), "same scale")
})

test_that("roc.test checks conf.level when the method is selected automatically", {
  skip_on_cran()
  expect_error(roc.test(r.wfns, r.s100b, conf.level = 2), "conf.level must be between 0 and 1")
  expect_error(roc.test(r.wfns, r.s100b, conf.level = "0.9"), "conf.level must be numeric")
  expect_error(roc.test(aSAH$outcome, aSAH$wfns, aSAH$s100b, conf.level = 2), "conf.level must be between 0 and 1")
  expect_error(roc.test(r.wfns, r.s100b, method = "delong", conf.level = 2), "conf.level must be between 0 and 1")
  expect_error(roc.test(r.wfns, r.s100b, paired = FALSE, conf.level = 2), "conf.level must be between 0 and 1")
  expect_error(roc.test(r.s100b, r.ndka, method = "bootstrap", boot.n = 10, conf.level = 2), "conf.level must be between 0 and 1")
  expect_error(roc.test(r.s100b, r.ndka, method = "specificity", specificity = 0.9, boot.n = 10, conf.level = "0.9"), "conf.level must be numeric")
  # A logical is a number, as in t.test()
  expect_identical(as.numeric(roc.test(r.wfns, r.s100b, conf.level = TRUE)$conf.int), as.numeric(roc.test(r.wfns, r.s100b, conf.level = 1)$conf.int))
})

test_that("roc.test does not check conf.level for the tests that do not use it", {
  set.seed(42)
  for (conf.level in list(2, NA, "0.9")) {
    expect_is(roc.test(r.s100b, r.ndka, method = "venkatraman", boot.n = 10, conf.level = conf.level), "htest")
  }
})

test_that("two.sided roc.test produces identical p values when roc curves are reversed", {
  t1b <- roc.test(r.s100b, r.wfns)
  expect_equal(t1b$p.value, t1$p.value)
  expect_equal(t1b$statistic, -t1$statistic)

  t2b <- roc.test(r.ndka, r.wfns)
  expect_equal(t2b$p.value, t2$p.value)
  expect_equal(t2b$statistic, -t2$statistic)

  t3b <- roc.test(r.s100b, r.ndka)
  expect_equal(t3b$p.value, t3$p.value)
  expect_equal(t3b$statistic, -t3$statistic)
})

test_that("unpaired roc.test works", {
  # No warning: paired = FALSE is the user's decision
  expect_no_warning(roc.test_env$t1up <- roc.test(r.wfns, r.s100b, paired = FALSE))
  expect_no_warning(roc.test_env$t2up <- roc.test(r.wfns, r.ndka, paired = FALSE))
  expect_no_warning(roc.test_env$t3up <- roc.test(r.ndka, r.s100b, paired = FALSE))
})

test_that("unpaired roc.test statistic and p are as expected", {
  expect_equal(t1up$statistic, c(D = 1.43490640926908))
  expect_equal(t1up$p.value, 0.151313769072913)
  expect_equal(t1up$conf.int[[1]], -0.03377796696802099)
  expect_equal(t1up$conf.int[[2]], 0.21839856317398315)
  expect_identical(attr(t1up$conf.int, "conf.level"), 0.95)
  expect_null(t1up$parameter)
  expect_match(t1up$method, "DeLong")
  expect_identical(t1up$alternative, "two.sided")

  expect_equal(t2up$statistic, c(D = 3.10125096778969))
  expect_equal(t2up$p.value, 0.00192704888543429)
  expect_equal(t2up$conf.int[[1]], 0.07791509695192408)
  expect_equal(t2up$conf.int[[2]], 0.34552663746542012)
  expect_match(t2up$method, "DeLong")
  expect_identical(t2up$alternative, "two.sided")

  expect_equal(t3up$statistic, c(D = -1.55995743389685))
  expect_equal(t3up$p.value, 0.118769940514783)
  expect_equal(t3up$conf.int[[1]], -0.26944056975509384)
  expect_equal(t3up$conf.int[[2]], 0.03061943154371177)
  expect_match(t3up$method, "DeLong")
  expect_identical(t3up$alternative, "two.sided")
})

test_that("unpaired two.sided roc.test produces identical p values when roc curves are reversed", {
  t1upb <- roc.test(r.s100b, r.wfns, paired = FALSE)
  expect_equal(t1upb$p.value, t1up$p.value)
  expect_equal(t1upb$statistic, -t1up$statistic)

  t2upb <- roc.test(r.ndka, r.wfns, paired = FALSE)
  expect_equal(t2upb$p.value, t2up$p.value)
  expect_equal(t2upb$statistic, -t2up$statistic)

  t3upb <- roc.test(r.s100b, r.ndka, paired = FALSE)
  expect_equal(t3upb$p.value, t3up$p.value)
  expect_equal(t3upb$statistic, -t3up$statistic)
})


test_that("one-sided roc.test work and produce expected results", {
  t1gt <- roc.test(r.wfns, r.s100b, alternative = "greater")
  t1lt <- roc.test(r.wfns, r.s100b, alternative = "less")

  expect_equal(t1gt$statistic, t1$statistic)
  expect_equal(t1lt$statistic, t1$statistic)

  expect_equal(t1gt$p.value, 0.0135878911145941)
  expect_equal(t1lt$p.value, 0.986412108885406)

  expect_match(t1gt$method, "DeLong")
  expect_match(t1gt$method, "correlated")
  expect_identical(t1gt$alternative, "greater")
  expect_match(t1lt$method, "DeLong")
  expect_match(t1lt$method, "correlated")
  expect_identical(t1lt$alternative, "less")
})

test_that("unpaired one-sided roc.test work and produce expected results", {
  t1upgt <- roc.test(r.wfns, r.s100b, alternative = "greater", paired = FALSE)
  t1uplt <- roc.test(r.wfns, r.s100b, alternative = "less", paired = FALSE)

  expect_equal(t1upgt$statistic, t1up$statistic)
  expect_equal(t1uplt$statistic, t1up$statistic)

  expect_equal(t1upgt$p.value, 0.0756568845364565)
  expect_equal(t1uplt$p.value, 0.924343115463544)

  expect_match(t1upgt$method, "DeLong")
  expect_identical(t1upgt$alternative, "greater")
  expect_match(t1uplt$method, "DeLong")
  expect_identical(t1uplt$alternative, "less")
})

test_that("roc.formula works", {
  expect_silent(t1c <- roc.test(aSAH$outcome ~ aSAH$wfns + aSAH$s100b, quiet = TRUE)) # make sure silent is passed
  expect_equal(t1c$statistic, t1$statistic)
  expect_equal(t1c$p.value, t1$p.value)
  expect_match(t1$method, "DeLong")
  expect_match(t1$method, "correlated")
  expect_identical(t1$alternative, "two.sided")

  t1upc <- roc.test(aSAH$outcome ~ aSAH$wfns + aSAH$s100b, quiet = TRUE, paired = FALSE)
  expect_equal(t1upc$statistic, t1up$statistic)
  expect_equal(t1upc$p.value, t1up$p.value)
  expect_match(t1upc$method, "DeLong")
  expect_identical(t1upc$alternative, "two.sided")
})


test_that("roc.formula supports subset and na.omit", {
  skip_on_cran()
  check.only.items <- c("p.value", "statistic")

  expect_identical(
    roc.test(outcome ~ wfns + ndka, data = aSAH, subset = (gender == "Female"), quiet = TRUE)[check.only.items],
    roc.test(aSAH$outcome[aSAH$gender == "Female"], aSAH$wfns[aSAH$gender == "Female"], aSAH$ndka[aSAH$gender == "Female"], quiet = TRUE)[check.only.items]
  )

  # Generate missing values
  aSAH.missing <- aSAH
  aSAH.missing$wfns[1:20] <- NA
  aSAH.missing$ndka[1:20] <- NA
  expect_warning(roctest1 <- roc.test(outcome ~ wfns + ndka, data = aSAH.missing, na.action = na.omit, quiet = TRUE), "na.omit")
  roctest2 <- roc.test(aSAH$outcome[21:113], aSAH$wfns[21:113], aSAH$ndka[21:113], quiet = TRUE)
  expect_identical(
    roctest1[check.only.items],
    roctest2[check.only.items]
  )
  # na.fail should fail
  expect_error(roc.test(outcome ~ wfns + ndka, data = aSAH.missing, na.action = na.fail, quiet = TRUE))
  # weights should fail too
  expect_error(roc.test(outcome ~ wfns + ndka, data = aSAH, weights = seq_len(nrow(aSAH))), regexp = "weights are not supported")

  # Both na.action and subset
  expect_warning(roctest1 <- roc.test(outcome ~ wfns + ndka, data = aSAH.missing, na.action = na.omit, subset = (gender == "Female"), quiet = TRUE), "na.omit")
  roctest2 <- roc.test(aSAH$outcome[21:113][aSAH[21:113, ]$gender == "Female"], aSAH$wfns[21:113][aSAH[21:113, ]$gender == "Female"], aSAH$ndka[21:113][aSAH[21:113, ]$gender == "Female"], quiet = TRUE)
  expect_identical(
    roctest1[check.only.items],
    roctest2[check.only.items]
  )
})

test_that("paired tests don't work on unpaired curves", {
  skip_on_cran()
  # Make an unpaired ROC curve
  up.r.ndka <- roc(controls = aSAH$ndka[aSAH$outcome == "Good"], cases = aSAH$ndka[aSAH$outcome == "Poor"], quiet = TRUE)
  # unpaired by default
  t4 <- roc.test(r.wfns, up.r.ndka)
  expect_false(grepl("correlated", t4$method))
  # Shoud be an error:
  expect_error(roc.test(r.wfns, up.r.ndka, paired = TRUE))
})

test_that("one-sided roc.test work with direction='>' and produce expected results", {
  r.mwfns <- roc(aSAH$outcome, -as.numeric(aSAH$wfns))
  r.ms100b <- roc(aSAH$outcome, -aSAH$s100b)
  ## We already tested those before:
  # t1gt <- roc.test(r.wfns, r.s100b, alternative = "greater")
  # t1lt <- roc.test(r.wfns, r.s100b, alternative = "less")
  # Test with inverted direction
  m1gt <- roc.test(r.mwfns, r.ms100b, alternative = "greater")
  m1lt <- roc.test(r.mwfns, r.ms100b, alternative = "less")

  expect_equal(m1gt$statistic, t1$statistic)
  expect_equal(m1lt$statistic, t1$statistic)

  expect_equal(m1gt$p.value, 0.0135878911145941)
  expect_equal(m1lt$p.value, 0.986412108885406)
})

test_that("paired roc.test works with bootstrap", {
  skip_slow()
  ht <- roc.test(r.wfns, r.s100b, method = "bootstrap", boot.n = 12, paired = TRUE)
  expect_bootstrap_htest(ht)
  expect_equal(ht$alternative, "two.sided")
  expect_equal(ht$method, "Bootstrap test for two correlated ROC curves")
  expect_equal(unname(ht$parameter), c(12, 1))
})

test_that("unpaired roc.test works with bootstrap", {
  skip_slow()
  ht <- roc.test(r.s100b, r.wfns, method = "bootstrap", boot.n = 12, paired = FALSE)
  expect_bootstrap_htest(ht)
  expect_equal(ht$alternative, "two.sided")
  expect_equal(ht$method, "Bootstrap test for two ROC curves")
  expect_equal(unname(ht$parameter), c(12, 1))
})

test_that("paired, non stratified roc.test works with bootstrap", {
  skip_slow()
  ht <- roc.test(r.s100b, r.wfns, method = "bootstrap", boot.n = 12, paired = TRUE, boot.stratified = FALSE)
  expect_bootstrap_htest(ht)
  expect_equal(ht$alternative, "two.sided")
  expect_equal(ht$method, "Bootstrap test for two correlated ROC curves")
  expect_equal(unname(ht$parameter), c(12, 0))
})

test_that("unpaired, non stratified roc.test works with bootstrap", {
  skip_slow()
  ht <- roc.test(r.s100b, r.wfns, method = "bootstrap", boot.n = 12, paired = FALSE, boot.stratified = FALSE)
  expect_bootstrap_htest(ht)
  expect_equal(ht$alternative, "two.sided")
  expect_equal(ht$method, "Bootstrap test for two ROC curves")
  expect_equal(unname(ht$parameter), c(12, 0))
})

test_that("bootstrap roc.test works with mixed roc, auc and smooth.roc objects", {
  skip_slow()
  for (roc1 in list(r.s100b, auc(r.s100b), smooth(r.s100b), r.s100b.partial2, auc(r.s100b, partial.auc = c(.9, .99), partial.auc.focus = "se"))) {
    for (roc2 in list(r.wfns, auc(r.wfns), smooth(r.wfns), r.wfns.partial1, auc(r.wfns, partial.auc = c(0.9, 0.99)))) {
      n <- round(runif(1, 3, 9)) # keep boot.n small
      stratified <- sample(c(TRUE, FALSE), 1)
      paired <- sample(c(TRUE, FALSE), 1)
      alternative <- sample(c("two.sided", "less", "greater"), 1)
      suppressWarnings( # All sorts of warnings are expected
        ht <- roc.test(roc1, roc2,
          method = "bootstrap",
          boot.n = n, paired = paired, boot.stratified = stratified,
          alternative = alternative
        )
      )
      expect_bootstrap_htest(ht)
      expect_equal(ht$alternative, alternative)
      if (paired) {
        expect_equal(ht$method, "Bootstrap test for two correlated ROC curves")
      } else {
        expect_equal(ht$method, "Bootstrap test for two ROC curves")
      }
      expect_equal(unname(ht$parameter), c(n, as.integer(stratified)))
    }
  }
})

test_that("se/sp roc.test works with mixed roc, auc and smooth.roc objects", {
  skip_slow()
  for (roc1 in list(r.s100b, auc(r.s100b), smooth(r.s100b), r.s100b.partial2, auc(r.s100b, partial.auc = c(.9, .99), partial.auc.focus = "se"))) {
    for (roc2 in list(r.wfns, auc(r.wfns), smooth(r.wfns), r.wfns.partial1, auc(r.wfns, partial.auc = c(0.9, 0.99)))) {
      for (method in c("sensitivity", "specificity")) {
        n <- round(runif(1, 3, 9)) # keep boot.n small
        stratified <- sample(c(TRUE, FALSE), 1)
        paired <- sample(c(TRUE, FALSE), 1)
        alternative <- sample(c("two.sided", "less", "greater"), 1)
        suppressWarnings( # All sorts of warnings are expected
          ht <- roc.test(roc1, roc2,
            method = method,
            sensitivity = 0.8,
            specificity = 0.8,
            boot.n = n, paired = paired, boot.stratified = stratified,
            alternative = alternative
          )
        )
        expect_bootstrap_htest(ht)
        expect_equal(ht$alternative, alternative)
        if (paired) {
          expect_equal(ht$method, sprintf("%s test for two correlated ROC curves", tools::toTitleCase(method)))
        } else {
          expect_equal(ht$method, sprintf("%s test for two ROC curves", tools::toTitleCase(method)))
        }
        expect_equal(unname(ht$parameter), c(n, as.integer(stratified)))
      }
    }
  }
})

test_that("roc.test keeps the partial AUC of auc objects of smoothed curves", {
  skip_on_cran()
  a1 <- auc(smooth(r.s100b), partial.auc = c(1, .8))
  a2 <- auc(smooth(r.ndka), partial.auc = c(1, .8))
  s1 <- smooth(roc(aSAH$outcome, aSAH$s100b, quiet = TRUE, partial.auc = c(1, .8)))
  s2 <- smooth(roc(aSAH$outcome, aSAH$ndka, quiet = TRUE, partial.auc = c(1, .8)))
  set.seed(42)
  t.auc <- roc.test(a1, a2, boot.n = 10)
  set.seed(42)
  t.smooth <- roc.test(s1, s2, boot.n = 10)
  expect_equal(unname(t.auc$estimate), c(as.numeric(a1), as.numeric(a2)))
  expect_equal(t.auc$estimate, t.smooth$estimate)
  expect_equal(t.auc$statistic, t.smooth$statistic)
})

test_that("roc.test errors on curves smoothed with numeric densities", {
  skip_on_cran()
  set.seed(42)
  x <- seq(0, 1, length.out = 64)
  s1 <- smooth(r.s100b, method = "density", density.controls = dnorm(x, .2, .2), density.cases = dnorm(x, .5, .2))
  s2 <- smooth(r.ndka, method = "density", density.controls = dnorm(x, .2, .2), density.cases = dnorm(x, .4, .2))
  expect_error(roc.test(s1, s2, boot.n = 2), "smoothed with numeric density.controls and density.cases")
  expect_error(roc.test(list(s1, smooth(r.ndka))), "smoothed with numeric density")
})

test_that("roc.test errors on curves built from numeric densities", {
  skip_on_cran()
  set.seed(42)
  x <- seq(-4, 6, length.out = 64)
  d1 <- roc(density.controls = dnorm(x), density.cases = dnorm(x, 1))
  d2 <- roc(density.controls = dnorm(x), density.cases = dnorm(x, 2))
  expect_error(roc.test(d1, d2, boot.n = 2), "smoothed with numeric density.controls and density.cases")
  expect_error(roc.test(d1, boot.n = 2), "Cannot compute the statistic on ROC curves smoothed with numeric density", fixed = TRUE)
})

test_that("roc.test of one curve tests the AUC against 0.5", {
  ht <- roc.test(r.ndka)
  expect_s3_class(ht, "htest")
  expect_identical(ht$method, "DeLong's test for one ROC curve")
  expect_equal(ht$statistic, c(Z = 1.982004), tolerance = 1e-6)
  expect_equal(unname(ht$statistic), (as.numeric(r.ndka$auc) - 0.5) / sqrt(var(r.ndka)))
  expect_equal(ht$p.value, 0.04747875, tolerance = 1e-6)
  expect_equal(as.numeric(ht$conf.int), c(0.5012450, 0.7226710), tolerance = 1e-6)
  expect_identical(ht$null.value, c(AUC = 0.5))
  expect_equal(ht$estimate, c(AUC = 0.6119580), tolerance = 1e-6)
  expect_identical(ht$data.name, "r.ndka")
  expect_null(ht$roc2)
  # The standard deviation and the interval of the AUC are those of a
  # contrast on this curve alone in a list, which is tested against 0
  listed <- roc.test(list(r.ndka, r.s100b), contrast = c(1, 0))
  expect_equal(unname(ht$estimate - 0.5) / unname(ht$statistic), unname(listed$estimate[1] / listed$statistic))
  expect_equal(ht$conf.int, listed$conf.int)

  # One-sided, with a one-sided interval
  tg <- roc.test(r.ndka, alternative = "greater")
  expect_equal(tg$p.value, ht$p.value / 2)
  expect_equal(as.numeric(tg$conf.int), c(0.5190447, Inf), tolerance = 1e-6)
  expect_equal(roc.test(r.ndka, alternative = "less")$p.value, 1 - tg$p.value)

  # Percent: same test on the 0-100 scale
  tp <- roc.test(r.ndka.percent)
  expect_equal(tp$statistic, ht$statistic)
  expect_equal(tp$p.value, ht$p.value)
  expect_identical(tp$null.value, c(AUC = 50))
  expect_equal(as.numeric(tp$conf.int), as.numeric(ht$conf.int) * 100)

  # All the entry points
  ta <- roc.test(auc(r.ndka))
  expect_equal(ta$p.value, ht$p.value)
  expect_identical(ta$data.name, "auc(r.ndka)")
  td <- roc.test(aSAH$outcome, aSAH$ndka, quiet = TRUE)
  expect_equal(td$p.value, ht$p.value)
  expect_identical(td$data.name, "aSAH$ndka by aSAH$outcome (Good, Poor)")
  # An explicit NULL (a misspelled column) is not a one-curve test
  expect_error(roc.test(aSAH$outcome, aSAH$s100b, NULL), "Missing argument predictor2")
  expect_error(roc.test(aSAH$outcome, aSAH$s100b, predictor2 = NULL), "Missing argument predictor2")
  tf <- roc.test(outcome ~ ndka, aSAH, quiet = TRUE)
  expect_equal(tf$p.value, ht$p.value)
  expect_identical(tf$data.name, "ndka in aSAH by outcome (Good, Poor)")
  expect_error(roc.test(outcome ~ ndka + s100b + wfns, aSAH, quiet = TRUE), "1 or 2 predictors are required")
  expect_error(roc.test(outcome ~ cbind(ndka, s100b), aSAH, quiet = TRUE), "Wrong dimension for predictor1")
  # smooth = TRUE through the default method, with the AUC recomputed
  ts <- roc.test(aSAH$outcome, aSAH$ndka, smooth = TRUE, reuse.auc = FALSE, quiet = TRUE)
  expect_identical(ts$null.value, c("Smoothed AUC" = 0.5))
})

test_that("roc.test of one curve bootstraps partial AUC and smoothed curves", {
  skip_on_cran()
  ht <- roc.test(r.ndka.partial, boot.n = 10)
  expect_identical(ht$method, "Bootstrap test for one ROC curve")
  expect_identical(ht$parameter, c(boot.n = 10, boot.stratified = 1))
  expect_identical(names(ht$statistic), "D")
  # The area under the diagonal between specificities 1 and 0.9
  expect_equal(ht$null.value, c("pAUC (1-0.9 specificity)" = 0.005))
  expect_equal(ht$estimate, c("pAUC (1-0.9 specificity)" = as.numeric(r.ndka.partial$auc)))
  expect_equal(mean(ht$conf.int), as.numeric(r.ndka.partial$auc))

  corrected <- auc(r.ndka.percent, partial.auc = c(100, 90), partial.auc.correct = TRUE)
  ht <- roc.test(corrected, boot.n = 10)
  expect_equal(ht$null.value, c("Corrected pAUC (100-90 specificity)" = 50))

  ht <- roc.test(auc(r.ndka.percent, partial.auc = c(100, 90)), boot.n = 10)
  expect_equal(ht$null.value, c("pAUC (100-90 specificity)" = 0.5))

  ht <- roc.test(r.s100b.partial2, boot.n = 10)
  expect_equal(ht$null.value, c("pAUC (0.99-0.9 sensitivity)" = 0.09 * 0.055))

  ht <- roc.test(smooth(r.ndka), method = "bootstrap", boot.n = 10)
  expect_identical(ht$method, "Bootstrap test for one ROC curve")
  expect_identical(ht$null.value, c("Smoothed AUC" = 0.5))
  expect_s3_class(ht$roc1, "smooth.roc")
  # Smoothings without a maximum-likelihood fit are bootstrapped
  expect_identical(roc.test(smooth(r.ndka, method = "density"), boot.n = 10)$method, "Bootstrap test for one ROC curve")
})

test_that("roc.test of one binormal curve is a Wald test with the ML variance", {
  skip_on_cran()
  s <- smooth(r.ndka)
  ht <- roc.test(s)
  expect_identical(ht$method, "Wald test for one binormal ROC curve")
  expect_equal(ht$statistic, c(Z = 1.8820466), tolerance = 1e-6)
  expect_equal(unname(ht$statistic), (as.numeric(s$auc) - 0.5) / sqrt(var(s)))
  expect_equal(ht$p.value, 0.05982969, tolerance = 1e-6)
  expect_equal(as.numeric(ht$conf.int), c(0.4957329, 0.7104062), tolerance = 1e-6)
  expect_identical(ht$null.value, c("Smoothed AUC" = 0.5))
  expect_null(ht$parameter)
  expect_equal(roc.test(s, method = "ml")$p.value, ht$p.value)
  # As a contrast on this curve alone in a list, tested against 0
  listed <- roc.test(list(s, smooth(r.s100b)), contrast = c(1, 0), paired = FALSE)
  expect_equal(ht$conf.int, listed$conf.int)
  expect_equal(roc.test(smooth(r.ndka.percent))$statistic, ht$statistic)
  # Only for the full AUC of curves with a maximum-likelihood fit
  expect_error(roc.test(r.ndka, method = "ml"), "The ML method is only supported")
  expect_error(roc.test(smooth(r.ndka, method = "density"), method = "ml"), "The ML method is only supported")
  expect_error(roc.test(auc(s, partial.auc = c(1, 0.9)), method = "ml"), "The ML method is only supported")
  expect_identical(roc.test(auc(s, partial.auc = c(1, 0.9)), boot.n = 10)$method, "Bootstrap test for one ROC curve")

  skip_if_not_installed("mvtnorm")
  proper <- proper.ndka
  ht <- roc.test(proper, alternative = "greater")
  expect_identical(ht$method, "Wald test for one binormal ROC curve")
  expect_equal(unname(ht$statistic), (as.numeric(proper$auc) - 0.5) / sqrt(var(proper)))
})

test_that("roc.test of one curve refuses the methods that need two curves", {
  skip_on_cran()
  for (method in c("venkatraman", "sensitivity", "specificity")) {
    expect_error(roc.test(r.ndka, method = method), "requires two ROC curves")
  }
  # The errors of the two-curve test
  expect_error(roc.test(r.ndka.partial, method = "delong"), "DeLong's method is not supported for partial AUC", fixed = TRUE)
  expect_error(roc.test(smooth(r.ndka), method = "delong"), "DeLong's method is not supported for smoothed ROCs", fixed = TRUE)
  expect_error(roc.test(r.ndka, conf.level = 2), "conf.level must be between 0 and 1")
  # A list is a comparison
  expect_error(roc.test(list(r.ndka)), "Use roc.test(roc) to test a single curve", fixed = TRUE)
  # As t.test(x, paired = TRUE)
  expect_error(roc.test(r.ndka, paired = TRUE), "'roc2' is missing for paired test", fixed = TRUE)
  expect_error(roc.test(aSAH$outcome, aSAH$ndka, paired = TRUE, quiet = TRUE), "'roc2' is missing for paired test", fixed = TRUE)
  expect_error(roc.test(outcome ~ ndka, aSAH, paired = TRUE, quiet = TRUE), "'roc2' is missing for paired test", fixed = TRUE)
  expect_s3_class(roc.test(r.ndka, paired = FALSE), "htest")
})

test_that("roc.test of one perfect curve has a null variance", {
  perfect <- roc(c(0, 0, 1, 1), c(1, 2, 3, 4), quiet = TRUE)
  expect_warning(ht <- roc.test(perfect), "AUC == 1 is always 0")
  expect_identical(ht$statistic, c(Z = Inf))
  expect_identical(ht$p.value, 0)
})

test_that("roc.test of one curve at the null with zero variance gives 0, p = 1", {
  constant <- roc(c(0, 0, 0, 1, 1, 1), rep(1, 6), quiet = TRUE)
  ht <- roc.test(constant)
  expect_identical(ht$statistic, c(Z = 0))
  expect_identical(ht$p.value, 1)
  expect_equal(as.numeric(ht$conf.int), c(0.5, 0.5))
  expect_identical(roc.test(constant, alternative = "greater")$p.value, 0.5)
  expect_identical(roc.test(constant, alternative = "less")$p.value, 0.5)

  constant.percent <- roc(c(0, 0, 0, 1, 1, 1), rep(1, 6), percent = TRUE, quiet = TRUE)
  ht.pct <- roc.test(constant.percent)
  expect_identical(ht.pct$statistic, c(Z = 0))
  expect_identical(ht.pct$p.value, 1)

  ht.boot <- roc.test(constant, method = "bootstrap", boot.n = 10)
  expect_identical(ht.boot$statistic, c(D = 0))
  expect_identical(ht.boot$p.value, 1)

  constant.pa <- auc(constant, partial.auc = c(1, 0.8))
  ht.pa <- roc.test(constant.pa, boot.n = 10)
  expect_identical(ht.pa$statistic, c(D = 0))
  expect_identical(ht.pa$p.value, 1)

  constant.pac <- auc(constant, partial.auc = c(1, 0.8), partial.auc.correct = TRUE)
  ht.pac <- roc.test(constant.pac, boot.n = 10)
  expect_identical(ht.pac$statistic, c(D = 0))
  expect_identical(ht.pac$p.value, 1)
})

test_that("roc.test selects the bootstrap when only roc2 has a partial AUC", {
  skip_on_cran()
  set.seed(42)
  expect_warning(res.12 <- roc.test(r.ndka, r.s100b.partial1, boot.n = 10), "Different AUC specifications")
  set.seed(42)
  expect_warning(res.21 <- roc.test(r.s100b.partial1, r.ndka, boot.n = 10), "Different AUC specifications")
  expect_equal(res.12$method, res.21$method)
  expect_equal(res.12$statistic, -res.21$statistic)
})

test_that("roc.test returns the documented data.name", {
  t <- roc.test(r.wfns, r.s100b)
  expect_identical(t$data.name, "r.wfns and r.s100b")
  t <- roc.test(aSAH$outcome, aSAH$wfns, aSAH$s100b)
  expect_identical(t$data.name, t$data.names)
  t <- roc.test(outcome ~ wfns + s100b, aSAH)
  expect_identical(t$data.name, t$data.names)
  old <- options(warnPartialMatchDollar = TRUE)
  on.exit(options(old))
  expect_warning(capture.output(print(t)), NA)
})

test_that("sensitivity and specificity tests report the tested values as estimates", {
  set.seed(42)
  t.sp <- roc.test(r.ndka, r.s100b, method = "specificity", specificity = 0.8, boot.n = 2)
  expect_equal(unname(t.sp$estimate), c(
    coords(r.ndka, 0.8, input = "specificity", ret = "sensitivity")[1, 1],
    coords(r.s100b, 0.8, input = "specificity", ret = "sensitivity")[1, 1]
  ))
  expect_match(names(t.sp$estimate), "sensitivity of roc[12] at 0.8 specificity")
  t.se <- roc.test(r.ndka, r.s100b, method = "sensitivity", sensitivity = 0.8, boot.n = 2)
  expect_equal(unname(t.se$estimate), c(
    coords(r.ndka, 0.8, input = "sensitivity", ret = "specificity")[1, 1],
    coords(r.s100b, 0.8, input = "sensitivity", ret = "specificity")[1, 1]
  ))
})

test_that("interpolate = \"conservative\" gives the test of Pepe et al. (2009)", {
  # Their empirical curve is the distribution function of 1 - pv, where pv is
  # the proportion of the controls below a case (Result 1): "a
  # right-continuous step function". The curve of wfns has no point between
  # the specificities 0.51 and 0.79.
  fpr <- function(roc) 1 - vapply(roc$cases, function(y) mean(roc$controls < y), numeric(1))
  t.sp <- roc.test(r.s100b, r.wfns.num, method = "specificity", specificity = 0.6, interpolate = "conservative", boot.n = 10)
  expect_equal(unname(t.sp$estimate), c(mean(fpr(r.s100b) <= 0.4), mean(fpr(r.wfns.num) <= 0.4)))
  expect_equal(unname(t.sp$estimate), c(27, 27) / 41)
  # and its inverse: the lowest false positive rate with that sensitivity
  inverse <- function(roc, se) {
    rates <- fpr(roc)
    min(rates[vapply(rates, function(rate) mean(rates <= rate), numeric(1)) >= se])
  }
  t.se <- roc.test(r.s100b, r.wfns.num, method = "sensitivity", sensitivity = 0.7, interpolate = "conservative", boot.n = 10)
  expect_equal(unname(t.se$estimate), 1 - c(inverse(r.s100b, 0.7), inverse(r.wfns.num, 0.7)))
  # In every replicate too: a sensitivity at a point of a resampled curve is
  # a count of its 41 cases
  sensitivities <- vapply(1:20, bootstrap.test.replicate, numeric(2),
    roc1 = r.s100b, roc2 = r.wfns.num, stratified = TRUE, test = "sp", x = 0.6,
    pairing = NULL, smoothing.args = list(), interpolate = "conservative"
  )
  expect_equal(sensitivities * 41, round(sensitivities * 41))
  specificities <- vapply(1:20, bootstrap.test.replicate, numeric(2),
    roc1 = r.s100b, roc2 = r.wfns.num, stratified = TRUE, test = "se", x = 0.7,
    pairing = NULL, smoothing.args = list(), interpolate = "conservative"
  )
  expect_equal(specificities * 72, round(specificities * 72))
  # and these replicates give the standard error of the test
  set.seed(42)
  t.unpaired <- roc.test(r.s100b, r.wfns.num, method = "specificity", specificity = 0.6, interpolate = "conservative", paired = FALSE, boot.n = 20)
  set.seed(42)
  sensitivities <- vapply(1:20, bootstrap.test.replicate, numeric(2),
    roc1 = roc_utils_sort_for_resampling(r.s100b, TRUE), roc2 = roc_utils_sort_for_resampling(r.wfns.num, TRUE),
    stratified = TRUE, test = "sp", x = 0.6, pairing = NULL, smoothing.args = list(), interpolate = "conservative"
  )
  expect_equal(diff(t.unpaired$conf.int) / (2 * qnorm(0.975)), sd(sensitivities[1, ] - sensitivities[2, ]))

  skip_on_cran()
  expect_error(
    roc.test(r.s100b, r.wfns, method = "delong", interpolate = "conservative"),
    "'interpolate' is only available with method=\"sensitivity\" or \"specificity\".",
    fixed = TRUE
  )
  expect_error(roc.test(r.s100b, r.wfns, interpolate = "linear"), "'interpolate' is only available")
  expect_error(roc.test(r.s100b, r.wfns, method = "specificity", specificity = 0.6, interpolate = "step"))
})

test_that("roc.test data.name is a single string for long calls", {
  skip_on_cran()
  set.seed(42)
  t1 <- roc.test(
    roc(aSAH$outcome, aSAH$s100b, levels = c("Good", "Poor"), direction = "<", quiet = TRUE),
    roc(aSAH$outcome, aSAH$wfns, levels = c("Good", "Poor"), direction = "<", quiet = TRUE)
  )
  expect_length(t1$data.name, 1)
  expect_identical(t1$data.names, t1$data.name)
  expect_match(t1$data.name, "quiet = TRUE) and roc(aSAH$outcome, aSAH$wfns", fixed = TRUE)

  t2 <- roc.test(aSAH$outcome, aSAH$s100b * 1000 + aSAH$ndka * 0 + aSAH$age * 0, aSAH$ndka * 1000 + aSAH$s100b * 0 + aSAH$age * 0, quiet = TRUE)
  expect_length(t2$data.name, 1)
  expect_match(t2$data.name, "aSAH$s100b * 1000 + aSAH$ndka * 0 + aSAH$age * 0 and aSAH$ndka * 1000", fixed = TRUE)

  t3 <- roc.test(outcome ~ s100b + ndka, data = aSAH[aSAH$age > 0 & aSAH$gender %in% c("Male", "Female") & !is.na(aSAH$wfns), ], quiet = TRUE)
  expect_length(t3$data.name, 1)
  expect_match(t3$data.name, "in aSAH[aSAH$age > 0", fixed = TRUE)

  t4 <- roc.test(
    auc(roc(aSAH$outcome, aSAH$s100b, levels = c("Good", "Poor"), direction = "<", quiet = TRUE)),
    roc(aSAH$outcome, aSAH$wfns, levels = c("Good", "Poor"), direction = "<", quiet = TRUE)
  )
  expect_length(t4$data.name, 1)

  t5 <- roc.test(
    smooth(roc(aSAH$outcome, aSAH$s100b, levels = c("Good", "Poor"), direction = "<", quiet = TRUE)),
    smooth(roc(aSAH$outcome, aSAH$ndka, levels = c("Good", "Poor"), direction = "<", quiet = TRUE)),
    method = "bootstrap", boot.n = 10, progress = "none"
  )
  expect_length(t5$data.name, 1)

  t6 <- roc.test(aSAH$outcome, data.frame(s100b = aSAH$s100b, ndka = aSAH$ndka, check.names = FALSE, stringsAsFactors = FALSE), quiet = TRUE)
  expect_length(t6$data.name, 1)
  expect_match(t6$data.name, "s100b and ndka in data.frame(s100b = aSAH$s100b", fixed = TRUE)
})

test_that("bootstrap se/sp tests give D = 0 when the tested values never differ", {
  set.seed(42)
  # se = 1 at sp = 0 and sp = 1 at se = 0 in every resample: zero variance
  t <- roc.test(r.s100b, r.ndka, method = "specificity", specificity = 0, boot.n = 20, progress = "none")
  expect_equal(unname(t$statistic), 0)
  expect_equal(t$p.value, 1)
  t <- roc.test(r.s100b, r.ndka, method = "sensitivity", sensitivity = 0, boot.n = 20, progress = "none")
  expect_equal(unname(t$statistic), 0)
  expect_equal(t$p.value, 1)
  # unpaired
  t <- roc.test(r.s100b, r.ndka, method = "specificity", specificity = 0, paired = FALSE, boot.n = 20, progress = "none")
  expect_equal(unname(t$statistic), 0)
  expect_equal(t$p.value, 1)
})

test_that("DeLong roc.test with a single case or control returns NA", {
  resp <- c(0, 1, 0, 0) # 1 case, 3 controls
  r1 <- roc(resp, c(0.1, 0.25, 0.2, 0.3), direction = "<", quiet = TRUE) # AUC 2/3
  r2 <- roc(resp, c(0.3, 0.25, 0.1, 0.2), direction = "<", quiet = TRUE) # AUC 2/3
  r3 <- roc(resp, c(0.4, 0.5, 0.6, 0.9), direction = "<", quiet = TRUE) # AUC 1/3
  t12 <- roc.test(r1, r2)
  expect_true(is.na(t12$p.value))
  expect_true(is.na(t12$statistic))
  expect_true(is.na(roc.test(r1, r1)$p.value))
  expect_true(is.na(roc.test(r1, r3)$p.value))

  resp2 <- c(1, 0, 1, 1) # 1 control, 3 cases
  r4 <- roc(resp2, c(0.6, 0.65, 0.7, 0.8), direction = "<", quiet = TRUE)
  r5 <- roc(resp2, c(0.9, 0.65, 0.3, 0.7), direction = "<", quiet = TRUE)
  expect_true(is.na(roc.test(r4, r5)$p.value))

  # A single control: the 0/0 variance could round to +Inf (Z = 0, p = 1)
  resp3 <- c(0, 1, 1, 1, 1, 1, 1)
  rA <- roc(resp3, c(0.5, 0.1, 0.2, 0.6, 0.7, 0.8, 0.9), direction = "<", quiet = TRUE) # AUC 4/6
  rB <- roc(resp3, c(0.5, 0.1, 0.2, 0.3, 0.4, 0.45, 0.9), direction = "<", quiet = TRUE) # AUC 1/6
  rC <- roc(resp3, c(0.5, 0.15, 0.25, 0.65, 0.75, 0.85, 0.95), direction = "<", quiet = TRUE) # AUC 4/6
  for (paired in c(TRUE, FALSE)) {
    for (t in list(roc.test(rA, rB, paired = paired), roc.test(rA, rC, paired = paired))) {
      expect_true(is.na(t$statistic))
      expect_true(is.na(t$p.value))
    }
  }
})

test_that("roc.test default/formula give a clear error when roc() returns NaN", {
  skip_on_cran()
  d <- data.frame(
    y = c(0, 0, 0, 1, 1, 1),
    x1 = c(1, 2, Inf, 4, 5, 6),
    x2 = c(2, 1, 3, 5, 4, 6)
  )
  expect_error(expect_warning(roc.test(d$y, d$x1, d$x2, quiet = TRUE), "Infinite"), "roc\\(\\) returned NA or NaN")
  expect_error(expect_warning(roc.test(d$y, d$x2, d$x1, quiet = TRUE), "Infinite"), "roc\\(\\) returned NA or NaN")
  expect_error(expect_warning(roc.test(d$y, d[c("x1", "x2")], quiet = TRUE), "Infinite"), "roc\\(\\) returned NA or NaN")
  expect_error(expect_warning(roc.test(y ~ x1 + x2, d, quiet = TRUE), "Infinite"), "roc\\(\\) returned NA or NaN")
})

test_that("roc.test works on curves smoothed in roc() with a partial AUC", {
  skip_on_cran()
  r1 <- roc(aSAH$outcome, aSAH$s100b, smooth = TRUE, partial.auc = c(1, .8), partial.auc.focus = "se", partial.auc.correct = TRUE, quiet = TRUE)
  r2 <- roc(aSAH$outcome, aSAH$ndka, smooth = TRUE, partial.auc = c(1, .8), partial.auc.focus = "se", partial.auc.correct = TRUE, quiet = TRUE)
  s1 <- smooth(roc(aSAH$outcome, aSAH$s100b, partial.auc = c(1, .8), partial.auc.focus = "se", partial.auc.correct = TRUE, quiet = TRUE))
  s2 <- smooth(roc(aSAH$outcome, aSAH$ndka, partial.auc = c(1, .8), partial.auc.focus = "se", partial.auc.correct = TRUE, quiet = TRUE))
  set.seed(42)
  expected <- roc.test(s1, s2, boot.n = 10)
  set.seed(42)
  t.roc <- roc.test(r1, r2, boot.n = 10)
  set.seed(42)
  t.mixed <- expect_warning(roc.test(r1, s2, boot.n = 10), NA)
  set.seed(42)
  t.default <- roc.test(aSAH$outcome, aSAH$s100b, aSAH$ndka, smooth = TRUE, partial.auc = c(1, .8), partial.auc.focus = "se", partial.auc.correct = TRUE, boot.n = 10, quiet = TRUE)
  set.seed(42)
  t.formula <- roc.test(outcome ~ s100b + ndka, data = aSAH, smooth = TRUE, partial.auc = c(1, .8), partial.auc.focus = "se", partial.auc.correct = TRUE, boot.n = 10, quiet = TRUE)
  expect_equal(unname(expected$estimate), c(as.numeric(r1$auc), as.numeric(r2$auc)))
  for (t in list(t.roc, t.mixed, t.default, t.formula)) {
    expect_equal(unname(t$estimate), unname(expected$estimate))
    expect_equal(t$statistic, expected$statistic)
  }
})

test_that("unpaired DeLong roc.test compares D to the normal distribution", {
  # Hanley and McNeil (1983), Eqs. 1 and 3 with r = 0
  t <- roc.test(r.wfns, r.s100b, paired = FALSE)
  d <- (as.numeric(auc(r.wfns)) - as.numeric(auc(r.s100b))) / sqrt(var(r.wfns) + var(r.s100b))
  expect_equal(unname(t$statistic), d)
  expect_equal(t$p.value, 2 * pnorm(-abs(d)))
})

test_that("bootstrap conf.int is as expected", {
  skip_on_cran()
  set.seed(42)
  t <- roc.test(r.s100b, r.ndka, method = "bootstrap", boot.n = 100)
  expect_equal(as.numeric(t$conf.int), c(-0.05590307622403937, 0.29472421443542141))
  expect_identical(attr(t$conf.int, "conf.level"), 0.95)
  # Percent curves: the interval is on the percent scale
  set.seed(42)
  tp <- roc.test(r.s100b.percent, r.ndka.percent, method = "bootstrap", boot.n = 100)
  expect_equal(as.numeric(tp$conf.int), as.numeric(t$conf.int) * 100)
  set.seed(42)
  t <- roc.test(r.s100b, r.ndka, method = "specificity", specificity = 0.9, boot.n = 100)
  expect_equal(as.numeric(t$conf.int), c(-0.058269062927995996, 0.448512965367020400))
})

test_that("bootstrap conf.int inverts the test", {
  # Holds for every resample: the interval is d +/- z * se, and D = d / se
  for (args in list(
    list(method = "bootstrap"),
    list(method = "bootstrap", paired = FALSE),
    list(method = "specificity", specificity = 0.9),
    list(method = "sensitivity", sensitivity = 0.9, paired = FALSE)
  )) {
    for (alternative in c("two.sided", "less", "greater")) {
      t <- do.call(roc.test, c(list(r.s100b, r.ndka, boot.n = 20, conf.level = 0.9, alternative = alternative), args))
      d <- t$estimate[[1]] - t$estimate[[2]]
      se <- d / t$statistic[[1]]
      z <- qnorm(if (alternative == "two.sided") 0.95 else 0.9)
      expected <- c(
        if (alternative == "less") -Inf else d - z * se,
        if (alternative == "greater") Inf else d + z * se
      )
      expect_equal(as.numeric(t$conf.int), expected)
      expect_identical(attr(t$conf.int, "conf.level"), 0.9)
      expect_identical(t$p.value < 0.1, 0 < t$conf.int[[1]] || t$conf.int[[2]] < 0)
    }
  }
})

test_that("unpaired DeLong conf.int inverts the test", {
  # DeLong et al. (1988), p. 841: L theta' with L = (1, -1) and S block diagonal
  diff <- as.numeric(auc(r.wfns)) - as.numeric(auc(r.s100b))
  se <- sqrt(var(r.wfns) + var(r.s100b))
  t <- roc.test(r.wfns, r.s100b, paired = FALSE, conf.level = 0.9)
  expect_equal(as.numeric(t$conf.int), diff + c(-1, 1) * qnorm(0.95) * se)
  expect_identical(attr(t$conf.int, "conf.level"), 0.9)
  # One-sided alternatives give a one-sided interval, as in t.test
  t <- roc.test(r.wfns, r.s100b, paired = FALSE, alternative = "greater")
  expect_equal(as.numeric(t$conf.int), c(diff - qnorm(0.95) * se, Inf))
  t <- roc.test(r.wfns, r.s100b, paired = FALSE, alternative = "less")
  expect_equal(as.numeric(t$conf.int), c(-Inf, diff + qnorm(0.95) * se))
  # Percent curves: the interval is on the percent scale
  t <- roc.test(r.wfns.percent, r.s100b.percent, paired = FALSE)
  expect_equal(as.numeric(t$conf.int), as.numeric(t1up$conf.int) * 100)
  # A single control: the variance is undefined
  r1 <- roc(c(0, 1, 1, 1), 1:4, quiet = TRUE)
  t <- roc.test(r1, r.s100b)
  expect_identical(as.numeric(t$conf.int), c(NA_real_, NA_real_))
})

test_that("unpaired DeLong roc.test with equal AUCs and zero variance gives D = 0, p = 1", {
  # AUC == 1: all placements are 1, the variance is exactly 0
  r1 <- roc(c(0, 0, 0, 1, 1, 1), c(1, 2, 3, 4, 5, 6), quiet = TRUE)
  r3 <- roc(c(0, 0, 0, 0, 1, 1, 1, 1), c(1, 2, 3, 4, 5, 6, 7, 8), quiet = TRUE)
  expect_warning(t <- roc.test(r1, r3), "AUC == 1")
  expect_equal(unname(t$statistic), 0)
  expect_equal(t$p.value, 1)
  expect_null(t$parameter)
  expect_warning(t <- roc.test(r1, r3, alternative = "greater"), "AUC == 1")
  expect_equal(t$p.value, 0.5)
  # Same as the paired test
  expect_warning(t.paired <- roc.test(r1, r1), "AUC == 1")
  expect_equal(unname(t.paired$statistic), 0)
  expect_equal(t.paired$p.value, 1)
})

test_that("roc.test compares the smoothing arguments of the curves", {
  skip_on_cran()
  set.seed(42)
  msg <- "Different smoothing parameters"
  s2 <- smooth(r.ndka)
  # curves returned by roc.test
  t <- roc.test(smooth(r.s100b), s2, method = "bootstrap", boot.n = 5)
  expect_no_warning(roc.test(t$roc1, s2, method = "bootstrap", boot.n = 5), message = msg)
  # real differences are reported
  expect_warning(roc.test(smooth(r.s100b, n = 100), s2, method = "bootstrap", boot.n = 5), msg)
  expect_warning(roc.test(smooth(r.s100b), smooth(r.ndka, method = "density"), boot.n = 5), msg)
  expect_warning(roc.test(smooth(r.s100b, method = "density", adjust = 2), smooth(r.ndka, method = "density"), boot.n = 5), msg)
  expect_warning(roc.test(smooth(r.s100b), r.ndka, boot.n = 5), msg)
  # and so are the other arguments given to smooth, as in 1.19.1
  s1.ci <- roc(aSAH$outcome, aSAH$s100b, smooth = TRUE, ci = TRUE, boot.n = 5, progress = "none", quiet = TRUE)
  expect_warning(roc.test(s1.ci, s2, boot.n = 5), msg)
})

test_that("roc.test rejects a missing or vector conf.level", {
  skip_on_cran()
  set.seed(42)
  msg <- "conf.level must be a single number between 0 and 1."
  expect_error(roc.test(r.s100b, r.ndka, conf.level = NA_real_), msg, fixed = TRUE)
  expect_error(roc.test(r.s100b, r.ndka, conf.level = c(0.9, 0.95)), msg, fixed = TRUE)
  # Not checked where it is not used
  expect_is(roc.test(r.s100b, r.ndka, method = "venkatraman", boot.n = 10, conf.level = c(0.9, 0.95)), "htest")
})

test_that("roc.test returns the smoothed curves with the call of the input curves", {
  skip_on_cran()
  set.seed(42)
  # do.call() stored the whole deparsed curve as the call
  s1 <- smooth(r.s100b)
  s2 <- roc(aSAH$outcome, aSAH$ndka, smooth = TRUE, quiet = TRUE)
  t <- roc.test(s1, s2, boot.n = 5, progress = "none")
  expect_identical(t$roc1$call, s1$call)
  expect_identical(t$roc2$call, s2$call)
  expect_s3_class(t$roc1, "smooth.roc")
  expect_equal(t$roc1$sensitivities, s1$sensitivities)
})

test_that("roc.test returns fitdistr curves with the names of the density functions", {
  skip_on_cran()
  skip_if_not_installed("MASS")
  # sd = exp(logsd) needs no 'lower': the bounded (L-BFGS-B) fit fails in
  # some bootstrap resamples
  dnorm.logsd <- function(x, mean, logsd, log = FALSE) dnorm(x, mean, exp(logsd), log = log)
  smooth.logsd <- function(curve) {
    smooth(curve, method = "fitdistr", density = dnorm.logsd, start = list(mean = 1, logsd = 0))
  }
  s100b <- aSAH$s100b
  s100b[c(3, 10, 20)] <- NA # re-paired curves
  s1 <- smooth.logsd(r.s100b)
  s2 <- smooth.logsd(roc(aSAH$outcome, s100b, quiet = TRUE))
  t <- roc.test(s1, s2, boot.n = 2, progress = "none")
  expect_identical(t$roc1$fit.controls$densfun, "dnorm.logsd")
  expect_identical(t$roc2$fit.cases$densfun, "dnorm.logsd")
  # also the curve stored in the AUC
  expect_identical(attr(t$roc1$auc, "roc")$fit.controls$densfun, "dnorm.logsd")
  expect_identical(attr(t$roc1$auc, "roc")$call, s1$call)
  t <- roc.test(list(s1, s1), boot.n = 2, progress = "none")
  expect_identical(t$rocs[[1]]$fit.controls$densfun, "dnorm.logsd")
  expect_identical(attr(t$rocs[[1]]$auc, "roc")$call, s1$call)
})

test_that("roc(smooth = TRUE) does not take the x of ci.coords as a smoothing argument", {
  skip_on_cran()
  set.seed(42)
  # x is a formal of density(), but the data of the smoother
  a <- roc(aSAH$outcome, aSAH$s100b,
    smooth = TRUE, smooth.method = "density",
    ci = TRUE, of = "coords", x = "best", boot.n = 5, progress = "none", quiet = TRUE
  )
  expect_null(a$smoothing.args$x)
  b <- roc(aSAH$outcome, aSAH$ndka,
    smooth = TRUE, smooth.method = "density",
    ci = TRUE, of = "coords", x = "best", boot.n = 5, progress = "none", quiet = TRUE
  )
  expect_is(roc.test(a, b, boot.n = 5), "htest")
})

test_that("one-sided paired DeLong tests return a one-sided conf.int", {
  # The one-sided 95% bound is the bound of the two-sided 90% interval
  ci90 <- roc.test(r.wfns, r.s100b, conf.level = 0.9)$conf.int
  t.gt <- roc.test(r.wfns, r.s100b, alternative = "greater")
  t.lt <- roc.test(r.wfns, r.s100b, alternative = "less")
  expect_equal(t.gt$conf.int[1:2], c(ci90[1], Inf))
  expect_equal(t.lt$conf.int[1:2], c(-Inf, ci90[2]))
  expect_identical(attr(t.gt$conf.int, "conf.level"), 0.95)
  expect_identical(attr(t.lt$conf.int, "conf.level"), 0.95)
  # p < 0.05 if and only if the interval excludes 0
  expect_true(t.gt$p.value < 0.05 && t.gt$conf.int[1] > 0)
  expect_true(t.lt$p.value > 0.05 && t.lt$conf.int[2] > 0)
  # percent
  t.gt.percent <- roc.test(r.wfns.percent, r.s100b.percent, alternative = "greater")
  expect_equal(t.gt.percent$conf.int[1:2], t.gt$conf.int[1:2] * 100)
  # Significant one-sided test whose two-sided interval contained 0
  response <- rep(0:1, each = 6)
  r1 <- roc(response, c(0.5, 1.1, 1.6, 2.0, 2.4, 3.1, 1.9, 2.8, 3.5, 4.2, 5.0, 6.3), quiet = TRUE)
  r2 <- roc(response, c(0.7, 2.1, 1.2, 3.0, 2.2, 4.1, 1.5, 2.5, 3.9, 4.4, 2.6, 5.3), quiet = TRUE)
  t <- roc.test(r1, r2, alternative = "greater")
  expect_equal(t$p.value, 0.04963006, tolerance = 1e-6)
  expect_gt(t$conf.int[1], 0)
  expect_identical(t$conf.int[2], Inf)
})

test_that("roc.test, cov and power.roc.test take the same 'paired' argument", {
  # Curves built from controls and cases of equal sizes can be paired (matched
  # by position), but nothing tells that they hold the same patients
  set.seed(1)
  r1 <- roc(controls = rnorm(10), cases = rnorm(15, 1), direction = "<", quiet = TRUE)
  r2 <- roc(controls = rnorm(10), cases = rnorm(15, 1), direction = "<", quiet = TRUE)
  expect_false(are.paired(r1, r2))
  # Explicit choices are silent
  expect_silent(expect_identical(cov(r1, r2, paired = FALSE), 0))
  expect_silent(t <- roc.test(r1, r2, paired = FALSE))
  expect_equal(t$p.value, 0.3185433, tolerance = 1e-6)
  expect_silent(p <- power.roc.test(r1, r2, paired = FALSE))
  expect_equal(p$power, pnorm(abs(t$statistic[[1]]) - qnorm(0.975)))
  expect_silent(t <- roc.test(r1, r2, paired = TRUE))
  expect_equal(t$p.value, 0.3395865, tolerance = 1e-6)
  expect_silent(expect_equal(cov(r1, r2, paired = TRUE), -0.0005869489, tolerance = 1e-6))
  expect_silent(power.roc.test(r1, r2, paired = TRUE))
  # Not paired automatically, with a warning
  msg <- "ROC curves built from 'controls' and 'cases' are not paired automatically."
  expect_warning(t <- roc.test(r1, r2), msg, fixed = TRUE)
  expect_equal(t$p.value, 0.3185433, tolerance = 1e-6)
  expect_warning(expect_identical(cov(r1, r2), 0), msg, fixed = TRUE)
  expect_warning(expect_equal(power.roc.test(r1, r2), p), msg, fixed = TRUE)
  expect_warning(expect_identical(cov(smooth(r1), auc(r2)), 0), msg, fixed = TRUE)
  # The same patients split by class, as with the formula interface
  good <- aSAH$outcome == "Good"
  s1 <- roc(controls = aSAH$s100b[good], cases = aSAH$s100b[!good], quiet = TRUE)
  s2 <- roc(controls = aSAH$ndka[good], cases = aSAH$ndka[!good], quiet = TRUE)
  expect_equal(roc.test(s1, s2, paired = TRUE)$p.value, roc.test(outcome ~ s100b + ndka, aSAH, quiet = TRUE)$p.value)
  expect_equal(cov(s1, s2, paired = TRUE), cov(r.s100b, r.ndka, paired = TRUE))
  # ... on the observations present in both, as for curves built from a response
  d <- aSAH
  d$s100b[which(good)[3]] <- NA
  d$ndka[which(good)[40]] <- NA
  d$ndka[which(!good)[5]] <- NA
  d$s100b[which(!good)[7]] <- NA
  n1 <- roc(controls = d$s100b[good], cases = d$s100b[!good], quiet = TRUE)
  n2 <- roc(controls = d$ndka[good], cases = d$ndka[!good], quiet = TRUE)
  formula.test <- roc.test(outcome ~ s100b + ndka, d, quiet = TRUE)
  t <- roc.test(n1, n2, paired = TRUE)
  expect_equal(t$p.value, formula.test$p.value)
  expect_equal(t$estimate, formula.test$estimate)
  expect_equal(cov(n1, n2, paired = TRUE), cov(roc(d$outcome, d$s100b, quiet = TRUE), roc(d$outcome, d$ndka, quiet = TRUE), paired = TRUE))
  expect_warning(roc.test(t$roc1, t$roc2), msg, fixed = TRUE)
  # The curves keep track of how they were built
  # (against a curve without the mark, which pairs with anything of its size)
  old2 <- s2
  old2$response.given <- NULL
  for (curve in list(s1, smooth(s1), roc(controls = aSAH$s100b[good], cases = aSAH$s100b[!good], smooth = TRUE, quiet = TRUE), auc(s1))) {
    expect_false(are.paired(curve, old2))
    expect_false(are.paired(old2, curve))
  }
  p1 <- roc(controls = aSAH$s100b[good], cases = aSAH$s100b[!good], percent = TRUE, quiet = TRUE)
  p2 <- roc(controls = aSAH$ndka[good], cases = aSAH$ndka[!good], percent = TRUE, quiet = TRUE)
  expect_warning(res <- power.roc.test(p1, p2), msg, fixed = TRUE)
  expect_equal(res$power, pnorm(abs(roc.test(p1, p2, paired = FALSE)$statistic[[1]]) - qnorm(0.975)))
  expect_silent(power.roc.test(p1, p2, paired = TRUE))
  # A curve without the mark that lost observations for another reason
  k <- roc(controls = aSAH$s100b[good], cases = aSAH$s100b[!good], quiet = TRUE)
  y <- c(rep(0, sum(good)), rep(1, sum(!good)))
  m <- roc(c(y, 2), c(named = 5, aSAH$ndka[good], aSAH$ndka[!good])[c(2:114, 1)], levels = c(0, 1), direction = "<", quiet = TRUE)
  t <- roc.test(k, m, paired = TRUE)
  expect_equal(t$p.value, roc.test(s1, s2, paired = TRUE)$p.value)
  expect_identical(t$roc1, k)
  # A curve with a given response and one without
  expect_message(expect_identical(cov(s1, r.ndka), 0), "Setting paired: FALSE", fixed = TRUE)
  # paired = TRUE on curves that cannot be paired
  r3 <- roc(controls = rnorm(12), cases = rnorm(15, 1), direction = "<", quiet = TRUE)
  msg <- "'paired = TRUE' cannot be applied to unpaired ROC curves."
  expect_error(roc.test(r1, r3, paired = TRUE), msg, fixed = TRUE)
  expect_error(cov(r1, r3, paired = TRUE), msg, fixed = TRUE)
  expect_error(power.roc.test(r1, r3, paired = TRUE), msg, fixed = TRUE)
})

test_that("roc.test, cov and power.roc.test tell the detected pairing", {
  skip_on_cran()
  unpaired <- roc(aSAH$outcome[-1], aSAH$ndka[-1], quiet = TRUE)
  expect_message(t <- roc.test(r.s100b, r.ndka), "Setting paired: TRUE", fixed = TRUE)
  expect_identical(t$method, "DeLong's test for two correlated ROC curves")
  expect_message(t <- roc.test(r.s100b, unpaired), "Setting paired: FALSE", fixed = TRUE)
  expect_identical(t$method, "DeLong's test for two ROC curves")
  expect_message(cov(r.s100b, r.ndka), "Setting paired: TRUE", fixed = TRUE)
  expect_message(expect_identical(cov(r.s100b, unpaired), 0), "Setting paired: FALSE", fixed = TRUE)
  expect_message(power.roc.test(r.s100b, r.ndka), "Setting paired: TRUE", fixed = TRUE)
  # Not with an explicit choice, nor with curves built from one response
  expect_silent(roc.test(r.s100b, r.ndka, paired = TRUE))
  expect_silent(roc.test(r.s100b, r.ndka, paired = FALSE))
  expect_silent(cov(r.s100b, r.ndka, paired = TRUE))
  expect_silent(power.roc.test(r.s100b, r.ndka, paired = TRUE))
  expect_silent(roc.test(aSAH$outcome, aSAH$s100b, aSAH$ndka, quiet = TRUE))
  expect_silent(t <- roc.test(outcome ~ s100b + ndka, aSAH, quiet = TRUE, paired = FALSE))
  expect_identical(t$method, "DeLong's test for two ROC curves")
  predictors <- aSAH[c("s100b", "ndka")]
  expect_silent(t <- roc.test(aSAH$outcome, predictors, quiet = TRUE, paired = FALSE))
  expect_identical(t$method, "DeLong's test for two ROC curves")
  expect_message(t <- roc.test(aSAH$outcome, predictors, quiet = TRUE, paired = NULL), "Setting paired: TRUE", fixed = TRUE)
  expect_identical(t$method, "DeLong's test for two correlated ROC curves")
})

test_that("roc.test with a list of curves works", {
  rocs <- list(s100b = r.s100b, ndka = r.ndka, wfns = r.wfns)
  ht <- roc.test(rocs)
  expect_s3_class(ht, "htest")
  expect_equal(ht$statistic, c("X-squared" = 12.5127282824235))
  expect_equal(ht$parameter, c(df = 2))
  expect_equal(ht$p.value, pchisq(12.5127282824235, 2, lower.tail = FALSE))
  expect_equal(ht$estimate, c("AUC of s100b" = 0.731368563685637, "AUC of ndka" = 0.611957994579946, "AUC of wfns" = 0.823678861788618))
  expect_null(ht$conf.int)
  expect_identical(ht$data.name, "rocs")
  # The same hypothesis with other contrasts, also redundant ones
  expect_equal(roc.test(rocs, contrast = rbind(c(1, -1, 0), c(1, 0, -1)))$statistic, ht$statistic)
  redundant <- roc.test(rocs, contrast = rbind(c(1, -1, 0), c(1, 0, -1), c(0, 1, -1)))
  expect_equal(redundant[c("statistic", "parameter")], ht[c("statistic", "parameter")])
  # auc objects and unnamed lists
  ht.auc <- roc.test(list(auc(r.s100b), r.ndka, auc(r.wfns)))
  expect_equal(ht.auc$statistic, ht$statistic)
  expect_named(ht.auc$estimate, paste("AUC of", c("roc1", "roc2", "roc3")))
  # The list that roc.formula returns
  expect_equal(roc.test(roc(outcome ~ s100b + ndka + wfns, aSAH, quiet = TRUE))$statistic, ht$statistic)
})

test_that("roc.test with a list of curves and one contrast works", {
  rocs <- list(r.s100b, r.ndka, r.wfns)
  ht <- roc.test(rocs, contrast = c(1, -0.5, -0.5))
  expect_equal(ht$statistic, c(Z = 0.2422995896107383))
  expect_equal(ht$p.value, 2 * pnorm(-0.2422995896107383))
  expect_equal(as.numeric(ht$conf.int), c(-0.0960570562027631, 0.1231573272054731))
  expect_equal(ht$null.value, c("contrast of AUCs" = 0))
  # A difference between two curves is the two-curve test
  two <- roc.test(r.s100b, r.ndka, alternative = "greater")
  for (ht in list(
    roc.test(list(r.s100b, r.ndka), alternative = "greater"),
    roc.test(rocs, contrast = c(1, -1, 0), alternative = "greater")
  )) {
    expect_equal(ht[c("statistic", "p.value", "conf.int")], two[c("statistic", "p.value", "conf.int")])
  }
  # and its square with redundant contrasts
  ht <- roc.test(list(r.s100b, r.ndka), contrast = rbind(c(1, -1), c(2, -2)))
  expect_equal(unname(ht$statistic), unname(two$statistic)^2)
  expect_equal(ht$parameter, c(df = 1))
  # percent
  ht <- roc.test(list(r.s100b.percent, r.ndka.percent, r.wfns.percent), contrast = c(1, -1, 0))
  two <- roc.test(r.s100b.percent, r.ndka.percent)
  expect_equal(ht[c("statistic", "p.value", "conf.int")], two[c("statistic", "p.value", "conf.int")])
})

test_that("roc.test with a list of curves handles degenerate cases", {
  # Identical curves
  ht <- roc.test(list(r.s100b, r.s100b, r.s100b))
  expect_identical(ht[c("statistic", "parameter", "p.value")], list(statistic = c("X-squared" = 0), parameter = c(df = 0L), p.value = 1))
  expect_equal(roc.test(list(r.s100b, r.s100b, r.ndka))$parameter, c(df = 1))
  # Contrasts that are not exact in floating point
  same <- list(r.s100b, roc(aSAH$outcome, log(aSAH$s100b), quiet = TRUE), roc(aSAH$outcome, rank(aSAH$s100b), quiet = TRUE), r.s100b)
  # ... when computed: what is left of their sum is not tested
  years <- c(2018, 2019, 2021)
  centred <- years - mean(years)
  expect_false(sum(centred) == 0)
  ht <- roc.test(same[1:3], contrast = centred)
  expect_identical(ht[c("statistic", "p.value")], list(statistic = c(Z = 0), p.value = 1))
  rocs <- list(r.s100b, r.ndka, r.wfns)
  redundant <- rbind(centred, c(1, -1, 0), c(0, 1, -1))
  expect_equal(roc.test(rocs, contrast = redundant)[c("statistic", "parameter")], roc.test(rocs)[c("statistic", "parameter")])
  for (contrast in list(c(1, -1 / 3, -1 / 3, -1 / 3), c(-0.9, 1.2, -(1.2 - 0.9), 0), c(0.1, 0.2, -0.3, 0), c(0, 0, 0, 0))) {
    ht <- roc.test(same, contrast = contrast)
    expect_identical(ht[c("statistic", "p.value")], list(statistic = c(Z = 0), p.value = 1))
    expect_identical(as.numeric(ht$conf.int), c(0, 0))
  }
  for (contrast in list(diag(4) - 1 / 4, t(contr.poly(4)), rbind(c(1, -0.3, -0.7, 0), c(0.1, 0.2, -0.3, 0)))) {
    ht <- roc.test(same, contrast = contrast)
    expect_identical(ht[c("statistic", "parameter", "p.value")], list(statistic = c("X-squared" = 0), parameter = c(df = 0L), p.value = 1))
  }
  # ... leave the other contrasts alone
  ht <- roc.test(list(r.s100b, same[[2]], r.ndka, r.wfns), contrast = rbind(c(1 / 3, 2 / 3, -1, 0), c(0.7, 0.3, 0, -1), c(0.6, -0.6, 0, 0)))
  expect_equal(ht[c("statistic", "parameter")], roc.test(list(r.s100b, r.ndka, r.wfns), contrast = rbind(c(1, -1, 0), c(1, 0, -1)))[c("statistic", "parameter")])
  # No variance but a difference: infinite, whatever the order of the curves
  y <- rep(0:1, each = 10)
  perfect <- roc(y, seq_along(y), direction = "<", quiet = TRUE)
  constant <- roc(y, rep(1, 20), direction = "<", quiet = TRUE)
  other <- roc(y, c(1:9, 15, 10:14, 16:20)[c(2, 1, 3:20)], direction = "<", quiet = TRUE)
  expect_identical(roc.test(perfect, constant, method = "delong")[c("statistic", "p.value")], list(statistic = c(Z = Inf), p.value = 0))
  for (rocs in list(list(perfect, constant), list(perfect, constant, perfect), list(perfect, constant, other), list(other, perfect, constant))) {
    ht <- roc.test(rocs)
    expect_identical(unname(ht$statistic), Inf)
    expect_identical(ht$p.value, 0)
  }
  # The scale and the redundancy of the contrasts do not matter
  rocs <- list(r.s100b, r.ndka, r.wfns)
  ht <- roc.test(rocs)
  expect_equal(roc.test(rocs, contrast = rbind(c(1, -1, 0), c(0, 1, -1)) * c(1e-7, 1))[c("statistic", "parameter")], ht[c("statistic", "parameter")])
  expect_equal(roc.test(rocs, contrast = rbind(c(0, 0, 0), c(1e5, -1e5, 0), c(1 / 3, 0, -1 / 3)))[c("statistic", "parameter")], ht[c("statistic", "parameter")])
  expect_equal(roc.test(rocs[3:1])$statistic, ht$statistic)
  # nor do rows of zeros, wherever they are
  full <- rbind(c(1, -0.5, -0.5), c(-0.5, 1, -0.5), c(-0.5, -0.5, 1))
  one <- rbind(c(1, -1, 0), c(0.5, -0.5, 0), c(3, -3, 0))
  ht.one <- roc.test(rocs, contrast = c(1, -1, 0))
  for (position in 0:3) {
    zero.row <- function(contrast) rbind(contrast[seq_len(position), , drop = FALSE], 0, contrast[seq_len(3) > position, , drop = FALSE])
    expect_equal(roc.test(rocs, contrast = zero.row(full))[c("statistic", "parameter")], ht[c("statistic", "parameter")])
    several <- roc.test(rocs, contrast = zero.row(one))
    expect_equal(unname(several$statistic), unname(ht.one$statistic)^2)
    expect_equal(several$parameter, c(df = 1))
  }
  # The confidence interval is on the scale of the contrast
  expect_equal(as.numeric(roc.test(rocs, contrast = c(2, -2, 0))$conf.int), 2 * as.numeric(ht.one$conf.int))
  expect_equal(as.numeric(roc.test(rocs, contrast = c(0.001, -0.001, 0))$conf.int), 0.001 * as.numeric(ht.one$conf.int))
  for (scale in c(1e-200, 1e200)) {
    expect_equal(roc.test(rocs, contrast = scale * c(1, -1, 0))$statistic, roc.test(rocs, contrast = c(1, -1, 0))$statistic)
  }
  # Coefficients of very different sizes: curve 2 ranks as curve 1
  two <- roc.test(r.ndka, r.wfns)
  ht <- roc.test(c(same[1:2], list(r.ndka, r.wfns)), contrast = c(1, -1, 1e-10, -1e-10))
  # the small terms keep about 6 digits, depending on the order of the sums (BLAS)
  expect_equal(ht[c("statistic", "p.value")], two[c("statistic", "p.value")], tolerance = 1e-4)
  # Curves without variance next to others: the rank does not depend on their order
  outcome <- aSAH$outcome == "Poor"
  perfect1 <- roc(aSAH$outcome, as.numeric(outcome), direction = "<", quiet = TRUE)
  perfect2 <- roc(aSAH$outcome, 10 * outcome + aSAH$s100b, direction = "<", quiet = TRUE)
  ht <- roc.test(list(r.s100b, r.ndka, r.wfns, perfect1, perfect2))
  expect_equal(ht$parameter, c(df = 3))
  expect_equal(roc.test(list(r.s100b, perfect1, perfect2, r.ndka, r.wfns))[c("statistic", "parameter")], ht[c("statistic", "parameter")])
  flat <- roc(aSAH$outcome, rep(1, nrow(aSAH)), direction = "<", quiet = TRUE)
  expect_identical(unname(roc.test(list(r.s100b, perfect1, flat, r.ndka, r.wfns))$statistic), Inf)
  # Nearly identical curves keep their small variance, with redundant contrasts too
  set.seed(42)
  n <- 3000
  y <- rep(0:1, each = n)
  a <- rnorm(2 * n) + y
  o <- order(a)
  i <- which(y[o][-1] != y[o][-(2 * n)])[1]
  swapped <- a
  swapped[o[c(i, i + 1)]] <- a[o[c(i + 1, i)]]
  near <- lapply(list(a, swapped, rnorm(2 * n) + y), function(x) roc(y, x, direction = "<", quiet = TRUE))
  # the difference between their AUCs, 1 / n^2, keeps about 9 digits
  expect_equal(unname(roc.test(near, contrast = c(1, -1, 0))$statistic)^2, 0.5, tolerance = 1e-5)
  ht <- roc.test(near)
  for (contrast in list(rbind(c(1, -1, 0), c(1, 0, -1), c(0, 1, -1)), diag(3) - 1 / 3)) {
    expect_equal(roc.test(near, contrast = contrast)[c("statistic", "parameter")], ht[c("statistic", "parameter")], tolerance = 1e-5)
    expect_equal(roc.test(near[c(3, 1, 2)], contrast = contrast)$statistic, ht$statistic, tolerance = 1e-5)
  }
  # A single case: no variance
  one <- lapply(list(c(1, 2, 3, 4), c(1, 3, 2, 4), c(2, 1, 3, 4)), function(x) roc(c(0, 0, 0, 1), x, quiet = TRUE))
  expect_warning(expect_identical(roc.test(one)$p.value, NA_real_), "AUC == 1")
  expect_warning(expect_identical(roc.test(one, contrast = c(1, -1, 0))$p.value, NA_real_), "AUC == 1")
  # ... unless no contrast uses that curve
  unpaired <- roc(aSAH$outcome[-1], aSAH$ndka[-1], quiet = TRUE)
  ht <- roc.test(list(r.s100b, unpaired, one[[1]]), contrast = c(1, -1, 0), paired = FALSE)
  expect_equal(ht[c("statistic", "p.value", "conf.int")], roc.test(r.s100b, unpaired, paired = FALSE)[c("statistic", "p.value", "conf.int")])
  # No bootstrap replicate: no variance either
  for (rocs in list(list(r.s100b, r.ndka), list(r.s100b, r.ndka, r.wfns))) {
    ht <- roc.test(rocs, method = "bootstrap", boot.n = 0, paired = TRUE, progress = FALSE)
    expect_identical(unname(ht$statistic), NA_real_)
    expect_identical(ht$p.value, NA_real_)
    expect_true(all(is.na(cov(rocs, method = "bootstrap", boot.n = 0, paired = TRUE, progress = FALSE))))
  }
})

test_that("roc.test with a list of curves refuses what it does not support", {
  skip_on_cran()
  rocs <- list(r.s100b, r.ndka, r.wfns)
  expect_error(roc.test(list(r.s100b)), "At least 2 ROC curves")
  expect_error(roc.test(list(r.s100b, 1)), "must be 'roc', 'smooth.roc' or 'auc' objects")
  expect_error(roc.test(rocs, contrast = 1:2), "'contrast' must be")
  expect_error(roc.test(rocs, contrast = c("a", "b", "c")), "'contrast' must be")
  expect_error(roc.test(rocs, alternative = "less"), "Only two-sided tests")
  expect_error(roc.test(list(r.s100b.partial, r.ndka.partial, r.wfns.partial), method = "delong"), "not supported for partial AUC")
  expect_error(roc.test(list(smooth(r.s100b), smooth(r.ndka)), method = "delong"), "not supported for smoothed ROCs")
  unpaired <- roc(aSAH$outcome[-1], aSAH$ndka[-1], quiet = TRUE)
  expect_error(roc.test(list(r.s100b, unpaired, r.wfns), paired = TRUE), "'paired = TRUE' cannot be applied to unpaired ROC curves.", fixed = TRUE)
  expect_error(roc.test(rocs, method = "venkatraman"), "available for a list of ROC curves")
  expect_error(roc.test(rocs, contrast = matrix(numeric(0), ncol = 3)), "'contrast' must be")
  expect_error(roc.test(rocs, contrast = c(1, Inf, 0)), "'contrast' must be")
  expect_error(roc.test(rocs, conf.level = 2), "conf.level")
  reversed <- roc(aSAH$outcome, -aSAH$ndka, direction = ">", quiet = TRUE)
  expect_warning(roc.test(list(r.s100b, reversed, r.wfns), method = "delong"), "different direction")
  expect_warning(roc.test(list(r.s100b.partial, r.ndka, r.wfns), boot.n = 10, progress = FALSE), "Different AUC specifications")
})

test_that("roc.test with a list of curves takes the explicit defaults and names", {
  rocs <- list(r.s100b, r.ndka, r.wfns)
  expect_no_warning(ht <- roc.test(rocs, method = "delong", paired = TRUE))
  expect_equal(ht$statistic, roc.test(rocs)$statistic)
  expect_equal(roc.test(rocs, method = c("delong", "bootstrap", "ml", "metz.kronman", "unbiased"))$statistic, ht$statistic)
  expect_equal(roc.test(rocs, method = "d")$statistic, ht$statistic)
  # Names of the contrast rows do not reach the statistic
  ht <- roc.test(rocs, contrast = rbind(s100b.vs.rest = c(1, -0.5, -0.5)))
  expect_named(ht$statistic, "Z")
  expect_null(names(ht$p.value))
  expect_null(names(ht$conf.int))
  # Partly named lists
  expect_named(roc.test(list(a = r.s100b, r.ndka, r.wfns))$estimate, paste("AUC of", c("a", "roc2", "roc3")))
})

test_that("bootstrap roc.test with a list of curves is the two-curve test for two curves", {
  skip_on_cran()
  for (rocs in list(list(r.s100b, r.ndka), list(r.s100b.partial, r.wfns.partial), list(r.s100b.percent, r.wfns.percent))) {
    set.seed(42)
    two <- roc.test(rocs[[1]], rocs[[2]], method = "bootstrap", boot.n = 20, alternative = "less", progress = FALSE)
    set.seed(42)
    ht <- roc.test(rocs, method = "bootstrap", boot.n = 20, alternative = "less", progress = FALSE)
    for (field in c("statistic", "parameter", "p.value", "conf.int")) {
      expect_equal(ht[[field]], two[[field]])
    }
    expect_equal(unname(ht$estimate), unname(two$estimate))
  }
})

test_that("bootstrap roc.test with a list of curves works", {
  rocs <- list(s100b = r.s100b, ndka = r.ndka, wfns = r.wfns)
  set.seed(42)
  ht <- roc.test(rocs, method = "bootstrap", boot.n = 20, progress = FALSE)
  expect_identical(ht$method, "Bootstrap test for 3 correlated ROC curves")
  expect_named(ht$statistic, "X-squared")
  expect_equal(ht$parameter, c(df = 2, boot.n = 20, boot.stratified = 1))
  # Eq. 5 with the bootstrap covariance matrix
  set.seed(42)
  S <- cov(rocs, method = "bootstrap", boot.n = 20, progress = FALSE)
  L <- rbind(c(1, -1, 0), c(0, 1, -1))
  theta <- vapply(rocs, function(roc) as.numeric(roc$auc), numeric(1))
  expect_equal(unname(ht$statistic), drop(theta %*% t(L) %*% solve(L %*% S %*% t(L)) %*% L %*% theta))
  # The same on the percent scale
  set.seed(42)
  percent <- roc.test(list(r.s100b.percent, r.ndka.percent, r.wfns.percent), method = "bootstrap", boot.n = 20, progress = FALSE)
  expect_equal(percent$statistic, ht$statistic)
})

test_that("roc.test with a list of curves uses the bootstrap for partial AUC", {
  rocs <- list(s100b = r.s100b.partial, ndka = r.ndka.partial, wfns = r.wfns.partial)
  ht <- roc.test(rocs, boot.n = 20, progress = FALSE)
  expect_identical(ht$method, "Bootstrap test for 3 correlated ROC curves")
  expect_equal(ht$estimate, c(
    "pAUC (1-0.9 specificity) of s100b" = 0.0327574525745257,
    "pAUC (1-0.9 specificity) of ndka" = 0.0107046070460705,
    "pAUC (1-0.9 specificity) of wfns" = 0.0334417344173442
  ))
  reversed <- roc(aSAH$outcome, -aSAH$ndka, direction = ">", quiet = TRUE)
  expect_no_warning(ht <- roc.test(list(r.s100b, reversed, r.wfns), boot.n = 20, progress = FALSE))
  expect_identical(ht$method, "Bootstrap test for 3 correlated ROC curves")
  # Names of corrected partial AUCs, as the two-curve test
  corrected <- lapply(list(r.s100b, r.ndka), auc, partial.auc = c(1, 0.9), partial.auc.correct = TRUE)
  corrected.names <- paste("Corrected pAUC (1-0.9 specificity) of", c("roc1", "roc2"))
  expect_named(roc.test(corrected, boot.n = 10, progress = FALSE)$estimate, corrected.names)
  expect_named(roc.test(corrected[[1]], corrected[[2]], boot.n = 10, progress = FALSE)$estimate, corrected.names)
})

test_that("bootstrap roc.test with a list of curves handles contrasts without variance", {
  same <- list(r.s100b, roc(aSAH$outcome, log(aSAH$s100b), quiet = TRUE), roc(aSAH$outcome, rank(aSAH$s100b), quiet = TRUE))
  ht <- roc.test(same, contrast = c(-0.3, 0.1, 0.2), method = "bootstrap", boot.n = 20, progress = FALSE)
  expect_identical(ht[c("statistic", "p.value")], list(statistic = c(D = 0), p.value = 1))
  ht <- roc.test(same, contrast = diag(3) - 1 / 3, method = "bootstrap", boot.n = 20, progress = FALSE)
  expect_identical(unname(ht$statistic), 0)
  expect_identical(ht$p.value, 1)
  mirror <- roc(aSAH$outcome, -aSAH$s100b, direction = "<", quiet = TRUE)
  ht <- roc.test(list(r.s100b, mirror), contrast = c(1, 1), method = "bootstrap", boot.n = 20, progress = FALSE)
  expect_identical(ht[c("statistic", "p.value")], list(statistic = c(D = Inf), p.value = 0))
})

test_that("roc.test with a list of smoothed curves uses the bootstrap", {
  skip_on_cran()
  smoothed <- list(a = smooth(r.s100b), b = smooth(r.ndka), c = smooth(r.wfns.num))
  # The two-curve test, for full and partial AUCs
  for (rocs in list(smoothed[1:2], lapply(smoothed[1:2], auc, partial.auc = c(1, 0.9), partial.auc.correct = TRUE))) {
    set.seed(42)
    two <- roc.test(rocs[[1]], rocs[[2]], boot.n = 10, progress = FALSE)
    set.seed(42)
    ht <- roc.test(unname(rocs), boot.n = 10, progress = FALSE)
    for (field in c("statistic", "parameter", "p.value", "conf.int", "estimate")) {
      expect_equal(ht[[field]], two[[field]])
    }
  }
  set.seed(42)
  ht <- roc.test(smoothed, boot.n = 10, progress = FALSE)
  expect_identical(ht$method, "Bootstrap test for 3 correlated ROC curves")
  expect_equal(ht$estimate, c(
    "Smoothed AUC of a" = as.numeric(smoothed$a$auc), "Smoothed AUC of b" = as.numeric(smoothed$b$auc),
    "Smoothed AUC of c" = as.numeric(smoothed$c$auc)
  ))
  # The curves are returned smoothed
  expect_s3_class(ht$rocs$a, "smooth.roc")
  expect_identical(ht$rocs$a$call, smoothed$a$call)
  expect_equal(ht$rocs$a$sensitivities, smoothed$a$sensitivities)
  # Smoothed and empirical curves
  expect_warning(roc.test(list(smoothed$a, r.ndka), boot.n = 10, progress = FALSE), "Different smoothing parameters")
})

test_that("roc.test with a list of unpaired curves works", {
  u.ndka <- roc(aSAH$outcome[-1], aSAH$ndka[-1], quiet = TRUE)
  u.wfns <- roc(aSAH$outcome[-(1:2)], aSAH$wfns[-(1:2)], quiet = TRUE)
  rocs <- list(r.s100b, u.ndka, u.wfns)
  expect_no_warning(ht <- roc.test(rocs))
  expect_identical(ht$method, "DeLong's test for 3 ROC curves")
  # Eq. 5 with independent curves
  theta <- vapply(rocs, function(roc) as.numeric(roc$auc), numeric(1))
  S <- diag(vapply(rocs, var, numeric(1)))
  L <- rbind(c(1, -1, 0), c(0, 1, -1))
  expect_equal(ht$statistic, c("X-squared" = drop(theta %*% t(L) %*% solve(L %*% S %*% t(L)) %*% L %*% theta)))
  expect_equal(ht$parameter, c(df = 2))
  # 'paired' as for two curves
  paired <- list(r.s100b, r.ndka, r.wfns)
  expect_no_warning(ht <- roc.test(paired, paired = FALSE))
  expect_identical(ht$method, "DeLong's test for 3 ROC curves")
  expect_identical(roc.test(paired)$method, "DeLong's test for 3 correlated ROC curves")
  # Only some curves are paired
  mixed <- list(r.s100b, r.ndka, u.wfns)
  expect_warning(ht <- roc.test(mixed), "Only some of the ROC curves are paired")
  expect_identical(ht$method, "DeLong's test for 3 ROC curves")
  expect_no_warning(expect_equal(roc.test(mixed, paired = FALSE)$statistic, ht$statistic))
  expect_error(roc.test(mixed, paired = TRUE), "'paired = TRUE' cannot be applied to unpaired ROC curves.", fixed = TRUE)
})

test_that("roc.test with a list of two unpaired curves is the two-curve test", {
  skip_on_cran()
  u.ndka <- roc(aSAH$outcome[-1], aSAH$ndka[-1], quiet = TRUE)
  fields <- c("statistic", "parameter", "p.value", "conf.int")
  expect_equal(roc.test(list(r.s100b, u.ndka))[fields], roc.test(r.s100b, u.ndka)[fields])
  expect_equal(roc.test(list(r.s100b, r.ndka), paired = FALSE)[fields], roc.test(r.s100b, r.ndka, paired = FALSE)[fields])
  cases <- list(
    list(r.s100b, u.ndka), list(r.s100b.partial, auc(u.ndka, partial.auc = c(1, 0.9))),
    list(smooth(r.s100b), smooth(u.ndka)), list(r.s100b.percent, r.ndka.percent)
  )
  for (rocs in cases) {
    for (stratified in c(TRUE, FALSE)) {
      set.seed(42)
      two <- roc.test(rocs[[1]], rocs[[2]], method = "bootstrap", paired = FALSE, boot.n = 10, boot.stratified = stratified, progress = FALSE)
      set.seed(42)
      ht <- roc.test(rocs, method = "bootstrap", paired = FALSE, boot.n = 10, boot.stratified = stratified, progress = FALSE)
      expect_equal(ht[fields], two[fields])
      expect_identical(ht$method, "Bootstrap test for 2 ROC curves")
    }
  }
})

test_that("roc.test and cov with a list of curves pair them as two curves", {
  skip_on_cran()
  good <- aSAH$outcome == "Good"
  rocs <- list(r.s100b, r.ndka, r.wfns.num)
  cc <- lapply(list(aSAH$s100b, aSAH$ndka, as.numeric(aSAH$wfns)), function(x) roc(controls = x[good], cases = x[!good], quiet = TRUE))
  unpaired <- roc(aSAH$outcome[-1], aSAH$ndka[-1], quiet = TRUE)
  paired.method <- "DeLong's test for 3 correlated ROC curves"
  unpaired.method <- "DeLong's test for 3 ROC curves"
  # The detection is told
  expect_message(ht <- roc.test(rocs), "Setting paired: TRUE", fixed = TRUE)
  expect_identical(ht$method, paired.method)
  expect_message(cov(rocs), "Setting paired: TRUE", fixed = TRUE)
  different <- list(r.s100b, unpaired, roc(aSAH$outcome[-(1:2)], aSAH$wfns[-(1:2)], quiet = TRUE))
  expect_message(t <- roc.test(different), "Setting paired: FALSE", fixed = TRUE)
  expect_identical(t$method, unpaired.method)
  # Explicit choices are silent
  expect_silent(expect_identical(roc.test(rocs, paired = TRUE)$method, paired.method))
  expect_silent(expect_identical(roc.test(rocs, paired = FALSE)$method, unpaired.method))
  expect_silent(cov(rocs, paired = TRUE))
  # Curves built from controls and cases are not paired automatically
  msg <- "ROC curves built from 'controls' and 'cases' are not paired automatically."
  expect_warning(t <- roc.test(cc), msg, fixed = TRUE)
  expect_identical(t$method, unpaired.method)
  expect_warning(S <- cov(cc), msg, fixed = TRUE)
  expect_equal(S[row(S) != col(S)], rep(0, 6))
  expect_silent(t <- roc.test(cc, paired = TRUE))
  expect_equal(t[c("statistic", "parameter", "p.value")], ht[c("statistic", "parameter", "p.value")])
  expect_silent(expect_equal(cov(cc, paired = TRUE), cov(rocs, paired = TRUE)))
  expect_silent(expect_identical(roc.test(cc, paired = FALSE)$method, unpaired.method))
  # ... nor with curves built from a response
  some <- "Only some of the ROC curves are paired"
  expect_warning(t <- roc.test(list(r.s100b, cc[[2]], cc[[3]])), some, fixed = TRUE)
  expect_identical(t$method, unpaired.method)
  expect_error(roc.test(list(r.s100b, cc[[2]], cc[[3]]), paired = TRUE), "'paired = TRUE' cannot be applied to unpaired ROC curves.", fixed = TRUE)
  # Missing values in different rows: partially paired
  d <- aSAH
  d$s100b[which(good)[3]] <- NA
  d$ndka[which(good)[40]] <- NA
  missing <- lapply(list(d$s100b, d$ndka, as.numeric(d$wfns)), function(x) roc(controls = x[good], cases = x[!good], quiet = TRUE))
  expect_identical(roc.test(missing, paired = TRUE)$method, "DeLong's test for 3 correlated ROC curves")
  expect_silent(roc.test(missing, paired = FALSE))
  # ... in the same rows: the same observations, with or without a given response
  d$ndka[which(good)[40]] <- aSAH$ndka[which(good)[40]]
  d$ndka[which(good)[3]] <- NA
  o <- order(!good)
  given <- roc(as.numeric(!good)[o], d$s100b[o], levels = c(0, 1), direction = "<", quiet = TRUE)
  same.rows <- list(given, roc(controls = d$ndka[good], cases = d$ndka[!good], direction = "<", quiet = TRUE))
  ht <- roc.test(same.rows, paired = TRUE)
  expect_identical(ht$method, "DeLong's test for 2 correlated ROC curves")
  expect_equal(ht$p.value, roc.test(same.rows[[1]], same.rows[[2]], paired = TRUE)$p.value)
  # A response missing in different rows: not the same observations either
  y3 <- y4 <- as.numeric(!good)
  y3[which(good)[3]] <- NA
  y4[which(good)[4]] <- NA
  shifted <- list(roc(y3, aSAH$s100b, levels = c(0, 1), direction = "<", quiet = TRUE), roc(y4, aSAH$ndka, levels = c(0, 1), direction = "<", quiet = TRUE))
  unpairable <- "'paired = TRUE' cannot be applied to unpaired ROC curves."
  expect_error(roc.test(shifted, paired = TRUE), unpairable, fixed = TRUE)
  expect_error(roc.test(shifted[[1]], shifted[[2]], paired = TRUE), unpairable, fixed = TRUE)
})

test_that("roc.test with a list of unpaired binormal curves uses the ml method", {
  skip_slow()
  u.ndka <- roc(aSAH$outcome[-1], aSAH$ndka[-1], quiet = TRUE)
  u.wfns <- roc(aSAH$outcome[-(1:2)], as.numeric(aSAH$wfns)[-(1:2)], quiet = TRUE)
  fields <- c("statistic", "parameter", "p.value", "conf.int", "estimate")
  methods <- c("binormal", if (requireNamespace("mvtnorm", quietly = TRUE)) "proper")
  for (method in methods) {
    smoothed <- list(smooth(r.s100b, method = method), smooth(u.ndka, method = method), smooth(u.wfns, method = method))
    # The two-curve test
    # boot.n: a bootstrap chosen by mistake fails quickly
    two <- roc.test(smoothed[[1]], smoothed[[2]], paired = FALSE, boot.n = 10, progress = FALSE)
    expect_identical(two$method, "Wald test for two binormal ROC curves")
    ht <- roc.test(smoothed[1:2], paired = FALSE, boot.n = 10, progress = FALSE)
    expect_identical(ht$method, "Wald test for 2 binormal ROC curves")
    expect_named(ht$statistic, "Z")
    expect_equal(unname(ht[fields]), unname(two[fields]))
    expect_equal(roc.test(smoothed[1:2], paired = FALSE, method = "ml", alternative = "less")$p.value, roc.test(smoothed[[1]], smoothed[[2]], paired = FALSE, method = "ml", alternative = "less")$p.value)
    # Eq. 5 with independent curves
    ht <- roc.test(smoothed, paired = FALSE, boot.n = 10, progress = FALSE)
    expect_identical(ht$method, "Wald test for 3 binormal ROC curves")
    theta <- vapply(smoothed, function(curve) as.numeric(curve$auc), numeric(1))
    S <- diag(vapply(smoothed, var, numeric(1), method = "ml"))
    L <- rbind(c(1, -1, 0), c(0, 1, -1))
    expect_equal(ht$statistic, c("X-squared" = drop(theta %*% t(L) %*% solve(L %*% S %*% t(L)) %*% L %*% theta)))
    expect_equal(ht$parameter, c(df = 2))
  }
  # Percent
  percent <- lapply(list(r.s100b.percent, roc(aSAH$outcome[-1], aSAH$ndka[-1], percent = TRUE, quiet = TRUE)), smooth)
  expect_equal(unname(roc.test(percent, paired = FALSE, method = "ml")[fields]), unname(roc.test(percent[[1]], percent[[2]], paired = FALSE, method = "ml")[fields]))
  # Not for paired curves, other curves, partial AUCs or cov
  paired <- list(smooth(r.s100b), smooth(r.ndka), smooth(r.wfns.num))
  expect_identical(roc.test(paired, paired = TRUE, boot.n = 10, progress = FALSE)$method, "Bootstrap test for 3 correlated ROC curves")
  expect_error(roc.test(paired, paired = TRUE, method = "ml"), "not supported for more than two paired ROC curves")
  expect_error(roc.test(list(r.s100b, u.ndka), paired = FALSE, method = "ml"), "ML method is only supported")
  mixed <- list(smooth(r.s100b), smooth(u.ndka), smooth(u.wfns, method = "density"))
  expect_warning(ht <- roc.test(mixed, paired = FALSE, boot.n = 10, progress = FALSE), "Different smoothing parameters")
  expect_identical(ht$method, "Bootstrap test for 3 ROC curves")
  expect_error(roc.test(mixed, paired = FALSE, method = "ml"), "ML method is only supported")
  partial <- lapply(list(smooth(r.s100b), smooth(u.ndka)), auc, partial.auc = c(1, 0.9))
  expect_identical(roc.test(partial, paired = FALSE, boot.n = 10, progress = FALSE)$method, "Bootstrap test for 2 ROC curves")
  expect_error(roc.test(partial, paired = FALSE, method = "ml"), "ML method is only supported")
  unpaired <- list(smooth(r.s100b), smooth(u.ndka))
  expect_equal(cov(unpaired, paired = FALSE, method = "ml"), diag(vapply(unpaired, var, numeric(1), method = "ml")))
  expect_identical(cov(unpaired, paired = FALSE), cov(unpaired, paired = FALSE, method = "ml"))
})

test_that("the curves returned by roc.test for auc inputs have no CI", {
  r1 <- roc(aSAH$outcome, aSAH$s100b, ci = TRUE, quiet = TRUE)
  r2 <- roc(aSAH$outcome, aSAH$ndka, ci = TRUE, quiet = TRUE)
  ht <- roc.test(auc(r1), auc(r2), paired = TRUE)
  expect_null(ht$roc1$ci)
  expect_null(ht$roc2$ci)
  expect_equal(ht$estimate, roc.test(r1, r2, paired = TRUE)$estimate)
  ht <- roc.test(r1, auc(r2), paired = TRUE)
  expect_identical(ht$roc1$ci, r1$ci)
  expect_null(ht$roc2$ci)
  expect_null(roc.test(auc(r1))$roc1$ci)
  ht <- roc.test(list(auc(r1), r2), paired = TRUE)
  expect_null(ht$rocs[[1]]$ci)
  expect_identical(ht$rocs[[2]]$ci, r2$ci)
})

test_that("roc.test and cov pair smoothed curves with a corrected partial AUC without warning", {
  skip_on_cran()
  pa <- function(s) auc(s, partial.auc = c(1, .9), partial.auc.focus = "sensitivity", partial.auc.correct = TRUE)
  x1 <- replace(aSAH$ndka, 1, NA)
  x2 <- replace(aSAH$s100b, 2, NA)
  s1 <- smooth(roc(aSAH$outcome, x1, quiet = TRUE))
  s2 <- smooth(roc(aSAH$outcome, x2, quiet = TRUE))
  # the empirical corrected pAUC of ndka is not defined, the smoothed one is
  s1$auc <- pa(s1)
  s2$auc <- pa(s2)
  # the bootstrap uses all the observations
  expected <- c(s1$auc, s2$auc)
  expect_no_warning(res <- roc.test(s1, s2, boot.n = 2, progress = "none", paired = TRUE))
  expect_equal(unname(res$estimate), as.numeric(expected))
  expect_no_warning(cov(s1, s2, boot.n = 2, progress = "none", paired = TRUE))
})

test_that("an invalid 'paired' stops in every two-curve function", {
  skip_on_cran()
  msg <- "'paired' must be TRUE, FALSE or NULL."
  for (paired in list(NA, "yes", c(TRUE, TRUE))) {
    expect_error(roc.test(r.s100b, r.wfns, paired = paired), msg, fixed = TRUE)
    expect_error(roc.test(list(r.s100b, r.wfns), paired = paired), msg, fixed = TRUE)
    expect_error(cov(r.s100b, r.wfns, paired = paired), msg, fixed = TRUE)
    expect_error(power.roc.test(r.s100b, r.wfns, paired = paired), msg, fixed = TRUE)
    expect_error(roc.test(mc.uv.ovo, mc.uv.ovr, paired = paired), msg, fixed = TRUE)
    expect_error(cov(mc.uv.ovo, mc.uv.ovr, paired = paired), msg, fixed = TRUE)
    # also where the curves are never paired: one curve, a multiclass roc2
    expect_error(roc.test(r.s100b, paired = paired), msg, fixed = TRUE)
    expect_error(roc.test(aupr(r.s100b), paired = paired), msg, fixed = TRUE)
    expect_error(power.roc.test(r.s100b, paired = paired), msg, fixed = TRUE)
    expect_error(cov(r.s100b, mc.uv.ovo, paired = paired), msg, fixed = TRUE)
    expect_error(cov(mc.uv.ovo, r.s100b, paired = paired), msg, fixed = TRUE)
  }
  expect_error(cov(mc.uv.ovo, r.s100b, method = "nonsense"), "'arg' should be one of")
  expect_equal(cov(r.s100b, r.wfns, paired = 1), cov(r.s100b, r.wfns, paired = TRUE))
  expect_error(roc.test(r.s100b, paired = 1), "'roc2' is missing for paired test", fixed = TRUE)
  expect_error(power.roc.test(r.s100b, paired = 1), "'roc2' is missing for paired test", fixed = TRUE)
})

test_that("roc.test stops on a missing sensitivity or specificity", {
  skip_on_cran()
  expect_error(roc.test(r.s100b, r.wfns, method = "specificity", specificity = NA_real_), "Argument 'specificity' must be numeric of length 1", fixed = TRUE)
  expect_error(roc.test(r.s100b, r.wfns, method = "sensitivity", sensitivity = NA_real_), "Argument 'sensitivity' must be numeric of length 1", fixed = TRUE)
  expect_error(roc.test(r.s100b, r.wfns, method = "specificity", specificity = TRUE), "Argument 'specificity' must be numeric of length 1", fixed = TRUE)
})

test_that("DeLong's roc.test uses all the observations of partially paired curves", {
  x1 <- replace(aSAH$s100b, c(3, 50, 60), NA)
  x2 <- replace(aSAH$ndka, c(10, 50, 90), NA)
  r1 <- roc(aSAH$outcome, x1, quiet = TRUE)
  r2 <- roc(aSAH$outcome, x2, quiet = TRUE)
  zg <- zhou_gatsonis(x1, x2, aSAH$outcome == "Poor")
  res <- roc.test(r1, r2)
  expect_identical(res$method, "DeLong's test for two correlated ROC curves")
  expect_equal(unname(res$estimate), zg$theta)
  sd <- sqrt(sum(zg$S * c(1, -1, -1, 1)))
  expect_equal(unname(res$statistic), (zg$theta[1] - zg$theta[2]) / sd)
  expect_equal(as.numeric(res$conf.int), zg$theta[1] - zg$theta[2] + c(-1, 1) * qnorm(0.975) * sd)
  # the curves as given
  expect_identical(res$roc1$cases, r1$cases)
  # Zhou and Gatsonis (1996) is DeLong's covariance with the same patients
  ok <- !is.na(x1) & !is.na(x2)
  q1 <- roc(aSAH$outcome[ok], x1[ok], quiet = TRUE)
  q2 <- roc(aSAH$outcome[ok], x2[ok], quiet = TRUE)
  expect_equal(zhou_gatsonis(x1[ok], x2[ok], aSAH$outcome[ok] == "Poor")$S, matrix(c(var(q1), cov(q1, q2), cov(q1, q2), var(q2)), 2))
})

test_that("DeLong's roc.test of curves sharing a single case is NA", {
  skip_on_cran()
  y <- c(0, 0, 0, 0, 1, 1, 1, 1)
  a <- c(1, 2, 3, 4, 3.5, 6, NA, 5)
  b <- c(2, 1, 4, 3, NA, NA, 7, 8)
  r1 <- roc(y, a, quiet = TRUE)
  r2 <- roc(y, b, quiet = TRUE)
  expect_true(is.na(roc.test(r1, r2)$statistic))
  expect_true(is.na(cov(r1, r2)))
})

test_that("the bootstrap roc.test resamples the patients of partially paired curves", {
  x1 <- replace(aSAH$s100b, c(3, 50, 60), NA)
  x2 <- replace(aSAH$ndka, c(10, 50, 90), NA)
  r1 <- roc(aSAH$outcome, x1, quiet = TRUE)
  r2 <- roc(aSAH$outcome, x2, quiet = TRUE)
  set.seed(42)
  res <- roc.test(r1, r2, method = "bootstrap", boot.n = 20)
  set.seed(42)
  resampled <- bootstrap_partially_paired(x1, x2, aSAH$outcome == "Poor", 20)
  expect_identical(res$method, "Bootstrap test for two correlated ROC curves")
  expect_equal(unname(res$estimate), c(as.numeric(auc(r1)), as.numeric(auc(r2))))
  expect_equal(unname(res$statistic), (as.numeric(auc(r1)) - as.numeric(auc(r2))) / sd(resampled[1, ] - resampled[2, ]))
})

test_that("the bootstrap roc.test of partially paired curves without stratification", {
  skip_on_cran()
  # x1 lacks a control (3) and a case (60); x2 lacks controls 10 and 90
  x1 <- replace(aSAH$s100b, c(3, 50, 60), NA)
  x2 <- replace(aSAH$ndka, c(10, 50, 90), NA)
  r1 <- roc(aSAH$outcome, x1, quiet = TRUE)
  r2 <- roc(aSAH$outcome, x2, quiet = TRUE)
  set.seed(42) # for the exact values
  res <- roc.test(r1, r2, method = "bootstrap", boot.n = 10, boot.stratified = FALSE)
  set.seed(42)
  resampled <- bootstrap_partially_paired(x1, x2, aSAH$outcome == "Poor", 10, stratified = FALSE)
  expect_equal(unname(res$estimate), c(as.numeric(auc(r1)), as.numeric(auc(r2))))
  expect_equal(unname(res$statistic), (as.numeric(auc(r1)) - as.numeric(auc(r2))) / sd(resampled[1, ] - resampled[2, ]))
  # complete curves: as before, the same resample of both curves
  set.seed(42)
  res <- roc.test(r.s100b, r.ndka, method = "bootstrap", boot.n = 10, boot.stratified = FALSE)
  set.seed(42)
  idx <- replicate(10, sample.int(113, replace = TRUE))
  diffs <- apply(idx, 2, function(i) {
    as.numeric(auc(aSAH$outcome[i], aSAH$s100b[i], quiet = TRUE, direction = "<")) -
      as.numeric(auc(aSAH$outcome[i], aSAH$ndka[i], quiet = TRUE, direction = "<"))
  })
  expect_equal(unname(res$statistic), (as.numeric(r.s100b$auc) - as.numeric(r.ndka$auc)) / sd(diffs))
})

test_that("the specificity roc.test resamples the patients of partially paired curves", {
  skip_on_cran()
  x1 <- replace(aSAH$s100b, c(3, 50, 60), NA)
  x2 <- replace(aSAH$ndka, c(10, 50, 90), NA)
  r1 <- roc(aSAH$outcome, x1, quiet = TRUE)
  r2 <- roc(aSAH$outcome, x2, quiet = TRUE)
  res <- roc.test(r1, r2, method = "specificity", specificity = 0.8, boot.n = 10)
  expect_identical(res$method, "Specificity test for two correlated ROC curves")
  expect_equal(unname(res$estimate), c(coords(r1, 0.8, "specificity", "sensitivity")[[1]], coords(r2, 0.8, "specificity", "sensitivity")[[1]]))
})

test_that("roc.test and cov of a list of partially paired curves", {
  x1 <- replace(aSAH$s100b, c(3, 50, 60), NA)
  x2 <- replace(aSAH$ndka, c(10, 50, 90), NA)
  x3 <- replace(as.numeric(aSAH$wfns), 1:3, NA)
  r1 <- roc(aSAH$outcome, x1, quiet = TRUE)
  r2 <- roc(aSAH$outcome, x2, quiet = TRUE)
  r3 <- roc(aSAH$outcome, x3, quiet = TRUE)
  case <- aSAH$outcome == "Poor"
  # DeLong: the covariances of each pair (Zhou and Gatsonis, 1996)
  S <- cov(list(r1, r2, r3))
  expect_equal(S[1:2, 1:2], zhou_gatsonis(x1, x2, case)$S)
  expect_equal(S[c(1, 3), c(1, 3)], zhou_gatsonis(x1, x3, case)$S)
  expect_equal(S[2:3, 2:3], zhou_gatsonis(x2, x3, case)$S)
  # two curves: the test of roc.test(roc1, roc2)
  expect_equal(roc.test(list(r1, r2))[c("statistic", "p.value", "conf.int", "estimate")], roc.test(r1, r2)[c("statistic", "p.value", "conf.int", "estimate")], ignore_attr = TRUE)
  # Eq. 5 of DeLong et al. (1988)
  res <- roc.test(list(r1, r2, r3))
  theta <- c(auc(r1), auc(r2), auc(r3))
  L <- rbind(c(1, -1, 0), c(0, 1, -1))
  expect_equal(unname(res$statistic), drop(t(L %*% theta) %*% solve(L %*% S %*% t(L)) %*% (L %*% theta)))
  expect_equal(unname(res$parameter), 2)
})

test_that("the bootstrap of a list of partially paired curves resamples the patients", {
  skip_on_cran()
  x1 <- replace(aSAH$s100b, c(3, 50, 60), NA)
  x2 <- replace(aSAH$ndka, c(10, 50, 90), NA)
  r1 <- roc(aSAH$outcome, x1, quiet = TRUE)
  r2 <- roc(aSAH$outcome, x2, quiet = TRUE)
  set.seed(42) # for the exact values
  S <- cov(list(r1, r2), method = "bootstrap", boot.n = 10)
  set.seed(42)
  resampled <- bootstrap_partially_paired(x1, x2, aSAH$outcome == "Poor", 10)
  expect_equal(S, cov(t(resampled)), ignore_attr = TRUE)
})

test_that("partially paired curves with a variance of the difference below zero give NaN", {
  skip_on_cran()
  y <- rep(0:1, each = 5)
  x1 <- c(10, NA, NA, 1, 4, 9, 3, 2, NA, 8)
  x2 <- c(10, 2, 8, 1, NA, NA, 3, NA, 9, 8)
  r1 <- roc(y, x1, direction = "<", quiet = TRUE)
  r2 <- roc(y, x2, direction = "<", quiet = TRUE)
  S <- cov(list(r1, r2))
  expect_lt(S[1, 1] + S[2, 2] - 2 * S[1, 2], 0)
  expect_true(is.nan(roc.test(list(r1, r2))$statistic))
  expect_true(is.nan(roc.test(r1, r2)$statistic))
})

test_that("roc.test does not fit smoothed curves again when it cannot change them", {
  skip_on_cran()
  # The tracer runs in the frame of smooth.roc: it counts in 'counter'
  counter <- new.env()
  counter$n <- 0L
  trace(pROC:::smooth.roc,
    tracer = bquote(assign("n", get("n", envir = .(counter)) + 1L, envir = .(counter))),
    print = FALSE
  )
  on.exit(suppressMessages(untrace(pROC:::smooth.roc)))
  count <- function(expr) {
    counter$n <- 0L
    force(expr)
    counter$n
  }
  s100b <- smooth(r.s100b)
  ndka <- smooth(r.ndka)
  expect_identical(count(roc.test(s100b, ndka, paired = FALSE, method = "ml")), 0L)
  expect_identical(count(roc.test(s100b, ndka, paired = TRUE, method = "ml")), 0L)
  expect_identical(count(roc.test(list(s100b, ndka), paired = FALSE, method = "ml")), 0L)
  expect_identical(count(cov(list(s100b, ndka), paired = FALSE, method = "ml")), 0L)
  # A percent curve is fitted again on fractions
  s100b.percent <- smooth(r.s100b.percent)
  expect_identical(count(roc.test(s100b.percent, ndka, paired = FALSE, method = "ml")), 1L)
  # Partially paired curves: not fitted again with all their observations
  s1 <- smooth(roc(aSAH$outcome, replace(aSAH$s100b, c(3, 50), NA), quiet = TRUE))
  s2 <- smooth(roc(aSAH$outcome, replace(aSAH$ndka, c(10, 90), NA), quiet = TRUE))
  expect_identical(count(roc.test(s1, s2, paired = TRUE, method = "ml")), 0L)
})

test_that("roc.test tests a difference against mu", {
  test <- roc.test(r.s100b, r.ndka, alternative = "greater", mu = -0.05)
  d <- unname(test$estimate[1] - test$estimate[2])
  se <- sqrt(var(r.s100b) + var(r.ndka) - 2 * cov(r.s100b, r.ndka))
  expect_equal(test$statistic, c(Z = (d + 0.05) / se))
  expect_equal(test$p.value, pnorm(-(d + 0.05) / se))
  expect_identical(test$null.value, c("difference in AUC" = -0.05))
  # mu does not change the CI
  expect_identical(test$conf.int, roc.test(r.s100b, r.ndka, alternative = "greater")$conf.int)
})

test_that("roc.test performs two one-sided tests with alternative = 'equivalence'", {
  test <- roc.test(r.s100b, r.ndka, alternative = "equivalence", mu = c(-0.15, 0.2))
  d <- unname(test$estimate[1] - test$estimate[2])
  se <- sqrt(var(r.s100b) + var(r.ndka) - 2 * cov(r.s100b, r.ndka))
  p <- c(pnorm(-(d + 0.15) / se), pnorm((d - 0.2) / se))
  expect_equal(test$p.value, max(p))
  expect_equal(test$statistic, c(Z = c((d + 0.15) / se, (d - 0.2) / se)[which.max(p)]))
  expect_identical(test$null.value, c("difference in AUC" = -0.15, "difference in AUC" = 0.2))
  expect_identical(test$alternative, "equivalence")
  # the two-sided CI at conf.level
  expect_identical(test$conf.int, roc.test(r.s100b, r.ndka)$conf.int)
  # A single value gives symmetric bounds, and the bounds can be in any order
  expect_identical(
    roc.test(r.s100b, r.ndka, alternative = "equivalence", mu = 0.15),
    roc.test(r.s100b, r.ndka, alternative = "equivalence", mu = c(0.15, -0.15))
  )
})

test_that("roc.test of equivalence agrees with its CI", {
  skip_on_cran()
  # The CI at conf.level lies within the bounds when the p-value is below
  # (1 - conf.level) / 2
  for (mu in c(0.1, 0.15, 0.2, 0.3)) {
    test <- roc.test(r.s100b, r.ndka, alternative = "equivalence", mu = mu, conf.level = 0.9)
    expect_identical(test$p.value < 0.05, test$conf.int[1] > -mu && test$conf.int[2] < mu)
  }
})

test_that("roc.test tests one curve and a contrast against mu", {
  test <- roc.test(r.s100b, alternative = "greater", mu = 0.6)
  expect_equal(test$statistic, c(Z = (as.numeric(auc(r.s100b)) - 0.6) / sqrt(var(r.s100b))))
  expect_identical(test$null.value, c(AUC = 0.6))
  # A contrast of two curves is the test of the two curves
  list.test <- roc.test(list(r.s100b, r.ndka), contrast = c(1, -1), alternative = "equivalence", mu = 0.2)
  test <- roc.test(r.s100b, r.ndka, alternative = "equivalence", mu = 0.2)
  expect_equal(list.test$statistic, test$statistic)
  expect_equal(list.test$p.value, test$p.value)
  expect_equal(list.test$conf.int, test$conf.int)
  expect_identical(list.test$null.value, c("contrast of AUCs" = -0.2, "contrast of AUCs" = 0.2))
})

test_that("roc.test takes mu on the scale of roc1", {
  skip_on_cran()
  test <- roc.test(r.s100b.percent, r.ndka, alternative = "equivalence", mu = 15)
  expected <- roc.test(r.s100b, r.ndka, alternative = "equivalence", mu = 0.15)
  expect_equal(test$p.value, expected$p.value)
  expect_equal(test$statistic, expected$statistic)
  expect_identical(test$null.value, c("difference in AUC" = -15, "difference in AUC" = 15))
  expect_equal(as.vector(test$conf.int), as.vector(expected$conf.int) * 100)
  expect_equal(
    roc.test(r.s100b.percent, alternative = "less", mu = 80)$p.value,
    roc.test(r.s100b, alternative = "less", mu = 0.8)$p.value
  )
})

test_that("roc.test with mu works with the bootstrap and ML", {
  skip_on_cran()
  # The same replicates: the statistic is (d - mu) / sd
  set.seed(42)
  test0 <- roc.test(r.s100b, r.ndka, method = "bootstrap", boot.n = 100, alternative = "less")
  set.seed(42)
  test <- roc.test(r.s100b, r.ndka, method = "bootstrap", boot.n = 100, alternative = "less", mu = 0.2)
  d <- unname(test$estimate[1] - test$estimate[2])
  expect_equal(test$statistic, c(D = (d - 0.2) * unname(test0$statistic) / d))
  expect_identical(test$conf.int[2], test0$conf.int[2])
  set.seed(42)
  test <- roc.test(r.s100b, r.ndka, method = "specificity", specificity = 0.9, boot.n = 100, alternative = "equivalence", mu = 0.3)
  expect_identical(names(test$null.value), rep("difference in sensitivity at 0.9 specificity", 2))
  expect_identical(unname(test$null.value), c(-0.3, 0.3))
  # One area under the PR curve: mu replaces the prevalence
  set.seed(42)
  test <- roc.test(aupr(r.s100b), alternative = "greater", mu = 0.5, boot.n = 100)
  expect_identical(test$null.value, c(AUPR = 0.5))
  area <- as.numeric(aupr(r.s100b))
  sig <- (area - test$conf.int[1]) / qnorm(0.95) # the one-sided CI
  expect_equal(test$statistic, c(D = (area - 0.5) / sig))

  # ML: the Wald statistic of the difference against mu
  s1 <- smooth(r.s100b)
  s2 <- smooth(r.ndka)
  test0 <- roc.test(s1, s2, paired = FALSE, method = "ml")
  test <- roc.test(s1, s2, paired = FALSE, method = "ml", alternative = "greater", mu = -0.1)
  d <- unname(test$estimate[1] - test$estimate[2])
  expect_equal(test$statistic, c(Z = (d + 0.1) * unname(test0$statistic) / d))
})

test_that("roc.test passes mu through the default and formula methods", {
  skip_on_cran()
  expected <- roc.test(r.s100b, r.ndka, alternative = "equivalence", mu = 0.2)
  expect_equal(roc.test(aSAH$outcome, aSAH$s100b, aSAH$ndka, alternative = "equivalence", mu = 0.2, quiet = TRUE)$p.value, expected$p.value)
  expect_equal(roc.test(outcome ~ s100b + ndka, aSAH, alternative = "equivalence", mu = 0.2, quiet = TRUE)$p.value, expected$p.value)
})

test_that("roc.test checks mu", {
  skip_on_cran()
  expect_error(roc.test(r.s100b, r.ndka, alternative = "equivalence"), "'mu' must give the equivalence bounds")
  expect_error(roc.test(r.s100b, r.ndka, alternative = "equivalence", mu = 0), "must differ")
  expect_error(roc.test(r.s100b, r.ndka, alternative = "equivalence", mu = c(0.1, 0.1)), "must differ")
  expect_error(roc.test(r.s100b, r.ndka, alternative = "equivalence", mu = 1:3 / 10), "one or two finite numbers")
  expect_error(roc.test(r.s100b, r.ndka, alternative = "equivalence", mu = c(-0.1, NA)), "one or two finite numbers")
  expect_error(roc.test(r.s100b, r.ndka, alternative = "equivalence", mu = c(-Inf, 0.1)), "one or two finite numbers")
  expect_error(roc.test(r.s100b, r.ndka, mu = c(-0.1, 0.1)), "'mu' must be a single number")
  expect_error(roc.test(r.s100b, r.ndka, mu = "0.1"), "'mu' must be a single number")
  expect_error(roc.test(r.s100b, r.ndka, mu = NA), "'mu' must be a single number")
  expect_error(roc.test(aupr(r.s100b), mu = c(0.1, 0.2)), "'mu' must be a single number")
  # The error names the user's call
  expect_identical(
    conditionCall(tryCatch(roc.test(r.s100b, r.ndka, mu = "a"), error = identity))[[1]],
    quote(roc.test.roc)
  )
})

test_that("roc.test refuses mu where it has no null value to set", {
  skip_on_cran()
  expect_error(roc.test(r.s100b, r.ndka, method = "venkatraman", mu = 0.1), "'mu' is not supported with Venkatraman's test")
  expect_error(roc.test(r.s100b, r.ndka, method = "metz.kronman", mu = 0.1), "'mu' is not supported with Metz and Kronman's test")
  expect_error(roc.test(r.s100b, method = "metz.kronman", mu = 0.1), "'mu' is not supported with Metz and Kronman's test")
  expect_error(roc.test(list(r.s100b, r.ndka, r.wfns), mu = 0.1), "'mu' is not supported with several contrasts")
  expect_error(roc.test(list(r.s100b, r.ndka, r.wfns), alternative = "equivalence", mu = 0.1), "Only two-sided tests are available with several contrasts")
  expect_error(roc.test(r.s100b, r.ndka, method = "venkatraman", alternative = "equivalence", mu = 0.1), "'mu' is not supported with Venkatraman's test")
})
