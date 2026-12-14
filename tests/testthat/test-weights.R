context("observation weights")

# Whole-number weights, with zeros: the curve of the replicated observations
k <- rep_len(c(2, 0, 1, 3, 1), nrow(aSAH))
# Fractional weights
w <- rep_len(c(0.3, 1.7, 0.9, 2.2, 0.1, 1), nrow(aSAH))

test_that("unit weights give the unweighted curve", {
  for (marker in c("s100b", "wfns")) {
    r <- roc(aSAH$outcome, aSAH[[marker]], quiet = TRUE)
    r.w <- roc(aSAH$outcome, aSAH[[marker]], weights = rep(1, nrow(aSAH)), quiet = TRUE)
    expect_identical(r.w$sensitivities, r$sensitivities)
    expect_identical(r.w$specificities, r$specificities)
    expect_identical(r.w$thresholds, r$thresholds)
    expect_identical(as.numeric(r.w$auc), as.numeric(r$auc))
  }
})

test_that("whole-number weights give the curve of the replicated observations", {
  for (marker in c("s100b", "wfns")) {
    for (percent in c(FALSE, TRUE)) {
      r.w <- roc(aSAH$outcome, aSAH[[marker]], weights = k, percent = percent, quiet = TRUE)
      r.rep <- roc(rep(aSAH$outcome, k), rep(aSAH[[marker]], k), percent = percent, quiet = TRUE)
      expect_identical(r.w$sensitivities, r.rep$sensitivities)
      expect_identical(r.w$specificities, r.rep$specificities)
      expect_identical(r.w$thresholds, r.rep$thresholds)
      expect_identical(r.w$direction, r.rep$direction)
      expect_identical(as.numeric(r.w$auc), as.numeric(r.rep$auc))
      for (x in c("all", "local maximas", "convex hull", "best")) {
        expect_identical(coords(r.w, x, ret = "all"), coords(r.rep, x, ret = "all"))
      }
    }
  }
  # the observations with a weight of 0 are not in the curve
  r.w <- roc(aSAH$outcome, aSAH$s100b, weights = k, quiet = TRUE)
  expect_identical(r.w$predictor, aSAH$s100b[k > 0])
  expect_identical(r.w$weights, k[k > 0])
  expect_identical(r.w$original.weights, k)
})

test_that("the weighted AUC is the weighted proportion of concordant pairs", {
  r.w <- roc(aSAH$outcome, aSAH$s100b, weights = w, quiet = TRUE)
  cases <- which(aSAH$outcome == "Poor")
  controls <- which(aSAH$outcome == "Good")
  concordant <- outer(aSAH$s100b[cases], aSAH$s100b[controls], ">") +
    outer(aSAH$s100b[cases], aSAH$s100b[controls], "==") / 2
  expected <- sum(concordant * outer(w[cases], w[controls])) / (sum(w[cases]) * sum(w[controls]))
  expect_equal(as.numeric(r.w$auc), expected)
  # weighted counts
  co <- coords(r.w, 0.205, ret = c("tp", "fn", "tn", "fp"))
  expect_equal(co$tp, sum(w[cases][aSAH$s100b[cases] > 0.205]))
  expect_equal(co$tp + co$fn, sum(w[cases]))
  expect_equal(co$tn, sum(w[controls][aSAH$s100b[controls] < 0.205]))
  expect_equal(co$tn + co$fp, sum(w[controls]))
})

test_that("weights are used with percent, direction '>', ordered predictors and levels", {
  manual.auc <- function(response, predictor, weights) {
    cases <- which(response == "Poor")
    controls <- which(response == "Good")
    concordant <- outer(predictor[cases], predictor[controls], ">") + outer(predictor[cases], predictor[controls], "==") / 2
    sum(concordant * outer(weights[cases], weights[controls])) / (sum(weights[cases]) * sum(weights[controls]))
  }
  expected <- manual.auc(aSAH$outcome, aSAH$s100b, w)
  expect_equal(as.numeric(roc(aSAH$outcome, aSAH$s100b, weights = w, percent = TRUE, quiet = TRUE)$auc), 100 * expected)
  expect_equal(as.numeric(roc(aSAH$outcome, -aSAH$s100b, weights = w, direction = ">", quiet = TRUE)$auc), expected)
  expect_equal(as.numeric(roc(aSAH$outcome, aSAH$s100b, weights = w, levels = c("Poor", "Good"), direction = ">", quiet = TRUE)$auc), expected)
  expect_equal(
    as.numeric(roc(aSAH$outcome, aSAH$wfns, weights = w, quiet = TRUE)$auc),
    manual.auc(aSAH$outcome, as.integer(aSAH$wfns), w)
  )
  # more than 2 response levels
  expect_equal(
    as.numeric(roc(aSAH$gos6, aSAH$s100b, weights = w, levels = c(5, 1), quiet = TRUE)$auc),
    as.numeric(roc(aSAH$gos6[aSAH$gos6 %in% c(1, 5)], aSAH$s100b[aSAH$gos6 %in% c(1, 5)], weights = w[aSAH$gos6 %in% c(1, 5)], levels = c(5, 1), quiet = TRUE)$auc)
  )
  # the shortcuts pass them on
  expect_equal(as.numeric(auc(aSAH$outcome, aSAH$s100b, weights = w, quiet = TRUE)), expected)
})

test_that("integer, very large and very small weights build a curve", {
  r <- roc(aSAH$outcome, aSAH$s100b, quiet = TRUE)
  expect_identical(roc(aSAH$outcome, aSAH$s100b, weights = rep(30000000L, nrow(aSAH)), quiet = TRUE)$sensitivities, r$sensitivities)
  tiny <- rep(1, nrow(aSAH))
  tiny[7] <- 1e-17
  r.tiny <- roc(aSAH$outcome, aSAH$ndka, weights = tiny, quiet = TRUE)
  expect_equal(as.numeric(r.tiny$auc), as.numeric(roc(aSAH$outcome[-7], aSAH$ndka[-7], quiet = TRUE)$auc))
  expect_error(roc(aSAH$outcome, aSAH$s100b, weights = rep(1e307, nrow(aSAH)), quiet = TRUE), "finite sum")
})

test_that("the weighted curve starts and ends exactly", {
  r.w <- roc(aSAH$outcome, aSAH$s100b, weights = w, percent = TRUE, quiet = TRUE)
  expect_identical(range(r.w$sensitivities), c(0, 100))
  expect_identical(range(r.w$specificities), c(0, 100))
})

test_that("direction = 'auto' compares the weighted medians", {
  # Unweighted medians: controls 2 < cases 3. Weighted: controls 2 > cases 1
  response <- c(0, 0, 0, 1, 1, 1)
  predictor <- c(1, 2, 3, 1, 3, 4)
  expect_identical(roc(response, predictor, quiet = TRUE)$direction, "<")
  expect_identical(roc(response, predictor, weights = c(1, 1, 1, 10, 1, 1), quiet = TRUE)$direction, ">")
})

test_that("direction = 'auto' works with weights on large integer predictors", {
  expect_identical(roc(c(0, 1), c(.Machine$integer.max, 1L), weights = c(1, 1), quiet = TRUE)$direction, ">")
  # Controls' weighted median is integer.max - 0.5, below the case
  predictor <- c(.Machine$integer.max - 1L, .Machine$integer.max, .Machine$integer.max)
  expect_identical(roc(c(0, 0, 1), predictor, weights = c(1, 1, 1), quiet = TRUE)$direction, "<")
})

test_that("weights work with a formula, missing values and subset", {
  aSAH.w <- aSAH
  aSAH.w$w <- w
  aSAH.w$w[3] <- NA
  expected <- roc(aSAH.w$outcome[-3], aSAH.w$s100b[-3], weights = w[-3], quiet = TRUE)
  r.f <- roc(outcome ~ s100b, aSAH.w, weights = w, quiet = TRUE)
  expect_identical(r.f$sensitivities, expected$sensitivities)
  expect_identical(as.numeric(r.f$auc), as.numeric(expected$auc))
  expect_identical(roc(aSAH.w$outcome, aSAH.w$s100b, weights = aSAH.w$w, na.rm = FALSE, quiet = TRUE), NA)

  female <- aSAH$gender == "Female"
  r.sub <- roc(outcome ~ s100b + ndka, aSAH, weights = w, subset = gender == "Female", quiet = TRUE)
  expect_identical(
    as.numeric(r.sub$ndka$auc),
    as.numeric(roc(aSAH$outcome[female], aSAH$ndka[female], weights = w[female], quiet = TRUE)$auc)
  )
  # the other formula methods refuse them
  expect_error(auc(outcome ~ s100b, aSAH, weights = w), "weights are not supported")
})

test_that("weights are a column of a data.frame", {
  aSAH.w <- aSAH
  aSAH.w$w <- w
  female <- aSAH.w[aSAH.w$gender == "Female", ]
  expected <- roc(female$outcome, female$s100b, weights = female$w, quiet = TRUE)
  expect_identical(roc(female, outcome, s100b, weights = w, quiet = TRUE)$sensitivities, expected$sensitivities)
  expect_identical(roc(female, "outcome", "s100b", weights = "w", quiet = TRUE)$sensitivities, expected$sensitivities)
  expect_identical(roc_(female, "outcome", "s100b", weights = "w", quiet = TRUE)$sensitivities, expected$sensitivities)
  # the column, not a variable of the same name in the calling environment
  aSAH.w$k <- w
  aSAH.w$weights <- w
  expect_identical(roc(aSAH.w, outcome, s100b, weights = k, quiet = TRUE)$weights, w)
  expect_identical(roc(aSAH.w, outcome, s100b, weights = weights, quiet = TRUE)$weights, w)
  expect_error(roc_(aSAH, "outcome", "s100b", weights = "w", quiet = TRUE), "Column 'w' not present")
  expect_error(roc_(aSAH, "outcome", "s100b", weights = w, quiet = TRUE), "name of a column")
  expect_warning(expect_error(roc(aSAH, outcome, s100b, weights = w, quiet = TRUE), "Column 'w' not present"), "non-standard evaluation")
  expect_null(roc(aSAH, outcome, s100b, weights = NULL, quiet = TRUE)$weights)
})

test_that("the weights are used with the superseded ret of roc.data.frame", {
  aSAH.w <- aSAH
  aSAH.w$w <- w
  expected <- roc(aSAH.w$outcome, aSAH.w$s100b, weights = w, quiet = TRUE)
  expect_identical(roc(aSAH.w, outcome, s100b, weights = w, ret = "coords", quiet = TRUE)$sensitivity, coords(expected)$sensitivity)
})

test_that("invalid weights are refused", {
  skip_on_cran()
  expect_error(roc(aSAH$outcome, aSAH$s100b, weights = w[-1], quiet = TRUE), "same length")
  expect_error(roc(aSAH$outcome, aSAH$s100b, weights = -w, quiet = TRUE), "non-negative")
  expect_error(roc(aSAH$outcome, aSAH$s100b, weights = as.character(w), quiet = TRUE), "numeric")
  expect_error(roc(controls = 1:3, cases = 2:4, weights = rep(1, 6), quiet = TRUE), "response")
  expect_error(roc(density.controls = dnorm(-3:3), density.cases = dnorm(-3:3, 1), weights = rep(1, 7)), "response")
  expect_error(roc(aSAH$outcome, aSAH$s100b, weights = as.numeric(aSAH$outcome == "Good"), quiet = TRUE), "No case observation")
})

test_that("print shows the observation weights", {
  expect_output(print(roc(aSAH$outcome, aSAH$s100b, weights = k, quiet = TRUE)), "Observation weights: 91 controls, 66 cases.", fixed = TRUE)
})

test_that("the bootstrap works with observation weights", {
  r.w <- roc(aSAH$outcome, aSAH$s100b, weights = w, quiet = TRUE)
  r.w2 <- roc(aSAH$outcome, aSAH$ndka, weights = w, quiet = TRUE)
  for (stratified in c(TRUE, FALSE)) {
    ci <- ci.auc(r.w, boot.n = 10, boot.stratified = stratified, progress = FALSE)
    expect_identical(attr(ci, "method"), "bootstrap")
    expect_false(is.unsorted(ci))
    expect_true(is.finite(var(r.w, boot.n = 10, boot.stratified = stratified, progress = FALSE)))
    expect_true(is.finite(cov(r.w, r.w2, boot.n = 10, boot.stratified = stratified, progress = FALSE)))
  }
  expect_identical(dim(ci.thresholds(r.w, thresholds = c(0.2, 0.5), boot.n = 10, progress = FALSE)$sensitivity), c(2L, 3L))
  expect_identical(dim(ci.se(r.w, specificities = c(0.5, 0.9), boot.n = 10, progress = FALSE)), c(2L, 3L))
  expect_identical(dim(ci.sp(r.w, sensitivities = c(0.5, 0.9), boot.n = 10, progress = FALSE)), c(2L, 3L))
  expect_identical(dim(ci.coords(r.w, x = 0.2, ret = "tp", boot.n = 10, progress = FALSE)$tp), c(1L, 3L))

  # the replicates are the weighted AUCs of the resamples
  set.seed(42)
  boot.var <- var(r.w, boot.n = 10, boot.stratified = FALSE, progress = FALSE)
  set.seed(42)
  expected.var <- var(replicate(10, {
    idx <- sample.int(nrow(aSAH), replace = TRUE)
    as.numeric(roc(aSAH$outcome[idx], aSAH$s100b[idx], weights = w[idx], levels = c("Good", "Poor"), direction = "<")$auc)
  }))
  expect_equal(boot.var, expected.var)
  # ordered predictor
  r.wo <- roc(aSAH$outcome, aSAH$wfns, weights = w, quiet = TRUE)
  expect_identical(dim(ci.thresholds(r.wo, thresholds = c("2", "4"), boot.n = 10, progress = FALSE)$sensitivity), c(2L, 3L))
  expect_false(is.unsorted(ci.auc(r.wo, boot.n = 10, progress = FALSE)))

  # two curves
  expect_true(are.paired(r.w, r.w2))
  expect_message(test <- roc.test(r.w, r.w2, boot.n = 10, progress = FALSE), "paired: TRUE")
  expect_identical(unname(test$estimate), c(as.numeric(r.w$auc), as.numeric(r.w2$auc)))
  expect_match(test$method, "Bootstrap")
  # the same resamples for both curves
  expect_identical(unname(roc.test(r.w, r.w, boot.n = 10, progress = FALSE, paired = TRUE)$statistic), 0)
  expect_match(roc.test(r.w, r.w2, paired = FALSE, boot.n = 10, progress = FALSE)$method, "Bootstrap")
  # the default method removes the missing values with their weights
  ndka.missing <- replace(aSAH$ndka, 3, NA)
  test.na <- roc.test(aSAH$outcome, aSAH$s100b, ndka.missing, weights = w, boot.n = 10, progress = FALSE, quiet = TRUE)
  expect_identical(test.na$roc2$weights, w[-3])
  expect_error(roc.test(aSAH$outcome, aSAH$s100b, ndka.missing, weights = w[-1], boot.n = 10, progress = FALSE, quiet = TRUE), "same length")
  expect_error(roc.test(aSAH$outcome, aSAH$s100b, aSAH$ndka, weights = w[1:50], boot.n = 10, progress = FALSE, quiet = TRUE), "same length")
  expect_match(roc.test(r.w, r.w2, method = "specificity", specificity = 0.9, paired = TRUE, boot.n = 10, progress = FALSE)$method, "Specificity")
})

test_that("a single weighted curve is tested with the bootstrap", {
  r.w <- roc(aSAH$outcome, aSAH$s100b, weights = w, quiet = TRUE)
  test <- roc.test(r.w, boot.n = 10, progress = FALSE)
  expect_identical(test$method, "Bootstrap test for one ROC curve")
  expect_identical(unname(test$estimate), as.numeric(r.w$auc))
  set.seed(42)
  statistic <- roc.test(r.w, boot.n = 10, progress = FALSE)$statistic
  set.seed(42)
  expect_equal(unname(statistic), (as.numeric(r.w$auc) - 0.5) / sqrt(var(r.w, boot.n = 10, progress = FALSE)))
  expect_error(roc.test(r.w, method = "delong"), "not supported for ROC curves with observation weights")
  # the default method passes the weights on
  test <- roc.test(aSAH$outcome, aSAH$s100b, weights = w, boot.n = 10, progress = FALSE, quiet = TRUE)
  expect_identical(test$method, "Bootstrap test for one ROC curve")
  expect_identical(test$roc1$weights, w)
  expect_identical(unname(test$estimate), as.numeric(r.w$auc))
  test <- roc.test(aSAH$outcome, replace(aSAH$s100b, 3, NA), weights = w, boot.n = 10, progress = FALSE, quiet = TRUE)
  expect_identical(test$roc1$weights, w[-3])
})

test_that("pairing requires identical weights", {
  skip_on_cran()
  r.w <- roc(aSAH$outcome, aSAH$s100b, weights = w, quiet = TRUE)
  r.w2 <- roc(aSAH$outcome, aSAH$ndka, weights = rev(w), quiet = TRUE)
  for (other in list(r.w2, r.ndka)) {
    expect_identical(are.paired(r.w, other), FALSE)
    expect_identical(are.paired(other, r.w, return.paired.rocs = TRUE), FALSE)
    expect_warning(test <- roc.test(r.w, other, boot.n = 10, progress = FALSE), "different observation weights")
    expect_match(test$method, "two ROC curves")
    expect_warning(expect_identical(cov(r.w, other, boot.n = 10, progress = FALSE), 0), "different observation weights")
    expect_error(roc.test(r.w, other, paired = TRUE, boot.n = 10, progress = FALSE), "different observation weights")
    expect_error(cov(r.w, other, paired = TRUE, boot.n = 10, progress = FALSE), "different observation weights")
    # asked for: no warning
    expect_warning(roc.test(r.w, other, paired = FALSE, boot.n = 10, progress = FALSE), NA)
  }
  # the same weights as integer or double
  expect_true(are.paired(
    roc(aSAH$outcome, aSAH$s100b, weights = k, quiet = TRUE),
    roc(aSAH$outcome, aSAH$ndka, weights = as.integer(k), quiet = TRUE)
  ))
})

test_that("lists of weighted curves are compared with the bootstrap", {
  skip_on_cran()
  r.w <- roc(aSAH$outcome, aSAH$s100b, weights = w, quiet = TRUE)
  r.w2 <- roc(aSAH$outcome, aSAH$ndka, weights = w, quiet = TRUE)
  r.w3 <- roc(aSAH$outcome, aSAH$wfns, weights = w, quiet = TRUE)
  # as two curves
  set.seed(42)
  expect_message(test.two <- roc.test(r.w, r.w2, boot.n = 10, progress = FALSE), "paired: TRUE")
  set.seed(42)
  expect_message(test.list <- roc.test(list(r.w, r.w2), boot.n = 10, progress = FALSE), "paired: TRUE")
  expect_equal(unname(test.list$statistic), unname(test.two$statistic))
  expect_equal(test.list$p.value, test.two$p.value)
  # the weighted AUCs and their variances
  expect_message(test <- roc.test(list(r.w, r.w2, r.w3), boot.n = 10, progress = FALSE), "paired: TRUE")
  expect_match(test$method, "Bootstrap")
  expect_identical(unname(test$estimate), c(as.numeric(r.w$auc), as.numeric(r.w2$auc), as.numeric(r.w3$auc)))
  set.seed(42)
  expect_message(covs <- cov(list(r.w, r.w2, r.w3), boot.n = 10, progress = FALSE), "paired: TRUE")
  set.seed(42)
  expect_equal(covs[1, 1], var(r.w, boot.n = 10, progress = FALSE))
  expect_error(roc.test(list(r.w, r.w2, r.w3), method = "delong", paired = TRUE), "not supported for ROC curves with observation weights")
  expect_error(cov(list(r.w, r.w2, r.w3), method = "delong", paired = TRUE), "not supported for ROC curves with observation weights")

  # different weights: not paired
  r.rev <- roc(aSAH$outcome, aSAH$ndka, weights = rev(w), quiet = TRUE)
  for (other in list(r.rev, r.ndka)) {
    expect_warning(test <- roc.test(list(r.w, other, r.w3), boot.n = 10, progress = FALSE), "different observation weights")
    expect_match(test$method, "Bootstrap test for 3 ROC curves")
    expect_error(roc.test(list(r.w, other, r.w3), paired = TRUE, boot.n = 10, progress = FALSE), "different observation weights")
    expect_warning(covs <- cov(list(r.w, other, r.w3), boot.n = 10, progress = FALSE), "different observation weights")
    expect_identical(covs[1, 2], 0)
    expect_error(cov(list(r.w, other, r.w3), paired = TRUE, boot.n = 10, progress = FALSE), "different observation weights")
    expect_warning(roc.test(list(r.w, other, r.w3), paired = FALSE, boot.n = 10, progress = FALSE), NA)
  }
})

test_that("curves with the same weights are paired on their common observations", {
  k.missing <- replace(k, 1, NA)
  ndka.missing <- replace(aSAH$ndka, 4, NA)
  r.k <- roc(aSAH$outcome, aSAH$s100b, weights = k.missing, quiet = TRUE)
  r.k2 <- roc(aSAH$outcome, ndka.missing, weights = k.missing, quiet = TRUE)
  paired <- are.paired(r.k, r.k2, return.paired.rocs = TRUE)
  expect_true(paired)
  keep <- !is.na(k.missing) & k.missing > 0 & !is.na(ndka.missing)
  expect_identical(attr(paired, "roc1")$predictor, aSAH$s100b[keep])
  # roc2 lost no observation: it is the input curve
  expect_identical(attr(paired, "roc2"), r.k2)
  expect_identical(as.vector(attr(paired, "roc2")$predictor), aSAH$ndka[keep])
  expect_identical(attr(paired, "roc1")$weights, k[keep])
  expect_identical(attr(paired, "roc2")$weights, k[keep])
})

test_that("what has no weighted version is refused", {
  skip_on_cran()
  r.w <- roc(aSAH$outcome, aSAH$s100b, weights = w, quiet = TRUE)
  refused <- "not supported for ROC curves with observation weights"
  expect_error(ci.auc(r.w, method = "delong"), refused)
  # also where DeLong's CI is not defined
  expect_error(ci.auc(roc(c(0, 0, 0, 0, 1), c(1, 2, 3, 4, 3.5), weights = c(1, 2, 1, 2, 1), quiet = TRUE), method = "delong"), refused)
  expect_error(var(r.w, method = "delong"), refused)
  expect_error(var(r.w, method = "obuchowski"), refused)
  expect_error(smooth(r.w), refused)
  expect_error(roc(aSAH$outcome, aSAH$s100b, weights = w, smooth = TRUE, quiet = TRUE), refused)
  r.w2 <- roc(aSAH$outcome, aSAH$ndka, weights = w, quiet = TRUE)
  expect_error(roc.test(r.w, r.w2, method = "delong", paired = TRUE), refused)
  expect_error(roc.test(r.w, r.ndka, method = "delong", paired = FALSE), refused)
  expect_error(roc.test(r.w2, r.w, method = "venkatraman", paired = TRUE), refused)
  expect_error(roc.test(r.ndka, r.w, method = "venkatraman", paired = FALSE), refused)
  expect_error(cov(r.w, r.w2, method = "delong", paired = TRUE), refused)
  expect_error(cov(r.w2, r.w, method = "obuchowski", paired = TRUE), refused)
  expect_error(power.roc.test(r.w), refused)
  expect_error(power.roc.test(r.ndka, r.w), refused)
})

test_that("weighted percent curves end exactly on 0 and 100", {
  # 100 * W / W is not always 100 with fractional weights
  w <- c(0.3, 1 / 3, 0.7, 0.2, 1 / 3, 1.1, 0.7, 0.3)
  response <- c(0, 0, 0, 1, 1, 1, 1, 0)
  predictor <- c(1, 2, 3, 2, 3, 4, 5, 1)
  for (r in list(
    roc(response, predictor, weights = w, percent = TRUE, direction = "<", quiet = TRUE),
    roc(response, -predictor, weights = w, percent = TRUE, direction = ">", quiet = TRUE),
    roc(response, ordered(predictor), weights = w, percent = TRUE, direction = "<", quiet = TRUE)
  )) {
    expect_identical(range(r$specificities), c(0, 100))
    expect_identical(range(r$sensitivities), c(0, 100))
    expect_false(is.unsorted(rev(r$sensitivities)))
  }
})

test_that("one-sided CIs of counts are bounded by the total weight of the class", {
  r <- roc(aSAH$outcome, aSAH$s100b, weights = rep(2, nrow(aSAH)), quiet = TRUE)
  ci <- ci.coords(r, 0.5, input = "sp", ret = c("tp", "fp"), sides = "lower", boot.n = 5, progress = "none")
  expect_equal(unname(ci$tp[, 3]), 82)
  expect_equal(unname(ci$fp[, 3]), 144)
  ci <- ci.coords(r, 0.5, input = "sp", ret = "tp", sides = "lower", boot.n = 5, boot.stratified = FALSE, progress = "none")
  expect_equal(unname(ci$tp[, 3]), 226)
  # Unequal weights: a resample can reach the class size times the largest weight
  r <- roc(aSAH$outcome, aSAH$s100b, weights = rep(c(1, 3), length.out = 113), quiet = TRUE)
  ci <- ci.coords(r, 0, input = "sp", ret = c("tp", "fp"), sides = "lower", boot.n = 5, progress = "none")
  expect_equal(unname(c(ci$tp[, 3], ci$fp[, 3])), c(41, 72) * 3)
  ci <- ci.coords(r, 0, input = "sp", ret = c("tp", "fp"), sides = "lower", boot.n = 5, boot.stratified = FALSE, progress = "none")
  expect_equal(unname(c(ci$tp[, 3], ci$fp[, 3])), c(113, 113) * 3)
})

test_that("the ends of a percent curve with fractional weights have exact counts", {
  y <- c(0, 0, 1, 1, 1)
  x <- c(1, 2, 2, 3, 4)
  w <- c(0.8, 1.1, 0.2, 0.9, 1.4)
  ret <- c("tp", "fp", "tn", "fn", "lr_pos")
  fraction <- coords(roc(y, x, weights = w, direction = "<", quiet = TRUE), "all", ret = ret)
  percent <- coords(roc(y, x, weights = w, direction = "<", quiet = TRUE, percent = TRUE), "all", ret = ret)
  expect_identical(percent$fp[3:5], c(0, 0, 0))
  expect_identical(percent$tp[5], 0)
  expect_identical(percent$lr_pos[3:5], c(Inf, Inf, NaN))
  expect_equal(percent, fraction)
})
