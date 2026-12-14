library(pROC)

context("multiclass-weights")

# Whole-number weights, with zeros: the curves of the replicated observations
mc.counts <- rep(c(1, 2, 0, 3), 15)
mc.replicated <- rep(seq_along(mc.response), mc.counts)

test_that("weighted one-vs-rest AUCs are those of scikit-learn", {
  # scikit-learn 1.9.1: roc_auc_score(multi_class = "ovr", sample_weight = );
  # yardstick 1.5.0 gives the same macro and macro_weighted with case_weights
  weighted <- multiclass.roc(mc.response, mc.scores, versus = "rest", weights = mc.weights)
  expect_equal(weighted$weights, mc.weights)
  expect_equal(as.numeric(weighted$auc), 0.9092475627)
  expect_equal(as.numeric(auc(weighted, average = "weighted")), 0.9102216089)
  expect_equal(as.numeric(auc(weighted, average = "micro")), 0.9107482993)
  expect_equal(attr(weighted$auc, "aucs"), c(a = 0.9027551020, b = 0.9061016144, c = 0.9188859715))
})

test_that("whole-number weights give the multiclass curve of the replicated observations", {
  for (versus in c("one", "rest")) {
    weighted <- list(
      multiclass.roc(mc.response, mc.scores, versus = versus, weights = mc.counts),
      multiclass.roc(mc.response, mc.marker, versus = versus, weights = mc.counts, quiet = TRUE)
    )
    replicated <- list(
      multiclass.roc(mc.response[mc.replicated], mc.scores[mc.replicated, ], versus = versus),
      multiclass.roc(mc.response[mc.replicated], mc.marker[mc.replicated], versus = versus, quiet = TRUE)
    )
    for (i in 1:2) {
      for (average in c("macro", "weighted")) {
        expect_equal(as.numeric(auc(weighted[[i]], average = average)), as.numeric(auc(replicated[[i]], average = average)))
      }
      expect_equal(
        as.numeric(auc(weighted[[i]], partial.auc = c(1, .8))),
        as.numeric(auc(replicated[[i]], partial.auc = c(1, .8)))
      )
    }
  }
  expect_equal(as.numeric(auc(weighted[[1]], average = "micro")), as.numeric(auc(replicated[[1]], average = "micro")))
})

test_that("unit weights give the unweighted multiclass curve", {
  ones <- rep(1, 60)
  for (versus in c("one", "rest")) {
    for (average in c("macro", "weighted")) {
      expect_equal(
        as.numeric(auc(multiclass.roc(mc.response, mc.scores, versus = versus, weights = ones), average = average)),
        as.numeric(auc(multiclass.roc(mc.response, mc.scores, versus = versus), average = average))
      )
      expect_equal(
        as.numeric(auc(multiclass.roc(mc.response, mc.marker, versus = versus, weights = ones, quiet = TRUE), average = average)),
        as.numeric(auc(multiclass.roc(mc.response, mc.marker, versus = versus, quiet = TRUE), average = average))
      )
    }
  }
})

test_that("multiclass.roc takes weights with a formula and a subset of levels", {
  d <- data.frame(y = mc.response, x = mc.marker, w = mc.weights, mc.scores)
  expect_equal(
    as.numeric(multiclass.roc(y ~ x, d, weights = w, quiet = TRUE)$auc),
    as.numeric(multiclass.roc(mc.response, mc.marker, weights = mc.weights, quiet = TRUE)$auc)
  )
  expect_equal(
    as.numeric(multiclass.roc(y ~ a + b + c, d, weights = w, versus = "rest", subset = x > 1)$auc),
    as.numeric(multiclass.roc(mc.response[mc.marker > 1], mc.scores[mc.marker > 1, ], weights = mc.weights[mc.marker > 1], versus = "rest")$auc)
  )
  sub <- mc.response %in% c("a", "c")
  for (versus in c("one", "rest")) {
    expect_equal(
      as.numeric(auc(multiclass.roc(mc.response, mc.scores, levels = c("a", "c"), versus = versus, weights = mc.weights), average = "weighted")),
      as.numeric(auc(multiclass.roc(droplevels(mc.response[sub]), mc.scores[sub, c("a", "c")], versus = versus, weights = mc.weights[sub]), average = "weighted"))
    )
  }
})

test_that("multiclass.roc validates weights", {
  skip_on_cran()
  expect_error(multiclass.roc(mc.response, mc.scores, weights = 1:3), "'weights' must be a numeric vector of the same length as 'response'.", fixed = TRUE)
  expect_error(multiclass.roc(mc.response, mc.marker, weights = rep("1", 60)), "'weights' must be a numeric vector of the same length as 'response'.", fixed = TRUE)
  expect_error(multiclass.roc(mc.response, mc.scores, versus = "rest", weights = -mc.weights), "'weights' must be non-negative, with a finite sum.", fixed = TRUE)
})

test_that("observations with a missing weight are dropped", {
  w <- mc.weights
  w[c(4, 33)] <- NA
  complete <- !is.na(w)
  for (versus in c("one", "rest")) {
    expect_equal(
      as.numeric(auc(multiclass.roc(mc.response, mc.scores, versus = versus, weights = w), average = "weighted")),
      as.numeric(auc(multiclass.roc(mc.response[complete], mc.scores[complete, ], versus = versus, weights = w[complete]), average = "weighted"))
    )
  }
  expect_equal(multiclass_rows(multiclass.roc(mc.response, mc.scores, weights = w)), which(complete))
  expect_equal(multiclass_rows(multiclass.roc(mc.response, mc.scores, weights = mc.counts)), which(mc.counts > 0))
})

test_that("a class without weight is a level without observation", {
  skip_on_cran()
  w <- ifelse(mc.response == "c", 0, mc.weights)
  expect_warning(mc <- multiclass.roc(mc.response, mc.scores, weights = w), "No observation for response level(s): c", fixed = TRUE)
  expect_equal(mc$levels, c("a", "b"))
  expect_warning(mc <- multiclass.roc(mc.response, mc.marker, weights = w, versus = "rest", quiet = TRUE), "No observation for response level(s): c", fixed = TRUE)
  expect_equal(mc$levels, c("a", "b"))
})

test_that("a missing weight outside the levels does not matter without na.rm", {
  w <- mc.weights
  w[mc.response == "c"][1] <- NA
  expect_equal(
    as.numeric(multiclass.roc(mc.response, mc.marker, levels = c("a", "b"), weights = w, na.rm = FALSE, quiet = TRUE)$auc),
    as.numeric(multiclass.roc(mc.response, mc.marker, levels = c("a", "b"), weights = mc.weights, quiet = TRUE)$auc)
  )
  expect_equal(
    as.numeric(auc(roc(mc.response, mc.marker, levels = c("a", "b"), weights = w, na.rm = FALSE, quiet = TRUE))),
    as.numeric(auc(roc(mc.response, mc.marker, levels = c("a", "b"), weights = mc.weights, quiet = TRUE)))
  )
  # in the levels: no curve
  w[1] <- NA
  expect_identical(roc(mc.response, mc.marker, levels = c("a", "b"), weights = w, na.rm = FALSE, quiet = TRUE), NA)
})

test_that("observations are resampled with their weight", {
  skip_on_cran()
  idx <- c(1:15, 1:5, 21:30, 30, 30, 36:60)
  for (versus in c("one", "rest")) {
    for (average in c("macro", "weighted", if (versus == "rest") "micro")) {
      mc <- multiclass.roc(mc.response, mc.scores, versus = versus, weights = mc.weights)
      mc$auc <- auc(mc, average = average)
      mc.idx <- multiclass.roc(mc.response[idx], mc.scores[idx, ], versus = versus, weights = mc.weights[idx])
      expect_equal(multiclass_resampled_auc(mc, idx), as.numeric(auc(mc.idx, average = average)))
    }
    uv <- multiclass.roc(mc.response, mc.marker, versus = versus, weights = mc.weights, direction = "<")
    uv$auc <- auc(uv, average = "weighted")
    uv.idx <- multiclass.roc(mc.response[idx], mc.marker[idx], versus = versus, weights = mc.weights[idx], direction = "<")
    expect_equal(multiclass_resampled_auc(uv, idx), as.numeric(auc(uv.idx, average = "weighted")))
  }
  weighted <- multiclass.roc(mc.response, mc.scores, weights = mc.counts)
  idx <- multiclass_resample_idx(weighted, stratified = TRUE)
  expect_true(all(mc.counts[idx] > 0))
  ci.weighted <- ci(weighted, boot.n = 20)
  expect_s3_class(ci.weighted, "ci.auc")
  expect_false(is.unsorted(ci.weighted))
})

test_that("multiclass curves with different weights are not paired", {
  skip_on_cran()
  weighted <- multiclass.roc(mc.response, mc.scores, weights = mc.weights)
  expect_true(are.paired(weighted, multiclass.roc(mc.response, mc.marker, weights = mc.weights, quiet = TRUE)))
  expect_false(are.paired(weighted, mc.ovo))
  expect_warning(ht <- roc.test(weighted, mc.ovo, boot.n = 20), "ROC curves with different observation weights are not paired.", fixed = TRUE)
  expect_equal(ht$method, "Bootstrap test for two multiclass ROC curves")
  expect_warning(expect_identical(cov(weighted, mc.ovo), 0), "ROC curves with different observation weights are not paired.", fixed = TRUE)
  expect_error(roc.test(weighted, mc.ovo, paired = TRUE), "'paired = TRUE' cannot be applied to ROC curves with different observation weights.", fixed = TRUE)
  expect_error(cov(weighted, mc.ovo, paired = TRUE), "'paired = TRUE' cannot be applied to ROC curves with different observation weights.", fixed = TRUE)
  expect_silent(roc.test(weighted, mc.ovo, boot.n = 20, paired = FALSE))
})
