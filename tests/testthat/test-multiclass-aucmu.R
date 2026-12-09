# S(i, j) of Kleiman and Page (2019, eq. 3 and 4): the Mann-Whitney AUC of
# the classes i and j on the difference of their scores
aucmu_pair <- function(scores, response, i, j) {
  difference <- scores[, i] - scores[, j]
  higher <- outer(difference[response == i], difference[response == j], "-")
  mean((higher > 0) + (higher == 0) / 2)
}

test_that("score = \"difference\" computes AUCmu", {
  pairs <- c(
    "a/b" = aucmu_pair(mc.scores, mc.response, "a", "b"),
    "a/c" = aucmu_pair(mc.scores, mc.response, "a", "c"),
    "b/c" = aucmu_pair(mc.scores, mc.response, "b", "c")
  )
  expect_s3_class(mc.mu, "mv.multiclass.roc")
  expect_identical(mc.mu$score, "difference")
  expect_identical(mc.ovo$score, "class")
  expect_equal(as.numeric(mc.mu$auc), mean(pairs))
  expect_equal(attr(mc.mu$auc, "aucs"), pairs)
  # one curve per pair, with the first class as controls
  expect_named(mc.mu$rocs, names(pairs))
  for (roc in mc.mu$rocs) {
    expect_s3_class(roc, "roc")
    expect_identical(roc$direction, ">")
  }
  expect_equal(as.numeric(mc.mu$rocs[["a/b"]]$controls), unname((mc.scores[, "a"] - mc.scores[, "b"])[mc.response == "a"]))
})

test_that("AUCmu is 1 when argmax classifies every observation, where M is not", {
  # each prediction has its highest probability for its class
  # (as Kleiman and Page 2019, Figure 1)
  response <- factor(c("a", "b", "c"))
  scores <- rbind(c(0.4, 0.35, 0.25), c(0.45, 0.5, 0.05), c(0.1, 0.3, 0.6))
  colnames(scores) <- levels(response)
  expect_equal(as.numeric(auc(multiclass.roc(response, scores, score = "difference"))), 1)
  expect_lt(as.numeric(auc(multiclass.roc(response, scores))), 1)
})

test_that("AUCmu of two classes is the AUC of the difference", {
  two <- multiclass.roc(mc.response, mc.scores, levels = c("a", "b"), score = "difference")
  expect_equal(as.numeric(two$auc), aucmu_pair(mc.scores, mc.response, "a", "b"))
  # and M when the scores sum to 1
  scores <- mc.scores[, c("a", "b")] / rowSums(mc.scores[, c("a", "b")])
  expect_equal(
    as.numeric(multiclass.roc(mc.response, scores, levels = c("a", "b"), score = "difference")$auc),
    as.numeric(multiclass.roc(mc.response, scores, levels = c("a", "b"))$auc)
  )
})

test_that("score = \"difference\" is refused where it is not defined", {
  expect_error(multiclass.roc(mc.response, mc.marker, score = "difference"), "'score = \"difference\"' needs a 'predictor' with one column per class", fixed = TRUE)
  expect_error(multiclass.roc(mc.response ~ mc.marker, score = "difference"), "'score = \"difference\"'", fixed = TRUE)
  expect_error(multiclass.roc(mc.response, mc.scores, score = "difference", versus = "rest"), "'score = \"difference\"' is only available for one-vs-one", fixed = TRUE)
  expect_error(multiclass.roc(mc.response, mc.scores, score = "ratio"), "'arg' should be one of")
  expect_error(multiclass.roc(mc.response, mc.scores, score = "difference", direction = "auto"), "direction")
  expect_error(auc(mc.mu, average = "micro"), "one-vs-rest")
})

test_that("score = \"difference\" with direction, percent, formula and data frames", {
  reversed <- multiclass.roc(mc.response, -mc.scores, score = "difference", direction = "<")
  expect_equal(as.numeric(reversed$auc), as.numeric(mc.mu$auc))
  percent <- multiclass.roc(mc.response, mc.scores, score = "difference", percent = TRUE)
  expect_equal(as.numeric(percent$auc), 100 * as.numeric(mc.mu$auc))
  data <- data.frame(response = mc.response, mc.scores)
  expect_equal(as.numeric(multiclass.roc(response ~ a + b + c, data, score = "difference")$auc), as.numeric(mc.mu$auc))
  expect_equal(as.numeric(multiclass.roc(mc.response, as.data.frame(mc.scores), score = "difference")$auc), as.numeric(mc.mu$auc))
})

test_that("a missing score leaves the pairs of its column only", {
  scores <- mc.scores
  scores[1, "b"] <- NA
  mc <- multiclass.roc(mc.response, scores, score = "difference")
  expect_length(mc$rocs[["a/b"]]$controls, 19)
  expect_length(mc$rocs[["a/c"]]$controls, 20)
  expect_equal(attr(mc$auc, "aucs")[["a/c"]], attr(mc.mu$auc, "aucs")[["a/c"]])
  expect_equal(attr(mc$auc, "aucs")[["a/b"]], aucmu_pair(scores[-1, ], mc.response[-1], "a", "b"))
})

test_that("averages, partial AUC and weights of score = \"difference\"", {
  sizes <- table(mc.response)
  pairs <- attr(mc.mu$auc, "aucs")
  shares <- c(sizes[["a"]] + sizes[["b"]], sizes[["a"]] + sizes[["c"]], sizes[["b"]] + sizes[["c"]])
  expect_equal(as.numeric(auc(mc.mu, average = "weighted")), sum(pairs * shares) / sum(shares))
  partial <- auc(mc.mu, partial.auc = c(1, 0.8))
  expect_equal(as.numeric(partial), mean(vapply(mc.mu$rocs, auc, numeric(1), partial.auc = c(1, 0.8))))
  weighted <- multiclass.roc(mc.response, mc.scores, score = "difference", weights = mc.weights)
  keep <- mc.response %in% c("a", "b")
  pair <- roc(mc.response[keep], (mc.scores[, "a"] - mc.scores[, "b"])[keep], levels = c("a", "b"), direction = ">", weights = mc.weights[keep])
  expect_equal(attr(weighted$auc, "aucs")[["a/b"]], as.numeric(auc(pair)))
})

test_that("print shows AUCmu", {
  expect_output(print(mc.mu$auc), "Multi-class area under the curve \\(AUC.+\\): 0.9402")
  expect_output(print(auc(mc.mu, average = "weighted")), "weighted average\\): 0.9408")
  expect_output(print(mc.mu), "AUC of each pair")
})

test_that("DeLong-type variance of AUCmu", {
  # Xu (2024), eq. 29: the placements of each class in its pairwise curves
  placements <- lapply(mc.mu$rocs, function(roc) delongPlacements(roc_utils_with_auc(roc)))
  centred <- list(
    a = (placements[["a/b"]]$Y - placements[["a/b"]]$theta) + (placements[["a/c"]]$Y - placements[["a/c"]]$theta),
    b = (placements[["a/b"]]$X - placements[["a/b"]]$theta) + (placements[["b/c"]]$Y - placements[["b/c"]]$theta),
    c = (placements[["a/c"]]$X - placements[["a/c"]]$theta) + (placements[["b/c"]]$X - placements[["b/c"]]$theta)
  )
  expected <- sum(vapply(centred, function(v) var(v / 3) / length(v), numeric(1)))
  expect_equal(var(mc.mu), expected)
  expect_identical(attr(confint(mc.mu), "method"), "delong")
  # with two classes, the variance of DeLong of the curve of the difference
  two <- multiclass.roc(mc.response, mc.scores, levels = c("a", "b"), score = "difference")
  expect_equal(var(two), var(two$rocs[[1]]))
  other <- multiclass.roc(mc.response, mc.scores^2 / rowSums(mc.scores^2), score = "difference", levels = c("c", "b", "a"))
  expect_message(test <- roc.test(mc.mu, other), "Setting paired: TRUE")
  d <- as.numeric(mc.mu$auc) - as.numeric(other$auc)
  expect_equal(unname(test$statistic), d / sqrt(var(mc.mu) + var(other) - 2 * cov(mc.mu, other, paired = TRUE)))
  expect_identical(test$method, "DeLong's test for two correlated multiclass ROC curves")
  # not with weights, missing values, a partial AUC or another average
  expect_error(var(auc(mc.mu, average = "weighted"), method = "delong"), "DeLong")
  expect_error(var(auc(mc.mu, partial.auc = c(1, 0.8)), method = "delong"), "DeLong")
  expect_error(var(multiclass.roc(mc.response, mc.scores, score = "difference", weights = mc.weights), method = "delong"), "DeLong")
})

test_that("AUCmu and M are different measures", {
  expect_warning(roc.test(mc.mu, mc.ovo, paired = TRUE), "Different AUC specifications")
})

test_that("bootstrap of AUCmu", {
  ci <- confint(mc.mu, method = "bootstrap", boot.n = 20, progress = FALSE)
  expect_identical(attr(ci, "method"), "bootstrap")
  expect_true(0 <= ci$lower && ci$lower <= ci$upper && ci$upper <= 1)
  # a resample of all the observations is the curve
  resampled <- multiclass_resample(mc.mu, seq_along(mc.response))
  expect_equal(vapply(resampled$rocs, auc, numeric(1)), vapply(mc.mu$rocs, auc, numeric(1)))
  expect_equal(multiclass_resampled_auc(mc.mu, seq_along(mc.response)), as.numeric(mc.mu$auc))
  # with a missing score, the curves are paired on the observations they share
  scores <- mc.scores
  scores[1, "b"] <- NA
  missing <- multiclass.roc(mc.response, scores, score = "difference")
  expect_gte(var(missing, boot.n = 20, progress = FALSE), 0)
  expect_true(are.paired(missing, mc.mu))
})

test_that("the bootstrap of AUCmu matches its DeLong-type variance", {
  skip_slow()
  expect_equal(var(mc.mu, method = "bootstrap", progress = FALSE) / var(mc.mu), 1, tolerance = 0.25)
})

test_that("plot, lines and ggroc of score = \"difference\" draw one curve per pair", {
  curves <- multiclass_plot_curves(mc.mu)
  expect_named(curves$rocs, c("a/b", "a/c", "b/c"))
  expect_false(any(curves$second))
  expect_doppelganger("multiclass-difference", function() plot(mc.mu))
  expect_ggroc_doppelganger("ggroc-multiclass-difference", function() print(ggroc(mc.mu)))
})

test_that("the bootstrap of AUCmu leaves out the observations that are in no curve", {
  scores <- mc.scores
  scores[1, "a"] <- NA
  with <- multiclass.roc(mc.response, scores, score = "difference")
  without <- multiclass.roc(mc.response[-1], mc.scores[-1, ], score = "difference")
  expect_identical(multiclass_rows(with), seq_along(mc.response)[-1])
  set.seed(42) # the same resamples
  expected <- var(without, method = "bootstrap", boot.n = 20, progress = FALSE)
  set.seed(42)
  expect_identical(var(with, method = "bootstrap", boot.n = 20, progress = FALSE), expected)
})
