sizes <- c(table(mc.response))
classes <- names(sizes)
ordered.pairs <- subset(expand.grid(k = classes, j = classes, stringsAsFactors = FALSE), j != k)

test_that("average = \"direction\" is AU1P on the two curves of each pair", {
  # Ferri et al. (2009, p. 30), with weights that sum to 1: AUC(j, k) is the
  # curve built on the column of j
  directed <- vapply(multiclass_curves(mc.ovo)$rocs, auc, numeric(1))
  au1p <- sum(mapply(function(j, k) sizes[[j]] / sum(sizes) * directed[[paste(j, k, sep = "/")]], ordered.pairs$j, ordered.pairs$k)) / 2
  result <- auc(mc.ovo, average = "direction")
  expect_equal(as.numeric(result), au1p)
  expect_identical(attr(result, "average"), "direction")
  expect_equal(attr(result, "aucs"), attr(mc.ovo$auc, "aucs"))
  expect_false(isTRUE(all.equal(as.numeric(result), as.numeric(auc(mc.ovo, average = "weighted")))))
  expect_output(print(result), "Multi-class area under the curve (direction average): ", fixed = TRUE)
})

test_that("average = \"direction\" is refused with one curve per pair or class", {
  for (mc in list(mc.mu, mc.uv.ovo, mc.ovr, mc.uv.ovr)) {
    expect_error(auc(mc, average = "direction"), "'average = \"direction\"' is only available", fixed = TRUE)
  }
})

test_that("average = \"pairs\" weighs by the number of pairs of observations", {
  # Kleiman and Page (2019, eq. 5): AUCSmu with score = "difference"
  pair.sizes <- utils::combn(sizes, 2, prod)
  expect_equal(as.numeric(auc(mc.mu, average = "pairs")), sum(pair.sizes * attr(mc.mu$auc, "aucs")) / sum(pair.sizes))
  expect_equal(as.numeric(auc(mc.uv.ovo, average = "pairs")), sum(pair.sizes * attr(mc.uv.ovo$auc, "aucs")) / sum(pair.sizes))
  expect_equal(as.numeric(auc(mc.ovo, average = "pairs")), sum(pair.sizes * attr(mc.ovo$auc, "aucs")) / sum(pair.sizes))
  expect_output(print(auc(mc.mu, average = "pairs")), "pairs average): ", fixed = TRUE)
  expect_error(auc(mc.ovr, average = "pairs"), "'average = \"pairs\"' is only available for one-vs-one curves", fixed = TRUE)
  expect_error(auc(mc.uv.ovr, average = "pairs"), "'average = \"pairs\"'", fixed = TRUE)
})

test_that("the averages are those of the classes with balanced classes", {
  balanced <- multiclass.roc(mc.response[c(1:15, 21:35, 36:50)], mc.scores[c(1:15, 21:35, 36:50), ])
  for (average in c("weighted", "direction", "pairs")) {
    expect_equal(as.numeric(auc(balanced, average = average)), as.numeric(balanced$auc))
  }
})

test_that("the new averages with observation weights, missing values and partial AUCs", {
  weighted <- multiclass.roc(mc.response, mc.scores, score = "difference", weights = mc.weights)
  weight.sizes <- tapply(mc.weights, mc.response, sum)
  pair.sizes <- utils::combn(weight.sizes, 2, prod)
  expect_equal(as.numeric(auc(weighted, average = "pairs")), sum(pair.sizes * attr(weighted$auc, "aucs")) / sum(pair.sizes))
  # the sizes of each curve, without the observations it lacks
  scores <- mc.scores
  scores[1:5, "a"] <- NA
  missing <- multiclass.roc(mc.response, scores)
  curves <- multiclass_curves(missing, "direction")
  expect_equal(curves$weights, c(15, 15, 15, 25, 15, 25) / 110)
  expect_equal(as.numeric(auc(missing, average = "direction")), sum(curves$weights * vapply(curves$rocs, auc, numeric(1))))
  # "pairs": the AUC of each pair by the pairs of observations of its two curves
  # (a/b and a/c: 15 * 15 without the 5 missing 'a' and 20 * 15 or 20 * 25 with them)
  pairs <- c(15 * 15 + 20 * 15, 15 * 25 + 20 * 25, 2 * 15 * 25)
  expect_equal(as.numeric(auc(missing, average = "pairs")), sum(pairs / sum(pairs) * attr(missing$auc, "aucs")))
  partial <- auc(mc.ovo, average = "direction", partial.auc = c(1, 0.8))
  curves <- multiclass_curves(mc.ovo, "direction")
  expect_equal(as.numeric(partial), sum(curves$weights * vapply(curves$rocs, auc, numeric(1), partial.auc = c(1, 0.8))))
})

test_that("the new averages have bootstrap confidence intervals and tests", {
  other <- multiclass.roc(mc.response, mc.scores^2 / rowSums(mc.scores^2))
  for (average in c("direction", "pairs")) {
    area <- auc(mc.ovo, average = average)
    expect_error(var(area, method = "delong"), "DeLong")
    ci <- confint(area, boot.n = 20, progress = FALSE)
    expect_identical(attr(ci, "method"), "bootstrap")
    expect_true(0 <= ci$lower && ci$lower <= ci$upper && ci$upper <= 1)
    # the average is replayed on a resample
    expect_equal(multiclass_resampled_auc(multiclass_from_auc(area), seq_along(mc.response)), as.numeric(area))
    test <- roc.test(area, auc(other, average = average), boot.n = 20, paired = TRUE, progress = FALSE)
    expect_identical(test$method, "Bootstrap test for two correlated multiclass ROC curves")
  }
})

test_that("the weighted average of pairs with missing values weights the AUC of each pair", {
  scores <- mc.scores
  scores[1:5, "a"] <- NA
  weighted <- auc(multiclass.roc(mc.response, scores), average = "weighted")
  sizes <- table(mc.response)
  # a/b and a/c: all of the other class, with the 5 missing 'a' in one of the two curves
  pairs <- c(2 * sizes[["a"]] - 5 + 2 * sizes[["b"]], 2 * sizes[["a"]] - 5 + 2 * sizes[["c"]], 2 * sizes[["b"]] + 2 * sizes[["c"]])
  expect_equal(as.numeric(weighted), sum(pairs / sum(pairs) * attr(weighted, "aucs")))
})
