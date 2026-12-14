library(pROC)

context("multiclass-aucmu")

kernel <- function(x, y) (x > y) + (x == y) / 2

# Kleiman and Page (2019), equations 3 and 4 with the argmax partition
# matrix: S(i, j) compares p_i - p_j between the classes i and j
aucmu_pairs <- function(response, scores) {
  pairs <- utils::combn(levels(response), 2)
  structure(apply(pairs, 2, function(pair) {
    i <- pair[1]
    j <- pair[2]
    score <- scores[, i] - scores[, j]
    mean(outer(score[response == i], score[response == j], kernel), na.rm = TRUE)
  }), names = apply(pairs, 2, paste, collapse = "/"))
}

# Xu (2024), Algorithm 1, with one kernel per pair on p_i - p_j: the
# structural components of each pair, by class, and their weighted sum
aucmu_xu_covariance <- function(response, scores1, scores2 = scores1) {
  classes <- levels(response)
  pairs <- utils::combn(classes, 2)
  components <- function(scores) {
    M <- lapply(classes, function(class) matrix(0, 0, sum(response == class)))
    names(M) <- classes
    for (k in seq_len(ncol(pairs))) {
      i <- pairs[1, k]
      j <- pairs[2, k]
      score <- scores[, i] - scores[, j]
      phi <- outer(score[response == i], score[response == j], kernel)
      M[[i]] <- rbind(M[[i]], rowMeans(phi) - mean(phi))
      M[[j]] <- rbind(M[[j]], colMeans(phi) - mean(phi))
    }
    M
  }
  M1 <- components(scores1)
  M2 <- components(scores2)
  sum(sapply(classes, function(class) {
    n <- sum(response == class)
    sum(M1[[class]] %*% t(M2[[class]])) / (n - 1) / ncol(pairs)^2 / n
  }))
}

mc.aucmu <- multiclass.roc(mc.response, mc.scores, score = "difference")
mc.scores2 <- (mc.scores^2 + 0.3 * abs(matrix(cos(1:180), 60)))[, c("c", "a", "b")]

test_that("AUCmu is the mean of the AUCs of the differences of the columns", {
  expect_s3_class(mc.aucmu, "mv.multiclass.roc")
  expect_identical(mc.aucmu$score, "difference")
  expect_identical(mc.ovo$score, "class")
  expect_named(mc.aucmu$rocs, c("a/b", "a/c", "b/c"))
  expect_true(all(vapply(mc.aucmu$rocs, inherits, logical(1), "roc")))
  pairs <- aucmu_pairs(mc.response, mc.scores)
  expect_equal(attr(mc.aucmu$auc, "aucs"), pairs)
  expect_equal(as.numeric(mc.aucmu$auc), mean(pairs))
  expect_identical(attr(mc.aucmu$auc, "score"), "difference")
  # the same through the formula method
  data <- data.frame(mc.scores, response = mc.response)
  expect_equal(as.numeric(multiclass.roc(response ~ a + b + c, data, score = "difference")$auc), mean(pairs))
})

test_that("AUCmu is 1 when argmax classifies every observation, M is not", {
  # class a: p_a highest, but lower than p_a of the class b observation
  scores <- rbind(c(0.4, 0.3, 0.3), c(0.45, 0.55, 0), c(0.3, 0.2, 0.5))
  colnames(scores) <- c("a", "b", "c")
  response <- factor(c("a", "b", "c"))
  expect_lt(as.numeric(multiclass.roc(response, scores)$auc), 1)
  expect_equal(as.numeric(multiclass.roc(response, scores, score = "difference")$auc), 1)
})

test_that("ties of the differences count 1/2", {
  scores <- cbind(a = c(0.6, 0.5, 0.4, 0.5), b = c(0.4, 0.5, 0.6, 0.5))
  response <- factor(c("a", "a", "b", "b"))
  # differences: a: 0.2, 0; b: -0.2, 0
  expect_equal(as.numeric(multiclass.roc(response, scores, score = "difference")$auc), (1 + 1 + 1 + 0.5) / 4)
})

test_that("with two classes AUCmu is the AUC, and M if the scores sum to 1", {
  two <- mc.response != "c"
  response <- droplevels(mc.response[two])
  scores <- mc.scores[two, c("a", "b")]
  roc <- roc(response, scores[, "a"] - scores[, "b"], levels = c("a", "b"), direction = ">", quiet = TRUE)
  aucmu <- multiclass.roc(response, scores, score = "difference")
  expect_equal(as.numeric(aucmu$auc), as.numeric(roc$auc))
  expect_equal(var(aucmu), var(roc, method = "delong"))
  scores <- scores / rowSums(scores)
  expect_equal(
    as.numeric(multiclass.roc(response, scores, score = "difference")$auc),
    as.numeric(multiclass.roc(response, scores)$auc)
  )
})

test_that("score = \"difference\" is refused where it is not defined", {
  expect_error(multiclass.roc(mc.response, mc.marker, score = "difference"), "score")
  expect_error(multiclass.roc(mc.response, mc.scores, score = "difference", versus = "rest"), "score")
  expect_error(multiclass.roc(mc.response, mc.scores, score = "difference", direction = "auto"), "direction")
  expect_error(multiclass.roc(mc.response, mc.scores, score = "other"))
  expect_error(auc(mc.aucmu, average = "micro"), "one-vs-rest")
})

test_that("direction keeps its meaning", {
  reversed <- multiclass.roc(mc.response, mc.scores, score = "difference", direction = "<")
  expect_equal(attr(reversed$auc, "aucs"), 1 - aucmu_pairs(mc.response, mc.scores))
})

test_that("a missing value leaves only the pairs of its column", {
  scores <- mc.scores
  scores[3, "c"] <- NA # an observation of class a
  aucmu <- multiclass.roc(mc.response, scores, score = "difference")
  expect_equal(length(aucmu$rocs[["a/b"]]$controls), 20)
  expect_equal(length(aucmu$rocs[["a/c"]]$controls), 19)
  expect_equal(attr(aucmu$auc, "aucs"), aucmu_pairs(mc.response, scores))
  # not in DeLong, as for M
  expect_error(var(aucmu, method = "delong"), "DeLong")
})

test_that("the weighted average weighs each pair by its observations", {
  sizes <- c("a/b" = 35, "a/c" = 45, "b/c" = 40)
  expect_equal(
    as.numeric(auc(mc.aucmu, average = "weighted")),
    sum(sizes * aucmu_pairs(mc.response, mc.scores)) / sum(sizes)
  )
})

test_that("observation weights give the weighted AUC of each pair", {
  aucmu <- multiclass.roc(mc.response, mc.scores, score = "difference", weights = mc.weights)
  expected <- vapply(utils::combn(c("a", "b", "c"), 2, simplify = FALSE), function(pair) {
    keep <- mc.response %in% pair
    as.numeric(roc(mc.response[keep], mc.scores[keep, pair[1]] - mc.scores[keep, pair[2]],
      levels = pair, direction = ">", weights = mc.weights[keep], quiet = TRUE
    )$auc)
  }, numeric(1))
  expect_equal(unname(attr(aucmu$auc, "aucs")), expected)
})

test_that("a partial AUC applies to each pair's curve", {
  partial <- auc(mc.aucmu, partial.auc = c(1, 0.8))
  expected <- vapply(mc.aucmu$rocs, function(roc) as.numeric(auc(roc, partial.auc = c(1, 0.8))), numeric(1))
  expect_equal(attr(partial, "aucs"), expected)
  expect_equal(as.numeric(partial), mean(expected))
})

test_that("the DeLong variance of AUCmu is that of Xu (2024) on the pairs", {
  expect_equal(var(mc.aucmu), aucmu_xu_covariance(mc.response, mc.scores))
  aucmu2 <- multiclass.roc(mc.response, mc.scores2, score = "difference")
  expect_equal(var(aucmu2), aucmu_xu_covariance(mc.response, mc.scores2))
  expect_message(covariance <- cov(mc.aucmu, aucmu2), "Setting paired: TRUE")
  expect_equal(covariance, aucmu_xu_covariance(mc.response, mc.scores, mc.scores2))
  test <- roc.test(mc.aucmu, aucmu2, paired = TRUE)
  expect_equal(
    unname(test$statistic),
    (as.numeric(mc.aucmu$auc) - as.numeric(aucmu2$auc)) / sqrt(var(mc.aucmu) + var(aucmu2) - 2 * covariance)
  )
  ci <- confint(mc.aucmu, scale = "auc")
  expect_equal(ci$upper - ci$lower, 2 * qnorm(0.975) * sqrt(var(mc.aucmu)))
})

test_that("comparing AUCmu with M warns that they are different measures", {
  expect_warning(roc.test(mc.aucmu, mc.ovo, paired = TRUE), "Different AUC specifications")
  expect_warning(cov(mc.aucmu, mc.ovo, paired = TRUE), "Different AUC specifications")
  expect_true(are.paired(mc.aucmu, mc.ovo))
})

test_that("the bootstrap rebuilds the curves of AUCmu", {
  # every resample has all the classes: the replicates are all valid
  aucs <- pROC:::bootstrap.multiclass(list(mc.aucmu), 20, TRUE)
  expect_identical(dim(aucs), c(1L, 20L))
  # a resample of all the observations is the curve itself
  expect_equal(
    pROC:::multiclass_resampled_auc(mc.aucmu, pROC:::multiclass_rows(mc.aucmu)),
    as.numeric(mc.aucmu$auc)
  )
  scores <- mc.scores
  scores[3, "c"] <- NA
  aucmu <- multiclass.roc(mc.response, scores, score = "difference")
  expect_equal(
    pROC:::multiclass_resampled_auc(aucmu, pROC:::multiclass_rows(aucmu)),
    as.numeric(aucmu$auc)
  )
  expect_s3_class(confint(aucmu, boot.n = 20, progress = "none"), "confint.roc")
})

test_that("an observation with only its own column is in no AUCmu curve", {
  scores <- mc.scores
  scores[3, c("b", "c")] <- NA
  aucmu <- multiclass.roc(mc.response, scores, score = "difference")
  expect_false(3 %in% pROC:::multiclass_rows(aucmu))
  expect_true(3 %in% pROC:::multiclass_rows(multiclass.roc(mc.response, scores)))
})

test_that("print shows AUCmu, in ASCII without UTF-8", {
  label <- if (l10n_info()[["UTF-8"]]) "AUC\u03bc" else "AUCmu"
  expect_output(print(mc.aucmu), paste0("Multi-class area under the curve (", label, "): "), fixed = TRUE)
  expect_output(print(auc(mc.aucmu, average = "weighted")), paste0("(", label, ", weighted average)"), fixed = TRUE)
})

test_that("plot draws one curve per pair", {
  pdf(NULL)
  on.exit(dev.off())
  expect_silent(plot(mc.aucmu))
  skip_if_not_installed("ggplot2")
  plot <- ggroc(mc.aucmu)
  expect_setequal(unique(as.character(plot$data$name)), c("a/b", "a/c", "b/c"))
})
