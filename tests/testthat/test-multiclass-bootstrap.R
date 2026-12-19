library(pROC)

context("multiclass-bootstrap")

mc.all <- list(mc.ovo, mc.ovr, mc.uv.ovo, mc.uv.ovr)

test_that("a multiclass curve is built again on the rows of a resample", {
  all.rows <- seq_along(mc.response)
  for (mc in mc.all) {
    for (average in c("macro", "weighted")) {
      mc$auc <- auc(mc, average = average, partial.auc = c(1, .8))
      expect_equal(multiclass_resampled_auc(mc, all.rows), as.numeric(mc$auc))
    }
  }
  mc <- mc.ovr
  mc$auc <- auc(mc, average = "micro")
  expect_equal(multiclass_resampled_auc(mc, all.rows), as.numeric(mc$auc))

  # some rows, with repeats: as the curve of these rows
  idx <- c(1:15, 1:5, 21:30, 30, 30, 36:60)
  for (versus in c("one", "rest")) {
    mv <- multiclass.roc(mc.response, mc.scores, versus = versus)
    mv.idx <- multiclass.roc(mc.response[idx], mc.scores[idx, ], versus = versus)
    for (average in c("macro", "weighted")) {
      mv$auc <- auc(mv, average = average)
      expect_equal(multiclass_resampled_auc(mv, idx), as.numeric(auc(mv.idx, average = average)))
    }
  }
  mv$auc <- auc(mv, average = "micro")
  expect_equal(multiclass_resampled_auc(mv, idx), as.numeric(auc(mv.idx, average = "micro")))
  resampled <- multiclass_resample(mc.ovo, idx)
  expect_named(resampled$rocs, c("a/b", "a/c", "b/c"))
  expect_equal(resampled$rocs[["a/c"]][[2]]$sensitivities, multiclass.roc(mc.response[idx], mc.scores[idx, ])$rocs[["a/c"]][[2]]$sensitivities)
})

test_that("a resample keeps the directions of the original curve", {
  expect_equal(mc.uv.ovo$rocs[["a/b"]]$direction, "<")
  # the highest a and the lowest b: direction = "auto" would turn to ">"
  a <- which(mc.response == "a")
  b <- which(mc.response == "b")
  idx <- c(a[order(mc.marker[a], decreasing = TRUE)][1:5], b[order(mc.marker[b])][1:5], which(mc.response == "c"))
  expect_equal(roc(mc.response[idx], mc.marker[idx], levels = c("a", "b"), quiet = TRUE)$direction, ">")
  resampled <- multiclass_resample(mc.uv.ovo, idx)
  expect_equal(resampled$rocs[["a/b"]]$direction, "<")
  expect_equal(
    as.numeric(auc(resampled$rocs[["a/b"]])),
    as.numeric(auc(mc.response[idx], mc.marker[idx], levels = c("a", "b"), direction = "<"))
  )
  expect_lt(auc(resampled$rocs[["a/b"]]), 0.5)
  # one-vs-rest
  expect_equal(
    sapply(multiclass_resample(mc.uv.ovr, idx)$rocs, "[[", "direction"),
    sapply(mc.uv.ovr$rocs, "[[", "direction")
  )
})

test_that("a resample without a class has no AUC", {
  idx <- which(mc.response != "c")
  for (mc in mc.all) {
    expect_null(multiclass_resample(mc, idx))
    expect_identical(multiclass_resampled_auc(mc, idx), NA_real_)
  }
})

test_that("resamples draw the observations that are in the curves", {
  response <- mc.response
  response[c(2, 40)] <- NA
  marker <- mc.marker
  marker[c(7, 25)] <- NA
  mc <- multiclass.roc(response, marker, levels = c("a", "c"), quiet = TRUE)
  rows <- which(response %in% c("a", "c") & !is.na(marker))
  expect_equal(multiclass_rows(mc), rows)
  idx <- multiclass_resample_idx(mc, stratified = TRUE)
  expect_true(all(idx %in% rows))
  # each class keeps its size
  expect_equal(table(response[idx]), table(response[rows]))
  idx <- multiclass_resample_idx(mc, stratified = FALSE)
  expect_true(all(idx %in% rows))
  expect_length(idx, length(rows))
  # the rows of a matrix with a missing value stay: they are in the curves of the other columns
  scores <- mc.scores
  scores[3, "a"] <- NA
  scores[5, ] <- NA
  expect_equal(multiclass_rows(multiclass.roc(response, scores)), setdiff(which(!is.na(response)), 5))
})

test_that("paired curves are resampled together", {
  for (stratified in c(TRUE, FALSE)) {
    aucs <- bootstrap.multiclass.replicate(1, list(mc.ovo, mc.ovo, mc.ovo), stratified = stratified, paired = TRUE)
    expect_length(aucs, 3)
    expect_equal(aucs[2:3], aucs[c(1, 1)])
  }
})

test_that("ci.auc of a multiclass curve is a bootstrap ci.auc", {
  skip_on_cran()
  for (mc in mc.all) {
    ci.mc <- ci.auc(mc, method = "bootstrap", boot.n = 20)
    expect_s3_class(ci.mc, c("ci.auc", "ci", "numeric"), exact = TRUE)
    expect_length(ci.mc, 3)
    expect_false(is.unsorted(ci.mc))
    expect_true(all(ci.mc >= 0 & ci.mc <= 1))
    expect_equal(attr(ci.mc, "method"), "bootstrap")
    expect_equal(attr(ci.mc, "boot.n"), 20)
    expect_true(attr(ci.mc, "boot.stratified"))
    expect_equal(attr(ci.mc, "conf.level"), 0.95)
    expect_identical(attr(ci.mc, "auc"), mc$auc)
  }
  # from the AUC, with its specifications
  weighted <- auc(mc.ovr, average = "weighted")
  ci.weighted <- ci(weighted, boot.n = 20, boot.stratified = FALSE, conf.level = 0.9)
  expect_equal(as.numeric(attr(ci.weighted, "auc")), as.numeric(weighted))
  expect_equal(attr(attr(ci.weighted, "auc"), "average"), "weighted")
  expect_false(attr(ci.weighted, "boot.stratified"))
  expect_equal(attr(ci.weighted, "conf.level"), 0.9)
  expect_output(print(ci.weighted), "90% CI: .* \\(20 non-stratified bootstrap replicates\\)")
})

test_that("ci.auc of a multiclass curve follows the seed and the AUC", {
  skip_on_cran()
  set.seed(42)
  ci.mc <- ci(auc(mc.ovr, average = "micro", partial.auc = c(1, .8)), boot.n = 20)
  set.seed(42)
  mc <- mc.ovr
  mc$auc <- auc(mc.ovr, average = "micro", partial.auc = c(1, .8))
  aucs <- bootstrap.multiclass(list(mc), 20, TRUE)
  expect_equal(dim(aucs), c(1, 20))
  expect_equal(as.numeric(ci.mc), unname(quantile(aucs[1, ], c(.025, .5, .975))))
  set.seed(42)
  expect_equal(var(mc, boot.n = 20), var(aucs[1, ]))
  # in percent
  mc.percent <- multiclass.roc(mc.response, mc.scores, versus = "rest", percent = TRUE)
  set.seed(42)
  ci.percent <- ci(auc(mc.percent, average = "micro", partial.auc = c(100, 80)), boot.n = 20)
  expect_equal(as.numeric(ci.percent), as.numeric(ci.mc) * 100)
  set.seed(42)
  expect_equal(var(auc(mc.percent, average = "micro", partial.auc = c(100, 80)), boot.n = 20), var(aucs[1, ]) * 100^2)
})

test_that("one-sided ci.auc of a multiclass curve extends to the limit of the AUC", {
  expect_equal(ci(mc.ovo, method = "bootstrap", boot.n = 20, sides = "lower")[3], c("100%" = 1))
  expect_equal(ci(mc.ovo, method = "bootstrap", boot.n = 20, sides = "upper")[1], c("0%" = 0))
  expect_equal(ci(auc(mc.ovo, partial.auc = c(1, .8)), boot.n = 20, sides = "lower")[3], c("100%" = 0.2))
  mc.percent <- multiclass.roc(mc.response, mc.scores, percent = TRUE)
  expect_equal(ci(mc.percent, method = "bootstrap", boot.n = 20, sides = "lower")[3], c("100%" = 100))
  expect_equal(ci(auc(mc.percent, partial.auc = c(100, 80)), boot.n = 20, sides = "lower")[3], c("100%" = 20))
  # McClish: 0.5 with the area of the diagonal, 0.02
  expect_equal(ci(auc(mc.ovo, partial.auc = c(1, .8), partial.auc.correct = TRUE), boot.n = 20, sides = "upper")[1], c("0%" = (1 - 0.02 / 0.18) / 2))
  expect_equal(ci(auc(mc.percent, partial.auc = c(100, 80), partial.auc.correct = TRUE), boot.n = 20, sides = "upper")[1], c("0%" = 100 * (1 - 0.02 / 0.18) / 2))
})

test_that("a perfect multiclass curve has no variance, with a warning", {
  response <- rep(c("a", "b", "c"), each = 5)
  perfect <- list(
    multiclass.roc(response, 1:15, direction = "<"),
    multiclass.roc(response, outer(response, c(a = "a", b = "b", c = "c"), "==") + 0),
    multiclass.roc(response, outer(response, c(a = "a", b = "b", c = "c"), "==") + 0, versus = "rest")
  )
  for (mc in perfect) {
    expect_warning(ci.mc <- ci(mc, method = "bootstrap", boot.n = 20), "ci.auc() of a ROC curve with AUC == 1 is always 1-1 and can be misleading.", fixed = TRUE)
    expect_equal(as.numeric(ci.mc), c(1, 1, 1))
    expect_warning(expect_equal(var(mc, method = "bootstrap", boot.n = 20), 0), "var() of a ROC curve with AUC == 1 is always 0 and can be misleading.", fixed = TRUE)
  }
  # DeLong
  expect_warning(ci.mc <- ci(perfect[[2]]), "ci.auc() of a ROC curve with AUC == 1 is always 1-1 and can be misleading.", fixed = TRUE)
  expect_equal(as.numeric(ci.mc), c(1, 1, 1))
  expect_warning(expect_equal(var(perfect[[2]]), 0), "var() of a ROC curve with AUC == 1 is always 0 and can be misleading.", fixed = TRUE)
  expect_warning(expect_equal(cov(perfect[[1]], perfect[[2]], boot.n = 20, paired = TRUE), 0), "cov() of two ROC curves with AUC == 1 is always 0 and can be misleading.", fixed = TRUE)
  expect_warning(ht <- roc.test(perfect[[1]], perfect[[2]], boot.n = 20, paired = TRUE), "roc.test() of two ROC curves with AUC == 1 has always p.value = 1 and can be misleading.", fixed = TRUE)
  expect_equal(ht$p.value, 1)
  # perfect classes on different scales: the micro-average curve is not perfect
  scores <- cbind(a = rep(c(.9, .5), each = 5), b = rep(c(.2, .4), each = 5))
  mc <- multiclass.roc(rep(c("a", "b"), each = 5), scores, versus = "rest")
  expect_true(multiclass_is_perfect(mc))
  mc$auc <- auc(mc, average = "micro")
  expect_false(multiclass_is_perfect(mc))
  # a middle class is not separated from the rest by a single marker
  expect_silent(expect_equal(var(multiclass.roc(response, 1:15, versus = "rest", direction = "<"), boot.n = 20), 0))
})

test_that("only the AUC of a multiclass curve has a CI", {
  skip_on_cran()
  for (mc in mc.all) {
    expect_error(ci(mc, of = "se"), "'ci.se' not available for multiclass ROC curves.", fixed = TRUE)
    expect_error(ci(mc$auc, of = "coords"), "'ci.coords' not available for multiclass ROC curves.", fixed = TRUE)
  }
})

test_that("the AUC of a multiclass curve is not specified in ci, var, cov and roc.test", {
  skip_on_cran()
  expect_error(ci(mc.ovo, average = "weighted"), "Unused arguments in '...'")
  expect_error(var(mc.ovo, partial.auc = c(1, .9)), "Unused arguments in '...'")
  expect_error(cov(mc.ovo, mc.ovr, average = "weighted"), "Unused arguments in '...'")
  expect_error(roc.test(mc.ovo, mc.ovr, reuse.auc = FALSE), "Unused arguments in '...'")
  expect_error(are.paired(mc.ovo, mc.ovr, return.paired.rocs = TRUE), "Unused arguments in '...'")
})

test_that("are.paired detects multiclass curves of the same response", {
  expect_true(are.paired(mc.ovo, mc.ovr))
  expect_true(are.paired(mc.ovo, mc.uv.ovo))
  expect_true(are.paired(auc(mc.ovo), auc(mc.uv.ovr)))
  # an observation missing in one of them
  marker <- mc.marker
  marker[3] <- NA
  expect_true(are.paired(mc.ovo, multiclass.roc(mc.response, marker, quiet = TRUE)))
  # other levels or responses
  expect_false(are.paired(mc.ovo, multiclass.roc(mc.response, mc.scores, levels = c("a", "b"))))
  expect_false(are.paired(mc.ovo, multiclass.roc(rev(mc.response), mc.scores)))
  expect_false(are.paired(mc.ovo, multiclass.roc(mc.response[-1], mc.scores[-1, ])))
  expect_false(are.paired(mc.ovo, multiclass.roc(as.character(mc.response), mc.scores)))
  # no shared observation in a class
  marker[mc.response == "b"] <- NA
  marker[21] <- 2
  scores <- mc.scores
  scores[21, ] <- NA
  expect_false(are.paired(multiclass.roc(mc.response, scores), multiclass.roc(mc.response, marker, quiet = TRUE)))
})

test_that("paired multiclass curves are compared on the observations they share with paired.na.action = na.omit", {
  skip_on_cran()
  marker <- mc.marker
  marker[c(3, 30)] <- NA
  scores <- mc.scores
  scores[41, ] <- NA
  shared <- setdiff(1:60, c(3, 30, 41))
  mc1 <- multiclass.roc(mc.response, scores, versus = "rest")
  mc2 <- multiclass.roc(mc.response, marker, versus = "rest", direction = "<")
  # by default: all the observations
  ht <- roc.test(auc(mc1, average = "weighted"), auc(mc2, average = "weighted"), boot.n = 20, paired = TRUE)
  expect_equal(unname(ht$estimate), c(as.numeric(auc(mc1, average = "weighted")), as.numeric(auc(mc2, average = "weighted"))))
  ht <- roc.test(auc(mc1, average = "weighted"), auc(mc2, average = "weighted"), boot.n = 20, paired = TRUE, paired.na.action = na.omit)
  expect_equal(ht$estimate, c(
    "AUC of roc1" = as.numeric(auc(multiclass.roc(mc.response[shared], scores[shared, ], versus = "rest"), average = "weighted")),
    "AUC of roc2" = as.numeric(auc(multiclass.roc(mc.response[shared], marker[shared], versus = "rest", direction = "<"), average = "weighted"))
  ))
  expect_equal(ht$roc1$response, mc.response[shared])
  expect_equal(attr(ht$roc1$auc, "average"), "weighted")
  set.seed(42)
  covariance <- cov(mc1, mc2, boot.n = 20, paired = TRUE, paired.na.action = na.omit)
  set.seed(42)
  expect_equal(covariance, cov(
    multiclass.roc(mc.response[shared], scores[shared, ], versus = "rest"),
    multiclass.roc(mc.response[shared], marker[shared], versus = "rest", direction = "<"),
    boot.n = 20, paired = TRUE
  ))
  # unpaired: all the observations of each curve
  ht <- roc.test(mc1, mc2, boot.n = 20, paired = FALSE)
  expect_equal(unname(ht$estimate), c(as.numeric(mc1$auc), as.numeric(mc2$auc)))
})

test_that("roc.test compares two multiclass curves", {
  skip_on_cran()
  expect_message(ht <- roc.test(mc.ovo, mc.uv.ovo, boot.n = 20), "Setting paired: TRUE")
  expect_s3_class(ht, "htest")
  expect_equal(ht$method, "Bootstrap test for two correlated multiclass ROC curves")
  expect_equal(ht$estimate, c("AUC of roc1" = as.numeric(mc.ovo$auc), "AUC of roc2" = as.numeric(mc.uv.ovo$auc)))
  expect_equal(ht$null.value, c("difference in AUC" = 0))
  expect_equal(ht$parameter, c(boot.n = 20, boot.stratified = 1))
  expect_named(ht$statistic, "D")
  expect_equal(ht$data.name, "mc.ovo and mc.uv.ovo")
  expect_equal(attr(ht$conf.int, "conf.level"), 0.95)
  expect_equal(mean(ht$conf.int), unname(ht$estimate[1] - ht$estimate[2]))
  expect_equal(ht$p.value, 2 * pnorm(-abs(unname(ht$statistic))))
  expect_identical(ht$roc1, mc.ovo)
  expect_identical(ht$roc2, mc.uv.ovo)
  partial <- roc.test(auc(mc.ovo, partial.auc = c(1, .8)), auc(mc.uv.ovo, partial.auc = c(1, .8)), boot.n = 20, paired = TRUE)
  expect_named(partial$estimate, c("pAUC (1-0.8 specificity) of roc1", "pAUC (1-0.8 specificity) of roc2"))

  expect_silent(ht <- roc.test(auc(mc.ovo), auc(mc.uv.ovo), boot.n = 20, paired = FALSE, alternative = "greater", conf.level = 0.9))
  expect_equal(ht$method, "Bootstrap test for two multiclass ROC curves")
  expect_equal(ht$alternative, "greater")
  expect_equal(ht$conf.int[2], Inf)
  expect_equal(ht$p.value, pnorm(-unname(ht$statistic)))
  expect_identical(ht$roc1$rocs, mc.ovo$rocs)
})

test_that("roc.test of a multiclass curve with itself finds no difference", {
  ht <- roc.test(mc.ovr, mc.ovr, boot.n = 20, paired = TRUE)
  expect_equal(unname(ht$statistic), 0)
  expect_equal(ht$p.value, 1)
  expect_equal(as.numeric(ht$conf.int), c(0, 0))
})

test_that("cov of two multiclass curves is the covariance of their paired replicates", {
  set.seed(42)
  covariance <- cov(mc.ovo, mc.uv.ovo, boot.n = 20, paired = TRUE, boot.return = TRUE)
  aucs <- attr(covariance, "resampled.values")
  expect_equal(dim(aucs), c(2, 20))
  expect_equal(as.numeric(covariance), stats::cov(aucs[1, ], aucs[2, ]))
  set.seed(42)
  expect_equal(cov(mc.ovo, mc.ovo, method = "bootstrap", boot.n = 20, paired = TRUE), var(aucs[1, ]))
  set.seed(42)
  expect_equal(var(mc.ovo, method = "bootstrap", boot.n = 20), var(aucs[1, ]))
  # unpaired curves have no covariance
  expect_identical(cov(mc.ovo, mc.uv.ovo, paired = FALSE), 0)
  unpaired <- multiclass.roc(mc.response[-1], mc.scores[-1, ])
  expect_message(expect_identical(cov(mc.ovo, unpaired), 0), "Setting paired: FALSE")
})

test_that("paired = TRUE needs multiclass curves of the same observations", {
  skip_on_cran()
  unpaired <- multiclass.roc(mc.response[-1], mc.scores[-1, ])
  expect_error(roc.test(mc.ovo, unpaired, paired = TRUE), "'paired = TRUE' cannot be applied to unpaired ROC curves.", fixed = TRUE)
  expect_error(cov(mc.ovo, unpaired, paired = TRUE), "'paired = TRUE' cannot be applied to unpaired ROC curves.", fixed = TRUE)
  expect_message(ht <- roc.test(mc.ovo, unpaired, method = "bootstrap", boot.n = 20), "Setting paired: FALSE")
  expect_equal(ht$method, "Bootstrap test for two multiclass ROC curves")
})

test_that("different multiclass AUCs are compared with a warning", {
  skip_on_cran()
  expect_warning(roc.test(mc.ovo, auc(mc.ovo, average = "weighted"), boot.n = 20, paired = TRUE), "Different AUC specifications")
  expect_warning(roc.test(mc.ovo, mc.ovr, boot.n = 20, paired = TRUE), "Different AUC specifications")
  expect_warning(cov(mc.ovo, auc(mc.ovo, partial.auc = c(1, .8)), boot.n = 20, paired = TRUE), "Different AUC specifications")
  expect_silent(roc.test(auc(mc.ovo, average = "weighted"), auc(mc.uv.ovo, average = "weighted"), boot.n = 20, paired = TRUE))
})

test_that("a multiclass curve is not compared with a ROC curve", {
  binary <- roc(mc.response == "a", mc.marker, quiet = TRUE)
  message <- "'roc.test' cannot compare a ROC curve with a multiclass ROC curve."
  expect_error(roc.test(binary, mc.ovo), message, fixed = TRUE)
  expect_error(roc.test(mc.ovo, binary), message, fixed = TRUE)
  expect_error(roc.test(auc(binary), auc(mc.ovo)), message, fixed = TRUE)
  expect_error(roc.test(smooth(binary), mc.uv.ovr), message, fixed = TRUE)
  # never paired, without covariance: as in pROC 1.19.1
  expect_false(are.paired(binary, mc.ovo))
  expect_false(are.paired(mc.ovo, binary))
  expect_false(are.paired(auc(binary), auc(mc.uv.ovr)))
  expect_identical(cov(mc.ovo, binary), 0)
  expect_identical(cov(binary, mc.ovo), 0)
  expect_identical(cov(auc(binary), auc(mc.uv.ovr)), 0)
  expect_identical(cov(auc(mc.uv.ovr), auc(binary)), 0)
})

test_that("the bootstrap of a multiclass curve runs on a cluster", {
  skip_on_cran()
  skip_if(nzchar(Sys.getenv("_R_CHECK_LIMIT_CORES_")), "Running under _R_CHECK_LIMIT_CORES_")
  set.seed(42)
  ci.mc <- ci(mc.ovr, boot.n = 20, cl = 2)
  set.seed(42)
  expect_identical(ci(mc.ovr, boot.n = 20, cl = 2), ci.mc)
})

test_that("roc.test of a multiclass curve against itself on the other scale finds no difference", {
  skip_on_cran()
  # The percent AUC of mc.uv.ovo divided by 100 is not its AUC in fraction:
  # the test converts the curve from its observations
  percent <- multiclass.roc(mc.response, mc.marker, percent = TRUE, quiet = TRUE)
  for (rocs in list(list(mc.uv.ovo, percent), list(percent, mc.uv.ovo))) {
    for (ht in list(
      roc.test(rocs[[1]], rocs[[2]], boot.n = 20, paired = TRUE),
      roc.test(auc(rocs[[1]], partial.auc = c(1, 0.8) * if (rocs[[1]]$percent) 100 else 1), auc(rocs[[2]], partial.auc = c(1, 0.8) * if (rocs[[2]]$percent) 100 else 1), boot.n = 20, paired = TRUE)
    )) {
      expect_identical(unname(ht$statistic), 0)
      expect_identical(ht$p.value, 1)
    }
  }
})

test_that("roc.test of an undefined corrected partial AUC is NA on percent multiclass curves too", {
  skip_on_cran()
  defined <- auc(multiclass.roc(mc.response, mc.scores, versus = "rest"), partial.auc = c(1, 0.8), partial.auc.correct = TRUE)
  for (scale in c(1, 100)) {
    mc <- multiclass.roc(mc.response, mc.marker, versus = "rest", percent = scale == 100, quiet = TRUE)
    expect_warning(
      undefined <- auc(mc, partial.auc = c(1, 0.8) * scale, partial.auc.correct = TRUE),
      "correction not defined"
    )
    ht <- roc.test(undefined, defined, boot.n = 10, paired = TRUE)
    expect_identical(unname(ht$statistic), NA_real_)
    expect_identical(ht$p.value, NA_real_)
    expect_identical(as.numeric(ht$conf.int), c(NA_real_, NA_real_))
  }
})
