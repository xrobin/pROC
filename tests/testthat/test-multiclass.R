library(pROC)
data(aSAH)

context("multiclass-roc")

test_that("univariate multiclass roc/auc works", {
  expect_warning(uv.mr <- multiclass.roc(aSAH$gos6, aSAH$s100b), "2")
  expect_equal(class(uv.mr), "multiclass.roc")
  expect_equal(length(uv.mr$rocs), 6)
  expect_equal(as.numeric(auc(uv.mr)), 0.6539999352)
  expect_false(uv.mr$percent)
  expect_false(attributes(uv.mr$auc)$partial.auc)
  expect_false(attributes(uv.mr$auc)$percent)
})

test_that("univariate multiclass roc works with formula", {
  skip_on_cran()
  expect_warning(uv.mr <- multiclass.roc(gos6 ~ s100b, aSAH), "2")
  expect_equal(as.numeric(auc(uv.mr)), 0.6539999352)
  expect_warning(uv.mr <- multiclass.roc(aSAH$gos6 ~ aSAH$s100b), "2")
  expect_equal(as.numeric(auc(uv.mr)), 0.6539999352)

  expect_warning(uv.mr <- multiclass.roc(gos6 ~ s100b, aSAH, subset = (gender == "Female")), "2")
  expect_equal(length(uv.mr$response), sum(aSAH$gender == "Female"))
})

test_that("univariate multiclass roc/auc works with percent=TRUE", {
  expect_warning(uv.mr <- multiclass.roc(aSAH$gos6, aSAH$s100b, percent = TRUE), "2")
  uv.ma <- auc(uv.mr)
  expect_equal(as.numeric(uv.ma), 65.39999352)
  expect_equal(as.numeric(uv.mr$auc), 65.39999352)
  expect_true(uv.mr$percent)
  expect_true(attributes(uv.mr$auc)$percent)
  expect_true(attributes(uv.ma)$percent)
  expect_false(attributes(uv.mr$auc)$partial.auc)
  expect_false(attributes(uv.ma)$partial.auc)
})

test_that("univariate multiclass roc/auc works with partial.auc", {
  pauc.spec <- c(1, .9)
  expect_warning(uv.mr <- multiclass.roc(aSAH$gos6, aSAH$s100b, partial.auc = pauc.spec), "2")
  uv.ma <- auc(uv.mr, partial.auc = pauc.spec)
  expect_equal(as.numeric(uv.mr$auc), 0.0116176879)
  expect_equal(as.numeric(uv.ma), 0.0116176879)
  expect_equal(attributes(uv.mr$auc)$partial.auc, pauc.spec)
  expect_equal(attributes(uv.ma)$partial.auc, pauc.spec)
  # Calling AUC without partial.auc gives a full AUC, even if ROC was called with it
  expect_equal(as.numeric(auc(uv.mr)), 0.6539999352)

  # SE
  expect_warning(uv.mr <- multiclass.roc(aSAH$gos6, aSAH$s100b, partial.auc = pauc.spec, partial.auc.focus = "se"), "2")
  uv.ma <- auc(uv.mr, partial.auc = pauc.spec, partial.auc.focus = "se")
  expect_equal(as.numeric(uv.mr$auc), 0.02513286)
  expect_equal(as.numeric(uv.ma), 0.02513286)
  expect_equal(attributes(uv.mr$auc)$partial.auc.focus, "sensitivity")
  expect_equal(attributes(uv.ma)$partial.auc.focus, "sensitivity")
})

test_that("univariate multiclass roc/auc works with directions", {
  expect_warning(uv.mr <- multiclass.roc(aSAH$gos6, aSAH$s100b, direction = "auto"), "2")
  expect_equal(unname(sapply(uv.mr$rocs, "[[", "direction")), c("<", ">", ">", ">", ">", ">"))
  expect_equal(as.numeric(uv.mr$auc), 0.6539999352)

  expect_warning(uv.mr <- multiclass.roc(aSAH$gos6, aSAH$s100b, direction = "<"), "2")
  expect_equal(unname(sapply(uv.mr$rocs, "[[", "direction")), rep("<", 6))
  expect_equal(as.numeric(uv.mr$auc), 0.3487473175)

  expect_warning(uv.mr <- multiclass.roc(aSAH$gos6, aSAH$s100b, direction = ">"), "2")
  expect_equal(unname(sapply(uv.mr$rocs, "[[", "direction")), rep(">", 6))
  expect_equal(as.numeric(uv.mr$auc), 0.6512526825)
})

test_that("univariate multiclass handles missing levels", {
  skip_on_cran()
  expect_warning(multiclass.roc(aSAH$gos6, aSAH$s100b), "response level")
})

test_that("multivariate multiclass roc/auc works", {
  n <- c(100, 80, 150)
  responses <- factor(c(rep("X1", n[1]), rep("X2", n[2]), rep("X3", n[3])))
  # construct prediction matrix: one column per class
  set.seed(42)

  # Perfect separation
  preds <- lapply(n, function(x) runif(x, 0.8, 1))
  predictor <- as.matrix(data.frame(
    "X1" = c(preds[[1]], runif(n[2] + n[3], 0, 0.3)),
    "X2" = c(runif(n[1], 0.1, 0.4), preds[[2]], runif(n[3], 0, 0.2)),
    "X3" = c(runif(n[1] + n[2], 0, 0.5), preds[[3]])
  ))
  mv.mr <- multiclass.roc(responses, predictor)
  expect_equal(class(mv.mr), "mv.multiclass.roc")
  expect_equal(length(mv.mr$rocs), 3)
  expect_equal(unname(sapply(mv.mr$rocs, length)), rep(2, 3))
  expect_equal(as.numeric(auc(mv.mr)), 1)


  # Imperfect separation
  preds <- lapply(n, function(x) runif(x, 0.4, 0.6))
  predictor <- as.matrix(data.frame(
    "X1" = c(preds[[1]], runif(n[2] + n[3], 0, 0.7)),
    "X2" = c(runif(n[1], 0.1, 0.4), preds[[2]], runif(n[3], 0.2, 0.8)),
    "X3" = c(runif(n[1] + n[2], 0.3, 0.7), preds[[3]])
  ))
  mv.mr <- multiclass.roc(responses, predictor)
  expect_equal(class(mv.mr), "mv.multiclass.roc")
  expect_equal(as.numeric(auc(mv.mr)), 0.6480791667)
  expect_false(mv.mr$percent)
  expect_false(attributes(mv.mr$auc)$partial.auc)
  expect_false(attributes(mv.mr$auc)$percent)
})


test_that("multivariate multiclass with formula works", {
  n <- c(100, 80, 150)
  responses <- factor(c(rep("X1", n[1]), rep("X2", n[2]), rep("X3", n[3])))
  # construct prediction matrix: one column per class
  set.seed(42)

  # Imperfect separation
  preds <- lapply(n, function(x) runif(x, 0.4, 0.6))
  predictor <- as.matrix(data.frame(
    "X1" = c(preds[[1]], runif(n[2] + n[3], 0, 0.7)),
    "X2" = c(runif(n[1], 0.1, 0.4), preds[[2]], runif(n[3], 0.2, 0.8)),
    "X3" = c(runif(n[1] + n[2], 0.3, 0.7), preds[[3]])
  ))
  test_data <- cbind(as.data.frame(predictor), "response" = responses)
  mv.mr <- multiclass.roc(responses, predictor)
  mv.mr.f <- multiclass.roc(response ~ ., data = test_data)
  expect_equal(as.numeric(auc(mv.mr.f)), as.numeric(auc(mv.mr)))

  mv.mr.f <- multiclass.roc(response ~ X1 + X2 + X3, data = test_data)
  expect_equal(as.numeric(auc(mv.mr)), as.numeric(auc(mv.mr)))

  subset <- rbinom(sum(n), 1, .5) == 1
  mv.mr.f <- multiclass.roc(response ~ X1 + X2 + X3, data = test_data, subset = subset)
  expect_equal(length(mv.mr.f$response), sum(subset))
})


test_that("multivariate multiclass roc/auc works with percent=TRUE", {
  n <- c(100, 80, 150)
  responses <- factor(c(rep("X1", n[1]), rep("X2", n[2]), rep("X3", n[3])))
  # construct prediction matrix: one column per class
  set.seed(42)

  # Perfect separation
  preds <- lapply(n, function(x) runif(x, 0.8, 1))
  predictor <- as.matrix(data.frame(
    "X1" = c(preds[[1]], runif(n[2] + n[3], 0, 0.3)),
    "X2" = c(runif(n[1], 0.1, 0.4), preds[[2]], runif(n[3], 0, 0.2)),
    "X3" = c(runif(n[1] + n[2], 0, 0.5), preds[[3]])
  ))
  mv.mr <- multiclass.roc(responses, predictor, percent = TRUE)
  expect_equal(as.numeric(auc(mv.mr)), 100)

  # Imperfect separation
  preds <- lapply(n, function(x) runif(x, 0.4, 0.6))
  predictor <- as.matrix(data.frame(
    "X1" = c(preds[[1]], runif(n[2] + n[3], 0, 0.7)),
    "X2" = c(runif(n[1], 0.1, 0.4), preds[[2]], runif(n[3], 0.2, 0.8)),
    "X3" = c(runif(n[1] + n[2], 0.3, 0.7), preds[[3]])
  ))
  mv.mr <- multiclass.roc(responses, predictor, percent = TRUE)
  expect_equal(as.numeric(auc(mv.mr)), 64.80791667)
  expect_true(mv.mr$percent)
  expect_false(attributes(mv.mr$auc)$partial.auc)
  expect_true(attributes(mv.mr$auc)$percent)
})


test_that("multivariate multiclass roc/auc works with partial.auc", {
  pauc.spec <- c(1, .9)
  n <- c(100, 80, 150)
  responses <- factor(c(rep("X1", n[1]), rep("X2", n[2]), rep("X3", n[3])))
  # construct prediction matrix: one column per class
  set.seed(42)

  # Perfect separation
  preds <- lapply(n, function(x) runif(x, 0.8, 1))
  predictor <- as.matrix(data.frame(
    "X1" = c(preds[[1]], runif(n[2] + n[3], 0, 0.3)),
    "X2" = c(runif(n[1], 0.1, 0.4), preds[[2]], runif(n[3], 0, 0.2)),
    "X3" = c(runif(n[1] + n[2], 0, 0.5), preds[[3]])
  ))
  mv.mr <- multiclass.roc(responses, predictor, partial.auc = c(1, .9))
  expect_equal(as.numeric(mv.mr$auc), .1)
  expect_equal(as.numeric(auc(mv.mr)), 1)
  expect_equal(as.numeric(auc(mv.mr, partial.auc = c(1, .9))), .1)

  # Imperfect separation
  preds <- lapply(n, function(x) runif(x, 0.4, 0.6))
  predictor <- as.matrix(data.frame(
    "X1" = c(preds[[1]], runif(n[2] + n[3], 0, 0.7)),
    "X2" = c(runif(n[1], 0.1, 0.4), preds[[2]], runif(n[3], 0.2, 0.8)),
    "X3" = c(runif(n[1] + n[2], 0.3, 0.7), preds[[3]])
  ))
  mv.mr <- multiclass.roc(responses, predictor, partial.auc = c(1, .9))
  expect_equal(as.numeric(mv.mr$auc), 0.0529250000)
  expect_equal(as.numeric(auc(mv.mr)), 0.6480791667)
  expect_equal(as.numeric(auc(mv.mr, partial.auc = c(1, .9))), 0.0529250000)
  expect_false(mv.mr$percent)
  expect_equal(attributes(mv.mr$auc)$partial.auc, pauc.spec)
  expect_false(attributes(mv.mr$auc)$percent)
})


test_that("multivariate multiclass roc/auc works with direction", {
  n <- c(100, 80, 150)
  responses <- factor(c(rep("X1", n[1]), rep("X2", n[2]), rep("X3", n[3])))
  # construct prediction matrix: one column per class
  set.seed(42)

  # Perfect separation
  preds <- lapply(n, function(x) runif(x, 0.8, 1))
  predictor <- as.matrix(data.frame(
    "X1" = c(preds[[1]], runif(n[2] + n[3], 0, 0.3)),
    "X2" = c(runif(n[1], 0.1, 0.4), preds[[2]], runif(n[3], 0, 0.2)),
    "X3" = c(runif(n[1] + n[2], 0, 0.5), preds[[3]])
  ))

  expect_error(multiclass.roc(responses, predictor, direction = "auto"))

  mr.mv.1 <- multiclass.roc(responses, predictor, direction = "<")
  mr.mv.2 <- multiclass.roc(responses, predictor, direction = ">")
  expect_equal(as.numeric(mr.mv.1$auc), 0)
  expect_equal(as.numeric(mr.mv.2$auc), 1)

  for (i in 1:3) {
    for (j in 1:2) {
      expect_equal(mr.mv.1$rocs[[i]][[j]]$direction, "<")
      expect_equal(mr.mv.2$rocs[[i]][[j]]$direction, ">")
    }
  }
})

test_that("multivariate behavior with missing levels/columns", {
  skip_on_cran()
  n <- c(10, 10, 10)
  responses <- factor(c(rep("X1", n[1]), rep("X2", n[2]), rep("X3", n[3])))
  # construct prediction matrix: one column per class
  set.seed(42)

  # Perfect separation
  preds <- lapply(n, function(x) runif(x, 0.8, 1))
  predictor <- as.matrix(data.frame(
    "X1" = c(preds[[1]], runif(n[2] + n[3], 0, 0.3)),
    "X2" = c(runif(n[1], 0.1, 0.4), preds[[2]], runif(n[3], 0, 0.2)),
    "X3" = c(runif(n[1] + n[2], 0, 0.5), preds[[3]])
  ))
  # Wrong number of predictor rows
  expect_error(multiclass.roc(responses[1:20], predictor), "agree")

  # Column in predictor not in response warns:
  expect_warning(multiclass.roc(as.character(responses[1:20]), predictor[1:20, ]), "X3")

  # Level with no obervation warns:
  expect_warning(multiclass.roc(responses[1:20], predictor[1:20, 1:2]), "X3")

  # Removed both level and column should be silent
  expect_silent(multiclass.roc(as.character(responses[1:20]), predictor[1:20, 1:2]))

  # Single column is an error
  expect_error(multiclass.roc(responses, predictor[, 1, drop = F]))

  # Wrong column names
  pr2 <- predictor
  colnames(pr2) <- c("Y1", "Y2", "Y3")
  expect_error(multiclass.roc(responses, pr2))
  colnames(pr2) <- c("Y1", "X2", "X3")
  expect_warning(multiclass.roc(as.character(responses[11:30]), pr2[11:30, ]), "Y1")
})

test_that("Invalid CI functions fail cleanly", {
  skip_on_cran()
  expect_warning(uv.mr <- multiclass.roc(aSAH$gos6, aSAH$s100b), "2")
  expect_error(ci.se(uv.mr), "not available for multiclass ROC curves")
  expect_error(ci.se(uv.mr$auc), "not available for multiclass ROC curves")
  expect_error(ci.sp(uv.mr), "not available for multiclass ROC curves")
  expect_error(ci.sp(uv.mr$auc), "not available for multiclass ROC curves")
  expect_error(ci.coords(uv.mr), "not available for multiclass ROC curves")
  expect_error(ci.coords(uv.mr$auc), "not available for multiclass ROC curves")
  expect_error(ci.thresholds(uv.mr), "not available for multiclass ROC curves")
  expect_error(ci.thresholds(uv.mr$auc), "not available for multiclass ROC curves")
})

test_that("multivariate with decision values for exactly half of the levels warns", {
  response <- factor(c("a", "a", "b", "b", "c", "c", "d", "d"))
  pred <- cbind(a = c(.9, .8, .1, .2, .1, .3, .2, .1), b = c(.1, .2, .7, .8, .2, .1, .3, .2))
  expect_warning(mc <- multiclass.roc(response, pred), "following classes: c,d")
  expect_equal(mc$levels, c("a", "b"))
  expect_equal(as.numeric(mc$auc), 1)
})

test_that("requested levels without observation are dropped whatever the response type", {
  skip_on_cran()
  x <- c(1, 2, 3, 4, 5, 6)
  resp <- c("a", "a", "b", "b", "c", "c")
  expect_warning(ref <- multiclass.roc(factor(resp, levels = c("a", "b", "c", "q")), x, quiet = TRUE), "No observation for response level\\(s\\): q")
  expect_warning(mc.chr <- multiclass.roc(resp, x, levels = c("a", "b", "c", "q"), quiet = TRUE), "No observation for response level\\(s\\): q")
  expect_warning(mc.fac <- multiclass.roc(factor(resp), x, levels = c("a", "b", "c", "q"), quiet = TRUE), "No observation for response level\\(s\\): q")
  for (mc in list(mc.chr, mc.fac)) {
    expect_equal(mc$levels, c("a", "b", "c"))
    expect_equal(as.numeric(mc$auc), as.numeric(ref$auc))
  }

  P <- cbind(a = c(.9, .8, .1, .2, .1, .3), b = c(.1, .2, .7, .8, .2, .1), c = c(.1, .1, .2, .1, .7, .8))
  expect_warning(mv <- multiclass.roc(resp, P, levels = c("a", "b", "c", "q")), "No observation for response level\\(s\\): q")
  expect_equal(mv$levels, c("a", "b", "c"))
})

test_that("multivariate with a subset of levels does not warn about columns present in response", {
  skip_on_cran()
  response <- c("a", "a", "b", "b", "c", "c")
  P <- cbind(a = c(.9, .8, .1, .2, .1, .3), b = c(.1, .2, .7, .8, .2, .1), c = c(.1, .1, .2, .1, .7, .8))
  expect_silent(mc <- multiclass.roc(response, P, levels = c("a", "b")))
  expect_equal(mc$levels, c("a", "b"))
  # A column really absent from response still warns
  expect_warning(multiclass.roc(response[1:4], P[1:4, ], levels = c("a", "b")), "not found in 'response': c")
})

test_that("multiclass.roc requires at least two levels", {
  skip_on_cran()
  response <- c(1, 1, 2, 2, 3, 3)
  predictor <- c(1, 2, 3, 4, 5, 6)
  expect_error(multiclass.roc(response, predictor, levels = 3, quiet = TRUE), "at least two levels")
  expect_error(multiclass.roc(response, predictor, levels = "3", quiet = TRUE), "at least two levels")
  expect_warning(
    expect_error(multiclass.roc(response, predictor, levels = c(3, 4), quiet = TRUE), "at least two levels"),
    "No observation for response level\\(s\\): 4"
  )
  # NA is not a level
  expect_error(multiclass.roc(c(1, NA, 1, 1), c(1, 2, 3, 4)), "at least two levels")
})

test_that("CI functions give a clear error for multivariate multiclass curves", {
  skip_on_cran()
  set.seed(42)
  response <- factor(rep(c("a", "b", "c"), each = 4))
  predictor <- matrix(c(9:1, 1:3, 1:12, 12:1), ncol = 3, dimnames = list(NULL, c("a", "b", "c")))
  mv.mr <- multiclass.roc(response, predictor)
  mv.auc <- auc(mv.mr)
  for (f in c("ci.se", "ci.sp", "ci.thresholds", "ci.coords")) {
    expect_error(match.fun(f)(mv.mr), "not available for multiclass ROC curves")
    expect_error(match.fun(f)(mv.auc), "not available for multiclass ROC curves")
  }
})

test_that("multiclass.roc with a data.frame response gives a clear error", {
  skip_on_cran()
  d <- data.frame(y = factor(rep(c("a", "b", "c"), each = 4)), x = c(1:4, 3:6, 5:8))
  expect_error(multiclass.roc(d["y"], d$x), "'response' must be a vector or factor")
  expect_error(multiclass.roc(list(d$y), d$x), "'response' must be a vector or factor")
  # A data.frame predictor (multivariate) is still accepted
  expect_s3_class(multiclass.roc(d$y, data.frame(a = d$x, b = -d$x, c = d$x)), "mv.multiclass.roc")
})

test_that("multiclass.roc with smooth = TRUE gives a clear error", {
  skip_on_cran()
  gos <- droplevels(aSAH$gos6)
  expect_error(multiclass.roc(gos, aSAH$s100b, smooth = TRUE, quiet = TRUE), "Smoothing of a multiclass ROC curve not implemented")
  m <- cbind("1" = aSAH$s100b, "3" = aSAH$ndka, "4" = aSAH$age, "5" = as.numeric(aSAH$wfns))
  expect_error(multiclass.roc(gos, m, smooth = TRUE), "Smoothing of a multiclass ROC curve not implemented")
  expect_error(multiclass.roc(gos ~ s100b, data = cbind(aSAH, gos = gos), smooth = TRUE, quiet = TRUE), "Smoothing of a multiclass ROC curve not implemented")
})

test_that("multiclass.roc with ci gives a clear error and ignores auc", {
  skip_on_cran()
  set.seed(42)
  gos <- droplevels(aSAH$gos6)
  m <- cbind("1" = aSAH$s100b, "3" = aSAH$ndka, "4" = aSAH$age, "5" = as.numeric(aSAH$wfns))
  expect_error(multiclass.roc(gos, aSAH$s100b, ci = TRUE, quiet = TRUE), "'ci = TRUE' is not available in 'multiclass.roc'")
  expect_error(multiclass.roc(gos ~ s100b, data = cbind(aSAH, gos = gos), ci = TRUE, quiet = TRUE), "'ci = TRUE' is not available in 'multiclass.roc'")
  expect_error(multiclass.roc(gos, m, ci = TRUE), "'ci = TRUE' is not available in 'multiclass.roc'")
  # The AUC is always computed
  expected <- as.numeric(multiclass.roc(gos, aSAH$s100b, quiet = TRUE)$auc)
  for (auc in c(TRUE, FALSE)) {
    expect_equal(as.numeric(multiclass.roc(gos, aSAH$s100b, auc = auc, quiet = TRUE)$auc), expected)
    expect_equal(as.numeric(multiclass.roc(gos, aSAH$s100b, auc = auc, ci = FALSE, quiet = TRUE)$auc), expected)
  }
  expect_equal(as.numeric(multiclass.roc(gos, m, auc = TRUE, ci = FALSE)$auc), as.numeric(multiclass.roc(gos, m)$auc))
})

test_that("multiclass.roc rejects duplicated levels", {
  skip_on_cran()
  expect_error(multiclass.roc(aSAH$gos6, aSAH$s100b, levels = c(1, 1, 3), quiet = TRUE), "'levels' must not contain duplicated values")
  m <- matrix(seq_len(3 * nrow(aSAH)), ncol = 3, dimnames = list(NULL, c("1", "3", "4")))
  expect_error(multiclass.roc(aSAH$gos6, m, levels = c(1, 1, 3)), "'levels' must not contain duplicated values")
  expect_error(multiclass.roc(aSAH$gos6, aSAH$s100b, levels = c("1", "3", "3"), quiet = TRUE), "'levels' must not contain duplicated values")
})

test_that("auc of a multiclass.roc computes each pairwise AUC once", {
  y <- factor(c("a", "a", "a", "b", "b", "b", "c", "c", "c"))
  x <- c(1, 2, 3, 2, 3, 4, 4, 5, 6)
  mr <- multiclass.roc(y, x, direction = ">", quiet = TRUE)
  # one warning per pairwise curve (3), not two
  expect_identical(
    capture_warnings(a <- auc(mr, partial.auc = c(1, 0.8), partial.auc.correct = TRUE)),
    rep("Partial AUC correction not defined for ROC curves below the diagonal.", 3)
  )
  expect_true(is.na(a))
  expect_true(attr(a, "partial.auc.correct"))
  mr2 <- multiclass.roc(y, x, quiet = TRUE)
  expect_equal(as.numeric(auc(mr2)), mean(sapply(mr2$rocs, function(r) as.numeric(auc(r)))))
})

test_that("multivariate multiclass.roc says when only one column matches a level", {
  skip_on_cran()
  y <- factor(c("a", "a", "b", "b", "c", "c"))
  p <- matrix(c(.9, .8, .1, .2, .1, .3, .1, .2, .8, .7, .1, .2, 0, 0, .1, .1, .8, .5), ncol = 3, dimnames = list(NULL, c("a", "B", "C")))
  expect_error(multiclass.roc(y, p), "Only one column of 'predictor' ('a') could be matched", fixed = TRUE)
  expect_error(multiclass.roc(y, p[, "a", drop = FALSE]), "For a single decision value, please provide 'predictor' as a vector.", fixed = TRUE)
})

test_that("the pairwise curves are named by pair of levels", {
  expect_named(mc.uv.ovo$rocs, c("a/b", "a/c", "b/c"))
  expect_named(mc.ovo$rocs, c("a/b", "a/c", "b/c"))
  expect_equal(mc.ovo$versus, "one")
  # the flat list of a multivariate curve names the class of the column first
  curves <- multiclass_curves(mc.ovo)
  expect_named(curves$rocs, c("a/b", "b/a", "a/c", "c/a", "b/c", "c/b"))
  expect_equal(curves$unit, rep(1:3, each = 2))
  expect_equal(curves$unit.names, c("a/b", "a/c", "b/c"))
  expect_equal(curves$weights, rep(1 / 6, 6))
  expect_identical(curves$rocs[["b/a"]], mc.ovo$rocs[["a/b"]][[2]])
})

test_that("auc keeps the AUC of each pair or class", {
  expect_equal(attr(mc.uv.ovo$auc, "aucs"), sapply(mc.uv.ovo$rocs, function(r) as.numeric(auc(r))))
  expect_equal(attr(mc.ovo$auc, "aucs"), sapply(mc.ovo$rocs, function(pair) mean(sapply(pair, auc))))
  expect_equal(attr(mc.ovo$auc, "aucs"), c("a/b" = 0.91, "a/c" = 0.918, "b/c" = 0.922666666667))
  # scikit-learn 1.9.1: roc_auc_score(multi_class = "ovr", average = None)
  expect_equal(attr(mc.ovr$auc, "aucs"), c(a = 0.9125, b = 0.915555555556, c = 0.923428571429))
  expect_equal(attr(auc(mc.ovr, partial.auc = c(1, .8)), "aucs"), sapply(mc.ovr$rocs, function(r) as.numeric(auc(r, partial.auc = c(1, .8)))))
})

test_that("one-vs-rest builds one curve per class", {
  expect_s3_class(mc.ovr, "mv.multiclass.roc")
  expect_s3_class(mc.ovr$auc, "mv.multiclass.auc")
  expect_s3_class(mc.uv.ovr, "multiclass.roc")
  expect_s3_class(mc.uv.ovr$auc, "multiclass.auc")
  expect_equal(mc.ovr$versus, "rest")
  expect_named(mc.ovr$rocs, c("a", "b", "c"))
  for (level in c("a", "b", "c")) {
    expect_equal_roc_formula(mc.ovr$rocs[[level]], roc(mc.response == level, mc.scores[, level], levels = c(FALSE, TRUE), direction = "<"))
    expect_equal_roc_formula(mc.uv.ovr$rocs[[level]], roc(mc.response == level, mc.marker, levels = c(FALSE, TRUE), quiet = TRUE))
  }
  expect_equal(sapply(mc.uv.ovr$rocs, "[[", "direction"), c(a = ">", b = "<", c = "<"))
  expect_error(multiclass.roc(mc.response, mc.scores, versus = "all"), "'arg' should be one of")
})

test_that("direction of a multivariate one-vs-rest curve reads as for the pairwise curves", {
  # with ">", the default, a class has higher values in its own column
  expect_equal(sapply(mc.ovr$rocs, "[[", "direction"), c(a = "<", b = "<", c = "<"))
  reversed <- multiclass.roc(mc.response, -mc.scores, versus = "rest", direction = "<")
  expect_equal(sapply(reversed$rocs, "[[", "direction"), c(a = ">", b = ">", c = ">"))
  expect_equal(as.numeric(reversed$auc), as.numeric(mc.ovr$auc))
  expect_equal(as.numeric(multiclass.roc(mc.response, mc.scores, versus = "rest", direction = "<")$auc), 1 - as.numeric(mc.ovr$auc))
})

test_that("auc averages as scikit-learn's roc_auc_score", {
  # scikit-learn 1.9.1, multi_class = "ovo" / "ovr"; yardstick 1.5.0 gives the
  # same hand_till, macro and macro_weighted
  expect_equal(as.numeric(auc(mc.ovo)), 0.9168888889)
  expect_equal(as.numeric(auc(mc.ovo, average = "macro")), 0.9168888889)
  expect_equal(as.numeric(auc(mc.ovo, average = "weighted")), 0.9172222222)
  expect_equal(as.numeric(auc(mc.ovr)), 0.9171613757)
  expect_equal(as.numeric(auc(mc.ovr, average = "weighted")), 0.9178174603)
  expect_equal(as.numeric(auc(mc.ovr, average = "micro")), 0.9204166667)
  expect_equal(attr(auc(mc.ovr, average = "weighted"), "average"), "weighted")
  expect_equal(attr(mc.ovr$auc, "average"), "macro")
  expect_null(attr(auc(mc.ovr, average = "micro"), "aucs"))
  expect_error(auc(mc.ovr, average = "mean"), "'arg' should be one of")
})

test_that("auc averages a single predictor", {
  aucs <- attr(mc.uv.ovo$auc, "aucs")
  expect_equal(as.numeric(auc(mc.uv.ovo)), mean(aucs))
  # pairs weighted by their share of the observations
  expect_equal(as.numeric(auc(mc.uv.ovo, average = "weighted")), weighted.mean(aucs, c(35, 45, 40)))
  aucs <- attr(mc.uv.ovr$auc, "aucs")
  expect_equal(as.numeric(auc(mc.uv.ovr)), mean(aucs))
  expect_equal(as.numeric(auc(mc.uv.ovr, average = "weighted")), weighted.mean(aucs, c(20, 15, 25)))
})

test_that("a marker separating ordered classes has a middle class at 0.5 against the rest", {
  ordered.mc <- multiclass.roc(rep(1:3, each = 5), 1:15, versus = "rest", quiet = TRUE)
  expect_equal(attr(ordered.mc$auc, "aucs"), c("1" = 1, "2" = 0.5, "3" = 1))
})

test_that("the micro average is refused where it is not defined", {
  skip_on_cran()
  expect_error(auc(mc.ovo, average = "micro"), "The micro-average is only available for one-vs-rest curves")
  expect_error(auc(mc.uv.ovo, average = "micro"), "The micro-average is only available for one-vs-rest curves")
  expect_error(auc(mc.uv.ovr, average = "micro"), "The micro-average needs a 'predictor' with one column per class")
})

test_that("the micro average is the AUC of the pooled curve", {
  pooled <- roc(as.vector(outer(as.character(mc.response), c("a", "b", "c"), "==")), as.vector(mc.scores), direction = "<", quiet = TRUE)
  expect_equal(as.numeric(auc(mc.ovr, average = "micro")), as.numeric(pooled$auc))
  expect_equal(
    as.numeric(auc(mc.ovr, average = "micro", partial.auc = c(1, .8), partial.auc.correct = TRUE)),
    as.numeric(auc(pooled, partial.auc = c(1, .8), partial.auc.correct = TRUE))
  )
  # a data.frame predictor, in percent, with columns in another order
  mc.df <- multiclass.roc(mc.response, as.data.frame(mc.scores)[c("c", "a", "b")], versus = "rest", percent = TRUE)
  expect_equal(as.numeric(auc(mc.df, average = "micro")), 92.04166667)
})

test_that("one-vs-rest drops the observations of the classes left out", {
  sub <- mc.response %in% c("a", "c")
  mc.sub <- multiclass.roc(mc.response, mc.scores, levels = c("a", "c"), versus = "rest")
  mc.ref <- multiclass.roc(droplevels(mc.response[sub]), mc.scores[sub, c("a", "c")], versus = "rest")
  for (average in c("macro", "weighted", "micro")) {
    expect_equal(as.numeric(auc(mc.sub, average = average)), as.numeric(auc(mc.ref, average = average)))
  }
  uv.sub <- multiclass.roc(mc.response, mc.marker, levels = c("a", "c"), versus = "rest", quiet = TRUE)
  uv.ref <- multiclass.roc(droplevels(mc.response[sub]), mc.marker[sub], versus = "rest", quiet = TRUE)
  expect_equal(as.numeric(auc(uv.sub, average = "weighted")), as.numeric(auc(uv.ref, average = "weighted")))
})

test_that("one-vs-rest and averages ignore missing values", {
  response <- mc.response
  response[c(3, 30)] <- NA
  scores <- mc.scores
  marker <- mc.marker
  marker[7] <- NA
  complete <- !is.na(response)
  for (average in c("macro", "weighted", "micro")) {
    expect_equal(
      as.numeric(auc(multiclass.roc(response, scores, versus = "rest"), average = average)),
      as.numeric(auc(multiclass.roc(response[complete], scores[complete, ], versus = "rest"), average = average))
    )
  }
  complete <- complete & !is.na(marker)
  for (versus in c("one", "rest")) {
    expect_equal(
      as.numeric(auc(multiclass.roc(response, marker, versus = versus, quiet = TRUE), average = "weighted")),
      as.numeric(auc(multiclass.roc(response[complete], marker[complete], versus = versus, quiet = TRUE), average = "weighted"))
    )
  }
})

test_that("has.partial.auc works on multiclass curves", {
  expect_false(has.partial.auc(mc.ovo))
  expect_false(has.partial.auc(mc.uv.ovr))
  expect_false(has.partial.auc(auc(mc.ovo)))
  expect_true(has.partial.auc(auc(mc.ovr, partial.auc = c(1, .9))))
  expect_true(has.partial.auc(auc(mc.uv.ovo, partial.auc = c(1, .9))))
  expect_true(has.partial.auc(multiclass.roc(mc.response, mc.scores, partial.auc = c(1, .9))))
})

test_that("functions without a multiclass method fail cleanly", {
  skip_on_cran()
  for (mc in list(mc.ovo, mc.uv.ovo, mc.ovr, mc.uv.ovr)) {
    for (f in c("smooth", "coords", "power.roc.test", "text", "points")) {
      expect_error(match.fun(f)(mc), sprintf("'%s' not available for multiclass ROC curves.", f), fixed = TRUE)
    }
    for (f in c("coords", "power.roc.test", "points")) {
      expect_error(match.fun(f)(mc$auc), sprintf("'%s' not available for multiclass ROC curves.", f), fixed = TRUE)
    }
  }
})

test_that("pairs of levels with the same name are not merged", {
  levels <- c("T1", "T1/T2", "T2/T3", "T3")
  response <- factor(rep(levels, each = 10), levels = levels)
  marker <- as.integer(response) + rep(c(-1.4, -.7, 0, .7, 1.4, 2, -2, .3, -.3, 1), 4)
  mc <- multiclass.roc(response, marker, direction = "<")
  expect_length(attr(mc$auc, "aucs"), 6)
  expect_equal(as.numeric(mc$auc), mean(sapply(mc$rocs, auc)))
  scores <- sapply(1:4, function(k) exp(-abs(marker - k)))
  colnames(scores) <- levels
  mv <- multiclass.roc(response, scores)
  expect_equal(as.numeric(mv$auc), mean(sapply(unlist(mv$rocs, recursive = FALSE), auc)))
  expect_equal(as.numeric(auc(mv, average = "weighted")), as.numeric(mv$auc))
})

test_that("auc takes the partial AUC by position", {
  expect_equal(auc(mc.uv.ovo, c(1, .9)), auc(mc.uv.ovo, partial.auc = c(1, .9)))
  expect_equal(auc(mc.ovo, c(1, .9)), auc(mc.ovo, partial.auc = c(1, .9)))
})

test_that("average is not an argument of multiclass.roc", {
  skip_on_cran()
  expect_error(multiclass.roc(mc.response, mc.scores, average = "weighted"), "'average' is an argument of 'auc'")
  expect_error(multiclass.roc(mc.response ~ mc.marker, average = "weighted", quiet = TRUE), "'average' is an argument of 'auc'")
})

test_that("plot draws the curves of a multiclass curve", {
  announce_on_skip(skip_if(getRversion() < "4.1"))
  expect_doppelganger("multiclass-rest-micro", function() plot(mc.ovr, micro = TRUE))
  expect_doppelganger("multiclass-one-multivariate", function() plot(mc.ovo))
  expect_doppelganger("multiclass-one-univariate", function() plot(mc.uv.ovo, legacy.axes = TRUE, col = c("red", "blue", "darkgreen")))
  expect_doppelganger("multiclass-lines", function() {
    plot(mc.uv.ovr, legend = FALSE, lwd = 1)
    lines(mc.ovr, lty = 3)
  })
})

test_that("plot and lines of a multiclass curve return it invisibly", {
  skip_on_cran()
  pdf(NULL)
  on.exit(dev.off())
  for (mc in list(mc.ovo, mc.ovr, mc.uv.ovo, mc.uv.ovr)) {
    expect_identical(expect_invisible(plot(mc)), mc)
    expect_identical(expect_invisible(lines(mc)), mc)
  }
  expect_error(plot(mc.ovo, micro = TRUE), "The micro-average is only available for one-vs-rest curves")
  expect_error(plot(mc.uv.ovr, micro = TRUE), "The micro-average needs a 'predictor' with one column per class")
})

test_that("ggroc draws the curves of a multiclass curve", {
  announce_on_skip(skip_if_not_installed("ggplot2", minimum_version = "4.0.0"))
  expect_ggroc_doppelganger("ggroc-multiclass-rest-micro", function() print(ggroc(mc.ovr, micro = TRUE)))
  expect_ggroc_doppelganger("ggroc-multiclass-one-multivariate", function() print(ggroc(mc.ovo, legacy.axes = TRUE)))
  # one line per curve
  expect_equal(levels(ggroc(mc.uv.ovo)$data$name), c("a/b", "a/c", "b/c"))
  expect_equal(levels(ggroc(mc.uv.ovr)$data$name), c("a", "b", "c"))
  gg <- ggroc(mc.ovo)
  expect_equal(levels(gg$data$name), c("a/b", "b/a", "a/c", "c/a", "b/c", "c/b"))
  curves <- unique(gg$data[c("name", "pair", "column")])
  expect_equal(as.character(curves$name), c("a/b", "b/a", "a/c", "c/a", "b/c", "c/b"))
  expect_equal(as.character(curves$pair), rep(c("a/b", "a/c", "b/c"), each = 2))
  expect_equal(as.character(curves$column), rep(c("first class", "second class"), 3))
  expect_error(ggroc(mc.ovo, micro = TRUE), "The micro-average is only available for one-vs-rest curves")
  # aes maps to the curves, except for the pairs of curves
  expect_equal(rlang::as_label(ggroc(mc.ovr, "linetype")$mapping$linetype), "name")
  expect_error(ggroc(mc.ovo, aes = "linetype"), "'aes' is not available for one-vs-one curves with one column per class")
})

test_that("multiclass plots handle many classes and classes named as curves", {
  levels <- c("a", "a/b", "b", "micro", "e", "f")
  response <- factor(rep(levels, each = 6), levels = levels)
  scores <- sapply(seq_along(levels), function(k) cos(seq_len(36) * k) + (as.integer(response) == k))
  colnames(scores) <- levels
  mc <- multiclass.roc(response, scores, versus = "rest")
  expect_equal(names(multiclass_plot_curves(mc, micro = TRUE)$rocs), c(levels, "micro.1"))
  announce_on_skip(skip_if(getRversion() < "4.1"))
  expect_doppelganger("multiclass-many-pairs", function() plot(multiclass.roc(response, scores[, 1], quiet = TRUE)))
  expect_doppelganger("multiclass-class-named-micro", function() plot(mc, micro = TRUE))
  announce_on_skip(skip_if_not_installed("ggplot2", minimum_version = "4.0.0"))
  expect_equal(levels(ggroc(mc, micro = TRUE)$data$name), c(levels, "micro.1"))
  expect_equal(nlevels(ggroc(multiclass.roc(response, scores))$data$name), 30)
})

test_that("multiclass.roc returns the NA or NaN of roc() for a curve it cannot build", {
  response <- factor(rep(c("a", "b", "c"), each = 4))
  predictor <- c(1, 2, 3, 4, 3, 4, 5, Inf, 6, 7, 8, 9)
  inf.msg <- "Infinite value(s) in predictor"
  w <- capture_warnings(res <- multiclass.roc(response, predictor, quiet = TRUE))
  expect_identical(res, NaN)
  expect_match(w, inf.msg, fixed = TRUE, all = TRUE)
  w <- capture_warnings(res <- multiclass.roc(response, predictor, versus = "rest", quiet = TRUE))
  expect_identical(res, NaN)
  expect_match(w, inf.msg, fixed = TRUE, all = TRUE)
  data <- data.frame(response, predictor)
  w <- capture_warnings(res <- multiclass.roc(response ~ predictor, data, quiet = TRUE))
  expect_identical(res, NaN)
  expect_match(w, inf.msg, fixed = TRUE, all = TRUE)
  m <- cbind(a = 12:1, b = 1:12, c = c(1:8, Inf, 10:12))
  w <- capture_warnings(res <- multiclass.roc(response, m, quiet = TRUE))
  expect_identical(res, NaN)
  expect_match(w, inf.msg, fixed = TRUE, all = TRUE)
  w <- capture_warnings(res <- multiclass.roc(response, m, versus = "rest", quiet = TRUE))
  expect_identical(res, NaN)
  expect_match(w, inf.msg, fixed = TRUE, all = TRUE)
  predictor[8] <- NA
  expect_identical(multiclass.roc(response, predictor, na.rm = FALSE, quiet = TRUE), NA)
  # values outside the levels are not in the curves
  predictor[8] <- Inf
  expect_s3_class(multiclass.roc(response, predictor, levels = c("a", "c"), quiet = TRUE), "multiclass.roc")
  # nor those with a weight of 0
  expect_s3_class(multiclass.roc(response, predictor, weights = c(rep(1, 7), 0, rep(1, 4)), quiet = TRUE), "multiclass.roc")
  # NA rather than NaN with both, as roc() gives, whichever pair has which
  predictor[12] <- NA
  w <- capture_warnings(res <- multiclass.roc(response, predictor, na.rm = FALSE, quiet = TRUE))
  expect_identical(res, NA)
  expect_match(w, inf.msg, fixed = TRUE, all = TRUE)
  expect_identical(roc(response, predictor, levels = c("b", "c"), na.rm = FALSE, quiet = TRUE), NA)
})
