library(pROC)

context("vus")

# The VUS and the placements written from their definition, over all the
# tuples of one observation per class: the kernel is the probability that
# breaking the ties at random orders the tuple, and each tuple weighs the
# product of the weights of its observations
vus_brute <- function(response, predictor, levels, weights = rep(1, length(response))) {
  x <- lapply(levels, function(l) predictor[response == l])
  w <- lapply(levels, function(l) weights[response == l])
  kernel <- function(t) if (is.unsorted(t)) 0 else prod(1 / factorial(rle(t)$lengths))
  tuples <- as.matrix(expand.grid(lapply(x, seq_along)))
  K <- apply(tuples, 1, function(i) kernel(mapply(`[`, x, i)))
  W <- apply(tuples, 1, function(i) prod(mapply(`[`, w, i)))
  vus <- sum(K * W) / sum(W)
  placements <- lapply(seq_along(levels), function(c) {
    vapply(seq_along(x[[c]]), function(o) mean(K[tuples[, c] == o]), numeric(1)) - vus
  })
  names(placements) <- levels
  list(vus = vus, placements = placements)
}

test_that("vus is the share of correctly ordered tuples, with ties counted as in Nakas and Yiannoutsos", {
  for (levels in list(c("a", "b", "c"), c("c", "a", "b"))) {
    mc <- multiclass.roc(mc.response, mc.marker, levels = levels, direction = "<")
    expected <- vus_brute(mc.response, mc.marker, levels)
    expect_equal(as.numeric(vus(mc)), expected$vus)
    expect_equal(vus_placements(mc), expected$placements)
  }
  # the other direction is the reverse order of the classes
  mc <- multiclass.roc(mc.response, mc.marker, levels = c("c", "b", "a"), direction = ">")
  expect_equal(as.numeric(vus(mc)), vus_brute(mc.response, mc.marker, c("a", "b", "c"))$vus)
  # four and five classes with many ties
  response <- rep(c("v", "w", "x", "y", "z"), c(4, 6, 3, 5, 4))
  predictor <- round(2 * sin(seq_along(response)) + match(response, c("v", "w", "x", "y", "z")) / 2)
  for (levels in list(c("v", "w", "x", "y"), c("v", "w", "x", "y", "z"))) {
    mc <- multiclass.roc(response, predictor, levels = levels, direction = "<")
    expected <- vus_brute(response, predictor, levels)
    expect_equal(as.numeric(vus(mc)), expected$vus)
    expect_equal(vus_placements(mc), expected$placements)
  }
})

test_that("vus weighs each observation with its weight", {
  mc <- multiclass.roc(mc.response, mc.marker, direction = "<", weights = mc.weights)
  expect_equal(as.numeric(vus(mc)), vus_brute(mc.response, mc.marker, c("a", "b", "c"), mc.weights)$vus)
  # whole-number weights count as replicated observations
  replicated <- rep(seq_along(mc.response), mc.weights * 2)
  mc.replicated <- multiclass.roc(mc.response[replicated], mc.marker[replicated], direction = "<")
  expect_equal(as.numeric(vus(mc)), as.numeric(vus(mc.replicated)))
})

test_that("with two classes the VUS is the AUC, with its DeLong variance and CI", {
  mc <- multiclass.roc(aSAH$outcome, aSAH$s100b, direction = "<")
  r <- roc(aSAH$outcome, aSAH$s100b, direction = "<", quiet = TRUE)
  v <- vus(mc)
  expect_equal(as.numeric(v), as.numeric(auc(r)))
  expect_equal(var(v), var(r))
  expect_equal(confint(v)[, c("lower", "upper")], confint(r)[, c("lower", "upper")])
  r2 <- roc(aSAH$outcome, aSAH$wfns, direction = "<", quiet = TRUE)
  v2 <- vus(multiclass.roc(aSAH$outcome, aSAH$wfns, direction = "<"))
  expect_message(expect_equal(cov(v, v2), cov(r, r2, method = "delong")), "Setting paired: TRUE")
  test <- roc.test(v, v2, paired = TRUE)
  test.roc <- roc.test(r, r2, method = "delong")
  expect_equal(unname(test$statistic), unname(test.roc$statistic))
  expect_equal(test$p.value, test.roc$p.value)
})

test_that("the DeLong variance comes from the placements, as for Hand and Till's M", {
  mc1 <- multiclass.roc(mc.response, mc.marker, direction = "<")
  mc2 <- multiclass.roc(mc.response, mc.scores[, "c"], direction = "<")
  V1 <- vus_brute(mc.response, mc.marker, c("a", "b", "c"))$placements
  V2 <- vus_brute(mc.response, mc.scores[, "c"], c("a", "b", "c"))$placements
  structural <- function(V1, V2) sum(mapply(function(v1, v2) cov(v1, v2) / length(v1), V1, V2))
  v1 <- vus(mc1)
  v2 <- vus(mc2)
  expect_equal(var(v1), structural(V1, V1))
  expect_equal(cov(v1, v2, paired = TRUE), structural(V1, V2))
  expect_equal(cov(v1, v1, paired = TRUE), var(v1))
  test <- roc.test(v1, v2, paired = TRUE)
  expect_equal(
    unname(test$statistic),
    (as.numeric(v1) - as.numeric(v2)) / sqrt(structural(V1, V1) + structural(V2, V2) - 2 * structural(V1, V2))
  )
  expect_equal(test$method, "DeLong's test for two correlated ROC surfaces")
  expect_equal(test$null.value, c("difference in VUS" = 0))
  # unpaired: no covariance
  unpaired <- roc.test(v1, v2, paired = FALSE)
  expect_equal(unname(unpaired$statistic), (as.numeric(v1) - as.numeric(v2)) / sqrt(var(v1) + var(v2)))
  expect_equal(unpaired$method, "DeLong's test for two ROC surfaces")
  expect_identical(cov(v1, v2, paired = FALSE), 0)
  ci <- confint(v1)
  expect_equal(c(ci$lower, ci$upper), as.numeric(v1) + c(-1, 1) * qnorm(0.975) * sqrt(var(v1)))
})

test_that("vus keeps the percent scale of the curve", {
  mc <- multiclass.roc(mc.response, mc.marker, direction = "<")
  mc.percent <- multiclass.roc(mc.response, mc.marker, direction = "<", percent = TRUE)
  expect_equal(as.numeric(vus(mc.percent)), 100 * as.numeric(vus(mc)))
  expect_equal(var(vus(mc.percent)), 100^2 * var(vus(mc)))
  expect_equal(unlist(confint(vus(mc.percent))[, c("lower", "upper")]), 100 * unlist(confint(vus(mc))[, c("lower", "upper")]))
  expect_output(print(vus(mc.percent)), "Volume under the ROC surface: [0-9.]+% \\(a < b < c; chance level 16.67%\\)")
})

test_that("the bootstrap resamples within the classes and keeps the direction", {
  mc <- multiclass.roc(mc.response, mc.marker, direction = "<")
  v <- vus(mc)
  set.seed(42)
  ci <- confint(v, method = "bootstrap", boot.n = 50)
  expect_equal(attr(ci, "method"), "bootstrap")
  expect_true(ci$lower <= ci$upper)
  expect_true(var(v, method = "bootstrap", boot.n = 50) > 0)
  # observation weights: the bootstrap by default, no DeLong
  vw <- vus(multiclass.roc(mc.response, mc.marker, direction = "<", weights = mc.weights))
  expect_equal(attr(confint(vw, boot.n = 20), "method"), "bootstrap")
  expect_error(var(vw, method = "delong"), "DeLong's method is not supported for ROC curves with observation weights")
  expect_error(confint(vw, method = "delong"), "DeLong's method is not supported for ROC curves with observation weights")
  vw2 <- vus(multiclass.roc(mc.response, mc.scores[, "c"], direction = "<", weights = mc.weights))
  test <- roc.test(vw, vw2, paired = TRUE, boot.n = 20)
  expect_equal(test$method, "Bootstrap test for two correlated ROC surfaces")
})

test_that("vus refuses curves without a single ordering of the classes", {
  # direction = "auto" chose different directions for the pairs
  mc <- multiclass.roc(aSAH$gos6, aSAH$ndka, levels = c(5, 4, 3, 1), quiet = TRUE)
  expect_error(vus(mc), "The curves of 'mc' have different directions .*'direction = \"<\"' or 'direction = \">\"'")
  expect_error(vus(mc.uv.ovr), "'vus' needs one-vs-one curves")
  expect_error(vus(mc.ovo), "'vus' needs a multiclass curve of a single predictor")
  v <- vus(multiclass.roc(mc.response, mc.marker, direction = "<"))
  expect_error(roc.test(v, mc.uv.ovo), "'roc.test' compares a 'vus' object with another 'vus' object.")
  expect_error(cov(v, auc(mc.uv.ovo)), "'cov' compares a 'vus' object with another 'vus' object.")
  expect_false(are.paired(v, mc.uv.ovo))
  # a VUS is not a multiclass AUC or a ROC curve
  expect_error(cov(mc.uv.ovo, v), "'cov' cannot take a 'vus' object for a ROC curve or its AUC.", fixed = TRUE)
  expect_error(cov(auc(mc.uv.ovo), v), "'cov' cannot take a 'vus' object", fixed = TRUE)
  expect_error(roc.test(mc.uv.ovo, v), "'roc.test' cannot take a 'vus' object", fixed = TRUE)
  expect_error(cov(r.s100b, v), "'cov' cannot take a 'vus' object", fixed = TRUE)
  expect_error(auc(v), "'auc' cannot take a 'vus' object", fixed = TRUE)
  expect_error(ci(v), "'ci' cannot take a 'vus' object", fixed = TRUE)
  expect_equal(as.numeric(ci(controls = r.s100b$controls, cases = r.s100b$cases)), as.numeric(ci(r.s100b)))
  # the direction error names the curve only when it is given by name
  expect_error(do.call(vus, list(mc)), "The curves of the multiclass curve have different directions")
})

test_that("the methods of vus check their arguments before pairing the curves", {
  v1 <- vus(multiclass.roc(mc.response, mc.marker, direction = "<"))
  v2 <- vus(multiclass.roc(mc.response, mc.scores[, "c"], direction = "<"))
  expect_error(var(v1, boot.stratifed = FALSE), "Unused arguments in '...'.", fixed = TRUE)
  expect_error(cov(v1, v2, boot.stratifed = FALSE), "Unused arguments in '...'.", fixed = TRUE)
  expect_error(roc.test(v1, v2, boot.stratifed = FALSE), "Unused arguments in '...'.", fixed = TRUE)
  expect_error(are.paired(v1, v2, boot.stratifed = FALSE), "Unused arguments in '...'.", fixed = TRUE)
  expect_silent(expect_error(cov(v1, v2, method = "foo")))
  expect_silent(expect_error(roc.test(v1, v2, method = "foo")))
})

test_that("a vus prints its classes in order and the chance level, and loses its attributes in arithmetic", {
  mc <- multiclass.roc(aSAH$gos6, aSAH$s100b, levels = c(5, 4, 3), direction = ">")
  expect_output(print(vus(mc)), "Volume under the ROC surface: 0.0[0-9]+ \\(5 > 4 > 3; chance level 0.1667\\)")
  v <- vus(mc)
  expect_identical(v + 0, as.numeric(v))
  expect_identical(sqrt(v), sqrt(as.numeric(v)))
})

# The points of the ROC surface for every pair of ordered thresholds between
# the distinct values (Nakas and Yiannoutsos 2004, p. 3440)
surface_brute <- function(response, predictor, levels, weights = rep(1, length(response))) {
  v <- sort(unique(predictor[response %in% levels]))
  thresholds <- c(-Inf, (head(v, -1) + tail(v, -1)) / 2, Inf)
  F <- function(level, t) sum(weights[response == level & predictor <= t]) / sum(weights[response == level])
  pairs <- subset(expand.grid(c1 = thresholds, c2 = thresholds), c1 <= c2)
  t(mapply(function(c1, c2) c(F(levels[1], c1), F(levels[2], c2) - F(levels[2], c1), 1 - F(levels[3], c2)), pairs$c1, pairs$c2))
}

test_that("the surface drawn has the highest fraction of the middle class at each pair of the other fractions", {
  for (weights in list(NULL, mc.weights)) {
    mc <- multiclass.roc(mc.response, mc.marker, direction = "<", weights = weights)
    surface <- vus_surface(mc)
    points <- surface_brute(mc.response, mc.marker, c("a", "b", "c"), if (is.null(weights)) rep(1, 60) else weights)
    expected <- outer(surface$x, surface$y, Vectorize(function(x, y) {
      heights <- points[points[, 1] == x & points[, 3] == y, 2]
      if (length(heights)) max(heights) else NA_real_
    }))
    expect_equal(surface$z, expected)
    expect_equal(surface$x, sort(unique(points[, 1])))
    expect_equal(surface$y, sort(unique(points[, 3])))
  }
})

test_that("plot draws the ROC surface of three classes", {
  pdf(NULL)
  on.exit(dev.off())
  v <- vus(multiclass.roc(aSAH$gos6, aSAH$s100b, levels = c(5, 4, 3), direction = "<"))
  expect_equal(dim(plot(v)), c(4, 4))
  expect_error(plot(vus(multiclass.roc(aSAH$gos6, aSAH$s100b, levels = c(5, 4), direction = "<"))), "The ROC surface can only be drawn for three classes.", fixed = TRUE)
  expect_doppelganger("plot-vus-surface", function() plot(v))
  # facets with a corner outside the surface, and all values tied
  expect_doppelganger("plot-vus-surface-ties", function() {
    par(mfrow = c(1, 2))
    plot(vus(multiclass.roc(rep(c("a", "b", "c"), c(4, 3, 4)), c(1, 2, 2, 3, 2, 3, 4, 3, 4, 4, 5), levels = c("a", "b", "c"), direction = "<")))
    plot(vus(multiclass.roc(rep(c("a", "b", "c"), each = 5), rep(1, 15), levels = c("a", "b", "c"), direction = "<")))
  })
  expect_doppelganger("plot-vus-surface-percent", function() {
    plot(vus(multiclass.roc(aSAH$gos6, aSAH$s100b, levels = c(5, 4, 3), direction = "<", percent = TRUE)), theta = 30, zlim = c(0, 150), col = "lightblue", border = "black", identity = FALSE)
  })
})
