test_that("rocch of one curve is coords(x = 'convex hull')", {
  expect_identical(rocch(r.s100b), coords(r.s100b, "convex hull"))
  expect_identical(rocch(r.wfns.percent, ret = c("t", "fpr", "fnr")), coords(r.wfns.percent, "convex hull", ret = c("t", "fpr", "fnr")))
  partial <- auc(r.s100b, partial.auc = c(1, 0.8))
  expect_identical(rocch(partial), coords(partial, "convex hull"))
})

test_that("rocch of a list gives the hull of all the curves", {
  hull <- rocch(list(s100b = r.s100b, wfns = r.wfns, ndka = r.ndka))
  expect_identical(hull$curve, c("ndka", "wfns", "wfns", "wfns", "s100b"))
  expect_equal(lapply(hull$threshold, as.character), list("3.44", "2", "4", "5", "0.51"))
  expect_equal(hull$specificity, c(1, 37, 60, 68, 72) / 72)
  expect_equal(hull$sensitivity, c(41, 39, 26, 18, 12) / 41)
  # Each vertex is a vertex of its own curve
  own <- coords(r.wfns, "convex hull", ret = "threshold")$threshold
  expect_true(all(vapply(hull$threshold[hull$curve == "wfns"], function(t) t %in% own, logical(1))))
  # Unnamed curves are numbered, and 'ret' is as in coords
  expect_equal(
    rocch(list(r.s100b, r.ndka), ret = c("fpr", "fnr")),
    data.frame(
      curve = c("2", "1", "1", "1"),
      fpr = c(71 / 72, 31 / 36, 7 / 36, 0),
      fnr = c(0, 1 / 41, 15 / 41, 29 / 41),
      stringsAsFactors = FALSE
    )
  )
})

test_that("rocch of a list is exact on curves of the same class sizes", {
  a <- roc(controls = c(3, 0, 0, 2, 1, 6, 4, 3), cases = c(3, 6, 3, 1, 3, 4, 4, 6, 4, 4, 2), direction = "<", quiet = TRUE)
  b <- roc(controls = c(3, 3, 1, 3, 1, 5, 2, 3), cases = c(4, 4, 0, 2, 0, 6, 6, 5, 1, 0, 4), direction = "<", quiet = TRUE)
  # 2.5 of a (tn 4, tp 9) is collinear with 0.5 of a (2, 11) and 3.5 of b (7, 6)
  hull <- rocch(list(a = a, b = b))
  expect_identical(hull$curve, c("a", "b", "b"))
  expect_equal(hull$threshold, c(0.5, 3.5, 5.5))
  # Fractional weights are not counts, even with the same class sizes:
  # rounding would lose the vertices -Inf and 2.5
  fractional <- roc(rep(0:1, each = 4), c(3, 4, 1, 2, 0, 3, 2, 3),
    weights = c(0.5, 1.5, 1, 1, 0.5, 1.5, 1, 1), direction = "<", quiet = TRUE
  )
  expect_equal(rocch(list(fractional, fractional))$threshold, rep(c(-Inf, 1.5, 2.5, Inf), each = 2))
})

test_that("rocch of a list takes percent curves, direction and the sensitivity focus", {
  percent <- rocch(list(s100b = r.s100b.percent, ndka = r.ndka.percent))
  expect_equal(percent$specificity, rocch(list(s100b = r.s100b, ndka = r.ndka))$specificity * 100)
  mirrored <- roc(aSAH$outcome, -aSAH$s100b, direction = ">", quiet = TRUE)
  expect_equal(rocch(list(mirrored, r.ndka))$threshold, c(3.44, -0.065, -0.205, -0.51))
  # -Inf of s100b and 1 of wfns are the same point
  hull <- rocch(list(auc(r.s100b, partial.auc = c(1, 0.9), partial.auc.focus = "se"), r.wfns))
  expect_identical(hull$curve, c("1", "2", "2", "2", "2", "2"))
  expect_equal(lapply(hull$threshold, as.character), list("-Inf", "1", "2", "4", "5", "Inf"))
})

test_that("rocch of a list names the curves as ggroc does", {
  curves <- list(r.s100b, r.ndka, r.wfns)
  names(curves)[2] <- "ndka"
  expect_identical(unique(rocch(curves)$curve), c("ndka", "3", "1"))
  expect_error(rocch(list(a = r.s100b, a = r.ndka)), "unique")
})

test_that("rocch of a list of one curve adds its name", {
  expect_identical(rocch(list(a = r.s100b)), cbind(curve = "a", coords(r.s100b, "convex hull"), stringsAsFactors = FALSE))
})

test_that("rocch reports a point of several curves for each of them", {
  hull <- rocch(list(a = r.s100b, b = r.s100b))
  expect_identical(hull$curve, rep(c("a", "b"), 4))
  expect_equal(hull$threshold, rep(c(-Inf, 0.065, 0.205, 0.51), each = 2))
})

test_that("rocch keeps the type of the thresholds when the curves share it", {
  expect_true(is.numeric(rocch(list(r.s100b, r.ndka))$threshold))
  ordered.hull <- rocch(list(r.wfns, r.wfns))$threshold
  expect_true(is.ordered(ordered.hull))
  expect_identical(levels(ordered.hull), levels(r.wfns$thresholds))
  expect_true(is.list(rocch(list(r.s100b, r.wfns))$threshold))
})

test_that("rocch of a list takes partial AUCs and curves of different sizes", {
  hull <- rocch(list(auc(r.s100b, partial.auc = c(1, 0.8)), r.ndka))
  expect_identical(hull$curve, c("2", "1", "1"))
  expect_equal(hull$threshold, c(3.44, 0.205, 0.51))
  # A curve with no threshold in its partial AUC contributes nothing
  expect_warning(none <- rocch(list(r.s100b, auc(r.ndka, partial.auc = c(0.51, 0.505)))), "No coordinates found")
  expect_identical(none$curve, rep("1", 4))
  expect_warning(expect_null(rocch(list(auc(r.ndka, partial.auc = c(0.51, 0.505))))), "No coordinates found")
  first60 <- roc(aSAH$outcome[1:60], aSAH$s100b[1:60], quiet = TRUE)
  expect_equal(rocch(list(r.s100b, first60))$threshold, c(0.065, 0.205, 0.22, 0.475, 0.51))
})

test_that("rocch refuses what has no thresholds or mixes scales", {
  expect_error(rocch(smooth(r.s100b)), "smoothed")
  expect_error(rocch(auc(smooth(r.s100b))), "smoothed")
  expect_error(rocch(list(r.s100b, smooth(r.s100b))), "smoothed")
  expect_error(rocch(list(r.s100b, r.s100b.percent)), "percent")
  # before any computation
  expect_no_warning(expect_error(rocch(list(auc(r.ndka, partial.auc = c(0.51, 0.505)), r.s100b.percent)), "percent"))
  expect_error(rocch(list()), "at least one")
  expect_error(rocch(list(r.s100b, 1)), "must be 'roc' or 'auc'")
  expect_error(rocch(aupr(r.s100b)))
  averaged <- average_roc(list(r.s100b, r.ndka))
  expect_error(rocch(averaged), "without observations")
  expect_error(rocch(auc(averaged)), "without observations")
  expect_error(rocch(list(r.s100b, averaged)), "must be 'roc' or 'auc'")
  expect_warning(rocch(r.s100b, foo = 1), "foo")
})
