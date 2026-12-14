test_that("roc_convex_hull of one curve is coords(x = 'convex hull')", {
  expect_identical(roc_convex_hull(r.s100b), coords(r.s100b, "convex hull"))
  expect_identical(roc_convex_hull(r.wfns.percent, ret = c("t", "fpr", "fnr")), coords(r.wfns.percent, "convex hull", ret = c("t", "fpr", "fnr")))
  partial <- auc(r.s100b, partial.auc = c(1, 0.8))
  expect_identical(roc_convex_hull(partial), coords(partial, "convex hull"))
  expect_identical(roc_convex_hull(partial, ret = "fpr"), coords(partial, "convex hull", ret = "fpr"))
})

test_that("roc_convex_hull matches 'ret' and names the user's call", {
  expect_identical(names(roc_convex_hull(list(a = r.s100b), ret = c("t", "sp"))), c("curve", "threshold", "specificity"))
  for (x in list(r.s100b, auc(r.s100b), list(r.s100b))) {
    err <- tryCatch(roc_convex_hull(x, ret = "foo"), error = identity)
    expect_match(conditionMessage(err), "'foo'")
    expect_identical(conditionCall(err)[[1]], as.name("roc_convex_hull"))
  }
  expect_error(roc_convex_hull(r.s100b, r.ndka), "'ret' must be a non-empty character vector")
  expect_error(roc_convex_hull(r.s100b, ret = character(0)), "'ret' must be a non-empty character vector")
})

test_that("roc_convex_hull of a list gives the hull of all the curves", {
  hull <- roc_convex_hull(list(s100b = r.s100b, wfns = r.wfns, ndka = r.ndka))
  expect_identical(hull$curve, c("ndka", "wfns", "wfns", "wfns", "s100b"))
  expect_equal(lapply(hull$threshold, as.character), list("3.44", "2", "4", "5", "0.51"))
  expect_equal(hull$specificity, c(1, 37, 60, 68, 72) / 72)
  expect_equal(hull$sensitivity, c(41, 39, 26, 18, 12) / 41)
  # Each vertex is a vertex of its own curve
  own <- coords(r.wfns, "convex hull", ret = "threshold")$threshold
  expect_true(all(vapply(hull$threshold[hull$curve == "wfns"], function(t) t %in% own, logical(1))))
  # Unnamed curves are numbered, and 'ret' is as in coords
  expect_equal(
    roc_convex_hull(list(r.s100b, r.ndka), ret = c("fpr", "fnr")),
    data.frame(
      curve = c("2", "1", "1", "1"),
      fpr = c(71 / 72, 31 / 36, 7 / 36, 0),
      fnr = c(0, 1 / 41, 15 / 41, 29 / 41),
      stringsAsFactors = FALSE
    )
  )
})

test_that("roc_convex_hull of a list is exact on the counts", {
  a <- roc(controls = c(3, 0, 0, 2, 1, 6, 4, 3), cases = c(3, 6, 3, 1, 3, 4, 4, 6, 4, 4, 2), direction = "<", quiet = TRUE)
  b <- roc(controls = c(3, 3, 1, 3, 1, 5, 2, 3), cases = c(4, 4, 0, 2, 0, 6, 6, 5, 1, 0, 4), direction = "<", quiet = TRUE)
  # 2.5 of a (tn 4, tp 9) is collinear with 0.5 of a (2, 11) and 3.5 of b (7, 6)
  hull <- roc_convex_hull(list(a = a, b = b))
  expect_identical(hull$curve, c("a", "b", "b"))
  expect_equal(hull$threshold, c(0.5, 3.5, 5.5))
  # Also with different class sizes: 1.5 of q (tn 1 of 2, tp 4 of 5) is
  # collinear with 2.5 of p (1 of 4, 2 of 2) and 4 of q (2 of 2, 2 of 5)
  p <- list(controls = c(4, 2, 3, 4), cases = c(4, 3))
  q <- list(controls = c(1, 3), cases = c(1, 6, 5, 3, 2))
  for (percent in c(FALSE, TRUE)) {
    curves <- lapply(list(p, q), function(d) roc(controls = d$controls, cases = d$cases, direction = "<", percent = percent, quiet = TRUE))
    expect_equal(roc_convex_hull(curves)$threshold, c(2.5, 4))
  }
  # Beyond 2^52 for the product of the least common multiples, in floating
  # point: the vertices are there, the collinear 1.5 of q may be too
  weighted <- lapply(list(list(p, 3001), list(q, 3539), list(p, 3557)), function(dw) {
    d <- dw[[1]]
    n <- c(length(d$controls), length(d$cases))
    roc(rep(0:1, n), c(d$controls, d$cases), weights = rep(dw[[2]], sum(n)), direction = "<", quiet = TRUE)
  })
  expect_true(all(c(2.5, 4) %in% roc_convex_hull(weighted)$threshold))
  # Also with whole-number weights
  weighted <- lapply(list(a, b), function(curve) {
    roc(rep(0:1, c(8, 11)), c(curve$controls, curve$cases), weights = rep(2, 19), direction = "<", quiet = TRUE)
  })
  expect_identical(roc_convex_hull(weighted)$curve, c("1", "2", "2"))
  # A curve that contributes no point does not decide the class sizes
  # (here its fractional weights would make it floating point)
  halves <- roc(aSAH$outcome, aSAH$ndka, weights = rep(0.5, nrow(aSAH)), quiet = TRUE)
  expect_warning(hull <- roc_convex_hull(list(a = a, b = b, ndka = auc(halves, partial.auc = c(0.51, 0.505)))), "No coordinates found")
  expect_identical(hull$curve, c("a", "b", "b"))
  # Fractional weights are not counts, even with the same class sizes:
  # rounding would lose the vertices -Inf and 2.5
  fractional <- roc(rep(0:1, each = 4), c(3, 4, 1, 2, 0, 3, 2, 3),
    weights = c(0.5, 1.5, 1, 1, 0.5, 1.5, 1, 1), direction = "<", quiet = TRUE
  )
  expect_equal(roc_convex_hull(list(fractional, fractional))$threshold, rep(c(-Inf, 1.5, 2.5, Inf), each = 2))
})

test_that("roc_convex_hull_lcm gives the least common multiple up to 2^52", {
  expect_identical(roc_convex_hull_lcm(c(72, 71, 70)), 178920)
  expect_identical(roc_convex_hull_lcm(c(4, 6)), 12)
  expect_identical(roc_convex_hull_lcm(c(2^40 + 1, 2^40 - 1, 3, 5)), Inf)
})

test_that("roc_convex_hull of a list takes percent curves, direction and the sensitivity focus", {
  percent <- roc_convex_hull(list(s100b = r.s100b.percent, ndka = r.ndka.percent))
  expect_equal(percent$specificity, roc_convex_hull(list(s100b = r.s100b, ndka = r.ndka))$specificity * 100)
  mirrored <- roc(aSAH$outcome, -aSAH$s100b, direction = ">", quiet = TRUE)
  expect_equal(roc_convex_hull(list(mirrored, r.ndka))$threshold, c(3.44, -0.065, -0.205, -0.51))
  # -Inf of s100b and 1 of wfns are the same point
  hull <- roc_convex_hull(list(auc(r.s100b, partial.auc = c(1, 0.9), partial.auc.focus = "se"), r.wfns))
  expect_identical(hull$curve, c("1", "2", "2", "2", "2", "2"))
  expect_equal(lapply(hull$threshold, as.character), list("-Inf", "1", "2", "4", "5", "Inf"))
})

test_that("roc_convex_hull of a list names the curves as ggroc does", {
  skip_on_cran()
  curves <- list(r.s100b, r.ndka, r.wfns)
  names(curves)[2] <- "ndka"
  expect_identical(unique(roc_convex_hull(curves)$curve), c("ndka", "3", "1"))
  expect_error(roc_convex_hull(list(a = r.s100b, a = r.ndka)), "Names of 'x' must be unique")
})

test_that("roc_convex_hull of a list of one curve adds its name", {
  expect_identical(roc_convex_hull(list(a = r.s100b)), cbind(curve = "a", coords(r.s100b, "convex hull"), stringsAsFactors = FALSE))
})

test_that("roc_convex_hull reports a point of several curves for each of them", {
  hull <- roc_convex_hull(list(a = r.s100b, b = r.s100b))
  expect_identical(hull$curve, rep(c("a", "b"), 4))
  expect_equal(hull$threshold, rep(c(-Inf, 0.065, 0.205, 0.51), each = 2))
})

test_that("roc_convex_hull keeps the type of the thresholds when the curves share it", {
  expect_true(is.numeric(roc_convex_hull(list(r.s100b, r.ndka))$threshold))
  ordered.hull <- roc_convex_hull(list(r.wfns, r.wfns))$threshold
  expect_true(is.ordered(ordered.hull))
  expect_identical(levels(ordered.hull), levels(r.wfns$thresholds))
  expect_true(is.list(roc_convex_hull(list(r.s100b, r.wfns))$threshold))
  doubled <- roc(aSAH$outcome, ordered(as.integer(aSAH$wfns) * 2), quiet = TRUE)
  expect_true(is.list(roc_convex_hull(list(r.wfns, doubled))$threshold))
})

test_that("roc_convex_hull of a list takes partial AUCs and curves of different sizes", {
  hull <- roc_convex_hull(list(auc(r.s100b, partial.auc = c(1, 0.8)), r.ndka))
  expect_identical(hull$curve, c("2", "1", "1"))
  expect_equal(hull$threshold, c(3.44, 0.205, 0.51))
  # A curve with no threshold in its partial AUC contributes nothing
  expect_warning(none <- roc_convex_hull(list(r.s100b, auc(r.ndka, partial.auc = c(0.51, 0.505)))), "No coordinates found")
  expect_identical(none$curve, rep("1", 4))
  expect_warning(expect_null(roc_convex_hull(list(auc(r.ndka, partial.auc = c(0.51, 0.505))))), "No coordinates found")
  first60 <- roc(aSAH$outcome[1:60], aSAH$s100b[1:60], quiet = TRUE)
  expect_equal(roc_convex_hull(list(r.s100b, first60))$threshold, c(0.065, 0.205, 0.22, 0.475, 0.51))
})

test_that("roc_convex_hull refuses what has no thresholds or mixes scales", {
  skip_on_cran()
  expect_error(roc_convex_hull(smooth(r.s100b)), "applicable method")
  expect_error(roc_convex_hull(auc(smooth(r.s100b))), "applicable method")
  expect_error(roc_convex_hull(list(r.s100b, smooth(r.s100b))), "must be 'roc' curves or their 'auc'")
  # before any computation
  expect_no_warning(expect_error(roc_convex_hull(list(auc(r.ndka, partial.auc = c(0.51, 0.505)), auc(smooth(r.s100b)))), "must be 'roc' curves or their 'auc'"))
  expect_error(roc_convex_hull(list(r.s100b, r.s100b.percent)), "percent")
  # before any computation
  expect_no_warning(expect_error(roc_convex_hull(list(auc(r.ndka, partial.auc = c(0.51, 0.505)), r.s100b.percent)), "percent"))
  expect_error(roc_convex_hull(list()), "at least one")
  expect_error(roc_convex_hull(list(r.s100b, 1)), "must be 'roc' curves or their 'auc'")
  expect_error(roc_convex_hull(aupr(r.s100b)), "applicable method")
  averaged <- average_roc(list(r.s100b, r.ndka))
  expect_error(roc_convex_hull(averaged), "applicable method")
  expect_error(roc_convex_hull(auc(averaged)), "applicable method")
  expect_error(roc_convex_hull(list(r.s100b, averaged)), "must be 'roc' curves or their 'auc'")
  expect_warning(roc_convex_hull(r.s100b, foo = 1), "foo")
  expect_warning(roc_convex_hull(auc(r.s100b), foo = 1), "foo")
  expect_warning(roc_convex_hull(list(r.s100b), foo = 1), "foo")
})
