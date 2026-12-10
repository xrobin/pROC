data(aSAH)

test_that("vus is the mean of the ordering kernel over all the tuples", {
  by.class <- split(mc.marker, mc.response)
  expect_equal(as.numeric(vus(mc.ordered)), vus_brute_force(by.class))
  # ties count 1/2 and 1/6
  expect_equal(as.numeric(vus(multiclass.roc(c(1, 2, 3), c(1, 1, 2), direction = "<", ordered = TRUE))), 1 / 2)
  expect_equal(as.numeric(vus(multiclass.roc(c(1, 2, 3), c(1, 2, 2), direction = "<", ordered = TRUE))), 1 / 2)
  expect_equal(as.numeric(vus(multiclass.roc(c(1, 2, 3), c(1, 1, 1), direction = "<", ordered = TRUE))), 1 / 6)
  expect_equal(as.numeric(vus(multiclass.roc(c(1, 2, 3), c(1, 2, 3), direction = "<", ordered = TRUE))), 1)
  expect_equal(as.numeric(vus(multiclass.roc(c(1, 2, 3), c(1, 3, 2), direction = "<", ordered = TRUE))), 0)
})

test_that("vus follows the levels and the direction of the curve", {
  wfns <- as.numeric(aSAH$wfns)
  by.class <- split(wfns, aSAH$gos6)[c("5", "4", "3", "1")]
  increasing <- multiclass.roc(aSAH$gos6, wfns, levels = c(5, 4, 3, 1), direction = "<", ordered = TRUE)
  expect_equal(as.numeric(vus(increasing)), vus_brute_force(by.class))
  decreasing <- multiclass.roc(aSAH$gos6, wfns, levels = c(1, 3, 4, 5), direction = ">", ordered = TRUE)
  expect_equal(as.numeric(vus(decreasing)), vus_brute_force(by.class))
  # an ordered predictor is ranked by its levels
  ordered <- multiclass.roc(aSAH$gos6, aSAH$wfns, levels = c(5, 4, 3, 1), direction = "<", ordered = TRUE)
  expect_equal(as.numeric(vus(ordered)), as.numeric(vus(increasing)))
  # missing values are not in the tuples
  marker <- replace(mc.marker, c(1, 30, 60), NA)
  expect_equal(
    as.numeric(vus(multiclass.roc(mc.response, marker, direction = "<", ordered = TRUE))),
    vus_brute_force(lapply(split(marker, mc.response), function(x) x[!is.na(x)]))
  )
})

test_that("vus of two classes is the AUC, with its DeLong variance and covariance", {
  two <- multiclass.roc(aSAH$outcome, aSAH$s100b, direction = "<", ordered = TRUE)
  two.ndka <- multiclass.roc(aSAH$outcome, aSAH$ndka, direction = "<", ordered = TRUE)
  expect_equal(as.numeric(vus(two)), as.numeric(auc(r.s100b)))
  expect_equal(var(vus(two)), var(r.s100b))
  expect_equal(cov(vus(two), vus(two.ndka), paired = TRUE), cov(r.s100b, r.ndka, paired = TRUE))
})

test_that("vus refuses the curves without an order of the classes", {
  expect_error(vus(mc.ovo), "ordered = TRUE")
  expect_error(vus(mc.uv.ovo), "ordered = TRUE")
  expect_error(vus(mc.uv.ovr), "ordered = TRUE")
  expect_error(var(vus(mc.ordered), method = "obuchowski"), "should be one of")
  expect_error(cov(vus(mc.ordered), auc(mc.ordered)), "another 'vus' object")
  expect_error(roc.test(vus(mc.ordered), r.s100b), "another 'vus' object")
  expect_error(roc.test(r.s100b, vus(mc.ordered)), "'vus' object")
})

test_that("vus in percent", {
  percent <- multiclass.roc(mc.response, mc.marker, direction = "<", ordered = TRUE, percent = TRUE)
  expect_equal(as.numeric(vus(percent)), 100 * as.numeric(vus(mc.ordered)))
  expect_equal(var(vus(percent)), 100^2 * var(vus(mc.ordered)))
  expect_equal(confint(vus(percent))$lower, 100 * confint(vus(mc.ordered))$lower)
  expect_warning(mixed <- cov(vus(percent), vus(mc.ordered2), paired = TRUE), "percent inconsistently")
  expect_equal(mixed, 100 * cov(vus(mc.ordered), vus(mc.ordered2), paired = TRUE))
})

test_that("print.vus shows the order of the classes and the chance level", {
  expect_output(print(vus(mc.ordered)), "Volume under the ROC surface: 0.5052 (a < b < c, chance level 0.1667)", fixed = TRUE)
  decreasing <- multiclass.roc(mc.response, -mc.marker, direction = ">", ordered = TRUE, percent = TRUE)
  expect_output(print(vus(decreasing)), "Volume under the ROC surface: 50.52% (a > b > c, chance level 16.67%)", fixed = TRUE)
})

test_that("Ops and Math drop the attributes of a vus", {
  v <- vus(mc.ordered)
  expect_identical(v * 2, as.numeric(v) * 2)
  expect_identical(sqrt(v), sqrt(as.numeric(v)))
})

test_that("the placements of a vus average to it", {
  placements <- vus_placements(mc.ordered)
  expect_named(placements, c("a", "b", "c"))
  expect_equal(lengths(placements), c(a = 20L, b = 15L, c = 25L))
  for (placement in placements) {
    expect_equal(mean(placement), as.numeric(vus(mc.ordered)))
  }
  # the mean kernel of the tuples of the first observation of each class
  by.class <- split(mc.marker, mc.response)
  for (class in 1:3) {
    expect_equal(placements[[class]][1], vus_brute_force(replace(by.class, class, list(by.class[[class]][1]))))
  }
  expect_equal(var(vus(mc.ordered)), sum(vapply(placements, var, numeric(1)) / lengths(placements)))
})

test_that("confint.vus with the DeLong-type variance", {
  v <- vus(mc.ordered)
  ci <- confint(v)
  expect_s3_class(ci, "confint.roc")
  expect_equal(ci$parm, "vus")
  expect_equal(c(ci$lower, ci$upper), as.numeric(v) + c(-1, 1) * qnorm(0.975) * sqrt(var(v)))
  expect_identical(attr(ci, "method"), "delong")
  upper <- confint(v, sides = "upper", level = 0.9)
  expect_equal(c(upper$lower, upper$upper), c(0, as.numeric(v) + qnorm(0.9) * sqrt(var(v))))
  expect_error(confint(v, parm = "auc"), "'parm' must be")
  expect_error(confint(v, level = 2), "'level'")
  # a class with a single observation has no variance
  single <- vus(multiclass.roc(c(1, 2, 2, 3, 3), c(1, 2, 3, 3, 4), direction = "<", ordered = TRUE))
  expect_true(is.na(var(single)))
  expect_true(all(is.na(confint(single)[c("lower", "upper")])))
})

test_that("a perfect vus warns", {
  perfect <- vus(multiclass.roc(rep(1:3, each = 3), 1:9, direction = "<", ordered = TRUE))
  expect_equal(as.numeric(perfect), 1)
  expect_warning(expect_equal(var(perfect), 0), "VUS == 1")
  expect_warning(confint(perfect), "VUS == 1")
  expect_warning(roc.test(perfect, perfect, paired = TRUE), "VUS == 1")
})

test_that("roc.test of two vus", {
  v1 <- vus(mc.ordered)
  v2 <- vus(mc.ordered2)
  expect_true(are.paired(v1, v2))
  expect_false(are.paired(v1, auc(mc.ordered2)))
  expect_message(paired <- roc.test(v1, v2), "Setting paired: TRUE")
  d <- as.numeric(v1) - as.numeric(v2)
  sig <- sqrt(var(v1) + var(v2) - 2 * cov(v1, v2, paired = TRUE))
  expect_equal(unname(paired$statistic), d / sig)
  expect_equal(paired$p.value, 2 * pnorm(-abs(d / sig)))
  expect_equal(as.numeric(paired$conf.int), d + c(-1, 1) * qnorm(0.975) * sig)
  expect_equal(unname(paired$estimate), c(as.numeric(v1), as.numeric(v2)))
  expect_identical(paired$method, "DeLong's test for two correlated ROC surfaces")
  expect_silent(unpaired <- roc.test(v1, v2, paired = FALSE, alternative = "greater"))
  sig <- sqrt(var(v1) + var(v2))
  expect_equal(unname(unpaired$statistic), d / sig)
  expect_equal(unpaired$p.value, pnorm(-d / sig))
  expect_equal(unpaired$conf.int[2], Inf)
  expect_identical(unpaired$method, "DeLong's test for two ROC surfaces")
  expect_silent(expect_identical(cov(v1, v2, paired = FALSE), 0))
  # curves on different observations cannot be paired
  other <- vus(multiclass.roc(mc.response[-1], mc.marker2[-1], direction = "<", ordered = TRUE))
  expect_error(roc.test(v1, other, paired = TRUE), "unpaired")
  expect_message(expect_identical(cov(v1, other), 0), "Setting paired: FALSE")
})

test_that("roc.test of paired vus uses the observations they share", {
  marker <- replace(mc.marker, c(1, 30), NA)
  v1 <- vus(multiclass.roc(mc.response, marker, direction = "<", ordered = TRUE))
  v2 <- vus(mc.ordered2)
  shared <- roc.test(v1, v2, paired = TRUE)
  complete <- roc.test(
    vus(multiclass.roc(mc.response[-c(1, 30)], mc.marker[-c(1, 30)], direction = "<", ordered = TRUE)),
    vus(multiclass.roc(mc.response[-c(1, 30)], mc.marker2[-c(1, 30)], direction = "<", ordered = TRUE)),
    paired = TRUE
  )
  expect_equal(shared$statistic, complete$statistic)
  expect_equal(shared$estimate, complete$estimate)
})

test_that("roc.test of one vus against the chance level", {
  v <- vus(mc.ordered)
  test <- roc.test(v)
  expect_equal(test$null.value, c(VUS = 1 / 6))
  expect_equal(unname(test$statistic), (as.numeric(v) - 1 / 6) / sqrt(var(v)))
  expect_equal(as.numeric(test$conf.int), as.numeric(v) + c(-1, 1) * qnorm(0.975) * sqrt(var(v)))
  expect_identical(test$method, "DeLong's test for one ROC surface")
  expect_error(roc.test(v, paired = TRUE), "'roc2' is missing")
})

test_that("bootstrap of the vus", {
  v1 <- vus(mc.ordered)
  v2 <- vus(mc.ordered2)
  ci <- confint(v1, method = "bootstrap", boot.n = 20, progress = FALSE)
  expect_identical(attr(ci, "method"), "bootstrap")
  expect_true(0 <= ci$lower && ci$lower <= ci$upper && ci$upper <= 1)
  lower <- confint(v1, method = "bootstrap", boot.n = 20, sides = "lower", progress = FALSE)
  expect_identical(lower$upper, 1)
  expect_gte(var(v1, method = "bootstrap", boot.n = 20, progress = FALSE), 0)
  covariance <- cov(v1, v2, method = "bootstrap", boot.n = 20, boot.return = TRUE, paired = TRUE, progress = FALSE)
  expect_identical(dim(attr(covariance, "resampled.values")), c(2L, 20L))
  test <- roc.test(v1, v2, method = "bootstrap", boot.n = 20, paired = TRUE, progress = FALSE)
  expect_identical(test$method, "Bootstrap test for two correlated ROC surfaces")
  expect_equal(test$parameter, c(boot.n = 20, boot.stratified = 1))
  one <- roc.test(v1, method = "bootstrap", boot.n = 20, boot.stratified = FALSE, progress = FALSE)
  expect_identical(one$method, "Bootstrap test for one ROC surface")
  # the stratified resamples of each class: the VUS of a perfect marker stays 1
  perfect <- vus(multiclass.roc(rep(1:3, each = 3), 1:9, direction = "<", ordered = TRUE))
  expect_warning(ci <- confint(perfect, method = "bootstrap", boot.n = 20, progress = FALSE), "VUS == 1")
  expect_identical(c(ci$lower, ci$upper), c(1, 1))
})

test_that("the bootstrap of the vus matches its DeLong-type variance", {
  skip_slow()
  v <- vus(mc.ordered)
  expect_equal(var(v, method = "bootstrap", progress = FALSE) / var(v), 1, tolerance = 0.25)
})

test_that("coords of three ordered classes gives the points of the ROC surface", {
  surface <- coords(mc.ordered)
  expect_named(surface, c("threshold1", "threshold2", "tcf1", "tcf2", "tcf3"))
  thresholds <- length(unique(mc.marker)) + 1
  expect_equal(nrow(surface), thresholds * (thresholds + 1) / 2)
  expect_true(all(surface$threshold1 <= surface$threshold2))
  # the decision rule on every pair of thresholds
  by.class <- split(mc.marker, mc.response)
  expect_identical(surface$tcf1, vapply(surface$threshold1, function(c1) sum(by.class$a < c1) / length(by.class$a), numeric(1)))
  expect_identical(surface$tcf2, mapply(function(c1, c2) sum(by.class$b > c1 & by.class$b < c2) / length(by.class$b), surface$threshold1, surface$threshold2))
  expect_identical(surface$tcf3, vapply(surface$threshold2, function(c2) sum(by.class$c > c2) / length(by.class$c), numeric(1)))
  # without the second class, the ROC curve of the first and third classes
  edge <- unique(surface[surface$threshold1 == surface$threshold2, c("tcf1", "tcf3")])
  curve <- unique(coords(mc.ordered$rocs[["a/c"]], "all", ret = c("specificity", "sensitivity")))
  expect_identical(unname(as.matrix(edge)), unname(as.matrix(curve)))
})

test_that("coords of the ROC surface follows the direction, the scale and the type of the predictor", {
  surface <- coords(mc.ordered)
  decreasing <- coords(multiclass.roc(mc.response, -mc.marker, direction = ">", ordered = TRUE))
  expect_identical(decreasing[3:5], surface[3:5])
  expect_identical(decreasing$threshold1, -surface$threshold1)
  expect_true(all(decreasing$threshold1 >= decreasing$threshold2))
  percent <- multiclass.roc(mc.response, mc.marker, direction = "<", ordered = TRUE, percent = TRUE)
  edge <- subset(coords(percent), threshold1 == threshold2, c("tcf1", "tcf3"))
  curve <- coords(percent$rocs[["a/c"]], "all", ret = c("specificity", "sensitivity"))
  expect_identical(unname(as.matrix(unique(edge))), unname(as.matrix(unique(curve))))
  ordered <- multiclass.roc(aSAH$gos6, aSAH$wfns, levels = c(5, 4, 3), direction = "<", ordered = TRUE)
  numeric <- multiclass.roc(aSAH$gos6, as.numeric(aSAH$wfns), levels = c(5, 4, 3), direction = "<", ordered = TRUE)
  expect_s3_class(coords(ordered)$threshold1, "ordered")
  expect_identical(coords(ordered)[3:5], coords(numeric)[3:5])
})

test_that("the thresholds of an ordered predictor keep the levels of the curves", {
  levels <- factor(c(1, 3, 3, 5, 1, 3, 5, 5, 7, 3, 7, 7), levels = 0:8, ordered = TRUE)
  for (direction in c("<", ">")) {
    predictor <- if (direction == "<") levels else factor(8 - as.numeric(as.character(levels)), levels = 0:8, ordered = TRUE)
    mc <- multiclass.roc(rep(c("x", "y", "z"), each = 4), predictor, levels = c("x", "y", "z"), direction = direction, ordered = TRUE)
    surface <- coords(mc)
    expect_identical(nrow(surface), 15L)
    expect_identical(levels(surface$threshold1), levels(mc$rocs[["x/z"]]$thresholds))
    expect_identical(unname(as.matrix(surface[3:5])), unname(as.matrix(coords(multiclass.roc(mc$response, as.numeric(levels), direction = "<", ordered = TRUE))[3:5])))
  }
})

test_that("the ROC surface of a constant predictor has its three corners", {
  constant <- multiclass.roc(rep(c("a", "b", "c"), each = 3), rep(1, 9), direction = "<", ordered = TRUE)
  surface <- coords(constant)
  expect_identical(unname(as.matrix(surface[3:5])), rbind(c(0, 0, 1), c(0, 1, 0), c(1, 0, 0)))
  expect_identical(surface$threshold1, c(-Inf, -Inf, Inf))
  pdf(NULL)
  on.exit(dev.off())
  expect_identical(dim(plot(constant)), c(4L, 4L))
})

test_that("the ROC surface is only available for three classes, and coords takes no other argument", {
  four <- multiclass.roc(aSAH$gos6, aSAH$s100b, levels = c(5, 4, 3, 1), direction = "<", ordered = TRUE)
  expect_error(coords(four), "three classes")
  expect_error(coords(mc.ordered, "best", ret = "threshold"), "takes no other argument")
  expect_error(coords(mc.uv.ovo), "not available")
  # the pairwise curves with another number of classes
  pdf(NULL)
  on.exit(dev.off())
  expect_identical(plot(four), four)
})

test_that("plot of three ordered classes passes the highest fraction of the second class to persp", {
  pdf(NULL)
  on.exit(dev.off())
  v <- mc.ordered
  expect_identical(dim(plot(v)), c(4L, 4L))
  expect_identical(dim(plot(v, xlim = c(0, 2), zlim = c(0, 2))), c(4L, 4L))
  drawn <- vus_surface_grid(vus_surface(v))
  surface <- coords(v)
  expect_identical(drawn$x, sort(unique(surface$tcf1)))
  expect_identical(drawn$y, sort(unique(surface$tcf3)))
  highest <- tapply(surface$tcf2, list(surface$tcf1, surface$tcf3), max)
  expect_identical(unname(drawn$z), unname(replace(highest, is.na(highest), 0)))
})

test_that("plot of three ordered classes draws the ROC surface", {
  v <- mc.ordered
  expect_doppelganger("ROC surface", function() plot(v))
  expect_doppelganger("ROC surface with persp arguments", function() plot(v, theta = 40, col = "lightblue", zlab = "Middle class"))
  percent <- multiclass.roc(mc.response, mc.marker, direction = "<", ordered = TRUE, percent = TRUE)
  expect_doppelganger("ROC surface in percent", function() plot(percent))
})

test_that("the placements of four classes with ties match the brute force, in both directions", {
  response <- rep(1:4, c(4, 3, 5, 4))
  marker <- c(1, 2, 2, 3, 2, 3, 4, 2, 3, 4, 4, 5, 4, 5, 5, 6)
  x <- split(marker, response)
  mc <- multiclass.roc(response, marker, direction = "<", ordered = TRUE)
  expected <- lapply(seq_along(x), function(j) {
    vapply(x[[j]], function(value) vus_brute_force(replace(x, j, value)), numeric(1))
  })
  expect_equal(unname(vus_placements(mc)), expected)
  expect_equal(as.numeric(vus(mc)), vus_brute_force(x))
  reversed <- multiclass.roc(response, -marker, direction = ">", ordered = TRUE)
  expect_equal(vus_placements(reversed), vus_placements(mc))
  expect_identical(var(vus(reversed)), var(vus(mc)))
})

test_that("a perfect vus is exactly 1 with more tuples than whole numbers in a double", {
  sizes <- c(556, 433, 142, 187, 471, 639)
  perfect <- vus(multiclass.roc(rep(1:6, sizes), seq_len(sum(sizes)), direction = "<", ordered = TRUE))
  expect_identical(as.numeric(perfect), 1)
  expect_warning(expect_identical(var(perfect), 0), "VUS == 1")
})

test_that("the statistic of roc.test of a vus is named as in the other roc.test methods", {
  expect_named(roc.test(vus(mc.ordered))$statistic, "Z")
  expect_named(roc.test(vus(mc.ordered), vus(mc.ordered2))$statistic, "Z")
  expect_named(roc.test(vus(mc.ordered), vus(mc.ordered2), paired = FALSE)$statistic, "D")
  expect_named(roc.test(vus(mc.ordered), method = "bootstrap", boot.n = 10, progress = FALSE)$statistic, "D")
  expect_named(roc.test(vus(mc.ordered), boot.n = -5)$roc1, names(attr(vus(mc.ordered), "roc")))
  two <- roc.test(vus(mc.ordered), vus(mc.ordered2))
  expect_named(two$roc1, setdiff(names(two$roc1), "volume"))
})

test_that("ordered = TRUE builds a curve of ordered classes with one direction", {
  expect_s3_class(mc.ordered, c("ordered.multiclass.roc", "multiclass.roc"), exact = TRUE)
  expect_identical(as.numeric(mc.ordered$auc), as.numeric(multiclass.roc(mc.response, mc.marker, direction = "<")$auc))
  # direction = "auto" is that of the first and the last class, for all the pairs
  response <- c(1, 1, 2, 2, 3, 3)
  marker <- c(3, 4, 1, 2, 5, 6)
  expect_message(up <- multiclass.roc(response, marker, ordered = TRUE), "Setting direction: 1 < 3", fixed = TRUE)
  expect_identical(unname(vapply(up$rocs, `[[`, character(1), "direction")), rep("<", 3))
  expect_identical(as.numeric(auc(up$rocs[["1/2"]])), 0)
  expect_message(down <- multiclass.roc(response, -marker, ordered = TRUE), "Setting direction: 1 > 3", fixed = TRUE)
  expect_identical(as.numeric(vus(down)), as.numeric(vus(up)))
  expect_silent(multiclass.roc(response, marker, ordered = TRUE, quiet = TRUE))
  expect_output(print(up), "3 ordered levels of response: 1 < 2 < 3.", fixed = TRUE)
  formula <- multiclass.roc(response ~ marker, data.frame(response, marker), ordered = TRUE, quiet = TRUE)
  expect_identical(as.numeric(vus(formula)), as.numeric(vus(up)))
})

test_that("ordered = TRUE refuses the curves without a single unweighted predictor", {
  expect_error(multiclass.roc(mc.response, mc.scores, ordered = TRUE), "single 'predictor'")
  expect_error(multiclass.roc(mc.response, mc.marker, ordered = TRUE, versus = "rest"), "one-vs-one")
  expect_error(multiclass.roc(mc.response, mc.marker, ordered = TRUE, weights = mc.weights), "weights")
  expect_error(multiclass.roc(mc.response, mc.marker, ordered = NA), "'ordered' must be TRUE or FALSE")
})

test_that("ordered = TRUE without observations in the first level gives the error of roc", {
  expect_error(multiclass.roc(rep(1:3, each = 4), c(NA, NA, NA, NA, 5:12), ordered = TRUE), "No control observation")
})

test_that("two vus with their levels in opposite orders are paired", {
  reversed <- multiclass.roc(mc.response, mc.marker, levels = rev(levels(mc.response)), direction = ">", ordered = TRUE)
  expect_equal(as.numeric(vus(reversed)), as.numeric(vus(mc.ordered)))
  expect_equal(cov(vus(reversed), vus(mc.ordered)), var(vus(mc.ordered)))
})

test_that("plot.roc, lines and ggroc of three ordered classes draw the pairwise curves", {
  expect_doppelganger("pairwise curves of ordered classes", function() {
    plot.roc(mc.ordered)
    lines(mc.ordered)
  })
  expect_ggroc_doppelganger("ggroc of ordered classes", ggroc(mc.ordered))
})

test_that("roc.test warns about volumes of different numbers of classes", {
  two <- vus(multiclass.roc(mc.response, mc.marker, levels = c("a", "c"), direction = "<", ordered = TRUE))
  expect_warning(test <- roc.test(vus(mc.ordered), two), "different numbers of classes")
  expect_identical(test$method, "DeLong's test for two ROC surfaces")
  expect_silent(expect_identical(cov(vus(mc.ordered), two, paired = FALSE), 0))
  expect_error(expect_silent(cov(vus(mc.ordered), two, paired = "x")), "paired")
  expect_warning(
    roc.test(hum(mc.ovo), hum(multiclass.roc(mc.response, mc.scores, levels = c("a", "c"))), boot.n = 10, progress = FALSE),
    "The two HUMs have different numbers of classes"
  )
  # the same number of classes on different scales
  percent <- vus(multiclass.roc(mc.response, mc.marker, direction = "<", ordered = TRUE, percent = TRUE))
  expect_warning(roc.test(vus(mc.ordered), percent), "percent")
})
