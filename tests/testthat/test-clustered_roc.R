# The curve of independent observations with the same points
o.reader1 <- roc(mra$disease, mra$reader1, quiet = TRUE)

test_that("clustered_roc has the points and the AUC of roc, in its own class", {
  expect_s3_class(c.reader1, c("clustered.roc", "basic.roc"), exact = TRUE)
  expect_s3_class(c.reader1$auc, c("clustered.auc", "basic.auc", "numeric"), exact = TRUE)
  expect_s3_class(auc(c.reader1, partial.auc = c(1, .9)), c("clustered.auc", "basic.auc", "numeric"), exact = TRUE)
  for (field in c("sensitivities", "specificities", "thresholds", "direction", "controls", "cases", "predictor", "response", "levels", "percent")) {
    expect_identical(c.reader1[[field]], o.reader1[[field]], info = field)
  }
  expect_identical(c.reader1$cluster, mra$patient)
  expect_identical(c.reader1$original.cluster, mra$patient)
  expect_identical(as.numeric(c.reader1$auc), as.numeric(o.reader1$auc))
  # Obuchowski (1997), p. 574
  expect_equal(round(as.numeric(c.reader1$auc), 3), 0.984)
  expect_equal(round(as.numeric(c.reader2$auc), 3), 0.985)
  expect_equal(as.numeric(c.reader1.percent$auc), 100 * as.numeric(o.reader1$auc))
})

test_that("clustered_roc takes the arguments of roc", {
  skip_on_cran()
  expect_identical(
    capture_messages(clustered_roc(mra$disease, mra$reader1, mra$patient)),
    c("Setting levels: control = 0, case = 1\n", "Setting direction: controls < cases\n")
  )
  flipped <- clustered_roc(mra$disease, mra$reader1, mra$patient, levels = c(1, 0), direction = ">")
  expect_identical(flipped$sensitivities, roc(mra$disease, mra$reader1, levels = c(1, 0), direction = ">")$sensitivities)
  # factor and character clusters, and an ordered predictor
  for (cluster in list(factor(mra$patient), paste("patient", mra$patient))) {
    curve <- clustered_roc(mra$disease, mra$reader1, cluster, quiet = TRUE)
    expect_identical(curve$cluster, cluster)
  }
  rating <- cut(mra$reader1, c(-Inf, 25, 50, 75, Inf), ordered_result = TRUE)
  expect_identical(
    clustered_roc(mra$disease, rating, mra$patient, quiet = TRUE)$sensitivities,
    roc(mra$disease, rating, quiet = TRUE)$sensitivities
  )
})

test_that("the formula method of clustered_roc takes the cluster in the data", {
  curve <- clustered_roc(disease ~ reader1, data = mra, cluster = patient, quiet = TRUE)
  expect_s3_class(curve, c("clustered.roc", "basic.roc"), exact = TRUE)
  expect_identical(curve$cluster, c.reader1$cluster)
  expect_identical(curve$sensitivities, c.reader1$sensitivities)
  expect_identical(curve$predictor.name, "reader1")
  expect_identical(attr(curve$auc, "roc")$response.name, "disease")
  skip_on_cran()
  # several predictors
  curves <- clustered_roc(disease ~ reader1 + reader2, mra, cluster = patient, quiet = TRUE)
  expect_named(curves, c("reader1", "reader2"))
  expect_identical(curves$reader2$sensitivities, c.reader2$sensitivities)
  expect_identical(curves$reader2$cluster, c.reader2$cluster)
  expect_identical(deparse(curves$reader2$call$formula), "disease ~ reader2")
  # names that are not syntactic, and a transformed predictor
  spaces <- stats::setNames(mra, c("patient", "disease", "reader 1", "reader 2"))
  curves <- clustered_roc(disease ~ `reader 1` + log(`reader 2` + 200), spaces, cluster = patient, quiet = TRUE)
  expect_identical(curves[[1]]$sensitivities, c.reader1$sensitivities)
  expect_identical(curves[[2]]$sensitivities, c.reader2$sensitivities)
  expect_identical(deparse(curves[[1]]$call$formula), "disease ~ `reader 1`")
  expect_identical(deparse(curves[[2]]$call$formula), "disease ~ log(`reader 2` + 200)")
  # subset, a cluster that is an expression, and no data
  some <- clustered_roc(disease ~ reader1, data = mra, cluster = paste0("p", patient), subset = patient > 10, quiet = TRUE)
  expect_identical(some$cluster, paste0("p", mra$patient[mra$patient > 10]))
  attached <- with(mra, clustered_roc(disease ~ reader1, cluster = patient, quiet = TRUE))
  expect_identical(attached$cluster, c.reader1$cluster)
  expect_error(clustered_roc(disease ~ reader1, data = mra), "'cluster' is required.", fixed = TRUE)
  expect_error(clustered_roc(disease ~ reader1, data = mra, cluster = patient, weights = patient), "weights are not supported", fixed = TRUE)
  expect_error(clustered_roc(disease ~ 1, data = mra, cluster = patient), "at least 1 predictor is required", fixed = TRUE)
})

test_that("clustered_roc drops the observations with a missing value", {
  missing.data <- mra
  missing.data$disease[2] <- NA
  missing.data$reader1[40] <- NA
  missing.data$patient[c(5, 30)] <- NA
  kept <- -c(2, 5, 30, 40)
  curve <- clustered_roc(missing.data$disease, missing.data$reader1, missing.data$patient, quiet = TRUE)
  complete <- clustered_roc(mra$disease[kept], mra$reader1[kept], mra$patient[kept], quiet = TRUE)
  expect_identical(curve$cluster, complete$cluster)
  expect_identical(curve$sensitivities, complete$sensitivities)
  expect_identical(curve$original.cluster, missing.data$patient)
  # each alone with na.rm = FALSE
  for (column in c("disease", "reader1", "patient")) {
    one <- mra
    one[[column]][3] <- NA
    expect_identical(clustered_roc(one$disease, one$reader1, one$patient, na.rm = FALSE, quiet = TRUE), NA)
  }
  # observations of other levels are not in the curve
  other <- c("none", "disease", "unsure")[c(mra$disease[-(1:5)] + 1, rep(3, 5))]
  curve <- clustered_roc(other, mra$reader1, mra$patient, levels = c("none", "disease"), quiet = TRUE)
  expect_identical(curve$cluster, mra$patient[other != "unsure"])
})

test_that("clustered_roc refuses invalid arguments", {
  skip_on_cran()
  invalid <- "'cluster' must be a vector or factor of the same length as 'response'."
  expect_error(clustered_roc(mra$disease, mra$reader1, mra$patient[-1]), invalid, fixed = TRUE)
  expect_error(clustered_roc(mra$disease, mra$reader1, mra["patient"]), invalid, fixed = TRUE)
  expect_error(clustered_roc(mra$disease, mra$reader1, NULL), invalid, fixed = TRUE)
  expect_error(clustered_roc(mra$disease, mra$reader1))
  for (name in c("weights", "ci", "smooth", "plot", "auc", "controls", "densty")) {
    args <- c(list(mra$disease, mra$reader1, mra$patient), stats::setNames(list(TRUE), name))
    expect_error(do.call(clustered_roc, args), sprintf("Unused argument of 'clustered_roc': '%s'.", name), fixed = TRUE)
  }
  # the checks of roc()
  expect_error(clustered_roc(mra$disease, as.character(mra$reader1), mra$patient, quiet = TRUE), "Predictor must be numeric or ordered.", fixed = TRUE)
  missing.cluster <- replace(mra$patient, nrow(mra), NA)
  expect_error(clustered_roc(mra$disease, mra$reader1[-1], missing.cluster, quiet = TRUE), "Response and predictor must be vectors of the same length.", fixed = TRUE)
  expect_warning(expect_identical(clustered_roc(mra$disease, replace(mra$reader1, 1, Inf), mra$patient, quiet = TRUE), NaN), "Infinite value(s) in predictor", fixed = TRUE)
})

test_that("print shows the clusters", {
  expect_output(print(c.reader1), "in 36 controls (mra$disease 0) < 29 cases (mra$disease 1).\nClusters: 36 (27 with controls, 23 with cases).\nArea under the curve: 0.9837", fixed = TRUE)
})

test_that("the coordinates and areas of a clustered curve are those of the same curve", {
  expect_identical(coords(c.reader1, "all", ret = "all"), coords(o.reader1, "all", ret = "all"))
  skip_on_cran()
  for (x in c("best", "local maximas", "convex hull", "precision-recall")) {
    expect_identical(coords(c.reader1, x), coords(o.reader1, x), info = x)
  }
  expect_identical(coords(c.reader1, 70), coords(o.reader1, 70))
  expect_identical(coords(c.reader1, .9, input = "sensitivity", ret = "ppv"), coords(o.reader1, .9, input = "sensitivity", ret = "ppv"))
  expect_identical(coords(c.reader1, .925, input = "se", interpolate = "nearest"), coords(o.reader1, .925, input = "se", interpolate = "nearest"))
  partial <- c(1, .9)
  expect_identical(coords(auc(c.reader1, partial.auc = partial), "best"), coords(auc(o.reader1, partial.auc = partial), "best"))
  expect_identical(roc_convex_hull(c.reader1), roc_convex_hull(o.reader1))
  expect_identical(roc_convex_hull(auc(c.reader1)), roc_convex_hull(o.reader1))
  expect_identical(roc_convex_hull(list(c.reader1, auc(c.reader2))), roc_convex_hull(list(o.reader1, roc(mra$disease, mra$reader2, quiet = TRUE))))
  expect_identical(as.numeric(aupr(c.reader1)), as.numeric(aupr(o.reader1)))
  expect_identical(as.numeric(auprg(c.reader1)), as.numeric(auprg(o.reader1)))
  for (method in c("vertical", "horizontal", "threshold")) {
    averaged <- average_roc(list(c.reader1, c.reader2), method = method)
    expect_identical(averaged$sensitivities, average_roc(list(o.reader1, roc(mra$disease, mra$reader2, quiet = TRUE)), method = method)$sensitivities)
  }
  expect_identical(roc_utils_unpercent(c.reader1.percent)$sensitivities, c.reader1$sensitivities)
  expect_s3_class(roc_utils_unpercent(c.reader1.percent)$auc, "clustered.auc")
})

test_that("clustered curves are drawn as other curves", {
  skip_on_cran()
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_silent({
    plot(c.reader1)
    lines(c.reader2)
    polygon(auc(c.reader1))
    text(auc(c.reader1))
    points(c.reader1, 70)
  })
  skip_if_not_installed("ggplot2", minimum_version = "4.0.0")
  expect_s3_class(ggplot2::ggplot_build(ggroc(list(c.reader1, c.reader2)) + geom_roc_threshold(c.reader1, 70) + geom_text_auc(auc(c.reader1)) + geom_polygon_auc(auc(c.reader1))), "ggplot_built")
})

test_that("what assumes independent observations refuses clustered curves", {
  skip_on_cran()
  refused <- "is not supported for clustered ROC curves"
  a.reader1 <- auc(c.reader1)
  for (x in list(c.reader1, a.reader1)) {
    expect_error(var(x), refused, fixed = TRUE)
    expect_error(cov(x, c.reader2), refused, fixed = TRUE)
    expect_error(confint(x), refused, fixed = TRUE)
    expect_error(roc.test(x), refused, fixed = TRUE)
    expect_error(roc.test(x, c.reader2), refused, fixed = TRUE)
    expect_error(are.paired(x, c.reader2), refused, fixed = TRUE)
    expect_error(power.roc.test(x), refused, fixed = TRUE)
    # dispatched on a curve of independent observations
    for (paired in c(TRUE, FALSE)) {
      expect_error(roc.test(o.reader1, x, paired = paired), refused, fixed = TRUE)
      expect_error(roc.test(o.reader1, x, paired = paired, method = "bootstrap", boot.n = 2), refused, fixed = TRUE)
      expect_error(roc.test(o.reader1, x, paired = paired, method = "venkatraman", boot.n = 2), refused, fixed = TRUE)
      expect_error(roc.test(list(o.reader1, x), paired = paired), refused, fixed = TRUE)
      expect_error(roc.test(list(o.reader1, x), paired = paired, method = "bootstrap", boot.n = 2), refused, fixed = TRUE)
      expect_error(power.roc.test(o.reader1, x, paired = paired), refused, fixed = TRUE)
    }
    for (method in c("delong", "bootstrap", "obuchowski", "unbiased")) {
      expect_error(cov(o.reader1, x, paired = TRUE, method = method, boot.n = 2), refused, fixed = TRUE)
    }
  }
  # also when a marker is missing in one curve only
  less <- replace(mra$reader2, c(5, 12), NA)
  c.less <- clustered_roc(mra$disease, less, mra$patient, quiet = TRUE)
  for (x in list(c.less, auc(c.less), aupr(c.less))) {
    expect_error(are.paired(o.reader1, x), refused, fixed = TRUE)
    expect_error(are.paired(aupr(c.reader1), x), refused, fixed = TRUE)
  }
  expect_error(roc.test(list(o.reader1, c.less), paired.na.action = stats::na.omit), refused, fixed = TRUE)
  expect_error(roc.test(o.reader1, c.less, method = "unbiased"), refused, fixed = TRUE)
  expect_error(cov(list(o.reader1, c.less), method = "unbiased"), refused, fixed = TRUE)
  expect_error(roc.test(aupr(c.reader1), aupr(c.less), paired = TRUE, paired.na.action = stats::na.omit, boot.n = 2), refused, fixed = TRUE)
  # the formula methods of independent observations do not read a 'cluster'
  expect_identical(
    roc(disease ~ reader1, data = mra, quiet = TRUE, cluster = patient)$sensitivities,
    o.reader1$sensitivities
  )
  expect_error(smooth(c.reader1), refused, fixed = TRUE)
  expect_error(confint(aupr(c.reader1), boot.n = 2), refused, fixed = TRUE)
  expect_error(var(aupr(c.reader1), boot.n = 2), refused, fixed = TRUE)
  expect_error(roc.test(aupr(c.reader1), aupr(c.reader2), paired = TRUE, boot.n = 2), refused, fixed = TRUE)
})
