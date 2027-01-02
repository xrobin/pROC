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
  for (x in list(c.reader1, auc(c.reader1))) {
    expect_error(power.roc.test(x), refused, fixed = TRUE)
    expect_error(power.roc.test(o.reader1, x, paired = FALSE), refused, fixed = TRUE)
    # as an expected AUC
    area <- if (inherits(x, "clustered.auc")) x else auc(x)
    expect_error(power.roc.test(ncases = 41, ncontrols = 72, auc = area), refused, fixed = TRUE)
    expect_error(power.roc.test(0.6, area, ncases = 41, ncontrols = 72), refused, fixed = TRUE)
    expect_error(power.roc.test(power = 0.9, auc1 = area, auc2 = 0.6), refused, fixed = TRUE)
    for (method in c("unbiased", "obuchowski")) {
      expect_error(var(x, method = method), refused, fixed = TRUE)
      expect_error(cov(x, c.reader2, paired = TRUE, method = method), refused, fixed = TRUE)
    }
    expect_error(var(x, method = "hanley.mcneil"), refused, fixed = TRUE)
    for (method in c("unbiased", "hanley.mcneil")) {
      expect_error(confint(x, method = method), refused, fixed = TRUE)
      expect_error(roc.test(x, method = method), refused, fixed = TRUE)
      expect_error(roc.test(x, o.reader1, method = method, paired = FALSE), refused, fixed = TRUE)
      expect_error(roc.test(o.reader1, x, method = method, paired = FALSE), refused, fixed = TRUE)
    }
    for (parm in c("auc", "se")) {
      expect_error(
        confint(x, parm, method = "asymptotic"),
        "only available for the confidence intervals of \"thresholds\" and \"coords\" of clustered curves that are not smoothed.",
        fixed = TRUE
      )
    }
    expect_error(
      confint(x, "thresholds", method = "delong"), "Only method = \"bootstrap\" and \"asymptotic\" are available",
      fixed = TRUE
    )
    for (method in c("clopper.pearson", "wilson")) {
      expect_error(confint(x, "thresholds", method = method), refused, fixed = TRUE)
    }
    expect_error(roc.test(x, c.reader2, paired = TRUE, method = "venkatraman", boot.n = 2), refused, fixed = TRUE)
    expect_error(roc.test(o.reader1, x, paired = FALSE, method = "venkatraman", boot.n = 2), refused, fixed = TRUE)
    expect_error(roc.test(list(x, c.reader2), paired = TRUE, method = "unbiased"), refused, fixed = TRUE)
    expect_error(delong_placements(list(x)), "must be an object of class 'roc' or 'auc'", fixed = TRUE)
  }
  # the formula methods of independent observations do not read a 'cluster'
  expect_identical(
    roc(disease ~ reader1, data = mra, quiet = TRUE, cluster = patient)$sensitivities,
    o.reader1$sensitivities
  )
})

# Obuchowski (1997), Eqs. 2-5 (pp. 569-570), as they are written
obuchowski_1997 <- function(roc1, roc2, cluster) {
  components <- function(roc) {
    psi <- outer(roc$cases, roc$controls, function(x, y) (x > y) + (x == y) / 2)
    centred <- list(cases = rowMeans(psi) - mean(psi), controls = colMeans(psi) - mean(psi))
    clusters <- split(cluster, roc$response)
    lapply(list(x = list(centred$cases, clusters[[2]]), y = list(centred$controls, clusters[[1]])), function(v) {
      vapply(unique(cluster), function(i) sum(v[[1]][v[[2]] == i]), numeric(1))
    })
  }
  v1 <- components(roc1)
  v2 <- components(roc2)
  M <- length(roc1$cases)
  N <- length(roc1$controls)
  I <- length(unique(cluster))
  I10 <- length(unique(cluster[roc1$response == roc1$levels[2]]))
  I01 <- length(unique(cluster[roc1$response == roc1$levels[1]]))
  S10 <- I10 / ((I10 - 1) * M) * sum(v1$x * v2$x)
  S01 <- I01 / ((I01 - 1) * N) * sum(v1$y * v2$y)
  S11 <- I / (I - 1) * sum(v1$x * v2$y)
  S11.21 <- I / (I - 1) * sum(v2$x * v1$y)
  S10 / M + S01 / N + S11 / (M * N) + S11.21 / (M * N)
}

test_that("DeLong's method for clustered data is that of Obuchowski (1997)", {
  # The example, p. 574
  expect_equal(round(sqrt(var(c.reader1)), 3), 0.011)
  expect_equal(round(sqrt(var(c.reader2)), 3), 0.010)
  expect_equal(round(cov(c.reader1, c.reader2, paired = TRUE), 5), 0.00008)
  expect_equal(round(confint(c.reader1)$lower, 2), 0.96)
  test <- roc.test(c.reader1, c.reader2, paired = TRUE)
  expect_equal(round(diff(test$estimate), 3), c("AUC of roc2" = 0.001))
  expect_equal(round(unname(diff(test$estimate) / -test$statistic), 3), 0.007)
  expect_equal(as.vector(round(test$conf.int, 3)), c(-0.014, 0.011))
  # The formulas
  expect_equal(var(c.reader1), obuchowski_1997(c.reader1, c.reader1, mra$patient), tolerance = 1e-12)
  expect_equal(cov(c.reader1, c.reader2, paired = TRUE), obuchowski_1997(c.reader1, c.reader2, mra$patient), tolerance = 1e-12)
})

test_that("DeLong's method with one observation per cluster is that of independent observations", {
  skip_on_cran()
  curves <- clustered_roc(outcome ~ s100b + ndka + wfns, data = aSAH, cluster = rownames(aSAH), quiet = TRUE)
  rocs <- roc(outcome ~ s100b + ndka + wfns, data = aSAH, quiet = TRUE)
  expect_equal(cov(curves, paired = TRUE), cov(rocs, paired = TRUE), tolerance = 1e-12)
  expect_identical(dimnames(cov(curves, paired = TRUE)), dimnames(cov(rocs, paired = TRUE)))
  expect_equal(var(curves$s100b), var(rocs$s100b), tolerance = 1e-12)
  test <- roc.test(curves, paired = TRUE)
  expect_equal(test$p.value, roc.test(rocs, paired = TRUE)$p.value, tolerance = 1e-10)
  expect_identical(test$method, "DeLong's test for 3 correlated ROC curves with clustered data")
  # the order of the observations and of the clusters does not matter
  shuffled <- mra[c(40:65, 1:39), ]
  expect_equal(var(clustered_roc(disease ~ reader1, shuffled, cluster = -patient, quiet = TRUE)), var(c.reader1), tolerance = 1e-12)
})

test_that("the variance of clustered curves reaches var, cov, confint and roc.test", {
  skip_on_cran()
  variance <- var(c.reader1)
  expect_identical(var(auc(c.reader1)), variance)
  expect_equal(var(c.reader1.percent), variance * 1e4)
  ci <- confint(c.reader1, method = "delong", sides = "lower", level = .9)
  expect_equal(ci$lower, as.numeric(c.reader1$auc) - qnorm(.9) * sqrt(variance))
  expect_equal(confint(auc(c.reader1.percent), sides = "lower", level = .9)$lower, 100 * ci$lower)
  # one curve
  one <- roc.test(c.reader1)
  expect_equal(unname(one$statistic), (as.numeric(c.reader1$auc) - .5) / sqrt(variance))
  expect_identical(one$method, "DeLong's test for one ROC curve with clustered data")
  # two curves: the same test from every entry point
  two <- roc.test(c.reader1, c.reader2, paired = TRUE)
  expect_identical(two$method, "DeLong's test for two correlated ROC curves with clustered data")
  expect_identical(two$data.names, "c.reader1 and c.reader2")
  expect_s3_class(two$roc1, "clustered.roc")
  for (test in list(
    roc.test(auc(c.reader1), auc(c.reader2), paired = TRUE),
    roc.test(list(c.reader1, c.reader2), paired = TRUE),
    roc.test(c.reader1.percent, c.reader2, paired = TRUE)
  )) {
    expect_equal(test$p.value, two$p.value, tolerance = 1e-10)
  }
  # unpaired curves, clustered or not
  unpaired <- roc.test(c.reader1, c.reader2, paired = FALSE)
  expect_equal(unname(unpaired$statistic), as.numeric(c.reader1$auc - c.reader2$auc) / sqrt(var(c.reader1) + var(c.reader2)))
  expect_identical(unpaired$method, "DeLong's test for two ROC curves with clustered data")
  mixed <- roc.test(o.reader1, c.reader2, paired = FALSE)
  expect_equal(unname(mixed$statistic), as.numeric(o.reader1$auc - c.reader2$auc) / sqrt(var(o.reader1) + var(c.reader2)))
  expect_identical(mixed$method, unpaired$method)
  expect_identical(cov(c.reader1, c.reader2, paired = FALSE), 0)
  # an ordered predictor
  rating <- cut(mra$reader1, c(-Inf, 25, 50, 75, Inf), ordered_result = TRUE)
  ordered <- clustered_roc(mra$disease, rating, mra$patient, quiet = TRUE)
  numbers <- clustered_roc(mra$disease, as.numeric(rating), mra$patient, quiet = TRUE)
  expect_equal(var(ordered), obuchowski_1997(numbers, numbers, mra$patient), tolerance = 1e-12)
})

test_that("curves with the same sums over each cluster have a difference without variance", {
  skip_on_cran()
  patient <- rep(1:4, each = 3)
  response <- rep(c(0, 1, 0, 1), each = 3)
  curve1 <- clustered_roc(response, c(5, 4, 5, 2, 2, 5, 3, 4, 2, 1, 2, 2), patient, direction = "<", quiet = TRUE)
  curve2 <- clustered_roc(response, c(5, 5, 4, 2, 5, 2, 3, 4, 2, 1, 2, 2), patient, direction = "<", quiet = TRUE)
  test <- roc.test(curve1, curve2, paired = TRUE)
  expect_identical(unname(test$statistic), 0)
  expect_identical(test$p.value, 1)
  expect_identical(as.vector(test$conf.int), c(0, 0))
})

test_that("fewer than two clusters with cases or with controls give an undefined variance", {
  skip_on_cran()
  # the cases of a single patient
  curve <- clustered_roc(rep(0:1, c(8, 3)), c(1:8, 7:9), c(1:8, 9, 9, 9), quiet = TRUE)
  other <- clustered_roc(rep(0:1, c(8, 3)), c(8:1, 7:9), c(1:8, 9, 9, 9), quiet = TRUE)
  expect_identical(var(curve), NA_real_)
  expect_identical(cov(curve, other, paired = TRUE), NA_real_)
  expect_identical(confint(curve)$lower, NA_real_)
  expect_identical(roc.test(curve)$p.value, NA_real_)
  expect_identical(roc.test(curve, other, paired = TRUE)$p.value, NA_real_)
  expect_identical(roc.test(list(curve, other), paired = TRUE)$p.value, NA_real_)
  # and the controls
  curve <- clustered_roc(rep(0:1, c(3, 8)), c(1:3, 2:9), c(9, 9, 9, 1:8), quiet = TRUE)
  expect_identical(var(curve), NA_real_)
})

test_that("clustered curves are paired on their observations and clusters", {
  expect_true(are.paired(c.reader1, c.reader2))
  skip_on_cran()
  expect_message(roc.test(c.reader1, c.reader2), "Setting paired: TRUE", fixed = TRUE)
  expect_message(roc.test(list(c.reader1, c.reader2)), "Setting paired: TRUE", fixed = TRUE)
  expect_true(are.paired(auc(c.reader1), aupr(c.reader2)))
  # the type of the clusters does not matter
  labels <- clustered_roc(mra$disease, mra$reader2, factor(mra$patient), quiet = TRUE)
  expect_true(are.paired(c.reader1, labels))
  # integer and double numbers, which have different labels
  numbers <- replace(mra$patient, mra$patient == 36, 100000L)
  expect_true(are.paired(
    clustered_roc(mra$disease, mra$reader1, as.integer(numbers), quiet = TRUE),
    clustered_roc(mra$disease, mra$reader2, as.double(numbers), quiet = TRUE)
  ))
  # or labels, of numbers or of strings
  named <- stats::setNames(as.double(numbers), numbers)
  for (labels in list(factor(as.double(numbers)), as.character(as.integer(numbers)))) {
    expect_true(are.paired(
      clustered_roc(mra$disease, mra$reader1, named, quiet = TRUE),
      clustered_roc(mra$disease, mra$reader2, labels, quiet = TRUE)
    ))
  }
  # not if distinct labels are the same number, or if some are not numbers
  labels <- as.character(mra$patient)
  labels[match(5, mra$patient)] <- "05"
  other <- replace(as.character(as.integer(numbers)), 1, "other")
  padded <- replace(sprintf("%03d", mra$patient), match(5, mra$patient), "05")
  for (clusters in list(list(mra$patient, labels), list(mra$patient, padded), list(named, other))) {
    curve1 <- clustered_roc(mra$disease, mra$reader1, clusters[[1]], quiet = TRUE)
    curve2 <- clustered_roc(mra$disease, mra$reader2, clusters[[2]], quiet = TRUE)
    expect_error(roc.test(curve1, curve2), "clusters in common, but not the same observations", fixed = TRUE)
    expect_error(roc.test(curve2, curve1), "clusters in common, but not the same observations", fixed = TRUE)
  }
  # no cluster in common: unpaired, also after the removal of missing values
  half <- mra$patient %in% c(1:3, 10:15, 20:25)
  expect_false(are.paired(
    clustered_roc(mra$disease, replace(mra$reader1, half, NA), mra$patient, quiet = TRUE),
    clustered_roc(mra$disease, replace(mra$reader2, !half, NA), mra$patient, quiet = TRUE)
  ))
  apart <- clustered_roc(mra$disease, mra$reader2, mra$patient + 100, quiet = TRUE)
  expect_false(are.paired(c.reader1, apart))
  expect_message(unpaired <- roc.test(c.reader1, apart), "Setting paired: FALSE", fixed = TRUE)
  expect_equal(unpaired$p.value, roc.test(c.reader1, c.reader2, paired = FALSE)$p.value)
  expect_message(roc.test(list(c.reader1, apart)), "Setting paired: FALSE", fixed = TRUE)
  # clusters in common, but not the same observations; or a single clustered curve
  some <- clustered_roc(disease ~ reader2, mra, cluster = patient, subset = patient > 10, quiet = TRUE)
  moved <- clustered_roc(mra$disease, mra$reader2, rev(mra$patient), quiet = TRUE)
  levels <- clustered_roc(mra$disease, -mra$reader2, mra$patient, levels = c(1, 0), quiet = TRUE)
  common <- "The ROC curves have clusters in common, but not the same observations"
  single <- "Only one of the ROC curves is clustered"
  for (case in list(list(some, common), list(moved, common), list(levels, common), list(roc(mra$disease, mra$reader2, quiet = TRUE), single))) {
    expect_identical(are.paired(c.reader1, case[[1]]), FALSE)
    for (fun in list(roc.test, cov)) {
      expect_error(fun(c.reader1, case[[1]]), case[[2]], fixed = TRUE)
      expect_error(fun(case[[1]], c.reader1), case[[2]], fixed = TRUE)
      expect_error(fun(list(c.reader1, case[[1]])), case[[2]], fixed = TRUE)
      expect_error(fun(c.reader1, case[[1]], paired = TRUE), "'paired = TRUE' cannot be applied to unpaired ROC curves.", fixed = TRUE)
      expect_error(fun(list(c.reader1, case[[1]]), paired = TRUE), "'paired = TRUE' cannot be applied to unpaired ROC curves.", fixed = TRUE)
    }
    expect_match(roc.test(c.reader1, case[[1]], paired = FALSE)$method, "two ROC curves with clustered data", fixed = TRUE)
  }
})

test_that("clustered curves with a marker missing are compared on the complete observations", {
  skip_on_cran()
  less <- mra
  less$reader1[3] <- NA
  less$reader2[c(5, 12)] <- NA
  curves <- clustered_roc(disease ~ reader1 + reader2, less, cluster = patient, quiet = TRUE)
  complete <- clustered_roc(disease ~ reader1 + reader2, less[-c(3, 5, 12), ], cluster = patient, quiet = TRUE)
  expect_true(are.paired(curves$reader1, curves$reader2))
  expected <- roc.test(complete$reader1, complete$reader2, paired = TRUE)
  expect_message(
    test <- roc.test(curves$reader1, curves$reader2, paired = TRUE),
    "Setting paired.na.action: na.omit (62 of 65 observations in every curve)",
    fixed = TRUE
  )
  expect_equal(test$statistic, expected$statistic)
  expect_s3_class(test$roc1, c("clustered.roc", "basic.roc"), exact = TRUE)
  expect_identical(test$roc1$cluster, complete$reader1$cluster)
  expect_equal(roc.test(curves, paired = TRUE, paired.na.action = stats::na.omit)$p.value, expected$p.value, tolerance = 1e-10)
  expect_equal(roc.test(auc(curves$reader1), auc(curves$reader2), paired = TRUE, paired.na.action = stats::na.omit)$p.value, expected$p.value)
  expect_equal(
    cov(curves$reader1, curves$reader2, paired = TRUE, paired.na.action = stats::na.omit),
    cov(complete$reader1, complete$reader2, paired = TRUE)
  )
  partially <- "DeLong's method is not supported for partially paired clustered ROC curves."
  for (fun in list(roc.test, cov)) {
    expect_error(fun(curves$reader1, curves$reader2, paired = TRUE, paired.na.action = stats::na.pass), partially, fixed = TRUE)
    expect_error(fun(curves, paired = TRUE, paired.na.action = stats::na.pass), partially, fixed = TRUE)
  }
  # the superseded paired curves
  paired <- are.paired(curves$reader1, curves$reader2, return.paired.rocs = TRUE)
  expect_identical(attr(paired, "roc2")$cluster, complete$reader2$cluster)
})

# Cluster bootstrap

test_that("the cluster bootstrap draws whole clusters", {
  clusters <- pROC:::roc_utils_with_resampling_clusters(c.reader1)$resampling.clusters
  with.cases <- tapply(c.reader1$response == 1, c.reader1$cluster, any)
  ids <- pROC:::roc_utils_cluster_ids(c.reader1)
  # the observations of each cluster, in the numbers of the clusters of the curve
  sizes <- cbind(tabulate(ids$controls, ids$n), tabulate(ids$cases, ids$n))
  expect_identical(sum(clusters$with.cases), sum(with.cases))
  for (stratified in c(TRUE, FALSE)) {
    for (i in 1:20) {
      idx <- pROC:::roc_utils_resample_idx(c.reader1, stratified)
      drawn <- cbind(tabulate(ids$controls[idx$controls], ids$n), tabulate(ids$cases[idx$cases], ids$n))
      # every observation of a cluster is drawn the same number of times
      times <- apply(drawn / sizes, 1, max, na.rm = TRUE)
      expect_equal(drawn, sizes * times)
      expect_equal(tabulate(idx$controls, length(ids$controls)), times[ids$controls])
      expect_equal(tabulate(idx$cases, length(ids$cases)), times[ids$cases])
      expect_equal(sum(times), ids$n)
      if (stratified) {
        expect_equal(sum(times[clusters$with.cases]), sum(with.cases))
      }
    }
  }
})

test_that("paired curves share the clusters of their resamples", {
  skip_on_cran()
  # with.missing lacks an observation of two patients
  with.missing <- clustered_roc(mra$disease, replace(mra$reader2, c(5, 12), NA), factor(mra$patient), quiet = TRUE)
  rocs <- list(c.reader1, with.missing)
  paired <- pROC:::roc_utils_paired(c.reader1, with.missing, NULL, na.action = na.pass)
  pairing <- pROC:::roc_utils_pairing_for_resampling(rocs, attr(paired, "pairing"), TRUE)
  for (stratified in c(TRUE, FALSE)) {
    idx <- pROC:::roc_utils_resample_paired_idx(pairing, stratified)
    drawn <- lapply(1:2, function(k) {
      roc <- rocs[[k]]
      cluster <- as.character(roc$cluster)
      table(factor(c(
        cluster[roc$response %in% roc$levels[1]][idx[[k]]$controls],
        cluster[roc$response %in% roc$levels[2]][idx[[k]]$cases]
      ), unique(mra$patient)))
    })
    complete <- setdiff(as.character(unique(mra$patient)), as.character(mra$patient[c(5, 12)]))
    expect_identical(drawn[[1]][complete], drawn[[2]][complete])
  }
})

test_that("the cluster bootstrap agrees with DeLong's method", {
  skip_on_cran()
  # margins at least 5 standard deviations of the ratios wide (1000 runs)
  args <- list(method = "bootstrap", boot.n = 500, progress = FALSE)
  for (stratified in c(TRUE, FALSE)) {
    ratio <- do.call(var, c(list(c.reader1, boot.stratified = stratified), args)) / var(c.reader1)
    expect_gt(ratio, 0.5)
    expect_lt(ratio, 2)
  }
  ratio <- do.call(cov, c(list(c.reader1, c.reader2, paired = TRUE), args)) / cov(c.reader1, c.reader2, paired = TRUE)
  expect_gt(ratio, 0.5)
  expect_lt(ratio, 2)
})

test_that("one observation per cluster gives the bootstrap of roc", {
  skip_on_cran()
  # Not stratified: the clusters are drawn as the observations are
  single <- clustered_roc(aSAH$outcome, aSAH$s100b, seq_len(nrow(aSAH)), quiet = TRUE)
  set.seed(42)
  clustered <- var(single, method = "bootstrap", boot.n = 20, boot.stratified = FALSE)
  set.seed(42)
  expect_equal(clustered, var(r.s100b, method = "bootstrap", boot.n = 20, boot.stratified = FALSE))
})

test_that("every bootstrap takes clustered curves", {
  skip_on_cran()
  boot.n <- 20
  for (stratified in c(TRUE, FALSE)) {
    for (curve in list(c.reader1, c.reader1.percent)) {
      limit <- if (curve$percent) 100 else 1
      for (parm in c("auc", "se", "sp", "thresholds")) {
        ci <- confint(curve, parm, method = "bootstrap", boot.n = boot.n, boot.stratified = stratified)
        expect_true(all(ci$lower >= 0 & ci$lower <= ci$upper & ci$upper <= limit))
      }
      ci <- confint(curve, "coords", x = 70, ret = c("tp", "fp"), sides = "lower", boot.n = boot.n, boot.stratified = stratified)
      # at most the largest cluster every time
      expect_true(all(ci$upper >= c(length(curve$cases), length(curve$controls))))
    }
    partial <- auc(c.reader1, partial.auc = c(1, 0.8))
    expect_gt(var(partial, boot.n = boot.n, boot.stratified = stratified), 0)
    expect_gt(var(aupr(c.reader1), boot.n = boot.n, boot.stratified = stratified), 0)
  }
  partial2 <- auc(c.reader2, partial.auc = c(1, 0.8))
  tests <- list(
    roc.test(partial, partial2, paired = TRUE, boot.n = boot.n),
    roc.test(partial, partial2, paired = FALSE, boot.n = boot.n),
    roc.test(c.reader1, c.reader2, paired = TRUE, method = "sensitivity", sensitivity = 0.9, boot.n = boot.n),
    roc.test(c.reader1, c.reader2, paired = TRUE, method = "specificity", specificity = 0.9, boot.n = boot.n),
    roc.test(list(c.reader1, c.reader2), paired = TRUE, method = "bootstrap", boot.n = boot.n),
    roc.test(aupr(c.reader1), aupr(c.reader2), paired = TRUE, boot.n = boot.n)
  )
  for (test in tests) {
    expect_true(test$p.value >= 0 && test$p.value <= 1)
    expect_match(test$method, "with clustered data", fixed = TRUE)
  }
})

test_that("the cluster bootstrap has the expected values", {
  skip_on_cran()
  set.seed(42)
  ci <- confint(c.reader1, method = "bootstrap", boot.n = 100)
  expect_equal(c(ci$lower, ci$upper), c(0.960536549599, 0.997826354680))
  set.seed(42)
  expect_equal(
    roc.test(c.reader1, c.reader2, paired = TRUE, method = "bootstrap", boot.n = 100)$p.value, 0.823043636112
  )
})

test_that("resamples of a clustered curve without cases are NA", {
  skip_on_cran()
  # A single cluster has the cases
  curve <- clustered_roc(c(1, 1, 0, 0, 0, 0), c(5, 6, 1, 2, 3, 4), c(1, 1, 2, 2, 3, 3), quiet = TRUE)
  lost <- c(FALSE, FALSE)
  while (!all(lost)) {
    idx <- pROC:::roc_utils_resample_idx(curve, FALSE)
    resampled <- pROC:::bootstrap.resampled.curve(curve, FALSE, idx = idx)
    empty <- length(idx$cases) == 0 || length(idx$controls) == 0
    expect_identical(is.null(resampled), empty)
    lost[1 + empty] <- TRUE
  }
  # never with strata
  for (i in 1:20) expect_length(pROC:::roc_utils_resample_idx(curve, TRUE)$cases, 2)
})

test_that("a list can hold clustered curves without a common cluster", {
  skip_on_cran()
  half <- mra$patient %in% c(1:3, 10:15, 20:25)
  curves <- list(
    clustered_roc(mra$disease, replace(mra$reader1, half, NA), mra$patient, quiet = TRUE),
    clustered_roc(mra$disease, replace(mra$reader2, !half, NA), mra$patient, quiet = TRUE),
    c.reader1
  )
  expect_message(v <- cov(curves, method = "bootstrap", boot.n = 20, paired.na.action = na.pass), "Setting paired: TRUE", fixed = TRUE)
  expect_false(anyNA(v))
  # no cluster in common at all: unpaired, as two curves
  expect_message(v <- cov(curves[1:2]), "Setting paired: FALSE", fixed = TRUE)
  expect_identical(v[1, 2], 0)
  expect_error(
    suppressMessages(cov(curves)), "No case left in the paired curves by 'paired.na.action'.",
    fixed = TRUE
  )
})

test_that("the test of one aupr takes the variation of the prevalence into account", {
  skip_on_cran()
  # every value is a tie: the area is the prevalence in every resample
  for (cases in c(7, 8, 18)) {
    for (percent in c(FALSE, TRUE)) {
      curve <- clustered_roc(
        rep(0:1, c(9, cases)), rep(1, 9 + cases), rep_len(1:5, 9 + cases),
        direction = "<", percent = percent, quiet = TRUE
      )
      test <- roc.test(aupr(curve), boot.n = 20, boot.stratified = FALSE)
      expect_identical(unname(test$statistic), 0)
      expect_identical(test$p.value, 1)
    }
  }
})

# Intervals at a threshold

test_that("the asymptotic CI at a threshold is that of Zhou et al. (2011), Eq. 4.22", {
  # Case study 2: the polyps found out of those of 25 patients (Table 4.2, p.
  # 112; patient 18 has two, as in its other columns), and controls
  polyps <- c(1, 2, 2, 1, 2, 2, 1, 1, 1, 1, 2, 1, 3, 2, 1, 1, 1, 2, 2, 2, 1, 2, 2, 2, 1)
  missed <- c(0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 0, 0, 0, 0, 1, 2, 0, 0, 0, 0, 1)
  found <- unlist(Map(function(n, m) rep(1:0, c(n - m, m)), polyps, missed))
  curve <- clustered_roc(
    rep(1:0, c(39, 10)), c(found, rep(0:1, c(8, 2))), c(rep(1:25, polyps), 31:40),
    direction = "<", quiet = TRUE
  )
  ci <- confint(curve, "thresholds", thresholds = 0.5, method = "asymptotic")
  # p. 111
  expect_equal(unlist(ci[2, c("lower", "upper")], use.names = FALSE), c(0.718, 0.974), tolerance = 1e-3)
  expect_equal((ci$upper[2] - 33 / 39) / qnorm(0.975), sqrt(0.00428), tolerance = 1e-3)
  # one control per cluster: the binomial variance, with n - 1
  expect_equal(ci$lower[1], 0.8 - qnorm(0.975) * sqrt(0.8 * 0.2 / 9))
  expect_identical(capture.output(print(ci))[1], "95% CI (asymptotic):")
})

test_that("the asymptotic CI at thresholds is the same from every entry point", {
  skip_on_cran()
  sd.of <- function(hits, cluster) {
    N <- table(cluster)
    Se <- tapply(hits, cluster, mean)
    sqrt(sum((N / mean(N))^2 * (Se - mean(hits))^2) / length(N) / (length(N) - 1))
  }
  cluster <- rep(1:38, 3)[1:113]
  poor <- aSAH$outcome == "Poor"
  # a numeric predictor, an ordered one, and a decreasing one in percent
  curves <- list(
    c.s100b, clustered_roc(aSAH$outcome, aSAH$wfns, cluster, quiet = TRUE),
    clustered_roc(aSAH$outcome, -aSAH$s100b, cluster, percent = TRUE, quiet = TRUE)
  )
  hits <- list(aSAH$s100b >= 0.2, aSAH$wfns >= "3", aSAH$s100b >= 0.2)
  for (i in 1:3) {
    x <- list(0.2, "3", -0.2)[[i]]
    one <- c(1, 1, 100)[i]
    se <- mean(hits[[i]][poor])
    sp <- mean(!hits[[i]][!poor])
    sd <- c(sd.of(!hits[[i]][!poor], cluster[!poor]), sd.of(hits[[i]][poor], cluster[poor]))
    ci <- confint(curves[[i]], "thresholds", thresholds = x, method = "asymptotic")
    expect_equal(ci$lower, (c(sp, se) - qnorm(0.975) * sd) * one)
    expect_equal(ci$upper, (c(sp, se) + qnorm(0.975) * sd) * one)
    logit <- confint(curves[[i]], "thresholds", thresholds = x, method = "asymptotic", scale = "logit", sides = "lower")
    expect_equal(logit$lower, plogis(qlogis(c(sp, se)) - qnorm(0.95) * sd / c(sp * (1 - sp), se * (1 - se))) * one)
    expect_equal(logit$upper, c(one, one))
    expect_identical(attr(logit, "scale"), "logit")
    coords <- confint(curves[[i]], "coords", x = x, ret = c("specificity", "sensitivity", "fpr", "fnr"), method = "asymptotic")
    expect_equal(coords$lower, c(ci$lower, one - ci$upper))
    expect_equal(confint(auc(curves[[i]]), "thresholds", thresholds = x, method = "asymptotic")$lower, ci$lower)
  }
})

test_that("the asymptotic CI at thresholds of degenerate clusters and thresholds", {
  skip_on_cran()
  ci <- confint(c.s100b, "thresholds", thresholds = c(-Inf, NA, Inf), method = "asymptotic")
  expect_identical(ci$lower, c(0, NA, 1, 1, NA, 0))
  expect_identical(ci$upper, ci$lower)
  lower <- confint(c.s100b, "thresholds", thresholds = NA_real_, method = "asymptotic", sides = "lower")
  expect_identical(lower$upper, c(NA_real_, NA_real_))
  # a perfect curve, as with the bootstrap
  perfect <- clustered_roc(rep(0:1, each = 10), 1:20, rep(1:10, 2), direction = "<", quiet = TRUE)
  for (method in c("asymptotic", "bootstrap")) {
    expect_warning(
      ci <- confint(perfect, "thresholds", thresholds = 10.5, method = method, boot.n = 10),
      "always gives null intervals", fixed = TRUE
    )
    expect_identical(ci$lower, c(1, 1))
  }
  # a single cluster with cases
  cluster <- ifelse(aSAH$outcome == "Poor", 1, seq_len(nrow(aSAH)))
  ci <- confint(clustered_roc(aSAH$outcome, aSAH$s100b, cluster, quiet = TRUE), "thresholds", thresholds = 0.2, method = "asymptotic")
  expect_identical(is.na(ci$lower), c(FALSE, TRUE))
  expect_error(
    confint(c.s100b, "coords", x = "best", method = "asymptotic"),
    "method = \"asymptotic\" needs fixed thresholds", fixed = TRUE
  )
  expect_error(
    confint(c.s100b, "coords", x = 0.2, ret = "ppv", method = "asymptotic"), "No confidence interval of 'ppv'",
    fixed = TRUE
  )
})

# Smoothed curves

# The rows of I^-1 u_i, for the cluster-robust covariance matrix of Toledano
# and Gatsonis (1996), Eq. 4, p. 1812: for all the parameters (a, b and the
# cut-points), with numerical derivatives of the probabilities of the
# categories
toledano_gatsonis_1996 <- function(curve) {
  roc <- attr(curve, "roc")
  fit <- curve$binormal
  theta <- c(fit$a, fit$b, fit$cutpoints)
  I <- nrow(fit$categories)
  probabilities <- function(theta) {
    z <- c(-Inf, theta[-(1:2)], Inf)
    c(diff(pnorm(z)), diff(pnorm(theta[2] * z - theta[1])))
  }
  p <- probabilities(theta)
  dp <- vapply(seq_along(theta), function(j) {
    h <- replace(numeric(length(theta)), j, 1e-6)
    (probabilities(theta + h) - probabilities(theta - h)) / 2e-6
  }, p)
  n <- rep(c(length(roc$controls), length(roc$cases)), each = I)
  information <- crossprod(dp, dp * n / p)
  # the category of each observation, from the sizes of the categories
  category <- integer(length(roc$predictor))
  category[order(roc$predictor)] <- rep(seq_len(I), rowSums(fit$categories))
  scores <- (dp / p)[category + I * (roc$response == roc$levels[2]), ]
  rowsum(scores, roc$cluster) %*% solve(information)
}

test_that("the ML variance of clustered binormal curves is that of Toledano and Gatsonis (1996)", {
  rows <- cbind(toledano_gatsonis_1996(c.s100b.smooth)[, 1:2], toledano_gatsonis_1996(c.ndka.smooth)[, 1:2])
  expected <- crossprod(rows)
  expect_equal(unname(vcov(c.s100b.smooth)), expected[1:2, 1:2], tolerance = 1e-5)
  a <- c(c.s100b.smooth$binormal$a, c.ndka.smooth$binormal$a)
  b <- c(c.s100b.smooth$binormal$b, c.ndka.smooth$binormal$b)
  # derivatives of pnorm(a / sqrt(1 + b^2))
  d <- dnorm(a / sqrt(1 + b^2)) * cbind(1 / sqrt(1 + b^2), -a * b / (1 + b^2)^1.5)
  gradient <- cbind(c(d[1, ], 0, 0), c(0, 0, d[2, ]))
  S <- crossprod(gradient, expected %*% gradient)
  expect_equal(var(c.s100b.smooth), S[1, 1], tolerance = 1e-5)
  expect_equal(cov(c.s100b.smooth, c.ndka.smooth, paired = TRUE), S[1, 2], tolerance = 1e-5)
  test <- roc.test(c.s100b.smooth, c.ndka.smooth, paired = TRUE)
  expect_equal(unname(test$statistic), -diff(pnorm(a / sqrt(1 + b^2))) / sqrt(S[1, 1] + S[2, 2] - 2 * S[1, 2]), tolerance = 1e-5)
  expect_identical(test$method, "Wald test for two correlated binormal ROC curves with clustered data")
})

test_that("smooth keeps the clusters and the curve", {
  skip_on_cran()
  for (method in c("binormal", "density")) {
    clustered <- smooth(c.s100b, method = method)
    smoothed <- smooth(r.s100b, method = method)
    expect_s3_class(clustered, c("clustered.smooth.roc", "basic.roc"), exact = TRUE)
    expect_s3_class(clustered$auc, c("clustered.auc", "basic.auc", "numeric"), exact = TRUE)
    expect_identical(clustered$sensitivities, smoothed$sensitivities)
    expect_identical(clustered$specificities, smoothed$specificities)
    expect_identical(as.numeric(clustered$auc), as.numeric(smoothed$auc))
    expect_identical(attr(clustered, "roc")$cluster, c.s100b$cluster)
  }
  expect_identical(coef(c.s100b.smooth), coef(smooth(r.s100b)))
  # a partial AUC, and smoothed again
  partial <- smooth(c.s100b, partial.auc = c(1, 0.8))
  again <- smooth(clustered)
  expect_identical(coef(again), coef(c.s100b.smooth))
  expect_s3_class(again, "clustered.smooth.roc")
  expect_output(print(again), "Clusters: 38", fixed = TRUE)
  expect_output(print(again), "Smoothing: binormal", fixed = TRUE)
  # curves without clusters are as before
  expect_s3_class(smooth(r.s100b), c("smooth.roc", "basic.roc"), exact = TRUE)
  expect_null(smooth(r.s100b)$binormal$clusters)
})

test_that("the ML variance of clustered binormal curves reaches confint, cov and roc.test", {
  skip_on_cran()
  s1 <- c.s100b.smooth
  s2 <- c.ndka.smooth
  sd <- sqrt(var(s1))
  auc1 <- as.numeric(s1$auc)
  ci <- confint(s1)
  expect_equal(ci$lower[1], auc1 - qnorm(0.975) * sd)
  expect_equal(ci$upper[2:3], unname(coef(s1) + qnorm(0.975) * sqrt(diag(vcov(s1)))))
  z <- -qnorm(0.8)
  se <- confint(s1, "se", specificities = 0.8)
  expect_equal(se$lower, pnorm(sum(coef(s1) * c(1, z)) - qnorm(0.975) * sqrt(sum(c(1, z) * vcov(s1) %*% c(1, z)))))
  percent <- smooth(clustered_roc(aSAH$outcome, aSAH$s100b, rep(1:38, 3)[1:113], percent = TRUE, quiet = TRUE))
  expect_equal(var(percent), var(s1) * 1e4)
  expect_equal(unname(roc.test(s1)$statistic), (auc1 - 0.5) / sd)
  # two curves: the same from every entry point
  test <- roc.test(s1, s2, paired = TRUE)
  expect_equal(test$p.value, roc.test(list(s1, s2), paired = TRUE)$p.value)
  expect_equal(test$p.value, roc.test(s1$auc, s2$auc, paired = TRUE)$p.value)
  expect_equal(test$p.value, roc.test(percent, s2, paired = TRUE)$p.value)
  expect_equal(cov(list(s1, s2), paired = TRUE), matrix(c(var(s1), rep(cov(s1, s2, paired = TRUE), 2), var(s2)), 2), ignore_attr = TRUE)
  expect_equal(cov(s1, s1, paired = TRUE), var(s1))
  unpaired <- roc.test(s1, s2, paired = FALSE)
  expect_equal(unname(unpaired$statistic), (auc1 - as.numeric(s2$auc)) / sqrt(var(s1) + var(s2)))
  # at a specificity
  at <- roc.test(s1, s2, specificity = 0.8, paired = TRUE)
  expect_equal(at$p.value, 2 * pnorm(-abs(unname(at$statistic))))
  expect_identical(at$method, "Wald specificity test for two correlated binormal ROC curves with clustered data")
})

test_that("paired binormal curves can lack observations", {
  skip_on_cran()
  cluster <- rep(1:38, 3)[1:113]
  lacking <- smooth(clustered_roc(aSAH$outcome, replace(aSAH$ndka, c(1, 2, 50), NA), cluster, quiet = TRUE))
  # every observation: the variances are those of each curve
  test <- roc.test(c.s100b.smooth, lacking, paired = TRUE, paired.na.action = na.pass)
  covariance <- cov(c.s100b.smooth, lacking, paired = TRUE, paired.na.action = na.pass)
  expect_equal(
    unname(test$statistic),
    -diff(unname(test$estimate)) / sqrt(var(c.s100b.smooth) + var(lacking) - 2 * covariance)
  )
  # complete observations by default
  expect_message(default <- roc.test(c.s100b.smooth, lacking, paired = TRUE), "na.omit (110 of 113", fixed = TRUE)
  kept <- -c(1, 2, 50)
  complete <- lapply(aSAH[kept, c("s100b", "ndka")], function(x) smooth(clustered_roc(aSAH$outcome[kept], x, cluster[kept], quiet = TRUE)))
  expect_equal(default$p.value, roc.test(complete$s100b, complete$ndka, paired = TRUE)$p.value)
})

test_that("the ML variance needs two clusters with cases and with controls", {
  skip_on_cran()
  # every case in the first cluster
  cluster <- ifelse(aSAH$outcome == "Poor", 1, seq_len(nrow(aSAH)))
  curve <- smooth(clustered_roc(aSAH$outcome, aSAH$s100b, cluster, quiet = TRUE))
  expect_identical(var(curve), NA_real_)
  expect_true(all(is.na(vcov(curve))))
  expect_identical(cov(curve, curve, paired = TRUE), NA_real_)
  # a single cluster
  single <- lapply(aSAH[c("s100b", "ndka")], function(x) smooth(clustered_roc(aSAH$outcome, x, rep(1, 113), quiet = TRUE)))
  expect_identical(cov(single$s100b, single$ndka, paired = TRUE), NA_real_)
  expect_identical(roc.test(single$s100b, single$ndka, paired = TRUE)$p.value, NA_real_)
  expect_identical(roc.test(single, paired = TRUE)$p.value, NA_real_)
})

test_that("identical clustered binormal curves have no difference", {
  skip_on_cran()
  cluster <- rep(1:38, 3)[1:113]
  # the same ranks, and the scale
  for (curve in list(
    smooth(clustered_roc(aSAH$outcome, log(aSAH$s100b), cluster, quiet = TRUE)),
    smooth(clustered_roc(aSAH$outcome, aSAH$s100b, cluster, percent = TRUE, quiet = TRUE))
  )) {
    expect_identical(roc.test(c.s100b.smooth, curve, paired = TRUE)$p.value, 1)
    expect_identical(roc.test(list(c.s100b.smooth, curve), paired = TRUE)$p.value, 1)
  }
  # the same categories, and about the same curve
  set.seed(5)
  y <- rep(0:1, 20)
  for (i in 1:20) {
    x <- rnorm(40) + 1.5 * y
    curves <- lapply(list(x, round(x, 2)), function(x) smooth(clustered_roc(y, x, rep(1:20, each = 2), direction = "<", quiet = TRUE)))
    if (identical(curves[[1]]$binormal$categories, curves[[2]]$binormal$categories)) {
      expect_identical(coef(curves[[1]]), coef(curves[[2]]))
    }
    two.curves <- roc.test(curves[[1]], curves[[2]], paired = TRUE)
    expect_equal(roc.test(curves, paired = TRUE)$p.value, two.curves$p.value)
  }
  # a singular covariance matrix: two clusters
  two <- lapply(aSAH[c("s100b", "ndka")], function(x) smooth(clustered_roc(aSAH$outcome, x, rep(1:2, 57)[1:113], quiet = TRUE)))
  expect_equal(roc.test(two, paired = TRUE)$p.value, roc.test(two$s100b, two$ndka, paired = TRUE)$p.value)
})

test_that("the clusters of smoothed curves are resampled", {
  skip_on_cran()
  boot.n <- 10
  for (method in c("binormal", "density")) {
    s1 <- smooth(c.s100b, method = method)
    s2 <- smooth(c.ndka, method = method)
    expect_gt(var(s1, method = "bootstrap", boot.n = boot.n), 0)
    ci <- confint(s1, "auc", method = "bootstrap", boot.n = boot.n)
    expect_lt(ci$lower, ci$upper)
    ci <- confint(s1, "se", specificities = 0.8, method = "bootstrap", boot.n = boot.n)
    expect_lt(ci$lower, ci$upper)
    test <- roc.test(s1, s2, paired = TRUE, method = "bootstrap", boot.n = boot.n)
    expect_identical(test$method, "Bootstrap test for two correlated ROC curves with clustered data")
  }
  # the same resamples as the empirical curve, smoothed
  set.seed(42)
  smoothed <- var(c.s100b.smooth, method = "bootstrap", boot.n = boot.n)
  set.seed(42)
  curve <- pROC:::roc_utils_with_resampling_clusters(c.s100b)
  aucs <- replicate(boot.n, {
    resampled <- pROC:::bootstrap.resampled.curve(curve, TRUE)
    as.numeric(auc(smooth(roc(resampled$response, resampled$predictor, levels = c.s100b$levels, direction = c.s100b$direction))))
  })
  expect_equal(smoothed, var(aucs))
})

test_that("what assumes independent observations refuses smoothed clustered curves", {
  skip_on_cran()
  refused <- "is not supported for clustered ROC curves"
  s1 <- c.s100b.smooth
  s2 <- c.ndka.smooth
  expect_error(power.roc.test(s1), refused, fixed = TRUE)
  expect_error(power.roc.test(smooth(r.s100b), s2, paired = FALSE), refused, fixed = TRUE)
  expect_error(roc.test(s1, method = "metz.kronman"), refused, fixed = TRUE)
  expect_error(roc.test(s1, s2, method = "metz.kronman", paired = TRUE), refused, fixed = TRUE)
  expect_error(roc.test(list(s1, s2), method = "metz.kronman", paired = TRUE), refused, fixed = TRUE)
  expect_error(roc.test(s1, smooth(r.ndka)), "Only one of the ROC curves is clustered", fixed = TRUE)
  skip_if_not_installed("mvtnorm")
  # few categories: a fast fit
  proper <- smooth(clustered_roc(aSAH$outcome, aSAH$wfns, rep(1:38, 3)[1:113], quiet = TRUE), method = "proper")
  refused <- "The ML method is not supported for clustered ROC curves smoothed with method=\"proper\"."
  expect_error(var(proper), refused, fixed = TRUE)
  expect_error(vcov(proper), paste(refused, "Use method=\"binormal\" smoothing instead."), fixed = TRUE)
  expect_error(confint(proper), paste(refused, "Use method=\"bootstrap\""), fixed = TRUE)
  expect_error(
    roc.test(proper, proper, specificity = 0.8, paired = FALSE), paste(refused, "Use method=\"specificity\""),
    fixed = TRUE
  )
  expect_error(confint(proper, "se", specificities = 0.8), refused, fixed = TRUE)
  expect_error(roc.test(proper, proper, paired = FALSE), refused, fixed = TRUE)
  expect_error(roc.test(proper, proper, paired = TRUE), "No method is selected automatically", fixed = TRUE)
})
