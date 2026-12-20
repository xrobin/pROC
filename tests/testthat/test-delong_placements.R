library(pROC)
data(aSAH)

# The placements by their definition: share of the controls below a case,
# of the cases above a control, ties counting half
naive_placements <- function(roc) {
  cases <- as.numeric(roc$cases)
  controls <- as.numeric(roc$controls)
  if (roc$direction == ">") {
    cases <- -cases
    controls <- -controls
  }
  psi <- outer(cases, controls, function(x, y) (y < x) + (y == x) / 2)
  list(cases = rowMeans(psi), controls = colMeans(psi))
}

test_that("placements of one curve follow their definition", {
  for (r in list(r.s100b, r.wfns, r.ndka.percent, roc(aSAH$outcome, aSAH$ndka, direction = ">", quiet = TRUE))) {
    p <- delong_placements(r)
    expect_named(p, c("observation", "status", "predictor", "placement"))
    expect_identical(p$observation, seq_len(nrow(aSAH)))
    expect_identical(p$status, factor(ifelse(aSAH$outcome == "Poor", "case", "control"), levels = c("control", "case")))
    expect_identical(p$predictor, r$original.predictor)
    naive <- naive_placements(r)
    expect_equal(p$placement[p$status == "case"], naive$cases)
    expect_equal(p$placement[p$status == "control"], naive$controls)
    auc <- as.numeric(auc(r)) / ifelse(r$percent, 100, 1)
    expect_equal(attr(p, "auc"), auc)
    expect_equal(mean(p$placement[p$status == "case"]), auc)
    expect_equal(mean(p$placement[p$status == "control"]), auc)
  }
})

test_that("placements of paired curves give the DeLong covariance", {
  p <- delong_placements(list(s100b = r.s100b, wfns = r.wfns, ndka = auc(r.ndka.percent)))
  expect_named(p, c("observation", "status", "s100b", "wfns", "ndka"))
  expect_equal(p$s100b, delong_placements(r.s100b)$placement)
  expect_equal(unname(attr(p, "auc")), c(as.numeric(auc(r.s100b)), as.numeric(auc(r.wfns)), as.numeric(auc(r.ndka))))
  cases <- as.matrix(p[p$status == "case", 3:5])
  controls <- as.matrix(p[p$status == "control", 3:5])
  S <- cov(cases) / nrow(cases) + cov(controls) / nrow(controls)
  expect_equal(unname(S), cov(list(r.s100b, r.wfns, r.ndka), paired = TRUE))
})

test_that("placements of several curves given in '...'", {
  expect_identical(delong_placements(r.s100b, auc(r.wfns)), delong_placements(list(r.s100b, auc(r.wfns))))
  expect_named(delong_placements(r.s100b, wfns = r.wfns), c("observation", "status", "placement.1", "wfns"))
})

test_that("placements of partially paired curves keep every patient", {
  s100b <- aSAH$s100b
  s100b[1:10] <- NA
  ndka <- aSAH$ndka
  ndka[c(15, 50)] <- NA
  r1 <- roc(aSAH$outcome, s100b, quiet = TRUE)
  r2 <- roc(aSAH$outcome, ndka, quiet = TRUE)
  p <- delong_placements(list(r1, r2))
  expect_named(p, c("observation", "status", "placement.1", "placement.2"))
  expect_identical(p$observation, seq_len(nrow(aSAH)))
  expect_identical(which(is.na(p$placement.1)), 1:10)
  expect_identical(which(is.na(p$placement.2)), c(15L, 50L))
  expect_equal(p$placement.1[-(1:10)], delong_placements(r1)$placement)
  expect_equal(p$placement.2[-c(15, 50)], delong_placements(r2)$placement)
  expect_identical(delong_placements(r1)$observation, 11:113)
})

test_that("placements of curves from controls and cases", {
  r <- roc(controls = c(1, NA, 3), cases = c(2, 5, NA, 6), quiet = TRUE)
  p <- delong_placements(r)
  expect_identical(p$observation, c(1L, 3L, 4L, 5L, 7L))
  expect_identical(p$predictor, c(1, 3, 2, 5, 6))
  expect_equal(p$placement, c(1, 2 / 3, 1 / 2, 1, 1))
})

test_that("placements of curves from controls and cases are paired on their order", {
  r1 <- roc(controls = c(1, 3), cases = c(2, 5, 6), quiet = TRUE)
  r2 <- roc(controls = c(4, 1), cases = c(3, 5, 2), quiet = TRUE)
  expect_silent(p <- delong_placements(list(r1, r2)))
  expect_equal(p$placement.2, delong_placements(r2)$placement)
  expect_equal(unname(cov(as.matrix(p[p$status == "case", 3:4])) / 3 + cov(as.matrix(p[p$status == "control", 3:4])) / 2), cov(list(r1, r2), paired = TRUE))
})

test_that("placements refuse what DeLong refuses", {
  skip_on_cran()
  expect_error(delong_placements(auc(r.s100b, partial.auc = c(1, 0.9))), "partial AUCs")
  expect_error(delong_placements(list(r.s100b, auc(r.wfns, partial.auc = c(1, 0.9)))), "element 2")
  expect_error(delong_placements(list(r.s100b, smooth(r.ndka))), "smoothed")
  expect_error(delong_placements(roc(aSAH$outcome, aSAH$s100b, weights = rep(2, 113), quiet = TRUE)), "weights")
  expect_error(delong_placements(list(r.s100b, roc(controls = 1:3, cases = 4:6, quiet = TRUE))), "not paired")
  expect_error(delong_placements(list(r.s100b, 1)), "element 2 of 'x' must be")
  expect_error(delong_placements(list()), "at least one")
  expect_error(delong_placements(list(1)), "element 1 of 'x' must be")
  expect_error(delong_placements(list(smooth(r.ndka))), "element 1 of 'x'")
  expect_named(delong_placements(setNames(list(r.s100b, r.wfns), c("a", NA))), c("observation", "status", "a", "placement.2"))
  expect_named(delong_placements(list(status = r.s100b, status = r.wfns)), c("observation", "status", "status.1", "status.2"))
  expect_error(delong_placements(smooth(r.ndka)), "no applicable method")
  expect_error(delong_placements(r.s100b, foo = 1), "'..1' must be")
  expect_warning(delong_placements(list(r.s100b), foo = 1), "foo")
  expect_error(delong_placements(r.s100b, smooth(r.ndka)), "'..1'")
  # The full curve of a curve holding a partial AUC
  expect_equal(attr(delong_placements(r.s100b.partial), "auc"), as.numeric(auc(r.s100b)))
})
