library(pROC)
data(aSAH)

context("ci.thresholds")

# Only test whether ci.thresholds runs and returns without error.
# Uses a very small number of iterations for speed
# Doesn't test whether the results are correct.

for (stratified in c(TRUE, FALSE)) {
  test_that("ci.threshold accepts thresholds=best", {
    n <- round(runif(1, 3, 9)) # keep boot.n small
    obtained <- ci.thresholds(r.wfns,
      thresholds = "best", boot.n = n,
      boot.stratified = stratified, conf.level = .91
    )
    expect_is(obtained, "ci.thresholds")
    expect_is(obtained, "ci")
    expect_equal(names(obtained), c("specificity", "sensitivity"))
    expect_equal(dim(obtained$specificity), c(1, 3))
    expect_equal(dim(obtained$sensitivity), c(1, 3))
    expect_equal(attr(obtained, "conf.level"), .91)
    expect_equal(attr(obtained, "boot.n"), n)
    expect_equal(colnames(obtained$specificity), c("4.5%", "50%", "95.5%"))
    expect_equal(colnames(obtained$sensitivity), c("4.5%", "50%", "95.5%"))
    expect_equal(attr(obtained, "boot.stratified"), stratified)
  })

  test_that("ci.threshold accepts thresholds=best", {
    n <- round(runif(1, 3, 9)) # keep boot.n small
    obtained <- ci.thresholds(r.ndka,
      thresholds = "local maximas", boot.n = n,
      boot.stratified = stratified, conf.level = .91
    )
    expected.thresholds <- coords(r.ndka, x = "l", ret = "t", transpose = FALSE)$threshold
    expect_is(obtained, "ci.thresholds")
    expect_is(obtained, "ci")
    expect_equal(names(obtained), c("specificity", "sensitivity"))
    expect_equal(dim(obtained$specificity), c(length(expected.thresholds), 3))
    expect_equal(dim(obtained$sensitivity), c(length(expected.thresholds), 3))
    expect_equal(attr(obtained, "conf.level"), .91)
    expect_equal(attr(obtained, "boot.n"), n)
    expect_equal(colnames(obtained$specificity), c("4.5%", "50%", "95.5%"))
    expect_equal(colnames(obtained$sensitivity), c("4.5%", "50%", "95.5%"))
    expect_equal(attr(obtained, "boot.stratified"), stratified)
  })

  test_that("ci.threshold accepts numeric thresholds", {
    n <- round(runif(1, 3, 9)) # keep boot.n small
    obtained <- ci.thresholds(r.ndka,
      thresholds = c(0.5, 0.2), boot.n = n,
      boot.stratified = stratified, conf.level = .91
    )
    expected.thresholds <- coords(r.ndka, x = "l", ret = "t", transpose = FALSE)$threshold
    expect_is(obtained, "ci.thresholds")
    expect_is(obtained, "ci")
    expect_equal(names(obtained), c("specificity", "sensitivity"))
    expect_equal(dim(obtained$specificity), c(2, 3))
    expect_equal(dim(obtained$sensitivity), c(2, 3))
    expect_equal(attr(obtained, "conf.level"), .91)
    expect_equal(attr(obtained, "boot.n"), n)
    expect_equal(colnames(obtained$specificity), c("4.5%", "50%", "95.5%"))
    expect_equal(colnames(obtained$sensitivity), c("4.5%", "50%", "95.5%"))
    expect_equal(attr(obtained, "boot.stratified"), stratified)
  })
}

test_that("ci.thresholds rejects character thresholds on a numeric ROC", {
  skip_on_cran()
  expect_error(
    ci.thresholds(r.ndka, thresholds = "10", boot.n = 3),
    "arg"
  )
  expect_error(
    ci.thresholds(r.ndka, thresholds = c("9", "10"), boot.n = 3),
    "'thresholds' of class character must be of length 1"
  )
})

test_that("ci.thresholds with NA thresholds gives NA rows", {
  set.seed(42)
  ci <- ci.thresholds(r.s100b, thresholds = c(0.5, NA), boot.n = 10)
  set.seed(42)
  ci1 <- ci.thresholds(r.s100b, thresholds = 0.5, boot.n = 10)
  expect_identical(ci$specificity[1, ], ci1$specificity[1, ])
  expect_identical(ci$sensitivity[1, ], ci1$sensitivity[1, ])
  expect_identical(unname(ci$specificity[2, ]), rep(NA_real_, 3))
  expect_identical(unname(ci$sensitivity[2, ]), rep(NA_real_, 3))
  expect_output(print(ci), "NA")
  # A logical NA selects a NA threshold, as in base R indexing
  ci <- ci.thresholds(r.s100b, thresholds = c(TRUE, NA, rep(FALSE, length(r.s100b$thresholds) - 2)), boot.n = 2)
  expect_identical(as.vector(attr(ci, "thresholds")), c(r.s100b$thresholds[1], NA))
  expect_identical(unname(ci$sensitivity[2, ]), rep(NA_real_, 3))
})

test_that("ci.thresholds 'all' on a partial AUC curve skips the window limits", {
  set.seed(42)
  # coords(r, "all") adds the interpolated window end with an NA threshold
  r <- roc(controls = c(1, 2, 3, 4, 5), cases = c(3, 4, 5, 6, 7), partial.auc = c(1, 0.7), quiet = TRUE)
  ci <- ci.thresholds(r, boot.n = 10, thresholds = "all")
  expect_identical(rownames(ci$sensitivity), c("4.5", "5.5", "6.5", "Inf"))
  expect_identical(rownames(ci$specificity), c("4.5", "5.5", "6.5", "Inf"))
  expect_false(anyNA(ci$sensitivity))
  expect_false(anyNA(ci$specificity))
  expect_output(print(ci), "6.5")
})

test_that("ci.thresholds gives a clear error with no threshold in the partial AUC window", {
  skip_on_cran()
  # specificities 0, 0.5, 0.5, 1, 1: none in [0.6, 0.8]
  r <- roc(controls = c(1, 3), cases = c(2, 4), partial.auc = c(0.8, 0.6), quiet = TRUE)
  msg <- "No threshold of the ROC curve in the partial AUC range. Pass the curve instead of its partial AUC to consider all thresholds."
  expect_error(ci.thresholds(r, boot.n = 2, thresholds = "all"), msg, fixed = TRUE)
  # coords() finds no point in the window either
  for (thresholds in c("local maximas", "best")) {
    expect_warning(
      expect_error(ci.thresholds(r, boot.n = 2, thresholds = thresholds), msg, fixed = TRUE),
      "No coordinates found"
    )
  }
  # the same error for a partial AUC given as an auc object
  pauc <- auc(roc(controls = c(1, 3), cases = c(2, 4), quiet = TRUE), partial.auc = c(0.8, 0.6))
  expect_error(ci.thresholds(pauc, boot.n = 2, thresholds = "all"), msg, fixed = TRUE)
})

test_that("ci.thresholds defaults to the local maximas, with unchanged CIs", {
  set.seed(42)
  ci <- ci.thresholds(r.s100b, boot.n = 100)
  thresholds <- attr(ci, "thresholds")
  expect_length(thresholds, 14)
  # The CIs of the thresholds that were local maximas before their
  # definition are the same, for the same seed
  dropped <- round(r.s100b$thresholds, 3) %in% c(0.075, 0.095, 0.105, 0.135, 0.325)
  previous <- r.s100b$thresholds[r.s100b$thresholds %in% thresholds | dropped]
  expect_length(previous, 19)
  set.seed(42)
  ci.previous <- ci.thresholds(r.s100b, thresholds = previous, boot.n = 100)
  kept <- match(thresholds, attr(ci.previous, "thresholds"))
  expect_false(anyNA(kept))
  expect_equal(ci$sensitivity, ci.previous$sensitivity[kept, ])
  expect_equal(ci$specificity, ci.previous$specificity[kept, ])
})

test_that("ci.thresholds takes the partial AUC of auc objects", {
  pauc <- auc(r.s100b, partial.auc = c(1, 0.9))
  set.seed(42)
  ci.auc.obj <- ci.thresholds(pauc, boot.n = 20)
  set.seed(42)
  ci.roc.obj <- ci.thresholds(r.s100b.partial, boot.n = 20)
  expect_equal(unclass(ci.auc.obj)[c("specificity", "sensitivity")], unclass(ci.roc.obj)[c("specificity", "sensitivity")])
  # The local maximas within the partial AUC only
  expect_equal(as.numeric(attr(ci.auc.obj, "thresholds")), c(0.435, 0.475, 0.485, 0.51))
  expect_error(ci.thresholds(auc(smooth(r.s100b))), "not available for smoothed ROC curves")
})

test_that("ci.thresholds is one-sided with sides", {
  boot.ci <- function(roc, ...) {
    set.seed(42) # the same replicates for each side
    ci.thresholds(roc, thresholds = c(0.1, 0.2), boot.n = 20, ...)
  }
  for (roc in list(r.s100b, r.s100b.percent)) {
    two.sided <- boot.ci(roc, conf.level = 0.9)
    max <- ifelse(roc$percent, 100, 1)
    lower <- boot.ci(roc, sides = "lower")
    upper <- boot.ci(roc, sides = "upper")
    for (what in c("specificity", "sensitivity")) {
      expect_equal(lower[[what]][, 1:2], two.sided[[what]][, 1:2], check.attributes = FALSE)
      expect_equal(unname(lower[[what]][, 3]), c(max, max))
      expect_equal(upper[[what]][, 2:3], two.sided[[what]][, 2:3], check.attributes = FALSE)
      expect_equal(unname(upper[[what]][, 1]), c(0, 0))
    }
    expect_identical(attr(upper, "sides"), "upper")
    expect_identical(attr(two.sided, "sides"), "two.sided")
  }
  expect_output(print(lower), "95% one-sided CI (20 stratified bootstrap replicates):", fixed = TRUE)
})
