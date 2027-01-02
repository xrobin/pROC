library(pROC)
library(parallel)
data(aSAH)

# Parallel bootstrapping (issue #46). pROC never allocates a core on its own:
# the user supplies the cluster, or asks for a number of workers explicitly.
#
# CRAN allows at most two cores, so every cluster here has two workers and the
# tests are skipped when the check farm asks for a single core.

B <- 50

skip_if_no_cluster <- function() {
  skip_on_cran()
  # _R_CHECK_LIMIT_CORES_ is set on the CRAN check machines.
  if (nzchar(Sys.getenv("_R_CHECK_LIMIT_CORES_"))) {
    skip("Running under _R_CHECK_LIMIT_CORES_")
  }
}

with_cluster <- function(n, code) {
  cl <- parallel::makeCluster(n)
  on.exit(parallel::stopCluster(cl))
  code(cl)
}


test_that("a cluster gives the same answer however many workers it has", {
  skip_if_no_cluster()
  two <- with_cluster(2, function(cl) {
    set.seed(42)
    ci.auc(r.s100b, method = "bootstrap", boot.n = B, cl = cl)
  })
  # A second cluster of a different size must not change the result: each
  # replicate owns its RNG stream, so the worker that runs it is irrelevant.
  one <- with_cluster(1, function(cl) {
    set.seed(42)
    ci.auc(r.s100b, method = "bootstrap", boot.n = B, cl = cl)
  })
  expect_equal(as.numeric(two), as.numeric(one))
})


test_that("the same seed gives the same answer twice", {
  skip_if_no_cluster()
  with_cluster(2, function(cl) {
    set.seed(42)
    a <- ci.auc(r.s100b, method = "bootstrap", boot.n = B, cl = cl)
    set.seed(42)
    b <- ci.auc(r.s100b, method = "bootstrap", boot.n = B, cl = cl)
    expect_identical(a, b)
    set.seed(1)
    d <- ci.auc(r.s100b, method = "bootstrap", boot.n = B, cl = cl)
    expect_false(isTRUE(all.equal(as.numeric(a), as.numeric(d))))
  })
})


test_that("every bootstrap entry point accepts a cluster", {
  skip_if_no_cluster()
  with_cluster(2, function(cl) {
    expect_s3_class(ci.auc(r.s100b, method = "bootstrap", boot.n = B, cl = cl), "ci.auc")
    expect_s3_class(ci.se(r.s100b, specificities = c(0.1, 0.9), boot.n = B, cl = cl), "ci.se")
    expect_s3_class(ci.sp(r.s100b, sensitivities = c(0.1, 0.9), boot.n = B, cl = cl), "ci.sp")
    expect_s3_class(
      ci.thresholds(r.s100b, thresholds = c(0.1, 0.5), boot.n = B, cl = cl),
      "ci.thresholds"
    )
    expect_s3_class(ci.coords(r.s100b,
      x = c(0.1, 0.9), input = "specificity",
      ret = "sensitivity", boot.n = B, cl = cl
    ), "ci.coords")
    expect_true(is.finite(var(r.s100b, method = "bootstrap", boot.n = B, cl = cl)))
    expect_true(is.finite(cov(r.s100b, r.ndka, method = "bootstrap", boot.n = B, cl = cl)))
    expect_s3_class(
      roc.test(r.s100b, r.ndka, method = "bootstrap", boot.n = B, cl = cl),
      "htest"
    )
  })
})


test_that("smoothed bootstraps run on a cluster", {
  skip_if_no_cluster()
  s <- smooth(r.ndka)
  with_cluster(2, function(cl) {
    expect_s3_class(ci.auc(s, method = "bootstrap", boot.n = B, cl = cl), "ci.auc")
    expect_s3_class(ci.se(s, method = "bootstrap", specificities = c(0.1, 0.9), boot.n = B, cl = cl), "ci.se")
  })
})


test_that("an integer creates and stops a cluster", {
  skip_if_no_cluster()
  before <- length(getDefaultCluster())
  set.seed(42)
  by.number <- ci.auc(r.s100b, method = "bootstrap", boot.n = B, cl = 2)
  by.cluster <- with_cluster(2, function(cl) {
    set.seed(42)
    ci.auc(r.s100b, method = "bootstrap", boot.n = B, cl = cl)
  })
  expect_equal(as.numeric(by.number), as.numeric(by.cluster))
  # The cluster pROC made must not outlive the call.
  expect_identical(length(getDefaultCluster()), before)
})


test_that("cl = TRUE uses the registered default cluster", {
  skip_if_no_cluster()
  cl <- parallel::makeCluster(2)
  on.exit({
    parallel::setDefaultCluster(NULL)
    parallel::stopCluster(cl)
  })
  parallel::setDefaultCluster(cl)
  set.seed(42)
  by.default <- ci.auc(r.s100b, method = "bootstrap", boot.n = B, cl = TRUE)
  set.seed(42)
  explicit <- ci.auc(r.s100b, method = "bootstrap", boot.n = B, cl = cl)
  expect_equal(as.numeric(by.default), as.numeric(explicit))
})


test_that("cl = TRUE without a default cluster is an informative error", {
  skip_on_cran()
  parallel::setDefaultCluster(NULL)
  expect_error(
    ci.auc(r.s100b, method = "bootstrap", boot.n = 5, cl = TRUE),
    "needs a default cluster"
  )
})


test_that("sequential values of cl stay sequential", {
  set.seed(42)
  plain <- ci.auc(r.s100b, method = "bootstrap", boot.n = B)
  for (value in list(NULL, FALSE)) {
    set.seed(42)
    expect_identical(
      ci.auc(r.s100b, method = "bootstrap", boot.n = B, cl = value),
      plain
    )
  }
})


test_that("a nonsensical cl is rejected", {
  skip_on_cran()
  expect_error(ci.auc(r.s100b, method = "bootstrap", boot.n = 5, cl = "snow"), "'cl' must be")
  expect_error(ci.auc(r.s100b, method = "bootstrap", boot.n = 5, cl = list(1, 2)), "'cl' must be")
  expect_error(ci.auc(r.s100b, method = "bootstrap", boot.n = 5, cl = -1), "'cl' must be")
})


test_that("RNG streams are one per replicate, not one per worker", {
  # The distinguishing property: a replicate's stream depends only on its
  # index, so results survive a change in the number of workers. This is what
  # clusterSetRNGStream() -- one stream per worker -- cannot promise.
  set.seed(42)
  streams <- roc_utils_rng_streams(5)
  expect_length(streams, 5)
  # .Random.seed[1] is kind + 100 * normal.kind + 10000 * sample.kind. Only the
  # kind is ours to assert: the other two are whatever the session happens to
  # use, and other files in this suite change them.
  expect_true(all(vapply(streams, function(s) s[1] %% 100L == 7L, logical(1)))) # L'Ecuyer-CMRG
  # L'Ecuyer-CMRG state: the code plus six integers.
  expect_true(all(vapply(streams, length, integer(1)) == 7L))
  expect_false(identical(streams[[1]], streams[[2]]))
  # Same seed, same streams.
  set.seed(42)
  expect_identical(roc_utils_rng_streams(5), streams)
})


test_that("generating streams leaves the caller's generator as it found it", {
  skip_on_cran()
  set.seed(42, kind = "Mersenne-Twister")
  before.kind <- RNGkind()
  invisible(roc_utils_rng_streams(10))
  expect_identical(RNGkind(), before.kind)
  # The caller's stream advances by the single draw used to seed the streams,
  # and stays usable afterwards.
  expect_silent(runif(1))
})


test_that("cl = 1 gives the same answer as any other number of workers", {
  skip_if_no_cluster()
  set.seed(42)
  by.one <- ci.auc(r.s100b, method = "bootstrap", boot.n = B, cl = 1)
  set.seed(42)
  by.two <- ci.auc(r.s100b, method = "bootstrap", boot.n = B, cl = 2)
  expect_equal(as.numeric(by.one), as.numeric(by.two))
})

test_that("the cluster bootstrap does not depend on the number of workers", {
  skip_if_no_cluster()
  variance <- lapply(1:2, function(workers) {
    set.seed(42)
    var(c.reader1, method = "bootstrap", boot.n = B, cl = workers)
  })
  expect_identical(variance[[1]], variance[[2]])
})


test_that("a bootstrap leaves the generator of the user's workers as it was", {
  skip_if_no_cluster()
  with_cluster(2, function(cl) {
    # Workers without a seed stay without one, with their RNG kind
    fresh <- clusterEvalQ(cl, list(RNGkind(), exists(".Random.seed", envir = globalenv())))
    invisible(ci.auc(r.s100b, method = "bootstrap", boot.n = 10, cl = cl))
    expect_identical(clusterEvalQ(cl, list(RNGkind(), exists(".Random.seed", envir = globalenv()))), fresh)

    # Seeded workers keep their own streams
    clusterSetRNGStream(cl, 42)
    expected <- clusterEvalQ(cl, runif(3))
    clusterSetRNGStream(cl, 42)
    invisible(ci.auc(r.s100b, method = "bootstrap", boot.n = 10, cl = cl))
    expect_identical(clusterEvalQ(cl, runif(3)), expected)

    clusterEvalQ(cl, set.seed(1, kind = "Mersenne-Twister"))
    expected <- clusterEvalQ(cl, list(RNGkind(), runif(3)))
    clusterEvalQ(cl, set.seed(1, kind = "Mersenne-Twister"))
    invisible(ci.auc(r.s100b, method = "bootstrap", boot.n = 10, cl = cl))
    expect_identical(clusterEvalQ(cl, list(RNGkind(), runif(3))), expected)
  })
})

test_that("bootstrap values on a cluster are pinned", {
  # Characterisation (cluster F decision on PR #148): generated before the
  # replicate wrapper. A fork cluster (cl = 2) and a PSOCK cluster give the
  # same values, each replicate having its own RNG stream.
  skip_if_no_cluster()
  expected <- c(0.5994071816, 0.7476287263, 0.7825838415)
  set.seed(42)
  expect_equal(as.numeric(ci.auc(r.s100b, method = "bootstrap", boot.n = 10, cl = 2)), expected, tolerance = 1e-8)
  set.seed(42)
  psock <- with_cluster(2, function(cl) ci.auc(r.s100b, method = "bootstrap", boot.n = 10, cl = cl))
  expect_equal(as.numeric(psock), expected, tolerance = 1e-8)
  # Smoothed curves are smoothed again on the workers
  set.seed(42)
  t <- roc.test(smooth(r.s100b), smooth(r.ndka), method = "bootstrap", boot.n = 10, cl = 2)
  expect_equal(unname(t$statistic), 1.632028505, tolerance = 1e-8)
})

test_that("the bootstrap of aupr and auprg runs on a cluster", {
  skip_if_no_cluster()
  for (area in list(aupr(r.s100b), auprg(r.s100b))) {
    expect_false(is.unsorted(as.numeric(ci(area, boot.n = 10, cl = 2))))
    expect_true(var(area, boot.n = 10, cl = 2) >= 0)
  }
  ht <- roc.test(aupr(r.s100b), aupr(r.ndka), boot.n = 10, paired = TRUE, cl = 2)
  expect_identical(ht$method, "Bootstrap test for two correlated PR curves")
  expect_identical(dim(cov(list(auprg(r.s100b), auprg(r.ndka)), boot.n = 10, paired = TRUE, cl = 2)), c(2L, 2L))
})
