test_that("hum is the proportion of the tuples that are correctly assigned", {
  expect_equal(as.numeric(hum(mc.ties)), hum_brute_force(mc.scores.ties, mc.response))
  # without ties
  expect_equal(as.numeric(hum(mc.ovo)), hum_brute_force(mc.scores, mc.response))
  # four classes, in another order than the columns
  response <- factor(rep(c("a", "b", "c", "d"), c(5, 4, 6, 3)))
  scores <- sapply(c(a = 1, b = 2, c = 3, d = 4), function(k) {
    round(4 * (1 + sin(seq_len(18) * (k + 0.5))) + 6 * (as.integer(response) == k)) / 16
  })
  four <- multiclass.roc(response, scores, levels = c("d", "b", "a", "c"))
  expect_equal(as.numeric(hum(four)), hum_brute_force(scores, response, c("d", "b", "a", "c")))
  # a subset of the classes uses their columns only
  three <- multiclass.roc(response, scores, levels = c("a", "b", "d"))
  expect_equal(as.numeric(hum(three)), hum_brute_force(scores, response, c("a", "b", "d")))
})

test_that("hum counts ties as the share of the correct assignment", {
  response <- factor(c("a", "b", "c"))
  scores <- function(...) matrix(c(...), 3, byrow = TRUE, dimnames = list(NULL, c("a", "b", "c")))
  expect_equal(as.numeric(hum(multiclass.roc(response, scores(1, 0, 0, 0, 1, 0, 0, 0, 1)))), 1)
  expect_equal(as.numeric(hum(multiclass.roc(response, scores(0, 1, 0, 1, 0, 0, 0, 0, 1)))), 0)
  # all the assignments at the same distance
  expect_equal(as.numeric(hum(multiclass.roc(response, scores(1, 1, 1, 1, 1, 1, 1, 1, 1)))), 1 / 6)
  # the first two observations can be swapped
  expect_equal(as.numeric(hum(multiclass.roc(response, scores(1, 1, 0, 1, 1, 0, 0, 0, 1)))), 1 / 2)
})

test_that("hum of two classes is the AUC of the difference of the scores", {
  two <- multiclass.roc(mc.response, mc.scores.ties, levels = c("a", "b"), score = "difference")
  expect_equal(as.numeric(hum(two)), as.numeric(two$auc))
  # whatever the curves of the multiclass curve
  expect_equal(as.numeric(hum(multiclass.roc(mc.response, mc.scores.ties, levels = c("a", "b")))), as.numeric(two$auc))
})

test_that("hum only depends on the scores, the levels and the direction", {
  h <- as.numeric(hum(mc.ties))
  expect_equal(as.numeric(hum(multiclass.roc(mc.response, mc.scores.ties, versus = "rest"))), h)
  expect_equal(as.numeric(hum(multiclass.roc(mc.response, mc.scores.ties, score = "difference"))), h)
  expect_equal(as.numeric(hum(multiclass.roc(mc.response, -mc.scores.ties, direction = "<"))), h)
  expect_equal(as.numeric(hum(multiclass.roc(mc.response, -mc.scores.ties, direction = "<", versus = "rest"))), h)
  expect_equal(as.numeric(hum(multiclass.roc(mc.response, as.data.frame(mc.scores.ties)))), h)
  expect_equal(as.numeric(hum(multiclass.roc(mc.response, mc.scores.ties, percent = TRUE))), 100 * h)
  # an observation with a missing score is in no tuple
  scores <- mc.scores.ties
  scores[c(1, 30), "b"] <- NA
  expect_equal(
    as.numeric(hum(multiclass.roc(mc.response, scores))),
    as.numeric(hum(multiclass.roc(mc.response[-c(1, 30)], mc.scores.ties[-c(1, 30), ])))
  )
})

test_that("hum refuses the curves it is not defined for", {
  expect_error(hum(mc.uv.ovo), "one column of predictions per class")
  expect_error(hum(multiclass.roc(mc.response, mc.scores, weights = mc.weights)), "weights")
  expect_error(var(hum(mc.ovo), method = "delong"), "bootstrap")
  expect_error(confint(hum(mc.ovo), method = "delong"), "bootstrap")
  expect_error(cov(hum(mc.ovo), mc.ovo$auc), "another 'hum' object")
  expect_error(roc.test(hum(mc.ovo), vus(mc.ordered)), "another 'hum' object")
  expect_error(roc.test(mc.ovo, hum(mc.ovo)), "'hum' object")
})

test_that("print.hum shows the number of classes and the chance level", {
  expect_output(print(hum(mc.ties)), "Hypervolume under the manifold: 0.8351 (3 classes, chance level 0.1667)", fixed = TRUE)
  percent <- hum(multiclass.roc(mc.response, mc.scores.ties, percent = TRUE))
  expect_output(print(percent), "Hypervolume under the manifold: 83.51% (3 classes, chance level 16.67%)", fixed = TRUE)
})

test_that("Ops and Math drop the attributes of a hum", {
  h <- hum(mc.ovo)
  expect_identical(h * 2, as.numeric(h) * 2)
  expect_identical(sqrt(h), sqrt(as.numeric(h)))
})

test_that("the hum of a resample counts each tuple as many times as it is drawn", {
  rows <- c(1, 1, 2, 5, 21, 22, 22, 40, 41, 41, 41, 60)
  resample <- multiclass.roc(mc.response[rows], mc.scores.ties[rows, ])
  expect_equal(hum_value(hum_data(mc.ties), rows), as.numeric(hum(resample)))
  # NA without an observation of a class
  expect_identical(hum_value(hum_data(mc.ties), 1:30), NA_real_)
})

test_that("bootstrap of the hum", {
  h1 <- hum(mc.ovo)
  h2 <- hum(mc.ovo2)
  ci <- confint(h1, boot.n = 20, progress = FALSE)
  expect_s3_class(ci, "confint.roc")
  expect_identical(ci$parm, "hum")
  expect_identical(attr(ci, "method"), "bootstrap")
  expect_true(0 <= ci$lower && ci$lower <= ci$upper && ci$upper <= 1)
  expect_identical(confint(h1, boot.n = 20, sides = "upper", progress = FALSE)$lower, 0)
  expect_gte(var(h1, boot.n = 20, progress = FALSE), 0)
  expect_true(are.paired(h1, h2))
  expect_false(are.paired(h1, mc.ovo2$auc))
  covariance <- cov(h1, h2, boot.n = 20, boot.return = TRUE, paired = TRUE, progress = FALSE)
  expect_identical(dim(attr(covariance, "resampled.values")), c(2L, 20L))
  expect_silent(expect_identical(cov(h1, h2, paired = FALSE), 0))
  expect_message(test <- roc.test(h1, h2, boot.n = 20, progress = FALSE), "Setting paired: TRUE")
  expect_identical(test$method, "Bootstrap test for two correlated ROC manifolds")
  expect_equal(unname(test$estimate), c(as.numeric(h1), as.numeric(h2)))
  expect_named(test$estimate, c("HUM of roc1", "HUM of roc2"))
  unpaired <- roc.test(h1, h2, boot.n = 20, paired = FALSE, boot.stratified = FALSE, progress = FALSE)
  expect_identical(unpaired$method, "Bootstrap test for two ROC manifolds")
  one <- roc.test(h1, boot.n = 20, progress = FALSE)
  expect_identical(one$method, "Bootstrap test for one ROC manifold")
  expect_equal(one$null.value, c(HUM = 1 / 6))
  # the stratified resamples of perfectly separated classes stay perfect
  perfect <- hum(multiclass.roc(mc.response, 1 * outer(as.integer(mc.response), 1:3, "==") + 0 * mc.scores))
  expect_equal(as.numeric(perfect), 1)
  expect_warning(ci <- confint(perfect, boot.n = 20, progress = FALSE), "HUM == 1")
  expect_identical(c(ci$lower, ci$upper), c(1, 1))
})

test_that("paired hum are compared on the observations they share", {
  scores <- mc.scores
  scores[c(1, 30), "b"] <- NA
  set.seed(42)
  shared <- cov(hum(multiclass.roc(mc.response, scores)), hum(mc.ovo2), boot.n = 20, boot.return = TRUE, paired = TRUE, progress = FALSE)
  set.seed(42)
  complete <- cov(
    hum(multiclass.roc(mc.response[-c(1, 30)], mc.scores[-c(1, 30), ])),
    hum(multiclass.roc(mc.response[-c(1, 30)], mc.scores2[-c(1, 30), ])),
    boot.n = 20, boot.return = TRUE, paired = TRUE, progress = FALSE
  )
  expect_equal(shared, complete)
})

test_that("hum is NA when a class has no observation with all its scores", {
  scores <- cbind(a = c(4, 3, 1, 1, NA, 1), b = c(1, 1, 4, 3, 1, NA), c = c(1, 2, 1, 2, 4, 3)) / 8
  incomplete <- multiclass.roc(c("a", "a", "b", "b", "c", "c"), scores)
  expect_identical(as.numeric(hum(incomplete)), NA_real_)
})

test_that("an invalid boot.n is refused before the tuples are counted", {
  expect_error(confint(hum(mc.ovo), boot.n = -1), "boot.n")
  expect_error(var(hum(mc.ovo), boot.n = -1), "boot.n")
  expect_error(cov(hum(mc.ovo), hum(mc.ovo2), boot.n = -1), "boot.n")
})

test_that("the assignments of a tuple are compared exactly", {
  # the six assignments of three identical observations tie
  for (p in list(c(0.1, 0.2, 0.7), c(0.6, 0.3, 0.1), c(1 / 3, 1 / 3, 1 / 3))) {
    scores <- rbind(p, p, p)
    colnames(scores) <- c("a", "b", "c")
    expect_equal(as.numeric(hum(multiclass.roc(c("a", "b", "c"), scores))), 1 / 6)
    expect_equal(as.numeric(hum(multiclass.roc(c("a", "b", "c"), scores, direction = "<"))), 1 / 6)
  }
  # the sign of sums that floating point gets wrong
  terms <- rbind(
    c(0.2, -0.1, 0.7, -0.2, 0.1, -0.7),
    c(1e17, 1, -1e17, 0, 0, 0),
    c(1e17, -1, -1e17, 2^-60, 0, 0),
    c(0.1, 0.2, -0.3, 0, 0, 0)
  )
  expect_identical(hum_sum_sign(terms), c(0, 1, -1, 1))
})

test_that("hum takes integer scores and counts each distinct vector of scores once", {
  p <- c(0L, 1000000000L, 2000000000L)
  scores <- rbind(p, p, p)
  colnames(scores) <- c("a", "b", "c")
  expect_equal(as.numeric(hum(multiclass.roc(c("a", "b", "c"), scores))), 1 / 6)
  # repeated observations: the kernel is over the distinct vectors
  repeated <- multiclass.roc(rep(mc.response, 2), rbind(mc.scores.ties, mc.scores.ties))
  data <- hum_data(repeated)
  expect_identical(dim(data$kernel), dim(hum_data(mc.ties)$kernel))
  expect_equal(as.numeric(hum(repeated)), as.numeric(hum(mc.ties)))
  rows <- c(1, 1, 2, 61, 25, 85, 30, 40, 41, 41, 119)
  resample <- multiclass.roc(rep(mc.response, 2)[rows], rbind(mc.scores.ties, mc.scores.ties)[rows, ])
  expect_equal(hum_value(data, rows), as.numeric(hum(resample)))
})
