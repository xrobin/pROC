library(pROC)
data(aSAH)

context("auc")

test_that("full auc works", {
  expect_equal(as.numeric(auc(r.wfns)), 0.823678861788618)
  expect_equal(as.numeric(auc(r.wfns.percent)), 82.3678861788618)

  expect_equal(as.numeric(auc(r.ndka)), 0.611957994579946)
  expect_equal(as.numeric(auc(r.ndka.percent)), 61.1957994579946)
})


test_that("partial auc works on arbitrary intervals", {
  expect_equal(as.numeric(auc(r.wfns, partial.auc = c(1, .9))), 0.0334417344173442)
  expect_equal(as.numeric(auc(r.wfns.percent, partial.auc = c(100, 90))), 3.34417344173442)
  # direction is unspecified
  expect_equal(as.numeric(auc(r.wfns, partial.auc = c(.9, 1))), 0.0334417344173442)
  expect_equal(as.numeric(auc(r.wfns.percent, partial.auc = c(90, 100))), 3.34417344173442)

  # Arbitrary intervals
  expect_equal(as.numeric(auc(r.wfns, partial.auc = c(.9, .8))), 0.0598373983739837)
  expect_equal(as.numeric(auc(r.wfns.percent, partial.auc = c(90, 80))), 5.98373983739837)
  expect_equal(as.numeric(auc(r.wfns, partial.auc = c(.5, 0))), 0.488134475939354)
  expect_equal(as.numeric(auc(r.wfns.percent, partial.auc = c(50, 0))), 48.8134475939354)

  # NDKA
  expect_equal(as.numeric(auc(r.ndka, partial.auc = c(1, .9))), 0.0107046070460705)
  expect_equal(as.numeric(auc(r.ndka.percent, partial.auc = c(100, 90))), 1.07046070460705)
  # direction is unspecified
  expect_equal(as.numeric(auc(r.ndka, partial.auc = c(.9, 1))), 0.0107046070460705)
  expect_equal(as.numeric(auc(r.ndka.percent, partial.auc = c(90, 100))), 1.07046070460705)

  # Arbitrary intervals
  expect_equal(as.numeric(auc(r.ndka, partial.auc = c(.9, .8))), 0.0277777777777778)
  expect_equal(as.numeric(auc(r.ndka.percent, partial.auc = c(90, 80))), 2.77777777777778)
  expect_equal(as.numeric(auc(r.ndka, partial.auc = c(.5, 0))), 0.416836043360434)
  expect_equal(as.numeric(auc(r.ndka.percent, partial.auc = c(50, 0))), 41.6836043360434)

  # Full interval == full auc
  expect_equal(as.numeric(auc(r.wfns, partial.auc = c(1, 0))), 0.823678861788618)
  expect_equal(as.numeric(auc(r.wfns.percent, partial.auc = c(100, 0))), 82.3678861788618)
  # direction is unspecified
  expect_equal(as.numeric(auc(r.ndka, partial.auc = c(1, 0))), 0.611957994579946)
  expect_equal(as.numeric(auc(r.ndka.percent, partial.auc = c(100, 0))), 61.1957994579946)
})


test_that("partial auc works with focus on SE", {
  expect_equal(as.numeric(auc(r.wfns, partial.auc = c(1, .9), partial.auc.focus = "se")), 0.0400999322493225)
  expect_equal(as.numeric(auc(r.wfns.percent, partial.auc = c(100, 90), partial.auc.focus = "se")), 4.00999322493225)
  # direction is unspecified
  expect_equal(as.numeric(auc(r.wfns, partial.auc = c(.9, 1), partial.auc.focus = "se")), 0.0400999322493225)
  expect_equal(as.numeric(auc(r.wfns.percent, partial.auc = c(90, 100), partial.auc.focus = "se")), 4.00999322493225)

  # Arbitrary intervals
  expect_equal(as.numeric(auc(r.wfns, partial.auc = c(.9, .8), partial.auc.focus = "se")), 0.0609953703703703)
  expect_equal(as.numeric(auc(r.wfns.percent, partial.auc = c(90, 80), partial.auc.focus = "se")), 6.09953703703703)
  expect_equal(as.numeric(auc(r.wfns, partial.auc = c(.5, 0), partial.auc.focus = "se")), 0.483358739837398)
  expect_equal(as.numeric(auc(r.wfns.percent, partial.auc = c(50, 0), partial.auc.focus = "se")), 48.3358739837398)

  # NDKA
  expect_equal(as.numeric(auc(r.ndka, partial.auc = c(1, .9), partial.auc.focus = "se")), 0.0037940379403794)
  expect_equal(as.numeric(auc(r.ndka.percent, partial.auc = c(100, 90), partial.auc.focus = "se")), 0.37940379403794)
  # direction is unspecified
  expect_equal(as.numeric(auc(r.ndka, partial.auc = c(.9, 1), partial.auc.focus = "se")), 0.0037940379403794)
  expect_equal(as.numeric(auc(r.ndka.percent, partial.auc = c(90, 100), partial.auc.focus = "se")), 0.37940379403794)

  # Arbitrary intervals
  expect_equal(as.numeric(auc(r.ndka, partial.auc = c(.9, .8), partial.auc.focus = "se")), 0.0242547425474255)
  expect_equal(as.numeric(auc(r.ndka.percent, partial.auc = c(90, 80), partial.auc.focus = "se")), 2.42547425474255)
  expect_equal(as.numeric(auc(r.ndka, partial.auc = c(.5, 0), partial.auc.focus = "se")), 0.428523035230352)
  expect_equal(as.numeric(auc(r.ndka.percent, partial.auc = c(50, 0), partial.auc.focus = "se")), 42.8523035230352)

  # Full interval == full auc
  expect_equal(as.numeric(auc(r.wfns, partial.auc = c(1, 0), partial.auc.focus = "se")), 0.823678861788618)
  expect_equal(as.numeric(auc(r.wfns.percent, partial.auc = c(100, 0), partial.auc.focus = "se")), 82.3678861788618)
  # direction is unspecified
  expect_equal(as.numeric(auc(r.ndka, partial.auc = c(1, 0), partial.auc.focus = "se")), 0.611957994579946)
  expect_equal(as.numeric(auc(r.ndka.percent, partial.auc = c(100, 0), partial.auc.focus = "se")), 61.1957994579946)
})


test_that("partial auc works with correction enabled", {
  expect_equal(as.numeric(auc(r.wfns, partial.auc = c(1, .9), partial.auc.correct = TRUE)), 0.649693339038653)
  expect_equal(as.numeric(auc(r.wfns.percent, partial.auc = c(100, 90), partial.auc.correct = TRUE)), 64.9693339038653)
  # direction is unspecified
  expect_equal(as.numeric(auc(r.wfns, partial.auc = c(.9, 1), partial.auc.correct = TRUE)), 0.649693339038653)
  expect_equal(as.numeric(auc(r.wfns.percent, partial.auc = c(90, 100), partial.auc.correct = TRUE)), 64.9693339038653)

  # Arbitrary intervals
  expect_equal(as.numeric(auc(r.wfns, partial.auc = c(.9, .8), partial.auc.correct = TRUE)), 0.763749402199904)
  expect_equal(as.numeric(auc(r.wfns.percent, partial.auc = c(90, 80), partial.auc.correct = TRUE)), 76.3749402199904)
  expect_equal(as.numeric(auc(r.wfns, partial.auc = c(.5, 0), partial.auc.correct = TRUE)), 0.952537903757416)
  expect_equal(as.numeric(auc(r.wfns.percent, partial.auc = c(50, 0), partial.auc.correct = TRUE)), 95.2537903757416)

  # NDKA
  expect_equal(as.numeric(auc(r.ndka, partial.auc = c(1, .9), partial.auc.correct = TRUE)), 0.530024247610897)
  expect_equal(as.numeric(auc(r.ndka.percent, partial.auc = c(100, 90), partial.auc.correct = TRUE)), 53.0024247610897)
  # direction is unspecified
  expect_equal(as.numeric(auc(r.ndka, partial.auc = c(.9, 1), partial.auc.correct = TRUE)), 0.530024247610897)
  expect_equal(as.numeric(auc(r.ndka.percent, partial.auc = c(90, 100), partial.auc.correct = TRUE)), 53.0024247610897)

  # Arbitrary intervals
  expect_equal(as.numeric(auc(r.ndka, partial.auc = c(.9, .8), partial.auc.correct = TRUE)), 0.575163398692811)
  expect_equal(as.numeric(auc(r.ndka.percent, partial.auc = c(90, 80), partial.auc.correct = TRUE)), 57.5163398692811)
  expect_equal(as.numeric(auc(r.ndka, partial.auc = c(.5, 0), partial.auc.correct = TRUE)), 0.667344173441734)
  expect_equal(as.numeric(auc(r.ndka.percent, partial.auc = c(50, 0), partial.auc.correct = TRUE)), 66.7344173441734)

  # Full interval == full auc
  expect_equal(as.numeric(auc(r.wfns, partial.auc = c(1, 0), partial.auc.correct = TRUE)), 0.823678861788618)
  expect_equal(as.numeric(auc(r.wfns.percent, partial.auc = c(100, 0), partial.auc.correct = TRUE)), 82.3678861788618)
  # direction is unspecified
  expect_equal(as.numeric(auc(r.ndka, partial.auc = c(1, 0), partial.auc.correct = TRUE)), 0.611957994579946)
  expect_equal(as.numeric(auc(r.ndka.percent, partial.auc = c(100, 0), partial.auc.correct = TRUE)), 61.1957994579946)
})


test_that("partial auc works with focus on SE and correction enabled", {
  expect_equal(as.numeric(auc(r.wfns, partial.auc = c(1, .9), partial.auc.focus = "se", partial.auc.correct = TRUE)), 0.68473648552275)
  expect_equal(as.numeric(auc(r.wfns.percent, partial.auc = c(100, 90), partial.auc.focus = "se", partial.auc.correct = TRUE)), 68.473648552275)
  # direction is unspecified
  expect_equal(as.numeric(auc(r.wfns, partial.auc = c(.9, 1), partial.auc.focus = "se", partial.auc.correct = TRUE)), 0.68473648552275)
  expect_equal(as.numeric(auc(r.wfns.percent, partial.auc = c(90, 100), partial.auc.focus = "se", partial.auc.correct = TRUE)), 68.473648552275)

  # Arbitrary intervals
  expect_equal(as.numeric(auc(r.wfns, partial.auc = c(.9, .8), partial.auc.focus = "se", partial.auc.correct = TRUE)), 0.770561002178649)
  expect_equal(as.numeric(auc(r.wfns.percent, partial.auc = c(90, 80), partial.auc.focus = "se", partial.auc.correct = TRUE)), 77.0561002178649)
  expect_equal(as.numeric(auc(r.wfns, partial.auc = c(.5, 0), partial.auc.focus = "se", partial.auc.correct = TRUE)), 0.933434959349593)
  expect_equal(as.numeric(auc(r.wfns.percent, partial.auc = c(50, 0), partial.auc.focus = "se", partial.auc.correct = TRUE)), 93.3434959349593)

  # NDKA
  expect_warning(auc(r.ndka, partial.auc = c(1, .9), partial.auc.focus = "se", partial.auc.correct = TRUE))
  expect_warning(auc(r.ndka.percent, partial.auc = c(100, 90), partial.auc.focus = "se", partial.auc.correct = TRUE))
  expect_warning(expect_identical(as.numeric(auc(r.ndka, partial.auc = c(1, .9), partial.auc.focus = "se", partial.auc.correct = TRUE)), NA_real_))
  expect_warning(expect_identical(as.numeric(auc(r.ndka.percent, partial.auc = c(100, 90), partial.auc.focus = "se", partial.auc.correct = TRUE)), NA_real_))
  # direction is unspecified
  expect_warning(auc(r.ndka, partial.auc = c(.9, 1), partial.auc.focus = "se", partial.auc.correct = TRUE))
  expect_warning(auc(r.ndka.percent, partial.auc = c(90, 100), partial.auc.focus = "se", partial.auc.correct = TRUE))
  expect_warning(expect_identical(as.numeric(auc(r.ndka, partial.auc = c(.9, 1), partial.auc.focus = "se", partial.auc.correct = TRUE)), NA_real_))
  expect_warning(expect_identical(as.numeric(auc(r.ndka.percent, partial.auc = c(90, 100), partial.auc.focus = "se", partial.auc.correct = TRUE)), NA_real_))

  # Arbitrary intervals
  expect_equal(as.numeric(auc(r.ndka, partial.auc = c(.9, .8), partial.auc.focus = "se", partial.auc.correct = TRUE)), 0.554439662043679)
  expect_equal(as.numeric(auc(r.ndka.percent, partial.auc = c(90, 80), partial.auc.focus = "se", partial.auc.correct = TRUE)), 55.4439662043679)
  expect_equal(as.numeric(auc(r.ndka, partial.auc = c(.5, 0), partial.auc.focus = "se", partial.auc.correct = TRUE)), 0.714092140921409)
  expect_equal(as.numeric(auc(r.ndka.percent, partial.auc = c(50, 0), partial.auc.focus = "se", partial.auc.correct = TRUE)), 71.4092140921409)

  # Full interval == full auc
  expect_equal(as.numeric(auc(r.wfns, partial.auc = c(1, 0), partial.auc.focus = "se", partial.auc.correct = TRUE)), 0.823678861788618)
  expect_equal(as.numeric(auc(r.wfns.percent, partial.auc = c(100, 0), partial.auc.focus = "se", partial.auc.correct = TRUE)), 82.3678861788618)
  # direction is unspecified
  expect_equal(as.numeric(auc(r.ndka, partial.auc = c(1, 0), partial.auc.focus = "se", partial.auc.correct = TRUE)), 0.611957994579946)
  expect_equal(as.numeric(auc(r.ndka.percent, partial.auc = c(100, 0), partial.auc.focus = "se", partial.auc.correct = TRUE)), 61.1957994579946)
})


test_that("auc can create a roc curve", {
  expect_equal(as.numeric(auc(aSAH$outcome, aSAH$wfns)), as.numeric(auc(r.wfns)))
  expect_equal(as.numeric(auc(aSAH$outcome, aSAH$ndka)), as.numeric(auc(r.ndka)))
  # With formula
  expect_equal(as.numeric(auc(outcome ~ wfns, aSAH)), as.numeric(auc(r.wfns)))
  expect_equal(as.numeric(auc(outcome ~ ndka, aSAH)), as.numeric(auc(r.ndka)))
})

test_that("auc can create a roc curve with percent", {
  expect_equal(as.numeric(auc(aSAH$outcome, aSAH$wfns, percent = TRUE)), as.numeric(auc(r.wfns.percent)))
  expect_equal(as.numeric(auc(aSAH$outcome, aSAH$ndka, percent = TRUE)), as.numeric(auc(r.ndka.percent)))
  # With formula
  expect_equal(as.numeric(auc(outcome ~ wfns, aSAH, percent = TRUE)), as.numeric(auc(r.wfns.percent)))
  expect_equal(as.numeric(auc(outcome ~ ndka, aSAH, percent = TRUE)), as.numeric(auc(r.ndka.percent)))
})


test_that("auc.formula behaves", {
  expect_equal(
    as.numeric(auc(outcome ~ wfns, data = aSAH)),
    as.numeric(auc(aSAH$outcome, aSAH$wfns))
  )

  expect_equal(
    as.numeric(auc(outcome ~ wfns, data = aSAH, subset = (gender == "Female"))),
    as.numeric(auc(aSAH$outcome[aSAH$gender == "Female"], aSAH$wfns[aSAH$gender == "Female"]))
  )

  # Generate missing values
  aSAH.missing <- aSAH
  aSAH.missing$ndka[1:20] <- NA
  expect_warning(auc1 <- auc(outcome ~ ndka, data = aSAH.missing, na.action = na.omit), "na.omit")
  auc2 <- auc(aSAH[21:113, ]$outcome, aSAH[21:113, ]$ndka)
  expect_equal(as.numeric(auc1), as.numeric(auc2))
  # na.fail should fail
  expect_error(auc(outcome ~ ndka, data = aSAH.missing, na.action = na.fail))
  # weights should fail too
  expect_error(auc(outcome ~ ndka, data = aSAH, weights = seq_len(nrow(aSAH))), regexp = "weights are not supported")

  # Both na.action and subset
  expect_warning(auc1 <- auc(outcome ~ ndka, data = aSAH.missing, na.action = na.omit, subset = (gender == "Female")), "na.omit")
  auc2 <- auc(aSAH[21:113, ]$outcome[aSAH[21:113, ]$gender == "Female"], aSAH[21:113, ]$ndka[aSAH[21:113, ]$gender == "Female"])
  expect_equal(as.numeric(auc1), as.numeric(auc2))
})

test_that("has.partial.auc requires a partial.auc of length 2", {
  a <- auc(r.s100b)
  expect_false(has.partial.auc(a))
  expect_true(has.partial.auc(auc(r.s100b, partial.auc = c(1, 0.8))))
  attr(a, "partial.auc") <- 0.8
  expect_false(has.partial.auc(a))
  attr(a, "partial.auc") <- c(1, 0.9, 0.8)
  expect_false(has.partial.auc(a))
})

test_that("auc rejects out of range partial.auc bounds", {
  expect_error(auc(r.s100b, partial.auc = c(1, -0.2)), "within \\[0, 1\\]")
  expect_error(auc(r.s100b, partial.auc = c(1.2, 0.8)), "within \\[0, 1\\]")
  expect_error(auc(r.s100b, partial.auc = c(-0.1, -0.5)), "within \\[0, 1\\]")
  expect_error(auc(r.s100b.percent, partial.auc = c(100, 120)), "within \\[0, 100\\]")
  expect_error(auc(r.s100b.percent, partial.auc = c(1, 0.8), partial.auc.focus = "se"), NA)
  # Bounds at the limits are fine
  expect_equal(as.numeric(auc(r.s100b, partial.auc = c(1, 0))), as.numeric(auc(r.s100b)))
  expect_equal(as.numeric(auc(r.s100b.percent, partial.auc = c(100, 0))), as.numeric(auc(r.s100b.percent)))
})

test_that("auc returns NA for NA partial.auc bounds", {
  a <- auc(r.s100b, partial.auc = c(NA, 0.8))
  expect_identical(as.numeric(a), NA_real_)
  expect_identical(attr(a, "partial.auc"), c(0.8, NA))
  expect_true(has.partial.auc(a))
  expect_identical(as.numeric(auc(r.s100b, partial.auc = c(NA, 0.8), partial.auc.correct = TRUE)), NA_real_)
  expect_identical(as.numeric(auc(r.s100b.percent, partial.auc = c(80, NA))), NA_real_)
  # The range check still applies to the other bound
  expect_error(auc(r.s100b, partial.auc = c(NA, 1.2)), "within \\[0, 1\\]")
})

test_that("auc returns NaN for equal partial.auc bounds with the correction", {
  expect_identical(as.numeric(auc(r.s100b, partial.auc = c(0.8, 0.8))), 0)
  expect_identical(as.numeric(auc(r.s100b, partial.auc = c(0.8, 0.8), partial.auc.correct = TRUE)), NaN)
  expect_identical(as.numeric(auc(r.s100b.percent, partial.auc = c(80, 80), partial.auc.correct = TRUE)), NaN)
})

test_that("auc stores the partial AUC specification in a canonical form", {
  set.seed(42)
  y <- c(0, 0, 0, 0, 0, 1, 1, 1, 1, 1)
  a <- c(1, 2, 3, 5, 7, 4, 6, 8, 9, 10)
  r <- roc(y, a, quiet = TRUE)
  # partial.auc.correct = 1 is the corrected pAUC, and printed so
  a1 <- expect_no_warning(auc(r, partial.auc = c(1, 0.8), partial.auc.correct = 1))
  aT <- auc(r, partial.auc = c(1, 0.8), partial.auc.correct = TRUE)
  expect_identical(a1, aT)
  expect_match(capture.output(print(a1)), "^Corrected partial area", all = FALSE)
  # integer bounds are the same specification as double bounds
  p1 <- roc(aSAH$outcome, aSAH$s100b, percent = TRUE, partial.auc = c(100, 80), quiet = TRUE)
  p2 <- roc(aSAH$outcome, aSAH$ndka, percent = TRUE, partial.auc = c(100L, 80L), quiet = TRUE)
  expect_identical(attributes(p1$auc)[c("partial.auc", "partial.auc.correct")], attributes(p2$auc)[c("partial.auc", "partial.auc.correct")])
  expect_no_warning(roc.test(p1, p2, boot.n = 2), message = "Different AUC specifications")
})

test_that("the partial auc of a binormal curve is the integral of the fitted curve", {
  s <- smooth(r.s100b, method = "binormal")
  a <- s$binormal$a
  b <- s$binormal$b
  # Area under se = pnorm(a + b * qnorm(fpf)) between two specificities
  area.sp <- function(sp) {
    integrate(function(fpf) pnorm(a + b * qnorm(fpf)), 1 - sp[1], 1 - sp[2], rel.tol = 1e-10)$value
  }
  # Area under sp = 1 - pnorm((qnorm(se) - a) / b) between two sensitivities
  area.se <- function(se) {
    integrate(function(se) pnorm((qnorm(se) - a) / b, lower.tail = FALSE), se[2], se[1], rel.tol = 1e-10)$value
  }
  for (partial.auc in list(c(1, .9), c(.9, .5), c(.3, 0))) {
    expect_equal(as.numeric(auc(s, partial.auc = partial.auc)), area.sp(partial.auc), tolerance = 1e-9)
    expect_equal(
      as.numeric(auc(s, partial.auc = partial.auc, partial.auc.focus = "se")), area.se(partial.auc),
      tolerance = 1e-9
    )
  }
  expect_equal(as.numeric(auc(s, partial.auc = c(.5, .5))), 0)
  # the whole range is the full AUC
  expect_equal(as.numeric(auc(s, partial.auc = c(1, 0))), as.numeric(auc(s)), tolerance = 1e-12)
  expect_equal(as.numeric(auc(s, partial.auc = c(1, 0), partial.auc.focus = "se")), as.numeric(auc(s)), tolerance = 1e-12)
  # whatever the number of points
  expect_equal(
    as.numeric(auc(smooth(r.s100b, method = "binormal", n = 10), partial.auc = c(1, .9))),
    as.numeric(auc(s, partial.auc = c(1, .9))),
    tolerance = 1e-12
  )
  # percent and correction
  s.percent <- smooth(r.s100b.percent, method = "binormal")
  expect_equal(
    as.numeric(auc(s.percent, partial.auc = c(100, 90), partial.auc.correct = TRUE)),
    as.numeric(auc(s, partial.auc = c(1, .9), partial.auc.correct = TRUE)) * 100
  )
})

test_that("the partial auc of a binormal curve matches the true values of Metz and Pan (1999)", {
  # Table 2, p. 22: a = 1.5, b = 0.8, FPF intervals (0, 0.25) to (0.75, 1)
  expect_equal(
    vapply(list(c(1, .75), c(.75, .5), c(.5, .25), c(.25, 0)), function(partial.auc) {
      binormal_partial_auc(1.5, .8, partial.auc, "specificity")
    }, numeric(1)),
    c(0.169, 0.222, 0.240, 0.248),
    tolerance = 5e-4, scale = 1
  )
})

test_that("the partial auc of flat, steep and decreasing binormal curves matches the bivariate normal form", {
  skip_if_not_installed("mvtnorm")
  # P(Z <= a + b X, X <= x) for independent standard normal Z and X
  below <- function(a, b, x) {
    rho <- -b / sqrt(1 + b^2)
    mvtnorm::pmvnorm(
      upper = c(a / sqrt(1 + b^2), x), corr = matrix(c(1, rho, rho, 1), 2),
      algorithm = mvtnorm::TVPACK()
    )[1]
  }
  for (b in c(-50, -2, -.5, 1e-3, 1, 50, 1e4)) {
    expect_equal(
      binormal_partial_auc(1, b, c(.9, .4), "specificity"),
      below(1, b, qnorm(.6)) - below(1, b, qnorm(.1)),
      tolerance = 1e-10, info = b
    )
    expect_equal(
      binormal_partial_auc(1, b, c(.9, .4), "sensitivity"),
      below(1 / b, 1 / b, qnorm(.6)) - below(1 / b, 1 / b, qnorm(.1)),
      tolerance = 1e-10, info = b
    )
  }
})

test_that("the partial auc of a binormal curve smoothed by pROC 1.19 uses its least-squares fit", {
  s <- smooth(r.s100b, method = "binormal")
  s$binormal <- NULL
  s$model <- lm(sp ~ se, data.frame(sp = qnorm(1 - c(.1, .3, .6)), se = qnorm(c(.4, .7, .9))))
  params <- smooth_roc_binormal_params(s)
  expect_equal(
    as.numeric(auc(s, partial.auc = c(1, .9))),
    integrate(function(fpf) pnorm(params[["a"]] + params[["b"]] * qnorm(fpf)), 0, .1, rel.tol = 1e-10)$value,
    tolerance = 1e-9
  )
  # all the points on one specificity, 2 / 3: the slope is a rounding
  # leftover of lm(), set here
  s$model$coefficients[] <- c(qnorm(2 / 3), 1e-16)
  expect_equal(as.numeric(auc(s, partial.auc = c(.67, .66))), .01 / 3)
})

test_that("the partial auc of a proper binormal curve is the integral of the fitted curve", {
  skip_if_not_installed("mvtnorm")
  s <- smooth(r.s100b, method = "proper")
  da <- s$proper$da
  c <- s$proper$c
  # Area under the curve (FPF(v), TPF(v)) between two specificities
  area.sp <- function(sp) {
    integrate(function(fpf) {
      proper_binormal_tpf(proper_binormal_invert(proper_binormal_fpf, fpf, da, c), da, c)
    }, 1 - sp[1], 1 - sp[2], rel.tol = 1e-10)$value
  }
  area.se <- function(se) {
    integrate(function(tpf) {
      1 - proper_binormal_fpf(proper_binormal_invert(proper_binormal_tpf, tpf, da, c), da, c)
    }, se[2], se[1], rel.tol = 1e-10)$value
  }
  for (partial.auc in list(c(1, .9), c(.9, .5), c(.3, 0))) {
    expect_equal(as.numeric(auc(s, partial.auc = partial.auc)), area.sp(partial.auc), tolerance = 1e-9)
    expect_equal(
      as.numeric(auc(s, partial.auc = partial.auc, partial.auc.focus = "se")), area.se(partial.auc),
      tolerance = 1e-9
    )
  }
  expect_equal(as.numeric(auc(s, partial.auc = c(.5, .5))), 0)
  # the whole range is the full AUC (Metz and Pan's Eq. 36)
  expect_equal(as.numeric(auc(s, partial.auc = c(1, 0))), as.numeric(auc(s)), tolerance = 1e-12)
  expect_equal(as.numeric(auc(s, partial.auc = c(1, 0), partial.auc.focus = "se")), as.numeric(auc(s)), tolerance = 1e-12)
  s.percent <- smooth(r.s100b.percent, method = "proper")
  expect_equal(
    as.numeric(auc(s.percent, partial.auc = c(100, 90), partial.auc.correct = TRUE)),
    as.numeric(auc(s, partial.auc = c(1, .9), partial.auc.correct = TRUE)) * 100
  )
  # every shape of the model, c close to 0 included
  da <- 2
  for (c in c(-.9, -1e-6, 0, 1e-6, .015, .9)) {
    expect_equal(proper_binormal_partial_auc(da, c, c(.9, .4), "specificity"), area.sp(c(.9, .4)), tolerance = 1e-8, info = c)
    expect_equal(proper_binormal_partial_auc(da, c, c(.9, .4), "sensitivity"), area.se(c(.9, .4)), tolerance = 1e-8, info = c)
    expect_equal(
      proper_binormal_partial_auc(da, c, c(1, .4), "specificity") + proper_binormal_partial_auc(da, c, c(.4, 0), "specificity"),
      proper_binormal_auc(da, c),
      tolerance = 1e-12, info = c
    )
  }
  # perfect performance
  expect_equal(proper_binormal_partial_auc(0, 1, c(1, .9), "specificity"), .1)
  expect_equal(proper_binormal_partial_auc(0, 1, c(1, .9), "sensitivity"), .1)
})

test_that("the curves stored in other objects are bare", {
  s <- smooth(r.s100b)
  mc <- mc.uv.ovo
  rci <- roc(aSAH$outcome, aSAH$s100b, ci = TRUE, of = "se", boot.n = 10, quiet = TRUE)
  stored <- list(
    attr(r.s100b$auc, "roc"), attr(r.ndka.partial1$auc, "roc"), attr(auc(s), "roc"),
    attr(auc(mc), "roc"), attr(aupr(r.s100b), "roc"), attr(auprg(r.s100b), "roc"),
    attr(s, "roc"), attr(smooth(rci), "roc"), attr(rci$ci, "roc"), attr(rci$auc, "roc"),
    attr(ci.sp(r.s100b, boot.n = 10), "roc"), attr(ci.thresholds(r.s100b, boot.n = 10), "roc"),
    attr(ci.coords(r.s100b, "best", boot.n = 10), "roc"), attr(ci.se(s, boot.n = 10), "roc")
  )
  for (curve in stored) {
    expect_null(curve$auc)
    expect_null(curve$ci)
  }
})

test_that("the areas stored in CIs have no curve", {
  mc <- mc.uv.ovo
  expect_null(attr(attr(ci(r.s100b), "auc"), "roc"))
  expect_null(attr(attr(ci(r.ndka.partial1, boot.n = 10), "auc"), "roc"))
  expect_null(attr(attr(ci(mc, boot.n = 10), "auc"), "roc"))
  expect_null(attr(attr(ci.aupr(r.s100b, boot.n = 10), "aupr"), "roc"))
  expect_null(attr(attr(ci.auprg(r.s100b, boot.n = 10), "auprg"), "roc"))
})

test_that("the AUC stored in a CI errors clearly where a curve is needed", {
  a <- attr(ci(r.s100b), "auc")
  expect_error(ci(a), "no ROC curve")
  expect_error(var(a), "no ROC curve")
  expect_error(coords(a, "best"), "no ROC curve")
  expect_error(cov(a, r.wfns), "no ROC curve")
  expect_error(cov(r.wfns, a), "no ROC curve")
  expect_error(roc.test(a, r.wfns), "no ROC curve")
  expect_error(roc.test(r.wfns, a), "no ROC curve")
  expect_error(are.paired(a, r.wfns), "no ROC curve")
  expect_error(are.paired(r.wfns, a), "no ROC curve")
  expect_error(roc.test(list(a, r.wfns)), "no ROC curve")
  expect_error(power.roc.test(a), "no ROC curve")
  expect_error(power.roc.test(r.wfns, a), "no ROC curve")
  expect_error(ci.thresholds(a), "no ROC curve")
  expect_error(ci.coords(a, "best"), "no ROC curve")
  pdf(NULL)
  on.exit(dev.off())
  plot(r.s100b)
  expect_error(points(a), "no ROC curve")
  expect_error(polygon_auc(a), "no ROC curve")
  mc <- mc.uv.ovo
  expect_error(ci(attr(ci(mc, boot.n = 10), "auc")), "no ROC curve")
})

test_that("geom layers stop clearly on the AUC stored in a CI", {
  skip_if_not_installed("ggplot2", minimum_version = "4.0.0")
  a <- attr(ci(r.s100b), "auc")
  expect_error(ggplot2::ggplot_build(ggroc(r.s100b) + geom_polygon_auc(a)), "no ROC curve")
  expect_error(ggplot2::ggplot_build(ggroc(r.s100b) + geom_roc_threshold(a)), "no ROC curve")
})

test_that("the aupr and auprg stored in a CI print and error clearly where a curve is needed", {
  pr <- attr(ci.aupr(r.s100b, boot.n = 10), "aupr")
  prg <- attr(ci.auprg(r.s100b, boot.n = 10), "auprg")
  expect_identical(capture.output(print(pr)), paste0("Area under the PR curve: ", signif(pr, 4)))
  expect_identical(capture.output(print(prg)), paste0("Area under the PRG curve: ", signif(prg, 4)))
  expect_error(ci(pr), "no ROC curve")
  expect_error(var(prg), "no ROC curve")
  expect_error(cov(pr, aupr(r.wfns)), "no ROC curve")
  expect_error(roc.test(aupr(r.wfns), pr), "no ROC curve")
  expect_error(roc.test(prg), "no ROC curve")
  expect_error(roc.test(list(pr, aupr(r.wfns))), "no ROC curve")
  expect_error(cov(list(pr, aupr(r.wfns))), "no ROC curve")
  pdf(NULL)
  on.exit(dev.off())
  expect_error(plot(pr), "no ROC curve")
})

test_that("smoothing a smoothed curve keeps its AUC and CI", {
  r <- roc(aSAH$outcome, aSAH$s100b, partial.auc = c(1, .8), partial.auc.correct = TRUE, quiet = TRUE)
  # its stored curve has no AUC: the specification comes from the smoothed curve
  s <- roc(aSAH$outcome, aSAH$s100b, partial.auc = c(1, .8), partial.auc.correct = TRUE, smooth = TRUE, quiet = TRUE)
  smoothed.auc <- smooth(s, method = "density")$auc
  expected <- smooth(r, method = "density")$auc
  expect_equal(as.numeric(smoothed.auc), as.numeric(expected))
  spec <- c("partial.auc", "partial.auc.focus", "partial.auc.correct")
  expect_identical(attributes(smoothed.auc)[spec], attributes(expected)[spec])
  s$ci <- ci.sp(s, boot.n = 10)
  expect_s3_class(smooth(s, method = "density", reuse.ci = TRUE)$ci, "ci.sp")
})

test_that("are.paired keeps the AUC of a smoothed curve with reuse.smooth = FALSE", {
  p <- are.paired(smooth(r.s100b), r.wfns, return.paired.rocs = TRUE, reuse.smooth = FALSE)
  expect_equal(as.numeric(attr(p, "roc1")$auc), as.numeric(r.s100b$auc))
})

test_that("smoothing again a curve with an ML CI re-uses the CI with the default method", {
  skip_slow()
  rs <- roc(aSAH$outcome, aSAH$ndka, smooth = TRUE, ci = TRUE, quiet = TRUE)
  expect_identical(attr(rs$ci, "method"), "ml")
  s <- smooth(rs, method = "density", reuse.ci = TRUE)
  expect_identical(attr(s$ci, "method"), "bootstrap")
  expect_null(attr(s$ci, "scale"))
})

test_that("are.paired with reuse.smooth = FALSE does not return an undefined corrected partial AUC", {
  expect_warning(
    r <- roc(aSAH$outcome, aSAH$ndka, partial.auc = c(1, .9), partial.auc.focus = "sensitivity", partial.auc.correct = TRUE, quiet = TRUE),
    "not defined"
  )
  s <- smooth(r)
  expect_warning(p <- are.paired(s, r.wfns, return.paired.rocs = TRUE, reuse.smooth = FALSE), "not defined")
  expect_true(is.na(attr(p, "roc1")$auc))
})

test_that("the curves tested by roc.test of smoothed curves hold no copy of their empirical curve in their call", {
  t <- roc.test(smooth(r.s100b), smooth(r.ndka))
  expect_identical(attr(t$roc1$auc, "roc")$call$roc, quote(roc))
  expect_identical(attr(t$roc2$auc, "roc")$call$roc, quote(roc))
})

test_that("are.paired of smoothed curves computes no empirical AUC unless it returns the empirical curve", {
  x <- seq(-3, 3, length.out = 100)
  rdens <- roc(density.controls = dnorm(x), density.cases = dnorm(x, 1))
  expect_false(are.paired(rdens, r.wfns))
  expect_false(are.paired(r.wfns, rdens, return.paired.rocs = TRUE, reuse.smooth = FALSE))
  # the corrected partial AUC of this empirical curve is not defined
  s <- smooth(r.ndka)
  s$auc <- auc(s, partial.auc = c(1, .9), partial.auc.focus = "sensitivity", partial.auc.correct = TRUE)
  expect_silent(are.paired(s, r.wfns, return.paired.rocs = TRUE))
  # re-paired curves: one warning, for the curve returned
  s.na <- smooth(roc(aSAH$outcome, replace(aSAH$ndka, 1, NA), quiet = TRUE))
  s.na$auc <- auc(s.na, partial.auc = c(1, .9), partial.auc.focus = "sensitivity", partial.auc.correct = TRUE)
  r.na <- roc(aSAH$outcome, replace(aSAH$s100b, 2, NA), quiet = TRUE)
  warnings <- character(0)
  withCallingHandlers(
    are.paired(s.na, r.na, return.paired.rocs = TRUE, reuse.smooth = FALSE),
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  expect_length(warnings, 1)
})

test_that("are.paired of two curves built from densities returns no curves", {
  x <- seq(-3, 3, length.out = 100)
  rd1 <- roc(density.controls = dnorm(x), density.cases = dnorm(x, 1))
  rd2 <- roc(density.controls = dnorm(x), density.cases = dnorm(x, 2))
  p <- are.paired(rd1, rd2, return.paired.rocs = TRUE, reuse.smooth = FALSE)
  expect_true(p)
  expect_null(attr(p, "roc1"))
  expect_true(are.paired(auc(rd1), rd2, return.paired.rocs = TRUE, reuse.smooth = FALSE))
})

test_that("the curve stored by a smoothed curve of pROC < 1.20 holds no AUC or CI once used", {
  r <- roc(aSAH$outcome, replace(aSAH$s100b, 1, NA), ci = TRUE, quiet = TRUE)
  s <- smooth(r)
  attr(s, "roc") <- r # as stored by pROC < 1.20
  s$auc <- auc(s, partial.auc = c(1, 0.9))
  expect_null(attr(attr(s$auc, "roc"), "roc")$auc)
  # same observations, then re-paired
  for (na in 1:2) {
    other <- roc(aSAH$outcome, replace(aSAH$ndka, na, NA), quiet = TRUE)
    p <- are.paired(s, other, return.paired.rocs = TRUE, reuse.smooth = FALSE, reuse.ci = TRUE)
    expect_identical(attr(attr(p, "roc1")$auc, "partial.auc"), c(1, 0.9))
    expect_null(attr(p, "roc1")$ci)
  }
})
