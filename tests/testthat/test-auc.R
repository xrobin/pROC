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
  skip_on_cran()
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
  skip_on_cran()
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
  p1 <- auc(r.s100b.percent, partial.auc = c(100, 80))
  p2 <- auc(r.ndka.percent, partial.auc = c(100L, 80L))
  expect_identical(attributes(p1)[c("partial.auc", "partial.auc.correct")], attributes(p2)[c("partial.auc", "partial.auc.correct")])
  expect_no_warning(roc.test(p1, p2, boot.n = 2), message = "Different AUC specifications")
})

test_that("an undefined corrected partial AUC is a double NA with the same specification", {
  skip_on_cran()
  expect_warning(a1 <- auc(r.ndka, partial.auc = c(1, .9), partial.auc.focus = "se", partial.auc.correct = TRUE), "Partial AUC correction not defined")
  a2 <- auc(r.s100b, partial.auc = c(1, .9), partial.auc.focus = "se", partial.auc.correct = TRUE)
  expect_identical(class(a1), class(a2))
  expect_type(a1, "double")
  expect_true(is.na(a1))
  expect_silent(roc.test(a1, a2, paired = TRUE, boot.n = 2, progress = FALSE))
  expect_silent(cov(a1, a2, paired = TRUE, boot.n = 2, progress = FALSE))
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

test_that("the sensitivity partial auc of a binormal curve matches the true values of Pan and Metz (1997)", {
  # Table 2, p. 386: a = 1.5, b = 0.8, PA2 (Eq. A2, the area to the right of
  # the curve) for the TPF intervals (0, 0.25) to (0.75, 1)
  expect_equal(
    vapply(list(c(.25, 0), c(.5, .25), c(.75, .5), c(1, .75)), function(partial.auc) {
      binormal_partial_auc(1.5, .8, partial.auc, "sensitivity")
    }, numeric(1)),
    c(0.250, 0.247, 0.231, 0.152),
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

test_that("the partial auc of a proper binormal curve is the integral of the fitted curve", {
  skip_if_not_installed("mvtnorm")
  # perfect performance
  expect_equal(proper_binormal_partial_auc(0, 1, c(1, .9), "specificity"), .1)
  expect_equal(proper_binormal_partial_auc(0, 1, c(1, .9), "sensitivity"), .1)
  skip_on_cran()
  s <- proper.s100b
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
})


test_that("the partial auc of a proper binormal curve matches the closed forms of Pan and Metz (1997)", {
  # Eqs. A5 (specificity) and A6 (sensitivity), p. 388, for c != 0, with F
  # the bivariate normal distribution function and H(c) = (c > 0). Eq. A6 is
  # printed with y1 = -d_a / sqrt(2), which does not give the area: its
  # terms derived from Eqs. 4 and A2 have y1 = d_a / sqrt(2), as Eq. A5.
  F <- function(h, k, rho) binormal_pbivnorm(h, k, rho)[1, 1]
  H <- function(c) as.numeric(c > 0)
  A5 <- function(da, c, fpf) {
    v <- proper_binormal_invert(proper_binormal_fpf, fpf, da, c)
    x <- -(1 - c) * v - da / 2 * sqrt(1 + c^2)
    xp <- -(1 - c) * v + da / (2 * c) * sqrt(1 + c^2)
    y1 <- da / sqrt(2)
    y2 <- da / sqrt(2) * (1 + c^2) / (2 * c)
    rho <- -(1 + c) / (sqrt(2) * sqrt(1 + c^2))
    F(x[2], y1, rho) - F(x[1], y1, rho) + F(x[2], y2, rho) - F(x[1], y2, rho) +
      F(xp[2], -y2, rho) - F(xp[1], -y2, rho) + F(xp[2], -y1, rho) -
      F(xp[1], -y1, rho) - H(c) * (pnorm(x[2]) - pnorm(x[1]) + pnorm(xp[2]) - pnorm(xp[1]))
  }
  A6 <- function(da, c, tpf) {
    v <- proper_binormal_invert(proper_binormal_tpf, tpf, da, c)
    x <- -(1 + c) * v + da / 2 * sqrt(1 + c^2)
    xp <- -(1 + c) * v + da / (2 * c) * sqrt(1 + c^2)
    y1 <- da / sqrt(2) # printed: -d_a / sqrt(2)
    y2 <- da / sqrt(2) * (1 + c^2) / (2 * c)
    rho <- -(1 - c) / (sqrt(2) * sqrt(1 + c^2))
    tpf[2] - tpf[1] - (F(x[2], -y1, rho) - F(x[1], -y1, rho) +
      F(x[2], y2, rho) - F(x[1], y2, rho) + F(xp[2], -y2, rho) -
      F(xp[1], -y2, rho) + F(xp[2], y1, rho) - F(xp[1], y1, rho) -
      H(c) * (pnorm(x[2]) - pnorm(x[1]) + pnorm(xp[2]) - pnorm(xp[1])))
  }
  for (p in list(c(1.2, .3), c(1.2, -.3), c(.5, .7), c(2, -.6))) {
    for (range in list(c(.1, .3), c(.3, .7))) {
      expect_equal(proper_binormal_partial_auc(p[1], p[2], 1 - range, "specificity"), A5(p[1], p[2], range), tolerance = 1e-10)
      expect_equal(proper_binormal_partial_auc(p[1], p[2], rev(range), "sensitivity"), A6(p[1], p[2], range), tolerance = 1e-10)
    }
  }
})

test_that("the curves stored in other objects are bare", {
  skip_on_cran()
  s <- smooth(r.s100b)
  rci <- roc(aSAH$outcome, aSAH$s100b, ci = TRUE, of = "se", boot.n = 10, quiet = TRUE)
  stored <- list(
    attr(r.s100b$auc, "roc"), attr(r.ndka.partial1$auc, "roc"), attr(auc(s), "roc"),
    attr(auc(mc.uv.ovo), "roc"), attr(aupr(r.s100b), "roc"), attr(auprg(r.s100b), "roc"),
    attr(s, "roc"), attr(smooth(rci), "roc"), attr(rci$ci, "roc"), attr(rci$auc, "roc"),
    attr(ci.sp(r.s100b, boot.n = 10), "roc"), attr(ci.thresholds(r.s100b, boot.n = 10), "roc"),
    attr(ci.coords(r.s100b, "best", boot.n = 10), "roc"), attr(ci.se(s, boot.n = 10), "roc"),
    attr(ci.sp(s, boot.n = 10), "roc"), attr(ci.coords(s, 0.9, input = "specificity", boot.n = 10), "roc"),
    attr(ci(s, of = "parameters"), "roc")
  )
  for (curve in stored) {
    expect_null(curve$auc)
    expect_null(curve$ci)
  }
})

test_that("the areas stored in CIs hold a bare copy of their curve", {
  skip_on_cran()
  s.no.curve <- smooth(r.s100b)
  attr(s.no.curve$auc, "roc") <- NULL
  areas <- list(
    attr(ci(r.s100b), "auc"), attr(ci(r.ndka.partial1, boot.n = 10), "auc"),
    attr(ci(smooth(r.s100b)), "auc"), attr(ci(mc.uv.ovo, boot.n = 10), "auc"),
    attr(ci.aupr(r.s100b, boot.n = 10), "aupr"), attr(ci.auprg(r.s100b, boot.n = 10), "auprg"),
    # a curve that holds a CI
    attr(ci(roc(aSAH$outcome, aSAH$s100b, ci = TRUE, quiet = TRUE)), "auc"),
    # curves whose AUC has no curve: as returned by roc.test, and stripped by hand
    attr(ci(roc.test(auc(r.s100b), r.wfns)$roc1), "auc"),
    attr(ci(s.no.curve), "auc")
  )
  for (area in areas) {
    curve <- attr(area, "roc")
    expect_true(inherits(curve, c("roc", "smooth.roc", "multiclass.roc")))
    expect_null(curve$auc)
    expect_null(curve$ci)
  }
  # the curve as it is, not as the CI computed it: in percent
  expect_true(attr(attr(ci(r.s100b.percent), "auc"), "roc")$percent)
  expect_true(attr(attr(ci(smooth(r.s100b.percent)), "auc"), "roc")$percent)
})

test_that("an AUC without its curve errors clearly where a curve is needed", {
  skip_on_cran()
  # as in pROC 1.19.1, the curves returned by roc.test hold their AUC without its curve
  a <- roc.test(auc(r.s100b), r.wfns)$roc1$auc
  expect_null(attr(a, "roc"))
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
  expect_error(polygon(a), "no ROC curve")
  # a multiclass AUC stripped of its curve by hand
  mc.auc <- auc(mc.uv.ovo)
  attr(mc.auc, "roc") <- NULL
  expect_error(ci(mc.auc), "no ROC curve")
})

test_that("geom layers stop clearly on an AUC without its curve", {
  skip_on_cran()
  skip_if_not_installed("ggplot2", minimum_version = "4.0.0")
  a <- roc.test(auc(r.s100b), r.wfns)$roc1$auc
  expect_error(ggplot2::ggplot_build(ggroc(r.s100b) + geom_polygon_auc(a)), "no ROC curve")
  expect_error(ggplot2::ggplot_build(ggroc(r.s100b) + geom_roc_threshold(a)), "no ROC curve")
})
