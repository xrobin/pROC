library(pROC)
data(aSAH)

context("coords")

test_that("coords with thresholds works", {
  return.rows <- c("threshold", "specificity", "sensitivity", "accuracy", "tn", "tp", "fn", "fp", "npv", "ppv", "1-specificity", "1-sensitivity", "1-accuracy", "1-npv", "1-ppv", "lr_pos", "lr_neg", "youden", "closest.topleft")
  obtained <- coords(r.s100b, "all", ret = return.rows)
  expect_equal(obtained, expected.coords[, return.rows])
})

test_that("coords returns all thresholds by default", {
  skip_on_cran()
  obtained <- coords(r.s100b)
  expect_equal(obtained, expected.coords[, c("threshold", "specificity", "sensitivity")])
  # but not if it's an empty numeric, as this might be indicative of user error
  expect_error(coords(r.s100b, numeric(0)), "length")
})


test_that("coords returns all thresholds by default with smooth.roc", {
  skip_on_cran()
  obtained <- coords(smooth(r.s100b))
  expect_equal(obtained, expected.coords.smooth[, c("specificity", "sensitivity")])
  # but not if it's an empty numeric, as this might be indicative of user error
  expect_error(coords(r.s100b, numeric(0)), "length")
})


test_that("coords returns all columns with ret = 'all' with smooth.roc", {
  obtained <- coords(smooth(r.s100b), ret = "all")
  expect_equal(obtained, expected.coords.smooth)
})


test_that("coords with transpose = TRUE works", {
  suppressWarnings({
    return.rows <- c("threshold", "specificity", "sensitivity", "accuracy", "tn", "tp", "fn", "fp", "npv", "ppv", "1-specificity", "1-sensitivity", "1-accuracy", "1-npv", "1-ppv", "youden", "closest.topleft")
    obtained <- coords(r.s100b, "all", ret = return.rows, transpose = TRUE)
    expect_equal(obtained, t(expected.coords[, return.rows]))
    obtained <- coords(r.s100b, transpose = TRUE)
    expect_equal(obtained, t(expected.coords[, c("threshold", "specificity", "sensitivity")]))

    # With drop=TRUE
    obtained <- coords(r.s100b, "all", ret = "se", transpose = TRUE, drop = TRUE)
    expect_is(obtained, "numeric")
    #  Not why drop.data.frame returns a list, skipping
    # obtained <- coords(r.s100b, "best", ret = "all", transpose = FALSE, drop=TRUE)

    # With drop=FALSE
    obtained <- coords(r.s100b, "all", ret = "se", transpose = TRUE, drop = FALSE)
    expect_is(obtained, "matrix")
  })
})


test_that("coords with ret='all' works", {
  obtained <- coords(r.s100b, "all", ret = "all")
  expect_equal(dim(obtained), c(51, 33))
  expect_equal(obtained[, colnames(expected.coords)], expected.coords)
})


test_that("coords with ret='all' doesn't accept additional options", {
  skip_on_cran()
  expect_error(coords(r.s100b, "all", ret = c("all", "thresholds")))
})


test_that("coords with percent works", {
  return.rows <- "all"
  percent.cols <- c("specificity", "sensitivity", "accuracy", "npv", "ppv", "1-specificity", "1-sensitivity", "1-accuracy", "1-npv", "1-ppv", "youden", "closest.topleft", "fdr", "fpr", "tpr", "tnr", "fnr", "precision", "recall", "precision.gain", "recall.gain", "rpp", "f1")
  obtained.percent <- coords(r.s100b.percent, "all", ret = return.rows)
  # Adjust for percent
  obtained.percent[, percent.cols] <- obtained.percent[, percent.cols] / 100
  expect_equal(obtained.percent, expected.coords)
})


test_that("coords with local maximas thresholds works", {
  return.rows <- "all"
  obtained <- coords(r.s100b, "local maximas", ret = return.rows)
  # expected.thresholds <- c(-Inf, 0.065, 0.085, 0.115, 0.155, 0.205, 0.245, 0.29, 0.345, 0.395, 0.435, 0.475, 0.485, 0.51)
  # 0.075, 0.095, 0.105, 0.135 and 0.325 (local maximas before the
  # definition) are on straight segments or dents of the curve
  expected.thresholds <- c(
    -Inf, 0x1.0a3d70a3d70a4p-4,
    0x1.5c28f5c28f5c2p-4,
    0x1.d70a3d70a3d7p-4, 0x1.3d70a3d70a3d7p-3,
    0x1.a3d70a3d70a3ep-3, 0x1.f5c28f5c28f5cp-3, 0x1.28f5c28f5c29p-2,
    0x1.6147ae147ae14p-2, 0x1.947ae147ae148p-2,
    0x1.bd70a3d70a3d7p-2, 0x1.e666666666666p-2, 0x1.f0a3d70a3d70ap-2,
    0x1.051eb851eb852p-1
  )
  expect_equal(as.vector(obtained[, "threshold"]), expected.thresholds)
  expect_equivalent(obtained, expected.coords[expected.coords[, "threshold"] %in% expected.thresholds, ])
})


test_that("coords with best threshold works", {
  return.rows <- "all"
  obtained <- coords(r.s100b, "best", ret = return.rows)
  expect_equivalent(obtained, expected.coords[abs(expected.coords[, "threshold"] - 0.205) < 0.001, , drop = FALSE])
})


test_that("coords with arbitrary thresholds works", {
  return.rows <- c("threshold", "specificity", "sensitivity", "accuracy", "tn", "tp", "fn", "fp", "npv", "ppv", "1-specificity", "1-sensitivity", "1-accuracy", "1-npv", "1-ppv", "youden", "closest.topleft")
  obtained <- coords(r.s100b, c(0.205, 0.055), input = "threshold", ret = return.rows)
  expect_equivalent(obtained, expected.coords[c(18, 4), return.rows])
})

test_that("coords with arbitrary thresholds at exact data point works", {
  return.rows <- "all"
  expect_equal(sum(aSAH$s100b == 0.05), 3)
  expect_equal(sum(aSAH$s100b == 0.52), 1)
  obtained <- coords(r.s100b, c(0.05, 0.52), input = "threshold", ret = return.rows)
  expect_equivalent(obtained[, -1], expected.coords[c(3, 40), -1])
})

test_that("coords with arbitrary thresholds works with direction=>", {
  obtained <- coords(r.s100b.reversed, c(0.05, 0.055, 0.205, 0.52), input = "threshold", ret = "all")
  expect_equivalent(obtained, expected.coords.reverse)
})


test_that("coords with single arbitrary threshold works", {
  return.rows <- "all"
  obtained <- coords(r.s100b, c(0.205), input = "threshold", ret = return.rows)
  expect_equivalent(obtained, expected.coords[18, , drop = FALSE])
})


test_that("coords with arbitrary thresholds at exact data point works", {
  expect_equal(sum(aSAH$s100b == 0.05), 3)
  expect_equal(sum(aSAH$s100b == 0.52), 1)
  obtained <- coords(r.s100b, c(0.05), input = "threshold", ret = "all")
  expect_equivalent(obtained[, -1], expected.coords[3, -1])
  obtained <- coords(r.s100b, c(0.52), input = "threshold", ret = "all")
  expect_equivalent(obtained[, -1], expected.coords[40, -1])
})


test_that("coords with arbitrary thresholds works with direction=>", {
  obtained <- coords(r.s100b.reversed, c(0.05), input = "threshold", ret = "all")
  expect_equivalent(obtained, expected.coords.reverse[1, ])
  obtained <- coords(r.s100b.reversed, c(0.055), input = "threshold", ret = "all")
  expect_equivalent(obtained, expected.coords.reverse[2, ])
  obtained <- coords(r.s100b.reversed, c(0.205), input = "threshold", ret = "all")
  expect_equivalent(obtained, expected.coords.reverse[3, ])
  obtained <- coords(r.s100b.reversed, c(0.52), input = "threshold", ret = "all")
  expect_equivalent(obtained, expected.coords.reverse[4, ])
})


test_that("coords with sensitivity works", {
  obtained <- coords(r.s100b, seq(0, 1, .1), input = "sensitivity", ret = c("threshold", "specificity", "sensitivity"))
  expect_equal(obtained[, "threshold"], c(Inf, rep(NA, 9), -Inf))
  expect_equal(obtained[, "sensitivity"], seq(0, 1, .1))
  expect_equal(obtained[, "specificity"], c(1, 1, 1, 0.972222222222222, 0.888888888888889, 0.833333333333333, 0.805555555555556, 0.56875, 0.447222222222222, 0.230555555555556, 0))
})


test_that("coords with sensitivity works with percent", {
  obtained <- coords(r.s100b.percent, seq(0, 100, 10), input = "sensitivity", ret = c("threshold", "specificity", "sensitivity"))
  expect_equal(obtained[, "threshold"], c(Inf, rep(NA, 9), -Inf))
  expect_equal(obtained[, "sensitivity"], seq(0, 100, 10))
  expect_equal(obtained[, "specificity"], c(1, 1, 1, 0.972222222222222, 0.888888888888889, 0.833333333333333, 0.805555555555556, 0.56875, 0.447222222222222, 0.230555555555556, 0) * 100)
})


test_that("coords with specificity works", {
  obtained <- coords(r.s100b, seq(0, 1, .1), input = "specificity", ret = c("threshold", "specificity", "sensitivity"))
  expect_equal(obtained[, "threshold"], c(-Inf, rep(NA, 9), 0.51))
  expect_equal(obtained[, "specificity"], seq(0, 1, .1))
  expect_equal(obtained[, "sensitivity"], c(1, 0.975609756097561, 0.921951219512195, 0.879674796747967, 0.823693379790941, 0.774390243902439, 0.675609756097561, 0.655284552845528, 0.634146341463415, 0.390243902439024, 0.292682926829268))
})


test_that("coords with specificity works with percent", {
  obtained <- coords(r.s100b.percent, seq(0, 100, 10), input = "specificity", ret = c("threshold", "specificity", "sensitivity"))
  expect_equal(obtained[, "threshold"], c(-Inf, rep(NA, 9), 0.51))
  expect_equal(obtained[, "specificity"], seq(0, 100, 10))
  expect_equal(obtained[, "sensitivity"], c(1, 0.975609756097561, 0.921951219512195, 0.879674796747967, 0.823693379790941, 0.774390243902439, 0.675609756097561, 0.655284552845528, 0.634146341463415, 0.390243902439024, 0.292682926829268) * 100)
})


test_that("drop works", {
  suppressWarnings({
    # First make sure we get matrices with drop = FALSE
    expect_is(coords(r.s100b, 0.51, input = "threshold", ret = c("sensitivity", "specificity"), drop = FALSE, transpose = TRUE), "matrix")
    expect_is(coords(r.s100b, 0.51, input = "threshold", ret = "specificity", drop = FALSE, transpose = TRUE), "matrix")
    expect_is(coords(r.s100b, "local maximas", input = "threshold", ret = "specificity", drop = FALSE, transpose = TRUE), "matrix")
    expect_is(coords(r.s100b, c(0.51, 0.2), input = "threshold", ret = "specificity", drop = FALSE, transpose = TRUE), "matrix")
    # Look for numeric
    expect_is(coords(r.s100b, 0.51, input = "threshold", ret = c("sensitivity", "specificity"), drop = TRUE, transpose = TRUE), "numeric")
    expect_is(coords(r.s100b, 0.51, input = "threshold", ret = "specificity", drop = TRUE, transpose = TRUE), "numeric")
    expect_is(coords(r.s100b, "local maximas", input = "threshold", ret = "specificity", drop = TRUE, transpose = TRUE), "numeric")
    expect_is(coords(r.s100b, c(0.51, 0.2), input = "threshold", ret = "specificity", drop = TRUE, transpose = TRUE), "numeric")
  })
})

test_that("coords returns the correct basic values ", {
  obtained <- coords(r.s100b, 0.205,
    ret = c(
      "t", "tp", "fp", "tn", "fn",
      "sp", "se", "acc",
      "npv", "ppv", "precision", "recall",
      "tpr", "fpr", "tnr", "fnr", "fdr"
    )
  )

  obtained.percent <- coords(r.s100b.percent, 0.205,
    ret = c(
      "t", "tp", "fp", "tn", "fn",
      "sp", "se", "acc",
      "npv", "ppv", "precision", "recall",
      "tpr", "fpr", "tnr", "fnr", "fdr"
    )
  )

  # We assume the following values:
  # tp fp tn fn N
  # 26 14 58 15 113

  expected <- data.frame(
    threshold = 0.205,
    tp = 26,
    fp = 14,
    tn = 58,
    fn = 15,
    specificity = 58 / (58 + 14),
    sensitivity = 26 / (26 + 15),
    accuracy = (26 + 58) / 113,
    npv = 58 / (58 + 15),
    ppv = 26 / (26 + 14),
    precision = 26 / (26 + 14),
    recall = 26 / (26 + 15),
    tpr = 26 / (26 + 15),
    fpr = 1 - (58 / (58 + 14)),
    tnr = 58 / (58 + 14),
    fnr = 1 - (26 / (26 + 15)),
    fdr = 14 / (26 + 14)
  )

  expect_equivalent(obtained, expected)
  expect_equivalent(obtained.percent[, 1:5], expected[, 1:5])
  expect_equivalent(obtained.percent[, 6:17], expected[, 6:17] * 100)
})


test_that("coords works with smooth.roc and x = 'best' and transpose=TRUE", {
  suppressWarnings({
    smooth.s100b <- smooth(r.s100b)
    expect <- structure(c(
      0.830159553263754, 0.551224218465366, 0.728952927363454,
      59.7714878349903, 22.60019295708, 18.39980704292, 12.2285121650097,
      0.764621948866816, 0.648895584198625, 0.351104415801375,
      0.169840446736245, 0.551224218465366, 0.830159553263754,
      0.448775781534634, 0.169840446736245, 0.448775781534634,
      0.271047072636546, 0.235378051133184, 0.351104415801375,
      0.648895584198625, 0.551224218465366, 3.24554150120314,
      0.540589793576766, 1.38138377172912, 0.230245479439589,
      0.691885006052366, 0.536390334394991,
      0.308218629399024, 1.78841953693767, 0.596085424924297,
      0.397125769041269, 6.00370473095559
    ), dim = c(
      32L,
      1L
    ), dimnames = list(c(
      "specificity", "sensitivity", "accuracy",
      "tn", "tp", "fn", "fp", "npv", "ppv", "fdr", "fpr", "tpr", "tnr",
      "fnr", "1-specificity", "1-sensitivity", "1-accuracy", "1-npv",
      "1-ppv", "precision", "recall", "lr_pos", "lr_neg", "youden",
      "closest.topleft", "precision.gain", "recall.gain",
      "rpp", "lift", "f1", "mcc", "dor"
    ), NULL))


    reduced.cols <- c("specificity", "sensitivity", "youden")

    obtained <- coords(smooth.s100b, "best", ret = reduced.cols, transpose = TRUE)
    expect_equal(obtained, expect[reduced.cols, ], tolerance = 1e-6)

    obtained <- coords(smooth.s100b, "best", ret = reduced.cols, drop = FALSE, transpose = TRUE)
    expect_equal(obtained, expect[reduced.cols, , drop = FALSE], tolerance = 1e-6)

    obtained <- coords(smooth.s100b, "best", ret = "all", drop = FALSE, transpose = TRUE)
    expect_equal(obtained, expect, tolerance = 1e-6)

    obtained <- coords(smooth.s100b, "best", ret = "all", transpose = TRUE)
    expect_equal(obtained, expect[, 1], tolerance = 1e-6)

    obtained <- coords(smooth.s100b, "best", ret = "all", drop = FALSE, transpose = TRUE)
    expect_equal(obtained, expect, tolerance = 1e-6)

    expect_warning(obtained <- coords(smooth.s100b, "best", ret = "all", as.list = TRUE), class = "deprecatedWarning")
    expect_equal(obtained, as.list(expect[, 1]), tolerance = 1e-6)
    expect_equal(names(obtained), rownames(expect))

    expect_warning(obtained <- coords(smooth.s100b, "best", ret = "all", as.list = TRUE, drop = FALSE), class = "deprecatedWarning")
    expect_equal(obtained[[1]], as.list(expect[, 1]), tolerance = 1e-6) # names
    expect_equal(names(obtained[[1]]), rownames(expect))

    expect_warning(obtained <- coords(smooth.s100b, "best", ret = reduced.cols, as.list = TRUE), class = "deprecatedWarning")
    expect_equal(obtained, as.list(expect[reduced.cols, 1]), tolerance = 1e-6)
    expect_equal(names(obtained), reduced.cols)

    expect_warning(obtained <- coords(smooth.s100b, "best", ret = reduced.cols, as.list = TRUE, drop = FALSE), class = "deprecatedWarning")
    expect_equal(obtained[[1]], as.list(expect[reduced.cols, 1]), tolerance = 1e-6) # names
    expect_equal(names(obtained[[1]]), reduced.cols)
  })
})


test_that("coords works with smooth.roc", {
  suppressWarnings({
    smooth.s100b <- smooth(r.s100b)
    expect <- structure(c(
      0.830159553263754, 0.551224218465366, 0.728952927363454,
      59.7714878349903, 22.60019295708, 18.39980704292, 12.2285121650097,
      0.764621948866816, 0.648895584198625, 0.351104415801375,
      0.169840446736245, 0.551224218465366, 0.830159553263754,
      0.448775781534634, 0.169840446736245, 0.448775781534634,
      0.271047072636546, 0.235378051133184, 0.351104415801375,
      0.648895584198625, 0.551224218465366, 3.24554150120314,
      0.540589793576766, 1.38138377172912, 0.230245479439589,
      0.691885006052366, 0.536390334394991,
      0.308218629399024, 1.78841953693767, 0.596085424924297,
      0.397125769041269, 6.00370473095559
    ), dim = c(
      32L,
      1L
    ), dimnames = list(c(
      "specificity", "sensitivity", "accuracy",
      "tn", "tp", "fn", "fp", "npv", "ppv", "fdr", "fpr", "tpr", "tnr",
      "fnr", "1-specificity", "1-sensitivity", "1-accuracy", "1-npv",
      "1-ppv", "precision", "recall", "lr_pos", "lr_neg", "youden",
      "closest.topleft", "precision.gain", "recall.gain",
      "rpp", "lift", "f1", "mcc", "dor"
    ), NULL))


    reduced.cols <- c("specificity", "sensitivity", "youden")

    obtained <- coords(smooth.s100b, "best", ret = reduced.cols)
    expect_equal(obtained, as.data.frame(t(expect[reduced.cols, , drop = FALSE])), tolerance = 1e-6)

    obtained <- coords(smooth.s100b, "best", ret = "all", drop = FALSE)
    expect_equal(obtained, as.data.frame(t(expect)), tolerance = 1e-6)

    # Without drop
    obtained <- coords(smooth.s100b, "best", ret = reduced.cols)
    expect_equivalent(obtained, as.data.frame(t(expect[reduced.cols, ])), tolerance = 1e-6)

    # drop = TRUE
    expect_warning(obtained <- coords(smooth.s100b, "best", ret = reduced.cols, drop = TRUE), class = "deprecatedWarning")
    expect_equal(obtained, as.list(expect[reduced.cols, ]), tolerance = 1e-6)

    # With as.matrix
    expect_warning(obtained <- coords(smooth.s100b, "best", ret = reduced.cols, as.matrix = TRUE), class = "deprecatedWarning")
    expect_equal(obtained, t(expect[reduced.cols, , drop = FALSE]), tolerance = 1e-6)

    # With matrix and drop = TRUE
    expect_warning(obtained <- coords(smooth.s100b, "best", ret = reduced.cols, as.matrix = TRUE, drop = TRUE), class = "deprecatedWarning")
    expect_equal(obtained, expect[reduced.cols, ], tolerance = 1e-6)

    # Default drop with numeric
    obtained <- coords(smooth.s100b, c(0.2, 0.5), input = "specificity", ret = "se")
    expect_is(obtained, "data.frame")

    # With numeric x
    obtained <- coords(smooth.s100b, c(0.2, 0.5, 0.6), input = "specificity")
    expect_is(obtained, "data.frame")
    expect_equal(dim(obtained), c(3, 2))
  })
})


test_that("coords works with smooth.roc and x = numeric", {
  smooth.s100b <- smooth(r.s100b)
  expect <- structure(list(
    specificity = c(0.5, 0.9), sensitivity = c(
      0.770066567571396,
      0.468075219364906
    ), accuracy = c(0.597988754605551, 0.743283929150099), tn = c(36, 64.8), tp = c(
      31.5727292704272,
      19.1910839939611
    ), fn = c(9.42727072957277, 21.8089160060389), fp = c(36, 7.2), npv = c(
      0.792475520140907,
      0.748190867502392
    ), ppv = c(0.467240699189056, 0.72718058865458), fdr = c(0.532759300810944, 0.27281941134542), fpr = c(
      0.5,
      0.1
    ), tpr = c(0.770066567571396, 0.468075219364906), tnr = c(0.5, 0.9), fnr = c(
      0.229933432428604,
      0.531924780635094
    ), "1-specificity" = c(0.5, 0.1), "1-sensitivity" = c(0.229933432428604, 0.531924780635094), "1-accuracy" = c(0.402011245394449, 0.256716070849901),
    "1-npv" = c(0.207524479859093, 0.251809132497608), "1-ppv" = c(
      0.532759300810944,
      0.27281941134542
    ), precision = c(
      0.467240699189056,
      0.72718058865458
    ), recall = c(0.770066567571396, 0.468075219364906), lr_pos = c(1.54013313514279, 4.68075219364906), lr_neg = c(
      0.459866864857208,
      0.591027534038994
    ), youden = c(1.2700665675714, 1.36807521936491), closest.topleft = c(0.3028693833484, 0.292943972253693),
    precision.gain = c(0.350705483063783, 0.786359123784245), recall.gain = c(0.829970133489309, 0.352878343771398),
    rpp = c(0.597988754605551, 0.233549415875762), lift = c(1.2877609514235, 2.0041806467797),
    f1 = c(0.58159594002261, 0.569543709837961), mcc = c(0.264840835025611, 0.418297087014471),
    dor = c(3.34908481745257, 7.91968550375563)
  ), class = "data.frame", row.names = c(NA, -2L))

  reduced.cols <- c("specificity", "sensitivity", "youden")

  obtained <- coords(smooth.s100b, c(0.5, 0.9), input = "sp", ret = "all")
  expect_equal(obtained, expect)

  obtained <- coords(smooth.s100b, c(0.5, 0.9), input = "spe", ret = reduced.cols)
  expect_equal(obtained, expect[, reduced.cols])

  obtained <- coords(smooth.s100b, 0.9, input = "specificity", ret = "all")
  expect_equivalent(obtained, expect[2, , drop = FALSE])

  obtained <- coords(smooth.s100b, 0.9, input = "specificity", ret = reduced.cols)
  expect_equivalent(obtained, expect[2, reduced.cols])

  obtained <- coords(smooth.s100b, 0.9, input = "specificity", ret = reduced.cols)
  expect_equivalent(obtained, expect[2, reduced.cols, drop = FALSE])
})


test_that("coords works with smooth.roc and x = numeric and input = 'se'", {
  smooth.s100b <- smooth(r.s100b)
  expect <- structure(list(
    specificity = c(0.876205532415737, 0.198027836062243), sensitivity = c(0.5, 0.9), accuracy = c(
      0.73970617994631,
      0.452725700853818
    ), tn = c(63.0867983339331, 14.2580041964815), tp = c(20.5, 36.9), fn = c(20.5, 4.1), fp = c(8.91320166606694, 57.7419958035185), npv = c(
      0.754745959785401,
      0.776664175684968
    ), ppv = c(0.696965948581184, 0.389890340822971), fdr = c(0.303034051418816, 0.610109659177029), fpr = c(
      0.123794467584263,
      0.801972163937757
    ), tpr = c(0.5, 0.9), tnr = c(
      0.876205532415737,
      0.198027836062243
    ), fnr = c(0.5, 0.1), "1-specificity" = c(
      0.123794467584263,
      0.801972163937757
    ), "1-sensitivity" = c(0.5, 0.1), "1-accuracy" = c(0.26029382005369, 0.547274299146182),
    "1-npv" = c(0.245254040214599, 0.223335824315032), "1-ppv" = c(
      0.303034051418816,
      0.610109659177029
    ), precision = c(0.696965948581184, 0.389890340822971), recall = c(0.5, 0.9), lr_pos = c(
      4.03895270731437,
      1.12223346453936
    ), lr_neg = c(0.570642368145609, 0.504979511913511), youden = c(1.37620553241574, 1.09802783606224), closest.topleft = c(
      0.265325070204471,
      0.653159351731009
    ),
    precision.gain = c(0.752411064831474, 0.108919817846936), recall.gain = c(0.430555555555556, 0.936728395061728),
    rpp = c(0.26029382005369, 0.837539785871845), lift = c(1.92090615096765, 1.07457581739014),
    f1 = c(0.582277172886437, 0.544079284316205), mcc = c(0.412233573336258, 0.127777066955171),
    dor = c(7.07790541462874, 2.22233464539364)
  ), class = "data.frame", row.names = c(
    NA,
    -2L
  ))

  reduced.cols <- c("specificity", "sensitivity", "youden")

  obtained <- coords(smooth.s100b, c(0.5, 0.9), input = "se", ret = "all")
  expect_equal(obtained, expect)

  obtained <- coords(smooth.s100b, c(0.5, 0.9), input = "se", ret = reduced.cols)
  expect_equal(obtained, expect[, reduced.cols])

  obtained <- coords(smooth.s100b, 0.9, input = "se", ret = "all")
  expect_equivalent(obtained, expect[2, , drop = FALSE])

  obtained <- coords(smooth.s100b, 0.9, input = "se", ret = reduced.cols)
  expect_equivalent(obtained, expect[2, reduced.cols, drop = FALSE])
})


test_that("coords with x = 'best' takes partial AUC into account", {
  # with sp
  obtained <- coords(r.s100b.partial1, "b", ret = "t")
  expect_equal(obtained$threshold, 0.475)

  # with se
  obtained <- coords(r.s100b.partial2, "b", ret = "t")
  expect_equal(obtained$threshold, 0.075)
})

test_that("coords with x = 'best' takes partial AUC into account with smooth.roc", {
  # with sp
  obtained <- coords(smooth(r.s100b.partial1), "b", ret = "sp")
  expect_equal(obtained$specificity, 0.9)

  obtained <- coords(smooth(r.s100b.partial1), "b", ret = c("se", "se", "youden"))
  expect_equivalent(as.vector(obtained), c(0.468075219364906, 0.468075219364906, 1.36807521936491))

  # with se
  obtained <- coords(smooth(r.s100b.partial2), "b", ret = "se")
  expect_equal(obtained$sensitivity, 0.9)

  obtained <- coords(smooth(r.s100b.partial2), "b", ret = c("se", "se", "youden"))
  expect_equivalent(as.vector(obtained), c(0.9, 0.9, 1.09802783606224))
})


test_that("coords with x = 'all' takes partial AUC into account", {
  # with sp
  obtained <- coords(r.s100b.partial1, "all", ret = c("t", "se", "sp"))
  expect_equal(dim(obtained), c(9, 3))
  expect_equivalent(obtained[1, ], c(NA, 0.3902439, 0.9))
  expect_equivalent(obtained[9, ], c(NA, 0.292682926, 0.99))

  # with se
  obtained <- coords(r.s100b.partial2, "all", ret = c("t", "se", "sp"))
  expect_equal(dim(obtained), c(7, 3))
  expect_equivalent(obtained[1, ], c(NA, 0.99, 0.0))
  expect_equivalent(obtained[7, ], c(NA, 0.9, 0.230555555555556))
})

test_that("coords with ignore.partial.auc = TRUE ignores partial AUC", {
  # with sp
  obtained <- coords(r.s100b.partial1, "all", ret = "t", ignore.partial.auc = TRUE)
  expect_equal(dim(obtained), c(51, 1))

  # with se
  obtained <- coords(r.s100b.partial2, "all", ret = "t", ignore.partial.auc = TRUE)
  expect_equal(dim(obtained), c(51, 1))

  # of an auc object
  expect_equal(
    coords(auc(r.s100b, partial.auc = c(1, 0.8)), "convex hull", ignore.partial.auc = TRUE),
    coords(r.s100b, "convex hull")
  )
})


test_that("coords with x = 'all' takes partial AUC into account with smooth.roc", {
  # with sp
  obtained <- coords(smooth(r.s100b.partial1), "all", ret = "sp")
  expect_equal(dim(obtained), c(125, 1))
  expect_equal(min(obtained), 0.9)
  expect_equal(max(obtained), 0.99)

  # with se
  obtained <- coords(smooth(r.s100b.partial2), "all", ret = "se")
  expect_equal(dim(obtained), c(48, 1))
  expect_equal(min(obtained), 0.9)
  expect_equal(max(obtained), 0.99)
})

test_that("coords with ignore.partial.auc = TRUE ignores partial AUC of smooth.roc", {
  # with sp
  obtained <- coords(smooth(r.s100b.partial1), "all", ret = "sp", ignore.partial.auc = TRUE)
  expect_equal(dim(obtained), c(514, 1))

  # with se
  obtained <- coords(smooth(r.s100b.partial2), "all", ret = "se", ignore.partial.auc = TRUE)
  expect_equal(dim(obtained), c(514, 1))
})


test_that("coords with x = 'local maximas' takes partial AUC into account", {
  # with sp
  obtained <- coords(r.s100b.partial1, "local maximas", ret = "t")
  expect_equal(obtained$threshold, c(0.435, 0.475, 0.485))

  # with se
  obtained <- coords(r.s100b.partial2, "local maximas", ret = "t")
  expect_equal(obtained$threshold, c(0.065, 0.075))
})

test_that("coords with x = 'convex hull' returns the points 'best' can return alone", {
  skip_on_cran()
  for (r in list(r.s100b, r.s100b.percent, r.wfns, r.ndka)) {
    hull <- coords(r, "convex hull", ret = "threshold")$threshold
    best <- lapply(10^seq(-3, 3, length.out = 200), function(w) {
      as.character(coords(r, "best", best.weights = c(w, 0.5), ret = "threshold")$threshold)
    })
    expect_setequal(as.character(hull), unlist(best))
  }
  expect_equal(coords(r.s100b, "convex hull", ret = "threshold")$threshold, c(-Inf, 0.065, 0.205, 0.51))
  expect_equal(coords(r.s100b, "conv"), coords(r.s100b, "convex hull"))
  # Mirrored predictor
  mirrored <- roc(aSAH$outcome, -aSAH$s100b, direction = ">", quiet = TRUE)
  expect_equal(coords(mirrored, "convex hull", ret = "threshold")$threshold, c(Inf, -0.065, -0.205, -0.51))
  # Fractional observation weights, in floating point
  halves <- roc(aSAH$outcome, aSAH$s100b, weights = rep(0.5, nrow(aSAH)), quiet = TRUE)
  expect_false(roc_utils_has_counts(halves))
  expect_equal(coords(halves, "convex hull"), coords(r.s100b, "convex hull"))
})

test_that("coords with x = 'convex hull' compares each threshold with all the others", {
  hull <- function(...) coords(roc(..., quiet = TRUE), "convex hull", ret = "threshold")$threshold
  # Local maximas under the hull (2.25) or collinear with it (2.5) are not reported
  expect_equal(hull(controls = 1:5, cases = c(0, 2.5), direction = "<"), c(-Inf, Inf))
  expect_equal(hull(controls = c(1, 2, 3, 5), cases = c(2, 3, 4, 5)), c(1.5, 3.5, Inf))
  # Every threshold at a vertex, as with "best": the empty level c is at the point of d
  pred <- ordered(c("a", "a", "b", "d", "d", "e", "e", "b", "d", "e"), levels = letters[1:5])
  r <- roc(c(0, 0, 0, 0, 1, 1, 1, 0, 1, 1), pred, quiet = TRUE)
  expect_equal(as.character(coords(r, "convex hull", ret = "threshold")$threshold), c("c", "d", "e"))
  # "local maximas" reports the point once, with its first threshold as in 1.19.1
  expect_equal(as.character(coords(r, "local maximas", ret = "threshold")$threshold), c("c", "e"))
  staircase <- list(controls = 1:10, cases = c(6.5, 8.5, 11, 12), direction = "<")
  expect_equal(do.call(hull, staircase), c(6.25, 10.5))
  # Within the partial AUC
  stairs <- do.call(roc, c(staircase, list(quiet = TRUE)))
  expect_equal(coords(auc(stairs, partial.auc = c(0.9, 0.5)), "convex hull", ret = "threshold")$threshold, c(6.25, 8.25, 9.5))
  expect_equal(coords(auc(r.s100b, partial.auc = c(1, 0.8)), "convex hull", ret = "threshold")$threshold, c(0.205, 0.51))
  expect_equal(coords(auc(r.s100b, partial.auc = c(1, 0.9), partial.auc.focus = "se"), "convex hull", ret = "threshold")$threshold, c(-Inf, 0.065, 0.075))
})

test_that("coords with x = 'convex hull' is not available on smoothed curves and in confint", {
  skip_on_cran()
  expect_error(coords(smooth(r.s100b), "convex hull"))
  expect_error(confint(r.s100b, "coords", x = "convex hull", boot.n = 2), "not available for confidence intervals")
})

test_that("the 'convex hull' thresholds can be marked, and their CIs computed", {
  hull <- coords(r.s100b, "convex hull", ret = "threshold")$threshold
  ci <- confint(r.s100b, "thresholds", thresholds = "convex hull", boot.n = 2)
  expect_equal(unique(ci$x), hull)
  pdf(NULL)
  on.exit(dev.off())
  expect_identical(plot(r.s100b, print.thres = "convex hull"), r.s100b)
  expect_identical(points(r.s100b, "convex hull"), r.s100b)
})

local.maximas <- function(...) coords(roc(..., quiet = TRUE), "local maximas", ret = "threshold")$threshold

test_that("local maximas are the points strictly better than their neighbours for some weighting", {
  # Points on straight segments are not reported: the flat bottom edge...
  expect_equal(local.maximas(controls = 1:5, cases = c(0, 2.5), direction = "<"), c(-Inf, 2.25, Inf))
  # ... the diagonal...
  expect_equal(local.maximas(controls = 1:3, cases = 1:3), c(-Inf, Inf))
  # ... and ties: 2.5 is collinear with its neighbours
  expect_equal(local.maximas(controls = c(1, 2, 3, 5), cases = c(2, 3, 4, 5)), c(1.5, 3.5, Inf))
  # Dents are not reported (2.5)
  expect_equal(local.maximas(controls = c(1, 2, 3, 3), cases = c(2, 2, 3, 4)), c(1.5, 3.5))
  # Corners of a staircase are, and the ends of a partial AUC window are
  # treated like the ends of the curve
  staircase <- list(controls = 1:10, cases = c(6.5, 8.5, 11, 12), direction = "<")
  expect_equal(do.call(local.maximas, staircase), c(6.25, 8.25, 10.5))
  expect_equal(do.call(local.maximas, c(staircase, list(partial.auc = c(0.9, 0.5)))), c(6.25, 8.25, 9.5))
  # A window with a single threshold reports it
  expect_equal(do.call(local.maximas, c(staircase, list(partial.auc = c(0.95, 0.85)))), 9.5)
  # The ends are dominated by the corner of a perfect separation
  expect_equal(local.maximas(controls = 1, cases = 2), 1.5)
})

test_that("local maximas of aSAH curves", {
  # wfns level 3 is a dent
  expect_equal(as.character(coords(r.wfns, "local maximas", ret = "threshold")$threshold), c("1", "2", "4", "5", "Inf"))
  expect_equal(coords(r.wfns.num, "local maximas", ret = "threshold")$threshold, c(-Inf, 1.5, 3.5, 4.5, Inf))
  # 0.325 is on a straight segment of s100b
  a <- auc(r.s100b, partial.auc = c(0.9, 0.8))
  expect_equal(coords(a, "local maximas", ret = "threshold")$threshold, c(0.205, 0.245, 0.29, 0.345, 0.395))
})

test_that("local maximas do not depend on the scale, or on which class is the case", {
  for (r in list(r.s100b, r.ndka, r.wfns.num)) {
    rp <- roc(controls = r$controls, cases = r$cases, percent = TRUE, quiet = TRUE)
    expect_identical(
      coords(rp, "local maximas", ret = "threshold"),
      coords(r, "local maximas", ret = "threshold")
    )
    mirror <- roc(controls = r$cases, cases = r$controls, quiet = TRUE)
    expect_identical(
      coords(mirror, "local maximas", ret = "threshold")$threshold,
      rev(coords(r, "local maximas", ret = "threshold")$threshold)
    )
  }
  expect_identical(
    coords(r.wfns.percent, "local maximas", ret = "threshold"),
    coords(r.wfns, "local maximas", ret = "threshold")
  )
  expect_identical(
    coords(r.s100b.percent.partial1, "local maximas", ret = "threshold"),
    coords(r.s100b.partial1, "local maximas", ret = "threshold")
  )
})

test_that("a partial AUC window that contains thresholds has local maximas", {
  skip_on_cran()
  set.seed(1)
  for (i in 1:200) {
    controls <- sample(1:6, sample(3:8, 1), replace = TRUE)
    cases <- sample(2:8, sample(3:8, 1), replace = TRUE)
    r <- roc(controls = controls, cases = cases, direction = "<", quiet = TRUE)
    low <- round(runif(1, 0, 0.8), 2)
    if (!any(r$specificities >= low & r$specificities <= low + 0.2)) next
    expect_gt(nrow(coords(auc(r, partial.auc = c(low + 0.2, low)), "local maximas")), 0)
  }
})

test_that("invalid best.weights", {
  skip_on_cran()
  expect_error(coords(r.s100b, "best", best.weights = 1))
  expect_error(coords(r.s100b, "best", best.weights = 0:1))
  expect_error(coords(r.s100b, "best", best.weights = c(0.1, 0.9)), NA)
  expect_error(coords(r.s100b, "best", best.weights = 1:3))
  # with smooth
  expect_error(coords(smooth(r.s100b), "best", best.weights = 1))
  expect_error(coords(smooth(r.s100b), "best", best.weights = 0:1))
  expect_error(coords(smooth(r.s100b), "best", best.weights = c(0.1, 0.9)), NA)
  expect_error(coords(smooth(r.s100b), "best", best.weights = 1:3))
})

test_that("invalid best.method", {
  skip_on_cran()
  expect_error(coords(r.s100b, "best", best.method = 1))
  expect_error(coords(r.s100b, "best", best.method = "1"))
  # with smooth
  expect_error(coords(smooth(r.s100b), "best", best.method = 1))
  expect_error(coords(smooth(r.s100b), "best", best.method = "1"))
})

test_that("invalid se/sp", {
  skip_on_cran()
  smooth.s100b <- smooth(r.s100b)
  for (inp in c("sens", "spec")) {
    for (r in list(r.s100b, smooth.s100b)) {
      expect_error(coords(r, x = -2, input = inp))
      expect_error(coords(r, x = 0, input = inp), NA)
      expect_error(coords(r, x = 1, input = inp), NA)
      expect_error(coords(r, x = 10, input = inp))
    }
  }
  smooth.s100b.percent <- smooth(r.s100b.percent)
  for (inp in c("sens", "spec")) {
    for (r in list(r.s100b.percent, smooth.s100b.percent)) {
      expect_error(coords(r, x = -2, input = inp))
      expect_error(coords(r, x = 0, input = inp), NA)
      expect_error(coords(r, x = 10, input = inp), NA)
      expect_error(coords(r, x = 100, input = inp), NA)
      expect_error(coords(r, x = 101, input = inp))
    }
  }
})

test_that("invalid x", {
  skip_on_cran()
  expect_error(coords(r.s100b.percent, x = list(1)))
  expect_error(coords(r.s100b, x = aSAH))
  expect_error(coords(smooth(r.s100b), x = mean))
  # character but invalid
  expect_error(coords(smooth(r.s100b), x = "c"))
  expect_error(coords(r.s100b, x = "z"))
})

test_that("Infinite values work with both directions", {
  # direction = >
  Data <- structure(list(Outcome = c(1L, 1L, 0L, 0L, 1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L, 0L, 1L, 1L, 1L, 1L, 0L, 1L, 1L, 1L, 1L, 0L, 1L, 1L, 0L, 1L, 0L, 1L, 1L, 1L, 1L), Value = c(72L, 65L, 271L, 73L, 87L, 114L, 111L, 47L, 88L, 44L, 121L, 207L, 33L, 138L, 284L, 62L, 120L, 116L, 202L, 172L, 117L, 69L, 102L, 150L, 131L, 77L, 124L, 46L, 579L, 117L, 96L, 83L, 102L)), class = "data.frame", row.names = c(NA, -33L))
  ROC <- roc(Outcome ~ Value, data = Data, direction = ">")
  co <- coords(ROC, x = c(-Inf, Inf))
  expect_equivalent(co, data.frame(threshold = c(-Inf, Inf), specificity = c(1, 0), sensitivity = c(0, 1)))

  # direction = <
  co <- coords(r.s100b, x = c(-Inf, Inf))
  expect_equivalent(co, data.frame(threshold = c(-Inf, Inf), specificity = c(0, 1), sensitivity = c(1, 0)))
})

test_that("Coords pick the right end of 'flat' bits of the curve, according to direction", {
  # expect_equal(r.s100b$sensitivities[2], 0.975609756097561) # tested elsewhere
  expect_equivalent(
    coords(r.s100b, 0.975609756097561, "se", "sp"),
    0.13888888888888889 # and not 0
  )
  expect_equivalent(
    coords(r.s100b, 1, "sp", "se"),
    0.2926829268292683 # and not 0
  )
})

test_that("coords with NA thresholds gives NA rows", {
  ret <- c("threshold", "specificity", "sensitivity")
  res <- coords(r.s100b, c(0.5, NA), input = "threshold", ret = ret)
  expect_identical(res[1, ], coords(r.s100b, 0.5, input = "threshold", ret = ret))
  expect_true(all(is.na(res[2, ])))
  expect_true(all(is.na(coords(r.s100b, NaN, input = "threshold", ret = ret))))
  r.rev <- roc(aSAH$outcome, aSAH$s100b, direction = ">", quiet = TRUE)
  expect_true(all(is.na(coords(r.rev, NA_real_, input = "threshold", ret = ret))))
  # Ordered predictor
  res <- coords(r.wfns, c("3", NA), input = "threshold", ret = ret)
  expect_identical(res$specificity[1], coords(r.wfns, "3", input = "threshold", ret = "specificity")$specificity)
  expect_true(all(is.na(res[2, ])))
  # ci.thresholds of an ordered curve, as of a numeric one
  set.seed(42)
  ci <- ci.thresholds(r.wfns, thresholds = c("3", NA), boot.n = 5)
  expect_true(all(is.na(ci$sensitivity[2, ])))
  expect_false(anyNA(ci$sensitivity[1, ]))
})

test_that("coords 'best' returns the right youden and closest.topleft with a specificity partial AUC", {
  resp <- c(0, 0, 0, 0, 0, 1, 1, 1, 1, 1)
  pred <- c(1, 2, 3, 4, 6, 5, 7, 8, 9, 10)
  r <- auc(roc(resp, pred, quiet = TRUE), partial.auc = c(1, 0.5))
  best.y <- coords(r, "best", ret = c("threshold", "youden"))
  expect_equal(best.y$threshold, c(4.5, 6.5))
  expect_equal(best.y$youden, c(1.8, 1.8))
  best.t <- coords(r, "best", ret = c("threshold", "closest.topleft"), best.method = "closest.topleft")
  expect_equal(best.t$threshold, c(4.5, 6.5))
  expect_equal(best.t$closest.topleft, c(0.04, 0.04))

  for (r in list(r.s100b.partial1, r.ndka.partial1, r.s100b.partial2)) {
    for (bm in c("youden", "closest.topleft")) {
      best <- coords(r, "best", ret = c("threshold", bm), best.method = bm)
      expect_equal(best[[bm]], coords(r, best$threshold, ret = bm)[[bm]])
    }
  }
})

test_that("coords 'best' closest.topleft is on the percent scale for percent curves", {
  resp <- c(0, 0, 0, 0, 0, 1, 1, 1, 1, 1)
  pred <- c(1, 2, 3, 4, 6, 5, 7, 8, 9, 10)
  rp <- roc(resp, pred, percent = TRUE, quiet = TRUE)
  best <- coords(rp, "best", ret = c("threshold", "closest.topleft"), best.method = "closest.topleft")
  expect_equal(best$closest.topleft, c(4, 4))

  for (r in list(r.s100b.percent, smooth(r.s100b.percent))) {
    best <- coords(r, "best", ret = "closest.topleft", best.method = "closest.topleft")
    # Requesting another column goes through roc_utils_calc_coords
    best.acc <- coords(r, "best", ret = c("closest.topleft", "accuracy"), best.method = "closest.topleft")
    expect_identical(best$closest.topleft, best.acc$closest.topleft)
  }
  # The same for youden on a partial AUC curve
  r <- auc(r.s100b, partial.auc = c(1, 0.9))
  best <- coords(r, "best", ret = "youden")
  expect_identical(best$youden, coords(r, "best", ret = c("youden", "accuracy"))$youden)
  expect_equal(best$youden, 1.299797, tolerance = 1e-6)
  expect_equal(
    coords(r.s100b.percent, "best", ret = "closest.topleft", best.method = "closest.topleft")$closest.topleft,
    100 * coords(r.s100b, "best", ret = "closest.topleft", best.method = "closest.topleft")$closest.topleft
  )
})

test_that("Coords pick the upper-left end of flat bits with complementary inputs", {
  resp <- c(0, 0, 0, 0, 0, 1, 1, 1, 1, 1)
  pred <- c(1, 2, 3, 4, 6, 5, 7, 8, 9, 10)
  r <- roc(resp, pred, quiet = TRUE)
  for (inp in c("fpr", "1-specificity", "fp")) {
    expect_equal(coords(r, 0, input = inp, ret = c("specificity", "sensitivity")), coords(r, 1, input = "specificity", ret = c("specificity", "sensitivity")), ignore_attr = TRUE, info = inp)
  }
  for (inp in c("fnr", "1-sensitivity", "fn")) {
    expect_equal(coords(r, 0, input = inp, ret = c("specificity", "sensitivity")), coords(r, 1, input = "sensitivity", ret = c("specificity", "sensitivity")), ignore_attr = TRUE, info = inp)
  }
  expect_equal(coords(r, 0, input = "fpr", ret = "sensitivity")$sensitivity, 0.8)
  expect_equal(coords(r, 0, input = "fnr", ret = "specificity")$specificity, 0.8)

  # Every point of a curve with ties
  for (sp in unique(r.wfns$specificities)) {
    expect_equal(
      coords(r.wfns, 1 - sp, input = "fpr", ret = c("specificity", "sensitivity")),
      coords(r.wfns, sp, input = "specificity", ret = c("specificity", "sensitivity")),
      ignore_attr = TRUE
    )
  }
  for (se in unique(r.wfns$sensitivities)) {
    expect_equal(
      coords(r.wfns, 1 - se, input = "fnr", ret = c("specificity", "sensitivity")),
      coords(r.wfns, se, input = "sensitivity", ret = c("specificity", "sensitivity")),
      ignore_attr = TRUE
    )
  }
})

test_that("coords returns the threshold of exact points with any numeric input", {
  skip_on_cran()
  resp <- c(0, 0, 0, 0, 0, 1, 1, 1, 1, 1)
  pred <- c(1, 2, 3, 4, 6, 5, 7, 8, 9, 10)
  r <- roc(resp, pred, quiet = TRUE)
  expect_equal(coords(r, 3, input = "tn")$threshold, 3.5)
  expect_equal(coords(r, 0.4, input = "fpr")$threshold, 3.5)
  expect_equal(coords(r, 2, input = "fp")$threshold, 3.5)
  expect_equal(coords(r, 3, input = "tp")$threshold, 7.5)
  expect_equal(coords(r, 0.4, input = "fnr")$threshold, 7.5)
  # Interpolated: still NA
  expect_true(is.na(coords(r, 2.5, input = "tn")$threshold))

  # All the points of a curve
  co <- coords(r.s100b, "all", ret = c("threshold", "tn", "tp"))
  for (inp in c("tn", "tp")) {
    for (i in seq_len(nrow(co))) {
      res <- coords(r.s100b, co[[inp]][i], input = inp, ret = c("threshold", "tn", "tp"))
      expect_equal(res[[inp]], co[[inp]][i])
      # The point is either this one, or another one with the same value of 'inp'
      expect_true(res$threshold %in% co$threshold[co[[inp]] == co[[inp]][i]])
    }
  }

  # Ordered predictor
  co <- coords(r.wfns, "all", ret = c("threshold", "tn"))
  expect_equal(coords(r.wfns, co$tn[3], input = "tn", ret = "threshold")$threshold, co$threshold[3])
})

test_that("coords interpolate = 'nearest' moves the input to the nearest point of the curve", {
  ret <- c("threshold", "specificity", "sensitivity")
  # s100b has 72 controls: specificities 67/72 and 69/72 around 0.94 and 0.95
  expect_equal(coords(r.s100b, c(0.94, 0.95), input = "specificity", ret = ret, interpolate = "nearest")$specificity, c(67, 69) / 72)
  # Exact points and NA are the same as with the default
  expect_identical(
    coords(r.s100b, c(69 / 72, NA), input = "specificity", ret = ret, interpolate = "nearest"),
    coords(r.s100b, c(69 / 72, NA), input = "specificity", ret = ret)
  )
  # The point is real: its threshold gives back the same coordinates
  co <- coords(r.s100b, c(0.91, 0.5), input = "sensitivity", ret = "all", interpolate = "nearest")
  expect_equal(coords(r.s100b, co$threshold, ret = "all"), co, ignore_attr = TRUE)

  # Exactly between two points, the one on the better side
  # Counts: tp 7, fp 4 and fn 34
  expect_equal(coords(r.s100b, 7, input = "tp", ret = "tp", interpolate = "nearest")$tp, 8)
  expect_equal(coords(r.s100b, 4, input = "fp", ret = "fp", interpolate = "nearest")$fp, 3)
  expect_equal(coords(r.s100b, 34, input = "fn", ret = "fn", interpolate = "nearest")$fn, 33)
  expect_equal(coords(r.s100b, 34.4, input = "fn", ret = "fn", interpolate = "nearest")$fn, 35)
  # Rates: a typed midpoint
  for (percent in c(FALSE, TRUE)) {
    r <- roc(controls = 1:30, cases = 1:30 + 0.5, direction = "<", percent = percent, quiet = TRUE)
    scale <- if (percent) 100 else 1
    mids <- scale * seq(1, 59, 2) / 60 # one rounding, as typed decimals
    expect_equal(coords(r, mids, input = "specificity", ret = "specificity", interpolate = "nearest")$specificity, scale * (1:30) / 30)
    expect_equal(coords(r, mids, input = "fpr", ret = "fpr", interpolate = "nearest")$fpr, scale * (0:29) / 30)
    expect_equal(coords(r, mids, input = "sensitivity", ret = "sensitivity", interpolate = "nearest")$sensitivity, scale * (1:30) / 30)
    expect_equal(coords(r, mids, input = "1-sensitivity", ret = "1-sensitivity", interpolate = "nearest")$`1-sensitivity`, scale * (0:29) / 30)
  }
  expect_equal(coords(r.s100b, 68 / 72, input = "specificity", ret = "specificity", interpolate = "nearest")$specificity, 69 / 72)
  expect_equal(coords(r.s100b.percent, 3700 / 72, input = "specificity", ret = "specificity", interpolate = "nearest")$specificity, 3900 / 72)

  # Smoothed curve: a point of the smoothed curve
  s <- smooth(r.s100b)
  expect_true(coords(s, 0.91, input = "specificity", ret = "sensitivity", interpolate = "nearest")$sensitivity %in% s$sensitivities)
})

test_that("coords interpolate = 'conservative' returns the best point that meets the input", {
  skip_slow()
  ret <- c("threshold", "specificity", "sensitivity")
  expect_equal(coords(r.s100b, c(0.9, 0.91, 0.95), input = "specificity", ret = "threshold", interpolate = "conservative")$threshold, c(0.435, 0.475, 0.475))
  # The upper-left end of a flat bit, including from an exact point
  expect_equal(coords(r.s100b, c(0.01, 1 / 41), input = "sensitivity", ret = "threshold", interpolate = "conservative")$threshold, c(0.51, 0.51))
  expect_identical(
    coords(r.s100b, NA_real_, input = "specificity", ret = ret, interpolate = "conservative"),
    coords(r.s100b, NA_real_, input = "specificity", ret = ret)
  )

  # Among the points on the better side of x, the best other coordinate, then
  # the best input coordinate
  check_conservative <- function(r) {
    all <- coords(r, "all", ret = "all")
    for (inp in names(pROC:::coord.higher.is.better)) {
      higher <- pROC:::coord.higher.is.better[[inp]]
      other <- if (pROC:::coord.class[[inp]] == "cases") "specificity" else "sensitivity"
      values <- sort(unique(all[[inp]]))
      for (value in c(values, (values[-1] + values[-length(values)]) / 2)) {
        meets <- all[if (higher) all[[inp]] >= value else all[[inp]] <= value, ]
        meets <- meets[meets[[other]] == max(meets[[other]]), ]
        expected <- meets[which.max(if (higher) meets[[inp]] else -meets[[inp]]), c("threshold", inp)]
        res <- coords(r, value, input = inp, ret = c("threshold", inp), interpolate = "conservative")
        expect_identical(as.list(res), as.list(expected), info = paste(inp, value))
      }
    }
  }
  check_conservative(r.s100b)
  check_conservative(r.s100b.percent)
  check_conservative(r.wfns)
  check_conservative(roc(aSAH$outcome, aSAH$s100b, direction = ">", quiet = TRUE))

  # Smoothed curve: meets x
  expect_gt(coords(smooth(r.s100b), 0.91, input = "specificity", ret = "specificity", interpolate = "conservative")$specificity, 0.91)
})

test_that("coords interpolate is checked and passed on", {
  ret <- c("threshold", "specificity", "sensitivity")
  expect_identical(
    coords(r.s100b, 0.91, input = "specificity", ret = ret),
    coords(r.s100b, 0.91, input = "specificity", ret = ret, interpolate = "linear")
  )
  expect_error(coords(smooth(r.s100b), "best", interpolate = "bogus"))
  expect_identical(
    coords(auc(r.s100b), 0.91, input = "specificity", interpolate = "conservative"),
    coords(r.s100b, 0.91, input = "specificity", interpolate = "conservative")
  )
})

test_that("coords.auc passes its arguments", {
  a <- auc(r.s100b)
  expect_equal(coords(a, "best", ret = "threshold"), coords(r.s100b, "best", ret = "threshold"))
  expect_equal(
    coords(a, x = 0.9, input = "specificity", ret = "sensitivity"),
    coords(r.s100b, x = 0.9, input = "specificity", ret = "sensitivity")
  )
  # Partial AUC is taken into account
  a.partial <- auc(r.s100b, partial.auc = c(1, 0.9))
  expect_equal(coords(a.partial, "best", ret = "threshold"), coords(r.s100b.partial, "best", ret = "threshold"))
  # Without arguments: unchanged
  expect_equal(coords(a), coords(r.s100b))
  # Smoothed curve
  s <- smooth(r.s100b)
  expect_equal(coords(auc(s), "best", ret = "specificity"), coords(s, "best", ret = "specificity"))
})

test_that("coords on smoothed curves with numeric x honour drop and transpose", {
  s <- smooth(r.s100b)
  expected <- coords(s, c(0.5, 0.9), input = "specificity", transpose = FALSE)
  expect_s3_class(expected, "data.frame")
  expect_warning(res <- coords(s, c(0.5, 0.9), input = "specificity", transpose = TRUE), class = "deprecatedWarning")
  expect_equal(res, t(expected))
  expect_warning(res <- coords(s, 0.5, input = "specificity", drop = TRUE), class = "deprecatedWarning")
  expect_identical(res, expected[1, , drop = TRUE])
})

test_that("coords as.list on smoothed curves with one numeric x returns a flat list", {
  s <- smooth(r.s100b)
  expect_warning(res <- coords(s, 0.5, input = "specificity", as.list = TRUE), class = "deprecatedWarning")
  expect_equal(names(res), c("specificity", "sensitivity"))
  expect_equal(res$specificity, 0.5)
})

test_that("coords on smoothed curves give each deprecation warning once", {
  s <- smooth(r.s100b)
  once <- function(expr) {
    n <- 0
    withCallingHandlers(expr, deprecatedWarning = function(w) {
      n <<- n + 1
      invokeRestart("muffleWarning")
    })
    expect_identical(n, 1)
  }
  once(coords(s, 0.5, input = "specificity", transpose = TRUE))
  once(coords(s, 0.5, input = "specificity", as.list = TRUE))
  once(coords(s, "best", as.list = TRUE))
  once(coords(s, "best", transpose = TRUE))
})

test_that("deprecated coords forms keep numeric coordinates on ordered curves", {
  r <- roc(aSAH$outcome, aSAH$wfns, quiet = TRUE)
  expect_warning(best <- coords(r, "best", as.list = TRUE), class = "deprecatedWarning")
  expect_type(best$specificity, "double")
  expect_type(best$sensitivity, "double")
  expect_equal(best$specificity, coords(r, "best")$specificity)
  # unchanged on numeric curves
  expect_warning(res <- coords(r.s100b, c(0.1, 0.5), input = "threshold", as.list = TRUE), class = "deprecatedWarning")
  expect_identical(res, apply(t(coords(r.s100b, c(0.1, 0.5), input = "threshold")), 2, as.list))
})

test_that("coords keeps the names of threshold x as row names whatever ret", {
  r <- roc(c(0, 0, 0, 1, 1, 1), c(1, 2, 3, 2.5, 4, 5), quiet = TRUE)
  x <- c(low = 1.5, high = 3.5)
  expect_equal(rownames(coords(r, x, input = "threshold", ret = c("threshold", "sensitivity"))), c("low", "high"))
  expect_equal(rownames(coords(r, x, input = "threshold", ret = c("threshold", "accuracy"))), c("low", "high"))
  expect_equal(rownames(coords(r, x, input = "threshold", ret = "all")), c("low", "high"))
  expect_equal(rownames(coords(r, x, input = "threshold", ret = c("threshold", "accuracy"), best.weights = c(2, 0.3))), c("low", "high"))
})

test_that("coords stops on unknown, misspelt or ambiguous 'ret' elements", {
  skip_on_cran()
  expect_error(
    coords(r.s100b, "best", ret = c("threshold", "specifcity", "sensitivity")),
    "Invalid or ambiguous coordinate(s) in 'ret': 'specifcity'.",
    fixed = TRUE
  )
  expect_error(
    coords(r.s100b, 0.9, input = "specificity", ret = c("sensitivity", "ppv", "npV")),
    "Invalid or ambiguous coordinate(s) in 'ret': 'npV'.",
    fixed = TRUE
  )
  expect_error(
    coords(smooth(r.s100b), "best", ret = c("threshold", "sensitivity")),
    "Invalid or ambiguous coordinate(s) in 'ret': 'threshold'.",
    fixed = TRUE
  )
  expect_error(
    coords(r.wfns, "best", ret = c("threshold", "prec", "rec")),
    "Invalid or ambiguous coordinate(s) in 'ret': 'prec', 'rec'.",
    fixed = TRUE
  )
  # nothing matches: a clear error, naming the calling function
  expect_error(coords(r.s100b, "best", ret = c("bogus", "x")), "Invalid or ambiguous coordinate(s) in 'ret': 'bogus', 'x'.", fixed = TRUE)
  expect_error(coords(smooth(r.s100b), "best", ret = "threshold"), "Invalid or ambiguous coordinate(s) in 'ret': 'threshold'.", fixed = TRUE)
  e <- tryCatch(coords(r.s100b, "best", ret = "specifcity"), error = identity)
  expect_identical(e$call[[1]], as.name("coords.roc"))
  e <- tryCatch(coords(r.s100b, "best", ret = c("specifcity", "se")), error = identity)
  expect_identical(e$call[[1]], as.name("coords.roc"))
  # valid, abbreviated and alias elements don't warn
  expect_no_warning(coords(r.s100b, "best", ret = c("t", "se", "sp", "npe", "topleft")))
  expect_no_warning(coords(r.s100b, "best", ret = "all"))
})

test_that("coords of a smoothed curve with numeric x uses best.weights", {
  s <- smooth(r.s100b)
  w <- c(2, 0.2) # r = (1 - 0.2) / (2 * 0.2) = 2
  res <- coords(s, 0.9, input = "specificity", ret = c("se", "sp", "youden", "closest.topleft"), best.weights = w)
  expect_equal(res$youden, res$sensitivity + 2 * res$specificity)
  expect_equal(res$closest.topleft, (1 - res$sensitivity)^2 + 2 * (1 - res$specificity)^2)
})

test_that("coords with NA in a numeric non-threshold x gives NA rows", {
  res <- coords(r.s100b, c(0.5, NA), input = "sensitivity")
  expect_identical(res[1, ], coords(r.s100b, 0.5, input = "sensitivity"))
  expect_true(all(is.na(res[2, ])))
  expect_true(all(is.na(coords(r.s100b, NaN, input = "specificity"))))
  res <- coords(r.s100b, c(NA, 0.5), input = "fpr", ret = "all")
  expect_true(all(is.na(res[1, ])))
  expect_false(anyNA(res[2, colnames(res) != "threshold"]))
  s <- smooth(r.s100b)
  res <- coords(s, c(0.5, NA), input = "specificity")
  expect_identical(res[1, ], coords(s, 0.5, input = "specificity"))
  expect_true(all(is.na(res[2, ])))
})

test_that("coords rejects an invalid best.weights cost or prevalence", {
  skip_on_cran()
  r <- roc(c(0, 0, 0, 1, 1, 1), c(1, 2, 3, 2, 3, 4), quiet = TRUE)
  cost.msg <- "cost ('best.weights[1]') must not be negative."
  prev.msg <- "prevalence ('best.weights[2]') must be in the interval ]0,1[."
  expect_error(coords(r, "best", best.weights = c(-1, 0.5)), cost.msg, fixed = TRUE)
  expect_error(coords(r, "best", best.weights = c(1, NA)), prev.msg, fixed = TRUE)
  expect_error(coords(smooth(r.s100b), "best", best.weights = c(-1, 0.5)), cost.msg, fixed = TRUE)
  # also when the coordinates asked for do not use the weights
  expect_error(coords(r, "all", ret = "ppv", best.weights = c(-1, 0.5)), cost.msg, fixed = TRUE)
  expect_error(coords(r, 0.5, input = "tpr", best.weights = c(-1, 0.5)), cost.msg, fixed = TRUE)
  expect_error(coords(smooth(r.s100b), "all", ret = c("ppv", "npv"), best.weights = c(-1, 0.5)), cost.msg, fixed = TRUE)
  expect_error(coords(r, 2.5, ret = "sensitivity", best.weights = c(-1, 0.5)), cost.msg, fixed = TRUE)
  expect_error(coords(smooth(r.s100b), 0.5, input = "specificity", best.weights = c(-1, 0.5)), cost.msg, fixed = TRUE)
  expect_error(confint(r, "coords", x = 2.5, ret = "sensitivity", best.weights = c(-1, 0.5), boot.n = 10), cost.msg, fixed = TRUE)
  expect_error(confint(r, "thresholds", thresholds = 2.5, best.weights = c(-1, 0.5), boot.n = 10), cost.msg, fixed = TRUE)
  # A zero cost gives NA rows, and an infinite r for youden and closest.topleft
  expect_true(all(is.na(coords(r, "best", best.weights = c(0, 0.5)))))
  expect_equal(nrow(coords(r, "best", best.weights = c(0, 0.5))), 5)
  expect_equal(
    unlist(coords(r, 0.5, input = "specificity", ret = c("youden", "closest.topleft"), best.weights = c(0, 0.5))),
    c(youden = Inf, closest.topleft = Inf)
  )
  # An infinite cost is valid: maximize the sensitivity
  expect_true(all(coords(r, "best", best.weights = c(Inf, 0.5))$sensitivity == 1))
  # A NA cost gives NA
  expect_true(all(is.na(coords(r, "best", best.weights = c(NA, 0.5)))))
  expect_true(all(is.na(coords(r, 0.5, input = "specificity", ret = c("youden", "closest.topleft"), best.weights = c(NA, 0.5)))))
})

test_that("coords and confint reject an invalid best.method whatever the coordinates asked for", {
  skip_on_cran()
  r <- roc(c(0, 0, 0, 1, 1, 1), c(1, 2, 3, 2, 3, 4), quiet = TRUE)
  msg <- "should be one of"
  expect_error(coords(r, 2.5, ret = "sensitivity", best.method = "bogus"), msg)
  expect_error(coords(smooth(r.s100b), 0.5, input = "specificity", best.method = "bogus"), msg)
  expect_error(confint(r, "coords", x = 2.5, ret = "sensitivity", best.method = "bogus", boot.n = 10), msg)
  expect_error(confint(r, "thresholds", thresholds = 2.5, best.method = "bogus", boot.n = 10), msg)
  # "topleft" is still an alias of "closest.topleft"
  expect_identical(coords(r, "best", best.method = "topleft"), coords(r, "best", best.method = "closest.topleft"))
})

test_that("coords 'best' with no point in the partial AUC window gives only pROC's warning", {
  # specificities 0, 0.5, 0.5, 1, 1: none in [0.6, 0.8]
  r <- roc(controls = c(1, 3), cases = c(2, 4), quiet = TRUE)
  w <- capture_warnings(co <- coords(auc(r, partial.auc = c(0.8, 0.6)), "best"))
  expect_null(co)
  expect_length(w, 1)
  expect_match(w, "No coordinates found")
  # smoothed curve without parameters, with no point in a narrow window
  r2 <- roc(controls = c(1, 3, 5, 2, 4), cases = c(2, 4, 6, 7, 5), quiet = TRUE)
  s <- auc(smooth(r2, method = "density", n = 10), partial.auc = c(0.80001, 0.8))
  w <- capture_warnings(co <- coords(s, "best"))
  expect_null(co)
  expect_length(w, 1)
  expect_match(w, "No coordinates found")
})

# Percent curves store 100 * k / n, one rounding, so that typed values match
# the points they denote, as on fraction curves (C1-C13 in the cluster C
# decision on PR #148)
exact.controls <- c(1:23, 30:46)
exact.cases <- c(23.6, 23.7, 23.8, 50:55)
tsp <- c("threshold", "specificity", "sensitivity")

test_that("C1: coords finds a typed specificity on percent as on fraction curves", {
  r <- roc(controls = exact.controls, cases = exact.cases, quiet = TRUE)
  rp <- roc(controls = exact.controls, cases = exact.cases, percent = TRUE, quiet = TRUE)
  f <- coords(r, 0.575, input = "specificity", ret = tsp)
  p <- coords(rp, 57.5, input = "specificity", ret = tsp)
  expect_identical(p$threshold, f$threshold)
  expect_identical(f$threshold, 23.3)
  expect_identical(p$specificity, 57.5)
  expect_identical(p$sensitivity, 100)
})

test_that("C2: ci.se at a typed specificity is the same on percent and fraction curves", {
  r <- roc(controls = exact.controls, cases = exact.cases, quiet = TRUE)
  rp <- roc(controls = exact.controls, cases = exact.cases, percent = TRUE, quiet = TRUE)
  set.seed(42)
  f <- ci.se(r, specificities = 0.575, boot.n = 100)
  set.seed(42)
  p <- ci.se(rp, specificities = 57.5, boot.n = 100)
  expect_equal(as.numeric(p), 100 * as.numeric(f))
})

test_that("C3: coords finds a typed count on percent curves", {
  rp2 <- roc(c(0, 0, 0, 0, 0, 1, 1, 1), c(1, 2, 3, 4, 5, 3.5, 6, 7), percent = TRUE, quiet = TRUE)
  p <- coords(rp2, 2, input = "tp", ret = tsp)
  expect_identical(p$threshold, 5.5)
  expect_identical(p$specificity, 100)
  expect_identical(p$sensitivity, 100 * 2 / 3)
})

test_that("C4: an fpr input finds the point of the equivalent specificity", {
  r4 <- roc(controls = c(1, 2, 5), cases = c(3, 4, 6), quiet = TRUE)
  expect_identical(coords(r4, 1 / 3, input = "fpr", ret = tsp), coords(r4, 2 / 3, input = "specificity", ret = tsp))
})

test_that("C5: counts derived from a fraction curve are integers and find their threshold", {
  r3 <- roc(c(rep(0, 5), rep(1, 22)), c(1:5, 0.5 + 0:6, 10 + 1:15), quiet = TRUE)
  expect_identical(coords(r3, 15, input = "tp", ret = "threshold")$threshold, 8.75)
})

test_that("C6: the counts of every point are integers", {
  r3 <- roc(c(rep(0, 5), rep(1, 22)), c(1:5, 0.5 + 0:6, 10 + 1:15), quiet = TRUE)
  rp2 <- roc(c(0, 0, 0, 0, 0, 1, 1, 1), c(1, 2, 3, 4, 5, 3.5, 6, 7), percent = TRUE, quiet = TRUE)
  for (r in list(r3, rp2)) {
    co <- coords(r, "all", ret = c("tp", "tn", "fp", "fn"))
    expect_identical(as.matrix(co), round(as.matrix(co)))
  }
})

test_that("C7: a percent partial AUC window ending on a curve point keeps the point", {
  args <- list(controls = c(43.3, 43.6, 80, 120), cases = 1:100, direction = "<", quiet = TRUE)
  rp <- auc(do.call(roc, c(args, percent = TRUE)), partial.auc = c(100, 57), partial.auc.focus = "se")
  r <- auc(do.call(roc, args), partial.auc = c(1, 0.57), partial.auc.focus = "se")
  p <- coords(rp, "all", ret = tsp)
  f <- coords(r, "all", ret = tsp)
  expect_identical(p$threshold, f$threshold)
  expect_identical(tail(p$sensitivity, 3), c(57, 57, 57))
})

test_that("C8: best in a percent window ending on a curve point", {
  args <- list(controls = 1:40, cases = c(rep(23.5, 8), 30, 31), direction = "<", quiet = TRUE)
  p <- coords(auc(do.call(roc, c(args, percent = TRUE)), partial.auc = c(100, 57.5)), "best", ret = tsp)
  f <- coords(auc(do.call(roc, args), partial.auc = c(1, 0.575)), "best", ret = tsp)
  expect_identical(p$threshold, f$threshold)
  expect_identical(p$threshold, 23.25)
  expect_identical(p$specificity, 57.5)
})

test_that("C11: a bootstrap roc.test of two perfect percent curves", {
  y <- c(0, 0, 0, 0, 0, 0, 1, 1)
  x1 <- c(-1, 0, 0, 1, -1, 1, 2, 2)
  x2 <- c(1, 1, 0, 0, 0, 0, 2.5, 1.5)
  p <- lapply(c(FALSE, TRUE), function(pc) {
    s <- if (pc) 100 else 1
    a <- auc(roc(y, x1, percent = pc, quiet = TRUE), partial.auc = c(1, .2) * s)
    b <- auc(roc(y, x2, percent = pc, quiet = TRUE), partial.auc = c(1, .2) * s)
    set.seed(42)
    expect_warning(t <- roc.test(a, b, method = "bootstrap", boot.n = 20), "AUC == 1")
    t$p.value
  })
  expect_identical(p[[2]], p[[1]])
  expect_identical(p[[1]], 1)
})

test_that("percent curves store 100 * k / n, and fraction curves k / n", {
  for (marker in c("s100b", "ndka", "wfns")) {
    rf <- roc(aSAH$outcome, aSAH[[marker]], quiet = TRUE)
    rp <- roc(aSAH$outcome, aSAH[[marker]], percent = TRUE, quiet = TRUE)
    n1 <- length(rp$cases)
    n0 <- length(rp$controls)
    tp <- round(rp$sensitivities * n1 / 100)
    tn <- round(rp$specificities * n0 / 100)
    expect_identical(rp$sensitivities, 100 * tp / n1)
    expect_identical(rp$specificities, 100 * tn / n0)
    expect_identical(rf$sensitivities, tp / n1)
    expect_identical(rf$specificities, tn / n0)
  }
})

# "best" is selected on the counts with the default best.weights (step 2 of
# the cluster C decision on PR #148)
test_that("best returns every exactly tied threshold, on fraction and percent curves", {
  co <- c(1, 1, 5, 2, 4, 1, 1)
  ca <- c(1, 5, 2, 5, 3, 4, 3)
  # 1.5 and 2.5 both have tp * n0 + tn * n1 = 70; se + sp rounds differently
  for (percent in c(FALSE, TRUE)) {
    r <- roc(controls = co, cases = ca, direction = "<", percent = percent, quiet = TRUE)
    expect_identical(coords(r, "best", ret = "threshold")$threshold, c(1.5, 2.5))
  }
})

test_that("the count criterion orders the thresholds as roc_utils_optim_crit", {
  set.seed(42)
  for (i in 1:20) {
    r <- roc(controls = rnorm(sample(5:30, 1)), cases = rnorm(sample(5:30, 1), 1), quiet = TRUE)
    for (method in c("youden", "closest.topleft")) {
      counts <- pROC:::roc_utils_optim_crit_counts(r, c(1, 0.5), method)
      crit <- pROC:::roc_utils_optim_crit(r$sensitivities, r$specificities, 1, c(1, 0.5), method)
      # Wherever the counts differ, the floating-point criterion orders the
      # two thresholds the same way (it can miss exact ties, not invert them)
      d.counts <- sign(outer(counts, counts, "-"))
      d.crit <- sign(outer(crit, crit, "-"))
      expect_identical(d.crit[d.counts != 0], d.counts[d.counts != 0])
    }
  }
  # Only with the default weights, and not on smoothed curves
  expect_null(pROC:::roc_utils_optim_crit_counts(r.s100b, c(1, 0.4), "youden"))
  expect_null(pROC:::roc_utils_optim_crit_counts(smooth(r.s100b), c(1, 0.5), "youden"))
})

test_that("best with other best.weights is selected on roc_utils_optim_crit", {
  co <- c(1, 1, 5, 2, 4, 1, 1)
  ca <- c(1, 5, 2, 5, 3, 4, 3)
  for (percent in c(FALSE, TRUE)) {
    r <- roc(controls = co, cases = ca, direction = "<", percent = percent, quiet = TRUE)
    for (method in c("youden", "closest.topleft")) {
      crit <- pROC:::roc_utils_optim_crit(r$sensitivities, r$specificities, ifelse(percent, 100, 1), c(1, 0.4), method)
      expect_identical(
        coords(r, "best", best.method = method, best.weights = c(1, 0.4), ret = "threshold")$threshold,
        r$thresholds[crit == max(crit)]
      )
    }
  }
})

test_that("coords 'precision-recall' gives Table 1 of Davis and Goadrich (2006)", {
  # 20 positives and 2000 negatives, A: TP = 5, FP = 5; B: TP = 10, FP = 30
  response <- rep(c(1, 0, 1, 0, 1, 0), c(5, 5, 5, 25, 10, 1970))
  predictor <- rep(c(3, 3, 2, 2, 1, 1), c(5, 5, 5, 25, 10, 1970))
  for (percent in c(FALSE, TRUE)) {
    r <- roc(response, predictor, percent = percent, quiet = TRUE)
    obtained <- coords(r, "precision-recall", ret = c("threshold", "tp", "fp", "recall", "precision"))
    a.to.b <- obtained[obtained$tp >= 5 & obtained$tp <= 10, ]
    scale <- ifelse(percent, 100, 1)
    expect_equal(a.to.b$threshold, c(1.5, NA, NA, NA, NA, 2.5))
    expect_equal(a.to.b$tp, 10:5)
    expect_equal(a.to.b$fp, c(30, 25, 20, 15, 10, 5))
    expect_equal(a.to.b$recall, scale * c(0.50, 0.45, 0.40, 0.35, 0.30, 0.25))
    expect_equal(a.to.b$precision, scale * c(10 / 40, 9 / 34, 8 / 28, 7 / 22, 6 / 16, 5 / 10))
    # The points of "all" are kept
    expect_equal(
      obtained[!is.na(obtained$threshold), -5],
      coords(r, "all", ret = c("threshold", "tp", "fp", "recall")),
      check.attributes = FALSE
    )
  }
})

test_that("coords 'precision-recall' has one point per true positive", {
  ret <- c("recall", "precision", "tp", "fp")
  for (r in list(r.wfns, r.wfns.percent, r.s100b)) {
    obtained <- coords(r, "precision-recall", ret = ret)
    expect_equal(sort(unique(obtained$tp)), 0:length(r$cases))
    # The interpolated points are those of a numeric x
    interpolated <- obtained[is.na(coords(r, "precision-recall", ret = "threshold")$threshold), ]
    expect_equal(interpolated, coords(r, interpolated$recall, input = "recall", ret = ret),
      check.attributes = FALSE
    )
    # The precision of the first point holds down to recall 0, where "all"
    # has 0 / 0
    all.precision <- coords(r, "all", ret = ret)$precision
    expect_identical(tail(all.precision, 1), NaN)
    expect_equal(tail(obtained$precision, 2), rep(tail(all.precision, 2)[1], 2))
    expect_equal(tail(coords(r, "pr", ret = c("fdr", "1-ppv", "ppv")), 1), tail(coords(r, "pr", ret = c("fdr", "1-ppv", "ppv")), 2)[1, ], check.attributes = FALSE)
  }
  # No ties, no interpolated points
  ret <- c("threshold", "specificity", "sensitivity", "tp", "fp")
  expect_identical(coords(r.ndka, "precision-recall", ret = ret), coords(r.ndka, "all", ret = ret))
})

test_that("coords 'precision-recall' works with partial AUC", {
  obtained <- coords(r.wfns.percent.partial1, "precision-recall", ret = c("threshold", "specificity", "tp", "fp"))
  expect_equal(range(obtained$specificity), c(90, 99))
  # The points of the whole curve in the window, and its boundaries
  expect_equal(obtained$threshold, ordered(c(NA, NA, NA, NA, "5", rep(NA, 15)), levels = levels(r.wfns$thresholds)))
  expect_equal(obtained$tp, c(21.2, 21:18, 17:4, 3.24))
  expect_equal(obtained$fp, c(7.2, 7:4, c(17:4, 3.24) * 4 / 18))
})

test_that("coords and ci.coords 'precision-recall' are not available with weights", {
  skip_on_cran()
  r <- roc(aSAH$outcome, aSAH$wfns, weights = rep(1, nrow(aSAH)), quiet = TRUE)
  expect_error(coords(r, "precision-recall"), "not supported for ROC curves with observation weights")
  expect_error(ci.coords(r, "pr", boot.n = 2, progress = "none"), "not supported for ROC curves with observation weights")
})

test_that("coords 'precision-recall' can be shortened and returns the recall and precision", {
  expect_identical(coords(r.wfns, "pr"), coords(r.wfns, "precision-recall", ret = c("recall", "precision")))
  expect_identical(coords(auc(r.wfns), "pr"), coords(r.wfns, "pr"))
  expect_named(coords(r.wfns, "pr", ret = "fdr"), "fdr")
  expect_error(coords(smooth(r.s100b), "precision-recall"))
  expect_error(pROC:::roc_utils_marked_thresholds(r.s100b, "pr", "youden", c(1, 0.5)), "cannot be marked")
})

test_that("coords 'precision-recall' gives the area of PRROC", {
  trapezoid <- function(r) {
    pr <- coords(r, "pr", ret = c("recall", "precision", "tp", "fp"))
    pr <- pr[order(pr$tp, pr$fp), ]
    sum(diff(pr$recall) * (head(pr$precision, -1) + tail(pr$precision, -1)) / 2)
  }
  # auc.davis.goadrich of PRROC::pr.curve (PRROC 1.4)
  expect_equal(trapezoid(r.wfns), 0.7089875, tolerance = 1e-7)
  # Top-ranked case, then top-ranked control: precision 1 and 0 at recall 0
  top.case <- roc(c(1, 0, 1, 1, 0, 0), 6:1, levels = c(0, 1), direction = "<", quiet = TRUE)
  expect_equal(tail(coords(top.case, "pr"), 1)$precision, 1)
  expect_equal(trapezoid(top.case), 0.7638889, tolerance = 1e-7)
  top.control <- roc(c(0, 1, 1, 0, 1, 0), 6:1, levels = c(0, 1), direction = "<", quiet = TRUE)
  expect_equal(tail(coords(top.control, "pr"), 2)$precision, c(0, 0))
  expect_equal(trapezoid(top.control), 0.4611111, tolerance = 1e-7)
})

test_that("coords 'precision-recall' takes the limit of the precision at every point without positive prediction", {
  # Unused top level: two such points
  predictor <- ordered(c("low", "low", "mid", "mid", "high", "high"), levels = c("low", "mid", "high", "very high"))
  r <- roc(c(0, 0, 0, 1, 1, 1), predictor, quiet = TRUE)
  obtained <- coords(r, "pr", ret = c("tp", "fp", "precision"))
  expect_equal(tail(obtained, 3), data.frame(tp = c(1, 0, 0), fp = c(0, 0, 0), precision = c(1, 1, 1)), check.attributes = FALSE)
  # In percent
  expect_equal(tail(coords(r.wfns.percent, "pr"), 1)$precision, 100 * 18 / 22)
  # direction ">" mirrors "<"
  lower <- roc(aSAH$outcome, -as.numeric(aSAH$wfns), direction = ">", quiet = TRUE)
  expect_equal(coords(lower, "pr"), coords(r.wfns.num, "pr"))
  # A window with that point only
  expect_equal(coords(auc(r.wfns, partial.auc = c(1, 1)), "pr")$precision, 18 / 22)
})

test_that("coords gives the precision and recall gains of Flach and Kull (2015)", {
  # Exact on the counts: 41 cases and 72 controls
  obtained <- coords(r.wfns, "all", ret = c("tp", "fp", "fn", "precision.gain", "recall.gain"))
  expect_identical(obtained$precision.gain[2], (39 * 72 - 35 * 41) / (39 * 72))
  expect_identical(obtained$recall.gain[2], (39 * 72 - 2 * 41) / (39 * 72))
  # The always-positive classifier, and no positive prediction
  expect_identical(unlist(obtained[1, 4:5]), c(precision.gain = 0, recall.gain = 1))
  expect_identical(unlist(obtained[6, 4:5]), c(precision.gain = NaN, recall.gain = -Inf))
  # Eq. 4: (prec - pi) / ((1 - pi) prec) and (rec - pi) / ((1 - pi) rec)
  pi <- 41 / 113
  prec.rec <- coords(r.wfns, "all", ret = c("precision", "recall"))
  expect_equal(obtained$precision.gain, (prec.rec$precision - pi) / ((1 - pi) * prec.rec$precision))
  expect_equal(obtained$recall.gain, (prec.rec$recall - pi) / ((1 - pi) * prec.rec$recall))
  # In percent
  obtained.percent <- coords(r.wfns.percent, "all", ret = c("precG", "recG"))
  expect_identical(obtained.percent$precision.gain[2], 100 * (39 * 72 - 35 * 41) / (39 * 72))
  expect_equal(obtained.percent, obtained[, 4:5] * 100)
  # Smoothed curves
  smoothed <- coords(smooth(r.s100b), "all", ret = c("precision", "recall", "precision.gain", "recall.gain"))
  expect_equal(smoothed$precision.gain, (smoothed$precision - pi) / ((1 - pi) * smoothed$precision))
  expect_equal(smoothed$recall.gain, (smoothed$recall - pi) / ((1 - pi) * smoothed$recall))
})

test_that("coords gains use the weighted proportion of cases", {
  w <- rep(1:3, length.out = nrow(aSAH))
  weighted <- roc(aSAH$outcome, aSAH$s100b, weights = w, quiet = TRUE)
  replicated <- roc(rep(aSAH$outcome, w), rep(aSAH$s100b, w), quiet = TRUE)
  ret <- c("precision.gain", "recall.gain")
  expect_identical(coords(weighted, "all", ret = ret), coords(replicated, "all", ret = ret))
})

test_that("coords gives the PRG curve of the authors' code", {
  # Example of create_prg_curve and calc_auprg in the authors' prg.R
  # (http://www.cs.bris.ac.uk/~flach/PRGcurves/)
  r <- roc(c(1, 1, 0, 0, 1, 0), c(0.8, 0.8, 0.6, 0.4, 0.4, 0.2), levels = c(0, 1), direction = "<", quiet = TRUE)
  ret <- c("tp", "fp", "precision.gain", "recall.gain")
  obtained <- coords(r, "all", ret = ret)
  expect_equal(obtained$tp, c(3, 3, 2, 2, 0))
  expect_equal(obtained$fp, c(3, 2, 1, 0, 0))
  expect_equal(obtained$precision.gain, c(0, 1 / 3, 0.5, 1, NaN))
  expect_equal(obtained$recall.gain, c(1, 1, 0.5, 0.5, -Inf))
  # Their crossing of the y axis
  crossing <- coords(r, 0, input = "recall.gain", ret = ret)
  expect_equal(unlist(crossing), c(tp = 1.5, fp = 0, precision.gain = 1, recall.gain = 0))
})

test_that("coords with input = \"recall.gain\" interpolates on straight lines of the PRG space", {
  ret <- c("threshold", "tp", "precision.gain", "recall.gain")
  for (r in list(r.wfns, r.wfns.percent)) {
    scale <- ifelse(r$percent, 100, 1)
    all <- coords(r, "all", ret = ret)
    # A point of the curve
    expect_equal(coords(r, all$recall.gain[3], input = "recall.gain", ret = ret), all[3, ], check.attributes = FALSE)
    # Between points 3 and 4 of the curve, at the counts of the linear
    # interpolation in the ROC space, which is a straight line in the PRG
    # space (Flach and Kull, 2015, theorem 1)
    tp <- 41 * 41 / (41 + 72 * (1 - 0.7))
    obtained <- coords(r, 0.7 * scale, input = "recG", ret = ret)
    expect_true(is.na(obtained$threshold))
    expect_equal(obtained$tp, tp)
    expect_equal(obtained$recall.gain, 0.7 * scale)
    expect_equal(obtained$precision.gain, coords(r, tp, input = "tp", ret = "precision.gain")$precision.gain)
    slope <- diff(all$precision.gain[3:4]) / diff(all$recall.gain[3:4])
    expect_equal(obtained$precision.gain, all$precision.gain[4] + slope * (0.7 * scale - all$recall.gain[4]))
    # Recall gain 0 at TP = n1^2 / n, as in the authors' prg.R
    expect_equal(coords(r, 0, input = "recall.gain", ret = "tp")$tp, 41^2 / 113)
    # The other interpolations
    expect_equal(coords(r, 0.7 * scale, input = "recall.gain", ret = ret, interpolate = "conservative"), all[3, ], check.attributes = FALSE)
    expect_equal(coords(r, 0.7 * scale, input = "recall.gain", ret = ret, interpolate = "nearest"), all[3, ], check.attributes = FALSE)
    expect_equal(coords(r, 0.6 * scale, input = "recall.gain", ret = ret, interpolate = "nearest"), all[4, ], check.attributes = FALSE)
  }
  # Smoothed curves
  obtained <- coords(smooth(r.s100b), c(-1, 0, 0.5), input = "recall.gain", ret = "recall.gain")
  expect_equal(obtained$recall.gain, c(-1, 0, 0.5))
})

test_that("coords 'precision-recall' takes the limit of the precision gain without positive prediction", {
  obtained <- coords(r.wfns, "precision-recall", ret = c("tp", "precision", "precision.gain", "recall.gain"))
  expect_equal(tail(obtained$precision.gain, 2), rep(tail(obtained$precision.gain, 2)[1], 2))
  expect_identical(tail(obtained$recall.gain, 1), -Inf)
  # Straight lines in the PRG space between the points of "all"
  segment <- obtained[obtained$tp >= 27 & obtained$tp <= 39, ]
  slopes <- diff(segment$precision.gain) / diff(segment$recall.gain)
  expect_equal(slopes, rep(slopes[1], length(slopes)))
})

test_that("coords gains are matched exactly or by unambiguous abbreviations", {
  expect_named(coords(r.wfns, "best", ret = c("precG", "recG")), c("precision.gain", "recall.gain"))
  expect_named(coords(r.wfns, "best", ret = c("precision.g", "recall.g")), c("precision.gain", "recall.gain"))
  expect_named(coords(r.wfns, "best", ret = c("precision", "recall")), c("precision", "recall"))
  expect_error(coords(r.wfns, "best", ret = "prec"), "Invalid or ambiguous coordinate(s) in 'ret': 'prec'.", fixed = TRUE)
  expect_error(coords(r.wfns, 0.5, input = "rec"))
  expect_identical(coords(r.wfns, 0.5, input = "recall"), coords(r.wfns, 0.5, input = "sensitivity"))
  # Not a valid input
  expect_error(coords(r.wfns, 0.5, input = "precision.gain"), "not monotone")
})

test_that("coords gives rpp, lift, f1, mcc and dor from the counts", {
  ret <- c("tp", "fp", "tn", "fn", "rpp", "lift", "f1", "mcc", "dor")
  obtained <- coords(r.wfns, "all", ret = ret)
  # 41 cases and 72 controls
  expect_identical(unlist(obtained[2, 1:4]), c(tp = 39, fp = 35, tn = 37, fn = 2))
  expect_identical(obtained$rpp[2], (39 + 35) / 113)
  expect_identical(obtained$lift[2], 39 * 113 / (41 * (39 + 35)))
  expect_identical(obtained$f1[2], 2 * 39 / (2 * 39 + 35 + 2))
  expect_identical(obtained$mcc[2], (39 * 37 - 35 * 2) / sqrt((39 + 35) * 41 * 72 * (37 + 2)))
  expect_identical(obtained$dor[2], 39 * 37 / (35 * 2))
  # The always-positive classifier, and no positive prediction
  expect_identical(unlist(obtained[1, 5:9]), c(rpp = 1, lift = 1, f1 = 2 * 41 / (2 * 41 + 72), mcc = NaN, dor = NaN))
  expect_identical(unlist(obtained[6, 5:9]), c(rpp = 0, lift = NaN, f1 = 0, mcc = NaN, dor = NaN))
  # The other definitions
  others <- coords(r.wfns, "all", ret = c("threshold", "ppv", "lr_pos", "lr_neg"))
  expect_equal(obtained$lift, others$ppv / (41 / 113))
  expect_equal(obtained$dor[2:5], others$lr_pos[2:5] / others$lr_neg[2:5])
  positive <- outer(as.integer(aSAH$wfns), 2:5, ">=")
  expect_equal(obtained$mcc[2:5], as.vector(cor(positive, aSAH$outcome == "Poor")))
  # In percent: rpp and f1 are rates, the others are not
  obtained.percent <- coords(r.wfns.percent, "all", ret = ret)
  expect_identical(obtained.percent$rpp[2], 100 * (39 + 35) / 113)
  expect_equal(obtained.percent, transform(obtained, rpp = rpp * 100, f1 = f1 * 100))
  # Abbreviations
  expect_named(coords(r.wfns, "best", ret = c("rp", "li", "m", "d")), c("rpp", "lift", "mcc", "dor"))
})

test_that("coords takes rpp as input", {
  ret <- c("threshold", "tp", "fp", "rpp")
  for (r in list(r.wfns, r.wfns.percent)) {
    scale <- ifelse(r$percent, 100, 1)
    all <- coords(r, "all", ret = ret)
    # A point of the curve
    expect_equal(coords(r, all$rpp[3], input = "rpp", ret = ret), all[3, ], check.attributes = FALSE)
    # Between points 2 and 3 (74 and 42 positive predictions), linearly
    obtained <- coords(r, 0.5 * scale, input = "rpp", ret = ret)
    expect_true(is.na(obtained$threshold))
    proportion <- (0.5 * 113 - 42) / (74 - 42)
    expect_equal(unlist(obtained[, 2:4]), c(tp = 27 + proportion * 12, fp = 15 + proportion * 20, rpp = 0.5 * scale))
    # The other interpolations: at most this rate, and the nearest
    expect_equal(coords(r, 0.6 * scale, input = "rpp", ret = ret, interpolate = "conservative"), all[3, ], check.attributes = FALSE)
    expect_equal(coords(r, 0.6 * scale, input = "rpp", ret = ret, interpolate = "nearest"), all[2, ], check.attributes = FALSE)
    # Exactly between the points: the lower rate
    expect_equal(coords(r, 58 / 113 * scale, input = "rpp", ret = ret, interpolate = "nearest"), all[3, ], check.attributes = FALSE)
  }
  # Smoothed curves
  obtained <- coords(smooth(r.s100b), c(0.1, 0.5), input = "rpp", ret = "rpp")
  expect_equal(obtained$rpp, c(0.1, 0.5))
  # The other coordinates are not monotone
  for (input in c("lift", "f1", "mcc", "dor")) {
    expect_error(coords(r.wfns, 1, input = input), "not monotone")
  }
})

test_that("coords 'precision-recall' takes the limit of the lift without positive prediction", {
  obtained <- coords(r.wfns, "precision-recall", ret = c("precision", "lift"))
  expect_equal(obtained$lift, obtained$precision / (41 / 113))
})

test_that("coords of binormal and proper curves are computed from the parameters", {
  # The sensitivity 0.999 is in the last step of the n points, where the
  # curve is steep (b > 1)
  s <- smooth(r.wfns.num)
  a <- s$binormal$a
  b <- s$binormal$b
  se <- c(0.001, 0.3, 0.999)
  sp <- c(0.001, 0.3, 0.999)
  expect_equal(coords(s, se, input = "sensitivity")$specificity, pnorm((a - qnorm(se)) / b))
  expect_equal(coords(s, sp, input = "specificity")$sensitivity, pnorm(a - b * qnorm(sp)))
  # the ML confidence interval of level 0 is the same point
  expect_equal(confint(s, "sp", level = 0, sensitivities = se)$lower, pnorm((a - qnorm(se)) / b))

  skip_if_not_installed("mvtnorm")
  # the same points as the ML confidence intervals
  expect_equal(coords(proper.ndka, sp, input = "specificity")$sensitivity, confint(proper.ndka, "se", level = 0, specificities = sp)$lower)
  expect_equal(coords(proper.ndka, se, input = "sensitivity")$specificity, confint(proper.ndka, "sp", level = 0, sensitivities = se)$lower)
})

test_that("coords of fitted curves are on the curve whatever the input", {
  skip_on_cran()
  check <- function(s) {
    one <- if (s$percent) 100 else 1
    for (input in names(pROC:::coord.higher.is.better)) {
      limits <- range(Filter(is.finite, coords(s, "all", ret = input)[[1]]))
      x <- limits[1] + c(0.0004, 0.21, 0.5, 0.9996) * diff(limits)
      co <- coords(s, x, input = input, ret = c(input, "specificity", "sensitivity"))
      expect_equal(co[[1]], x, info = input)
      # on the curve, read along the coordinate where it is not steep
      off.se <- abs(coords(s, co$specificity, input = "specificity")$sensitivity - co$sensitivity)
      off.sp <- abs(coords(s, co$sensitivity, input = "sensitivity")$specificity - co$specificity)
      expect_lt(max(pmin(off.se, off.sp)), 1e-8 * one)
    }
  }
  check(smooth(r.s100b, n = 10))
  check(smooth(r.s100b.percent, n = 10))
  skip_if_not_installed("mvtnorm")
  check(proper.s100b)
})

test_that("coords 'best' of fitted curves is found between the points", {
  s <- smooth(r.s100b, n = 10)
  a <- s$binormal$a
  b <- s$binormal$b
  # The maximum of pnorm(a + b * z) + r * pnorm(-z), where its derivative is 0
  youden <- function(r) {
    z <- (-a * b + sqrt(a^2 * b^2 - (b^2 - 1) * (a^2 - 2 * log(b / r)))) / (b^2 - 1)
    data.frame(specificity = pnorm(-z), sensitivity = pnorm(a + b * z))
  }
  expect_equal(coords(s, "best"), youden(1), tolerance = 1e-6)

  skip_on_cran()
  # r = (1 - 0.4) / (2 * 0.4)
  expect_equal(coords(s, "best", best.weights = c(2, 0.4)), youden(0.75), tolerance = 1e-6)
  percent <- coords(smooth(r.s100b.percent, n = 10), "best")
  expect_equal(percent, youden(1) * 100, tolerance = 1e-6)
  # closest.topleft: no point of a fine grid is closer
  topleft <- coords(s, "best", best.method = "closest.topleft", ret = "closest.topleft")$closest.topleft
  sp <- seq(0, 1, 0.001)
  expect_true(all(topleft <= (1 - sp)^2 + (1 - pnorm(a - b * qnorm(sp)))^2))
  # a corner is the best of the points, but not of the curve
  hooked <- smooth(r.s100b, n = 22)
  hooked$binormal[c("a", "b")] <- list(1.253366, 1.293928)
  hooked$specificities <- pnorm((1.253366 - qnorm(hooked$sensitivities)) / 1.293928)
  expect_equal(max(hooked$sensitivities + 4 * hooked$specificities), 4)
  expect_gt(coords(hooked, "best", best.weights = c(1, 0.2), ret = "youden")$youden, 4.0001)
  # the ends of the points are exact, for the search to start from them
  for (n in c(50, 99, 500)) {
    expect_identical(range(smooth(r.s100b, n = n)$sensitivities[-c(1, n + 2)]), c(0, 1))
  }
  # in a range without any of the 10 points, the best is at its limit
  expect_equal(coords(auc(s, partial.auc = c(0.901, 0.9)), "best"), coords(s, 0.9, input = "specificity"))
})

test_that("coords 'best' returns all the points of the chance line, and the corner of a perfect curve", {
  skip_on_cran()
  skip_if_not_installed("mvtnorm")
  chance <- smooth(roc(controls = c(2, 4, 6, 8), cases = c(1, 3, 5, 7), direction = "<", quiet = TRUE), method = "proper", n = 10)
  expect_identical(c(chance$proper$da, chance$proper$c), c(0, 0))
  expect_equal(nrow(coords(chance, "best")), 12)
  # in percent the ties are decided by rounding, but still among the points
  percent <- smooth(roc(controls = c(2, 4, 6, 8), cases = c(1, 3, 5, 7), direction = "<", percent = TRUE, quiet = TRUE), method = "proper")
  expect_true(all(coords(percent, "best")$specificity %in% percent$specificities))
  expect_equal(coords(chance, "best", best.method = "closest.topleft"), data.frame(specificity = 0.5, sensitivity = 0.5), tolerance = 1e-6)

  expect_warning(perfect <- smooth(roc(controls = 1:5, cases = 6:10, quiet = TRUE), method = "proper", n = 10), "Perfect performance")
  expect_equal(coords(perfect, "best"), data.frame(specificity = 1, sensitivity = 1))
  # rpp: 3 of the 5 cases, then all of them and 2 of the 5 controls
  expect_equal(coords(perfect, c(0.3, 0.7), input = "rpp"), data.frame(specificity = c(1, 0.6), sensitivity = c(0.6, 1)))
})
