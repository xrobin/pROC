# pROC: Tools Receiver operating characteristic (ROC curves) with
# (partial) area under the curve, confidence intervals and comparison.
# Copyright (C) 2010-2014 Xavier Robin, Alexandre Hainard, Natacha Turck,
# Natalia Tiberti, Frédérique Lisacek, Jean-Charles Sanchez
# and Markus Müller
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <http://www.gnu.org/licenses/>.

roc.test <- function(...) {
  UseMethod("roc.test")
}

roc.test.formula <- function(formula, data, ..., subset, na.action) {
  data.missing <- missing(data)
  call <- match.call()
  roc.data <- roc_utils_extract_formula(formula, data, ...,
    data.missing = data.missing,
    call = call
  )
  if (!length(roc.data$predictor.names) %in% 1:2) {
    stop("Invalid formula: 1 or 2 predictors are required in a formula of type response~predictor1+predictor2.")
  }
  response <- roc.data$response
  predictors <- roc.data$predictors
  if (length(predictors) == 1 && is.null(dim(predictors[[1]]))) {
    predictors <- predictors[[1]]
  }

  testres <- roc.test.default(response, predictors, ...)
  testres$call <- call
  testres$data.names <- sprintf(
    "%s%s by %s (%s, %s)", paste(roc.data$predictor.names, collapse = " and "),
    if (data.missing) "" else paste(" in", deparse1(substitute(data))),
    roc.data$response.name, testres$roc1$levels[1], testres$roc1$levels[2]
  )
  testres$data.name <- testres$data.names # the standard htest element

  return(testres)
}

roc.test.default <- function(response, predictor1, predictor2 = NULL, na.rm = TRUE, method = NULL, paired = TRUE, ..., weights = NULL) {
  if (is.matrix(predictor1) | is.data.frame(predictor1)) {
    if (!is.null(predictor2)) {
      stop("Predictor2 must not be specified if predictor1 is a matrix or a data.frame.")
    }
    if (dim(predictor1)[2] == 2 & length(response) == dim(predictor1)[1]) {
      roc1 <- roc(response, predictor1[, 1], ..., weights = weights)
      roc2 <- roc(response, predictor1[, 2], ..., weights = weights)
      if (!roc_utils_is_curve(roc1) || !roc_utils_is_curve(roc2)) {
        stop("Cannot compare ROC curves: roc() returned NA or NaN (NA values with na.rm = FALSE, or infinite predictor values).")
      }
      if (!is.null(names(predictor1))) {
        data.names <- sprintf("%s and %s in %s by %s (%s, %s)", names(predictor1)[1], names(predictor1)[2], deparse1(substitute(predictor1)), deparse1(substitute(response)), roc1$levels[1], roc1$levels[2])
      } else if (!is.null(colnames(predictor1))) {
        data.names <- sprintf("%s and %s in %s by %s (%s, %s)", colnames(predictor1)[1], colnames(predictor1)[2], deparse1(substitute(predictor1)), deparse1(substitute(response)), roc1$levels[1], roc1$levels[2])
      } else {
        data.names <- sprintf("%s by %s (%s, %s)", deparse1(substitute(predictor1)), deparse1(substitute(response)), roc1$levels[1], roc1$levels[2])
      }
    } else {
      stop("Wrong dimension for predictor1 as a matrix or a data.frame.")
    }
  } else {
    if (missing(predictor2)) {
      # A single predictor: test of one curve
      roc1 <- roc(response, predictor1, ..., weights = weights)
      if (!roc_utils_is_curve(roc1)) {
        stop("Cannot test the ROC curve: roc() returned NA or NaN (NA values with na.rm = FALSE, or infinite predictor values).")
      }
      test <- roc.test.roc(roc1, method = method, paired = if (!missing(paired)) paired, ...)
      test$data.names <- sprintf("%s by %s (%s, %s)", deparse1(substitute(predictor1)), deparse1(substitute(response)), roc1$levels[1], roc1$levels[2])
      test$data.name <- test$data.names # the standard htest element
      return(test)
    }
    if (is.null(predictor2)) {
      stop("Missing argument predictor2 with predictor1 as a vector.")
    }
    if (na.rm) {
      nas <- is.na(response) | is.na(predictor1) | is.na(predictor2)
      if (!is.null(weights) && length(weights) != length(response)) {
        stop("'weights' must be a numeric vector of the same length as 'response'.")
      }
      weights <- weights[!nas]
      response <- response[!nas]
      predictor1 <- predictor1[!nas]
      predictor2 <- predictor2[!nas]
    }
    roc1 <- roc(response, predictor1, ..., weights = weights)
    roc2 <- roc(response, predictor2, ..., weights = weights)
    if (!roc_utils_is_curve(roc1) || !roc_utils_is_curve(roc2)) {
      stop("Cannot compare ROC curves: roc() returned NA or NaN (NA values with na.rm = FALSE, or infinite predictor values).")
    }
    call <- match.call()
    data.names <- sprintf("%s and %s by %s (%s, %s)", deparse1(call$predictor1), deparse1(call$predictor2), deparse1(call$response), roc1$levels[1], roc1$levels[2])
  }
  # The two curves share their response: they are paired by construction
  test <- roc.test.roc(roc1, roc2, method = method, paired = paired, ...)
  test$data.names <- data.names
  test$data.name <- test$data.names # the standard htest element
  return(test)
}

roc.test.auc <- function(roc1, roc2, ...) {
  # First save the names
  data.names <- roc_test_data_names(substitute(roc1), if (!missing(roc2)) substitute(roc2))
  roc1 <- roc_utils_with_auc(roc1)
  testres <- roc.test.roc(roc1, roc2, ...)
  testres$call <- match.call()
  testres$data.names <- data.names
  testres$data.name <- testres$data.names # the standard htest element
  return(testres)
}

# Bootstrap tests of areas under the PR or PRG curve: of two areas of the
# same class, as the bootstrap test of roc.test.roc, or of one area against
# its value without discrimination, the prevalence (aupr) or 0 (auprg)
roc.test.aupr <- roc.test.auprg <- function(roc1, roc2, method = "bootstrap",
                                            alternative = c("two.sided", "less", "greater", "equivalence"),
                                            mu = NULL, paired = NULL, boot.n = 2000, boot.stratified = TRUE,
                                            progress = getOption("pROCProgress", interactive()),
                                            conf.level = 0.95, cl = NULL, paired.na.action = NULL, ...) {
  chkDots(...)
  roc_utils_pr_method(method)
  alternative <- match.arg(alternative)
  mu <- roc_test_check_mu(mu, alternative)
  paired <- roc_utils_check_paired(paired)
  paired.na.action <- roc_utils_check_paired_na_action(paired.na.action, roc_utils_is_clustered(roc1))
  roc_test_check_conf_level(conf.level)
  boot.n <- roc_utils_check_boot_n(boot.n)
  progress <- roc_utils_normalise_progress(progress)
  labels <- roc_utils_pr_labels(class(roc1))
  htest <- list(
    alternative = alternative,
    data.names = roc_test_data_names(substitute(roc1), if (!missing(roc2)) substitute(roc2)),
    parameter = c(boot.n = boot.n, boot.stratified = boot.stratified)
  )
  htest$data.name <- htest$data.names # the standard htest element
  if (missing(roc2)) {
    if (isTRUE(paired)) {
      stop("'roc2' is missing for paired test")
    }
    roc <- attr(roc1, "roc")
    d <- as.numeric(roc1)
    if (roc_utils_is_perfect_curve(roc)) {
      warning(roc_utils_var_perfect)
    }
    boot <- bootstrap.pr.area(roc1, boot.n, boot.stratified, progress, cl, statistic = bootstrap.pr.test, na = c(NA_real_, NA_real_))
    sig.area <- sd(boot[1, ])
    # The prevalence is that of the sample: it varies with the area, unless
    # the resamples have fixed numbers of cases and controls
    sig <- if (is.null(mu)) sd(boot[1, ] - boot[2, ]) else sig.area
    htest$estimate <- stats::setNames(d, labels$area)
    htest$null.value <- roc_test_null_value(mu, roc_utils_pr_null(roc, class(roc1)), labels$area)
    htest$method <- sprintf("Bootstrap test for one %s curve", labels$curve)
    htest$roc1 <- roc
  } else {
    x <- roc_utils_pr_pair(roc1, roc2, paired, "roc.test", paired.na.action)
    if (roc_utils_is_perfect_curve(x$roc1) && roc_utils_is_perfect_curve(x$roc2)) {
      warning("roc.test() of two ROC curves with AUC == 1 has always p.value = 1 and can be misleading.")
    }
    # Test on fractions, as roc.test.roc: the estimates on the scale of their
    # curve, the CI on the scale of roc1
    scale <- ifelse(c(x$roc1$percent, x$roc2$percent), 100, 1)
    boot <- bootstrap.test(roc_test_unpercent(x$roc1), roc_test_unpercent(x$roc2), x$type, NULL, x$pairing,
      boot.n, boot.stratified, list(),
      progress = progress, cl = cl
    )
    d <- boot$d * scale[1]
    sig <- boot$sig * scale[1]
    htest$estimate <- stats::setNames(boot$estimate * scale, paste(labels$area, "of", c("roc1", "roc2")))
    htest$null.value <- roc_test_null_value(mu, 0, paste("difference in", labels$area))
    htest$method <- sprintf("Bootstrap test for two %s%s curves", if (x$paired) "correlated " else "", labels$curve)
    htest$roc1 <- x$roc1
    htest$roc2 <- x$roc2
  }
  htest$method <- roc_test_title(htest$method, htest[intersect(c("roc1", "roc2"), names(htest))])
  # d, sig and the null value are on the scale of roc1
  htest <- roc_test_normal(htest, "D", d, sig, unname(htest$null.value), conf.level)
  if (missing(roc2)) {
    # of the area, not of its difference with the prevalence
    htest$conf.int <- roc_test_ci_normal(d, sig.area, conf.level, if (alternative == "equivalence") "two.sided" else alternative)
  }
  htest$call <- match.call()
  class(htest) <- "htest"
  htest
}

roc.test.smooth.roc <- function(roc1, roc2, ...) {
  testres <- roc.test.roc(roc1, roc2, ...)
  testres$call <- match.call()
  testres$data.names <- roc_test_data_names(substitute(roc1), if (!missing(roc2)) substitute(roc2))
  testres$data.name <- testres$data.names # the standard htest element
  return(testres)
}

roc.test.clustered.auc <- roc.test.auc
roc.test.clustered.smooth.roc <- roc.test.smooth.roc

# Test of contrasts of the (partial) AUCs of k ROC curves: DeLong et al.
# (1988) p. 841, with the DeLong, bootstrap or ML covariance matrix; or of
# the binormal parameters of k unpaired curves (Metz and Kronman, 1980) or of
# two paired ones
roc.test.list <- function(rocs, contrast = NULL, method = c("delong", "bootstrap", "ml", "metz.kronman", "unbiased"),
                          alternative = c("two.sided", "less", "greater", "equivalence"),
                          mu = NULL, paired = NULL, boot.n = 2000, boot.stratified = TRUE,
                          progress = getOption("pROCProgress", interactive()),
                          conf.level = 0.95, cl = NULL, paired.na.action = NULL, ...) {
  chkDots(...)
  alternative <- match.arg(alternative)
  mu <- roc_test_check_mu(mu, alternative)
  roc_test_check_conf_level(conf.level)
  paired.na.action <- roc_utils_check_paired_na_action(paired.na.action, (!missing(method) && roc_utils_is_unbiased(method)) || any(vapply(rocs, roc_utils_is_clustered, logical(1))))
  data.name <- deparse1(substitute(rocs))
  if (length(rocs) == 1) {
    stop("At least 2 ROC curves are required. Use roc.test(roc) to test a single curve.")
  }
  x <- roc_utils_list_rocs(rocs, paired, "the statistic on", paired.na.action)
  rocs <- x$curves
  estimate <- roc_utils_list_theta(x)
  # Test on fractions: the curves can have different scales (percent). The
  # estimates are on the scale of their curve, the CI on the scale of the
  # first curve.
  scale <- ifelse(vapply(x$rocs, `[[`, logical(1), "percent"), 100, 1)
  x$rocs <- lapply(x$rocs, roc_test_unpercent)
  x$curves <- lapply(x$curves, roc_test_unpercent)
  method <- roc_utils_list_method(x, if (missing(method)) NULL else method, c("delong", "bootstrap", "ml", "metz.kronman", "unbiased"))
  if (method == "metz.kronman") {
    roc_test_stop_if_no_metz_kronman(x$curves, x$paired, any(vapply(x$rocs, function(roc) has.partial.auc(roc$auc), logical(1))), alternative, mu)
  }
  if (all(vapply(x$rocs, roc_utils_is_perfect_curve, logical(1)))) {
    warning("roc.test() of ROC curves with AUC == 1 has always p.value = 1 and can be misleading.")
  }
  k <- length(rocs)

  if (is.null(contrast)) {
    # the k - 1 successive differences: all the AUCs are equal
    contrast <- cbind(diag(k - 1), 0) - cbind(0, diag(k - 1))
  } else if (!is.matrix(contrast)) {
    contrast <- matrix(contrast, nrow = 1)
  }
  if (!is.numeric(contrast) || ncol(contrast) != k || nrow(contrast) == 0 || !all(is.finite(contrast))) {
    stop("'contrast' must be a numeric vector with one coefficient per ROC curve, or a matrix with one such row per contrast.")
  }
  if (nrow(contrast) > 1) {
    if (alternative != "two.sided") {
      stop("Only two-sided tests are available with several contrasts.")
    }
    roc_test_stop_if_mu(mu, "several contrasts")
  }

  roc.names <- if (is.null(names(rocs))) rep("", k) else names(rocs)
  roc.names <- ifelse(roc.names == "", paste0("roc", seq_len(k)), roc.names)
  labels <- if (is.null(x$type)) list(area = "AUC", curve = "ROC") else roc_utils_pr_labels(x$type)
  names(estimate) <- if (is.null(x$type)) {
    mapply(roc_test_auc_name, lapply(rocs, `[[`, "auc"), roc.names, !vapply(x$smoothing.args, is.null, logical(1)))
  } else {
    paste(labels$area, "of", roc.names)
  }
  htest <- list(
    alternative = alternative,
    data.name = data.name,
    estimate = estimate,
    method = if (method == "ml") {
      sprintf("Wald test for %d %sbinormal ROC curves", k, if (x$paired) "correlated " else "")
    } else if (method == "metz.kronman") {
      sprintf("Metz and Kronman's test for %d %sbinormal ROC curves", k, if (x$paired) "correlated " else "")
    } else if (method == "unbiased") {
      sprintf("Test for %d %sROC curves with the unbiased variance", k, if (x$paired) "correlated " else "")
    } else {
      sprintf(
        "%s test for %d %s%s curves", if (method == "delong") "DeLong's" else "Bootstrap", k,
        if (x$paired) "correlated " else "", labels$curve
      )
    }
  )
  htest$method <- roc_test_title(htest$method, rocs)
  class(htest) <- "htest"

  if (method == "bootstrap") {
    boot.n <- roc_utils_check_boot_n(boot.n)
  }
  if (method == "metz.kronman") {
    # Each contrast of the curves is tested on a and on b together, which
    # are the estimates
    calcs <- roc_test_metz_kronman_calcs(x)
    htest$estimate <- stats::setNames(calcs$theta, paste(c("a", "b"), "of", rep(roc.names, each = 2)))
    tested <- roc_test_contrasts(kronecker(contrast, diag(2)), calcs$theta, calcs$W, calcs$absW)
  } else {
    calcs <- roc_utils_list_calcs(x, method, boot.n, boot.stratified, progress, cl)
    if (method == "ml" && x$paired) {
      htest$estimate[] <- calcs$theta * scale # those of the paired fit
    }
    tested <- roc_test_contrasts(contrast, calcs$theta, calcs$W, calcs$absW, calcs$S, calcs$absS)
  }

  if (nrow(contrast) == 1 && method != "metz.kronman") {
    # One contrast: L theta / sqrt(L S L') is standard normal
    # named as in roc.test.roc; 'mu' on the scale of the first curve, as the CI
    htest$null.value <- roc_test_null_value(mu, 0, sprintf("contrast of %ss", labels$area))
    htest <- roc_test_normal(
      htest, if (method == "ml" || (method %in% c("delong", "unbiased") && x$paired)) "Z" else "D",
      tested$d, tested$sd, if (!is.null(mu)) mu / scale[1], conf.level
    )
    htest$conf.int <- htest$conf.int * scale[1]
  } else {
    # Several contrasts, Eq. 5: (L theta)' (L S L')^-1 (L theta) is chi-square
    # with the rank of L S L' as degrees of freedom. 'tested' holds
    # uncorrelated combinations of the contrasts: the sum of their (d / sd)^2.
    # With the binormal parameters of unpaired curves, the successive
    # differences give Eq. 8 of Metz and Kronman (1980, p. 225), and a single
    # contrast the statistic of their Eq. 10 (p. 225), with the degrees of
    # freedom of the parameters tested instead of those of the overall test.
    if (anyNA(tested$sd)) {
      # A single case or control, or (partially paired curves) a variance
      # below zero: the statistic is undefined
      stat <- df <- NA_real_
    } else {
      # Contrasts without variance: no degree of freedom, and as for two
      # curves (roc_test_normal_stat) no difference if they are 0, infinite
      # otherwise
      df <- sum(tested$sd > 0)
      stat <- if (any(tested$sd == 0 & tested$d != 0)) Inf else sum(((tested$d / tested$sd)^2)[tested$sd > 0])
    }
    htest$statistic <- c("X-squared" = stat)
    htest$parameter <- c("df" = df)
    htest$p.value <- pchisq(stat, df, lower.tail = FALSE)
  }
  if (method == "bootstrap") {
    htest$parameter <- c(htest$parameter, "boot.n" = boot.n, "boot.stratified" = boot.stratified)
  }
  htest$contrast <- contrast
  htest$rocs <- rocs
  return(htest)
}

# The contrasts (rows of L) of the AUCs theta, d = L theta, and their
# standard deviations sd, with W a factor of the covariance matrix of theta
# (S = W'W, so that L S L' = A'A with A = W L').
# Several contrasts are replaced by uncorrelated combinations of them (the
# right singular vectors of A), so that Eq. 5 of DeLong et al. (1988) is
# sum((d / sd)^2) over the combinations with a variance, whose number is the
# rank of L S L'. A is decomposed rather than L S L' because the variance of
# the difference between two nearly identical curves is lost to cancellation
# in S.
# Contrasts are rarely exact in floating point (1/3), so that a d or an sd
# that should be 0, for curves that rank the observations identically, comes
# out as a rounding residue. They are set to 0 when they are within the
# rounding error of their computation: 'tol' times the value their terms
# would give without cancellation (absW: W before centring), plus the error
# of the decomposition, relative to the largest sd or d.
# Without a factor W (DeLong with partially paired curves, delong.cov), S
# and absS, the bound of the size of its terms: the eigenvectors of L S L'
# give the combinations, and those whose variance is negative beyond its
# rounding error have NaN as sd.
roc_test_contrasts <- function(L, theta, W, absW, S = NULL, absS = NULL) {
  # Only the curves that a contrast uses: the others cannot make it NA
  used <- colSums(L != 0) > 0
  if (!any(used)) {
    return(list(d = rep(0, nrow(L)), sd = rep(0, nrow(L))))
  }
  L <- L[, used, drop = FALSE]
  theta <- theta[used]
  if (is.null(W)) {
    S <- S[used, used, drop = FALSE]
    absS <- absS[used, used, drop = FALSE]
  } else {
    W <- W[, used, drop = FALSE]
    absW <- absW[, used, drop = FALSE]
  }
  if (anyNA(if (is.null(W)) S else W)) {
    return(list(d = as.vector(L %*% theta), sd = rep(NA_real_, nrow(L))))
  }
  # Rows on a common scale, by an exact power of 2 (in two steps, which
  # cannot overflow)
  scale <- unname(apply(abs(L), 1, max))
  exponent <- -ceiling(log2(ifelse(scale == 0, 1, scale)))
  half <- exponent %/% 2
  L <- L * 2^half * 2^(exponent - half)
  absd <- drop(abs(L) %*% abs(theta))
  tol <- sum(dim(L)) * tolerance_contrasts
  if (is.null(W)) {
    V <- L %*% S %*% t(L)
    absV <- abs(L) %*% absS %*% t(abs(L))
    decomposition <- eigen(V, symmetric = TRUE)
    U <- decomposition$vectors
    variance <- decomposition$values
    variance[abs(variance) <= tol * (colSums(abs(U) * (absV %*% abs(U))) + max(abs(variance)))] <- 0
    sd <- sqrt(pmax(variance, 0))
    sd[variance < 0] <- NaN
    d <- drop(crossprod(U, L %*% theta))
    d[abs(d) <= tol * (drop(crossprod(abs(U), absd)) + max(absd))] <- 0
    # on the scale of the contrasts (a single one: U is +-1)
    if (nrow(L) == 1) {
      return(list(d = d * U[1, 1] / 2^half / 2^(exponent - half), sd = sd / 2^half / 2^(exponent - half)))
    }
    return(list(d = d, sd = sd))
  }
  A <- W %*% t(L)
  absA <- absW %*% t(abs(L))
  if (nrow(L) == 1) {
    d <- as.vector(L %*% theta)
    sd <- sqrt(sum(A^2))
    d[abs(d) <= tol * absd] <- 0
    sd[sd <= tol * sqrt(sum(absA^2))] <- 0
    # on the scale of the contrast
    return(list(d = d / 2^half / 2^(exponent - half), sd = sd / 2^half / 2^(exponent - half)))
  }
  decomposition <- svd(A, nu = 0, nv = ncol(A))
  U <- decomposition$v
  sd <- c(decomposition$d, rep(0, ncol(A) - length(decomposition$d)))
  d <- drop(crossprod(U, L %*% theta))
  # ... and the error of the decomposition, relative to the largest sd and d
  sd[sd <= tol * (sqrt(colSums((absA %*% abs(U))^2)) + max(sd))] <- 0
  d[abs(d) <= tol * (drop(crossprod(abs(U), absd)) + max(absd))] <- 0
  list(d = d, sd = sd)
}

# The name of the (partial) AUC of the curve 'name' in the estimates of
# roc.test (name = NULL for the test of one curve)
roc_test_auc_name <- function(auc, name, smooth = FALSE) {
  smoothed <- if (smooth) "Smoothed " else ""
  of <- if (is.null(name)) "" else paste(" of", name)
  if (identical(attr(auc, "partial.auc"), FALSE)) {
    return(paste0(smoothed, "AUC", of))
  }
  nest <- paste0(
    if (attr(auc, "partial.auc.correct")) "Corrected " else "", smoothed,
    "pAUC (", attr(auc, "partial.auc")[1], "-", attr(auc, "partial.auc")[2], " ", attr(auc, "partial.auc.focus"),
    ")", of
  )
  sub("Corrected Smoothed", "Corrected smoothed", nest)
}

roc.test.roc <- function(roc1, roc2,
                         method = c("delong", "bootstrap", "venkatraman", "sensitivity", "specificity", "ml", "metz.kronman", "unbiased", "hanley.mcneil", "hanley.mcneil.exp"),
                         sensitivity = NULL, specificity = NULL,
                         alternative = c("two.sided", "less", "greater", "equivalence"),
                         mu = NULL,
                         paired = NULL,
                         reuse.auc = TRUE,
                         boot.n = 2000, boot.stratified = TRUE,
                         ties.method = "random",
                         progress = getOption("pROCProgress", interactive()),
                         parallel = FALSE,
                         conf.level = 0.95,
                         cl = NULL,
                         paired.na.action = NULL,
                         ...) {
  roc_utils_stop_if_not_curve(roc1, "roc1")
  alternative <- match.arg(alternative)
  mu <- roc_test_check_mu(mu, alternative)
  paired <- roc_utils_check_paired(paired)
  if (!missing(method) && !is.null(method)) {
    method <- match.arg(method)
  }
  paired.na.action <- roc_utils_check_paired_na_action(paired.na.action, identical(method, "unbiased") || roc_utils_is_clustered(roc1))
  # The rate held fixed to test one point of the curves instead of their AUC,
  # if any: with method = "ml", or without a method (the other methods are a
  # test of the AUC, or read their own rate)
  at <- if (missing(method) || is.null(method) || method == "ml") roc_test_at(sensitivity, specificity)
  data.names <- roc_test_data_names(substitute(roc1), if (!missing(roc2)) substitute(roc2))
  if (!missing(roc2) && is_multiclass(roc2)) {
    stop("'roc.test' cannot compare a ROC curve with a multiclass ROC curve.", call. = FALSE)
  }
  if (!missing(roc2)) {
    roc_utils_stop_if_pr_area(roc2, "roc.test")
  }
  if (missing(roc2)) {
    if (isTRUE(paired)) {
      stop("'roc2' is missing for paired test")
    }
    roc_test_check_conf_level(conf.level)
    smooth <- roc_utils_is_smoothed(roc1)
    if (smooth) {
      roc_utils_stop_if_numeric_density(roc1, "the statistic on")
    }
    roc1 <- roc_utils_with_auc(roc1, reuse.auc, ...)
    if (!is.null(at)) {
      stop(sprintf("The test at a fixed %s requires two ROC curves.", at$rate))
    }
    if (missing(method) || is.null(method)) {
      # As var()
      method <- if (roc_utils_has_ml(roc1)) {
        "ml"
      } else if (has.partial.auc(roc1$auc) || smooth || !is.null(roc1$weights)) {
        "bootstrap"
      } else {
        "delong"
      }
    } else {
      method <- match.arg(method)
      if (method %in% c("delong", "unbiased")) {
        if (has.partial.auc(roc1$auc)) {
          stop(roc_utils_no_delong("partial AUC", method))
        }
        if (smooth) {
          stop(roc_utils_no_delong("smoothed ROCs", method))
        }
      } else if (method == "ml") {
        roc_utils_stop_if_no_ml(roc1)
      } else if (method == "metz.kronman") {
        roc_test_stop_if_no_metz_kronman(list(roc1), FALSE, has.partial.auc(roc1$auc), alternative, mu)
        roc_utils_warn_deprecated_parallel(parallel)
        return(roc_test_metz_kronman_one_curve(roc1, data.names))
      } else if (is_hanley_mcneil(method)) {
        hanley_mcneil_stop_if_unsupported(roc1, call = NULL)
      } else if (method != "bootstrap") {
        stop(sprintf("method=\"%s\" requires two ROC curves.", method))
      }
    }
    return(roc_test_one_curve(roc1, method, alternative, mu, boot.n, boot.stratified,
      progress = progress, parallel = parallel, conf.level = conf.level, cl = cl,
      data.names = data.names
    ))
  }
  if (roc_utils_is_auc(roc2)) {
    roc2 <- roc_utils_with_auc(roc2)
  }
  roc_utils_stop_if_not_curve(roc2, "roc2")

  if (roc_utils_is_perfect_curve(roc1) && roc_utils_is_perfect_curve(roc2)) {
    warning("roc.test() of two ROC curves with AUC == 1 has always p.value = 1 and can be misleading.")
  }
  progress <- roc_utils_normalise_progress(progress)
  roc_utils_warn_deprecated_parallel(parallel)

  input1 <- roc1
  input2 <- roc2
  smoothing.args <- list()
  smooth1 <- roc_utils_is_smoothed(roc1)
  if (smooth1) {
    roc_utils_stop_if_numeric_density(roc1, "the statistic on")
    smoothing.args$roc1 <- roc1$smoothing.args
  }
  smooth2 <- roc_utils_is_smoothed(roc2)
  if (smooth2) {
    roc_utils_stop_if_numeric_density(roc2, "the statistic on")
    smoothing.args$roc2 <- roc2$smoothing.args
  }

  rocs.are.paired <- roc_utils_paired(roc1, roc2, paired, paired.na.action)
  paired <- isTRUE(rocs.are.paired)
  # the positions of the observations of each patient in paired curves
  pairing <- attr(rocs.are.paired, "pairing")
  if (paired) {
    # the curves as paired: also those of the ML fit
    input1 <- roc1 <- attr(rocs.are.paired, "roc1")
    input2 <- roc2 <- attr(rocs.are.paired, "roc2")
  }
  # The AUCs of the curves as paired, before they are unsmoothed
  roc1 <- roc_utils_with_auc(roc1, reuse.auc, ...)
  roc2 <- roc_utils_with_auc(roc2, reuse.auc, ...)
  paired1 <- roc1
  paired2 <- roc2
  # Unsmooth after the pairing, which re-pairs smoothed curves with their
  # smoothed AUC
  if (smooth1) {
    roc1 <- roc_utils_unsmooth(roc1)
  }
  if (smooth2) {
    roc2 <- roc_utils_unsmooth(roc2)
  }

  # Test on fractions: the curves can have different scales (percent). The
  # estimates are reported on the scale of their curve, the CI of the
  # difference on the scale of roc1.
  scale <- ifelse(c(roc1$percent, roc2$percent), 100, 1)
  reported1 <- roc1
  reported2 <- roc2
  roc1 <- roc_test_unpercent(roc1)
  roc2 <- roc_test_unpercent(roc2)

  roc_utils_warn_different_specifications(list(roc1$auc, roc2$auc), list(smoothing.args$roc1, smoothing.args$roc2))

  if (!is.null(at) && (missing(method) || is.null(method))) {
    # One point of the curves is tested by ML if both have an ML fit, as
    # their AUC, and with the bootstrap otherwise. The method is then checked
    # as one given in the call.
    # No bootstrap of a proper curve by default: it is fitted again at each
    # replicate.
    ml <- (!is.null(coef(input1)) && !is.null(coef(input2))) || !is.null(input1$proper) || !is.null(input2$proper)
    method <- if (ml) "ml" else at$rate
  }
  if (missing(method) | is.null(method)) {
    if (paired) {
      roc_utils_stop_if_paired_proper(list(input1, input2))
    }
    if (has.partial.auc(roc1$auc) || has.partial.auc(roc2$auc)) {
      method <- "bootstrap"
    } else if (roc_utils_has_ml(input1, roc1$auc) && roc_utils_has_ml(input2, roc2$auc) && (!paired || roc_utils_has_binormal_fits(input1, input2))) {
      method <- "ml"
    } else if (smooth1 || smooth2) {
      method <- "bootstrap"
    } else if (roc1$direction != roc2$direction) {
      # delong doesn't work well with opposite directions (will report high significance if roc1$auc and roc2$auc are similar and high)
      method <- "bootstrap"
    } else if (!is.null(roc1$weights) || !is.null(roc2$weights)) {
      method <- "bootstrap"
    } else {
      method <- "delong"
    }
  } else {
    method <- match.arg(method)
    if (method %in% c("delong", "unbiased")) {
      if (has.partial.auc(roc1$auc) || has.partial.auc(roc2$auc)) {
        stop(roc_utils_no_delong("partial AUC", method))
      }
      if (smooth1 || smooth2) {
        stop(roc_utils_no_delong("smoothed ROCs", method))
      }
      if (method == "unbiased" && paired) {
        delong_stop_if_partially_paired(pairing)
      }
      if (roc1$direction != roc2$direction) {
        warning(sprintf("%s should not be applied to ROC curves with a different direction.", roc_utils_delong_name(method)))
      }
    } else if (method == "venkatraman") {
      roc_test_stop_if_mu(mu, "Venkatraman's test")
      roc_utils_stop_if_weighted(roc1, "Venkatraman's test")
      roc_utils_stop_if_clustered(roc1, "Venkatraman's test")
      roc_utils_stop_if_weighted(roc2, "Venkatraman's test")
      roc_utils_stop_if_clustered(roc2, "Venkatraman's test")
      if (has.partial.auc(roc1$auc) || has.partial.auc(roc2$auc)) {
        stop("Venkatraman's test is not supported for partial AUC.")
      }
      if (smooth1 || smooth2) {
        stop("Venkatraman's test is not supported for smoothed ROCs.")
      }
      if (roc1$direction != roc2$direction) {
        warning("Venkatraman's test should not be applied to ROC curves with different directions.")
      }
      if (alternative != "two.sided") {
        stop("Only two-sided tests are available for Venkatraman.")
      }
    } else if (method == "ml" && !is.null(at)) {
      proper <- !is.null(input1$proper) || !is.null(input2$proper)
      if (is.null(coef(input1)) || is.null(coef(input2))) {
        # no bootstrap of proper curves: it fits them again at each replicate
        stop(sprintf(
          "The ML test at a fixed %s is only supported for curves smoothed with method=\"binormal\" or \"proper\".%s",
          at$rate, if (proper) "" else sprintf(" Use method=\"%s\" instead.", at$rate)
        ), call. = FALSE)
      }
      if (paired && proper) {
        stop(sprintf("The ML test at a fixed %s is not supported for paired ROC curves smoothed with method=\"proper\". Test the curves as unpaired with paired=FALSE, or smooth them with method=\"binormal\".", at$rate), call. = FALSE)
      }
      for (curve in list(input1, input2)) proper_binormal_stop_if_clustered(curve, boot = at$rate)
      roc_test_stop_if_mu(mu, sprintf("the ML test at a fixed %s", at$rate))
      roc_test_stop_if_scales_differ(scale, sprintf("The ML test at a fixed %s", at$rate))
      if (at$value < 0 || at$value > scale[1]) {
        stop(sprintf("Argument '%s' must be between 0 and %s.", at$rate, scale[1]), call. = FALSE)
      }
    } else if (method == "ml") {
      roc_utils_stop_if_no_ml(input1, roc1$auc)
      roc_utils_stop_if_no_ml(input2, roc2$auc)
      if (paired) {
        roc_utils_stop_if_no_paired_ml(input1, input2)
      }
    } else if (is_hanley_mcneil(method)) {
      if (paired) {
        stop(roc_utils_no_hanley_mcneil("paired ROC curves"))
      }
      # the curves are no longer smoothed
      if (smooth1 || smooth2) {
        stop(roc_utils_no_hanley_mcneil("smoothed ROCs"))
      }
      hanley_mcneil_stop_if_unsupported(roc1, call = NULL)
      hanley_mcneil_stop_if_unsupported(roc2, call = NULL)
    } else if (method == "metz.kronman") {
      roc_test_stop_if_no_metz_kronman(list(input1, input2), paired, has.partial.auc(roc1$auc) || has.partial.auc(roc2$auc), alternative, mu)
    } else if (method %in% c("sensitivity", "specificity")) {
      roc_test_stop_if_scales_differ(scale, sprintf("method=\"%s\"", method))
    }
  }

  # Venkatraman's test compares the patients of both curves only (it
  # refuses smoothed curves)
  if (paired && method == "venkatraman") {
    rocs <- roc_utils_complete_pair(attr(rocs.are.paired, "roc1"), attr(rocs.are.paired, "roc2"))
    reported1 <- roc_utils_with_auc(rocs[[1]], reuse.auc, ...)
    reported2 <- roc_utils_with_auc(rocs[[2]], reuse.auc, ...)
    roc1 <- roc_test_unpercent(reported1)
    roc2 <- roc_test_unpercent(reported2)
  }

  # The curves as tested, with the AUC specification of the test: the smoothed
  # ones as paired (the pairing fitted them again if it removed observations),
  # without their CI. Those on fractions for the test (a percent curve fitted
  # again on fractions), and those on the scale of the input curves for the
  # estimates and the returned curves.
  curve1 <- roc1
  curve2 <- roc2
  if (smooth1) {
    reported1 <- paired1
    reported1$ci <- NULL
    curve1 <- if (reported1$percent) roc_utils_resmooth_as(roc1, input1, reuse.auc = TRUE) else reported1
  }
  if (smooth2) {
    reported2 <- paired2
    reported2$ci <- NULL
    curve2 <- if (reported2$percent) roc_utils_resmooth_as(roc2, input2, reuse.auc = TRUE) else reported2
  }

  estimate <- c(reported1$auc, reported2$auc)
  names(estimate) <- c(roc_test_auc_name(reported1$auc, "roc1", smooth1), roc_test_auc_name(reported2$auc, "roc2", smooth2))
  # 'mu' is on the scale of roc1, as the CI, and on fractions for the test
  null.value <- roc_test_null_value(mu, 0, "difference in AUC")
  mu <- if (!is.null(mu)) mu / scale[1]
  htest <- list(
    alternative = alternative,
    data.names = data.names,
    data.name = data.names, # the standard htest element
    estimate = estimate,
    null.value = null.value
  )
  class(htest) <- "htest"

  if (method == "delong") {
    roc_test_check_conf_level(conf.level)
    if (paired) {
      delong.calcs <- delong.paired.calculations(roc1, roc2, pairing)
      htest$method <- "DeLong's test for two correlated ROC curves"
    } else {
      delong.calcs <- delong.unpaired.calculations(roc1, roc2)
      htest$method <- "DeLong's test for two ROC curves"
    }
    htest <- roc_test_normal(htest, if (paired) "Z" else "D", delong.calcs$d, delong.calcs$sig, mu, conf.level)
  } else if (method == "unbiased") {
    roc_test_check_conf_level(conf.level)
    calcs <- delong_unbiased_calculations(roc1, roc2, paired)
    htest$method <- sprintf("Test for two %sROC curves with the unbiased variance", if (paired) "correlated " else "")
    htest <- roc_test_normal(htest, if (paired) "Z" else "D", calcs$d, calcs$sig, mu, conf.level)
  } else if (method == "ml" && !is.null(at)) {
    # McNeil BJ, Hanley JA (1984) Med Decis Making 4:137-150: the normal
    # deviates Z1 and Z2 of the sensitivities of the two curves at a common
    # specificity are compared with (Z1 - Z2) / SE(Z1 - Z2) (Eq. 4, p. 141),
    # where the variance of Z1 - Z2 is var(Z1) + var(Z2) for unpaired curves
    # and that of Eq. 5, from the bivariate fit, for paired curves, as the
    # TPF test of Metz's INDROC and CORROC2. The same on the deviates of the
    # specificities at a common sensitivity, and for unpaired proper curves
    # (rates_roc_ml).
    of <- if (at$rate == "specificity") "se" else "sp"
    rate <- at$value / scale[1]
    if (paired) {
      fits <- roc_test_binormal_fits(input1, input2, pairing)
      point <- binormal_deviate(fits$a, fits$b, of, rate)
      contrast <- as.vector(t(point$gradient * c(1, -1)))
      deviate <- point$deviate
      variance <- if (is.null(fits$W)) sum(contrast * (fits$vcov %*% contrast)) else sum((fits$W %*% contrast)^2)
      sig <- sqrt(variance)
    } else {
      rates <- lapply(list(curve1, curve2), rates_roc_ml, of, rate)
      deviate <- c(rates[[1]]$z, rates[[2]]$z)
      sig <- sqrt(rates[[1]]$sd^2 + rates[[2]]$sd^2)
    }
    tested <- setdiff(c("sensitivity", "specificity"), at$rate)
    d <- deviate[1] - deviate[2]
    if (any(is.infinite(deviate))) {
      # A rate of 0 or 1 (to machine precision) without variance: at the
      # ends of the curves, and for a proper fit at the limit of perfect
      # performance (smooth_roc_proper). Two of them do not differ
      # (roc_test_normal_stat); one has no test.
      sig <- 0
      d <- if (deviate[1] == deviate[2]) 0 else NaN
      if (is.nan(d)) {
        warning(sprintf("The ML test at a fixed %s is undefined: the %s of one of the curves is 0 or 1, without variance.", at$rate, tested), call. = FALSE)
      }
    }
    stat <- roc_test_normal_stat(d, sig)
    htest$statistic <- c(Z = stat)
    htest$p.value <- roc_test_normal_pvalue(stat, alternative)
    htest$method <- sprintf("Wald %s test for two %sbinormal ROC curves", at$rate, if (paired) "correlated " else "")
    names(htest$null.value) <- sprintf("difference in %s at %s %s", tested, at$value, at$rate)
    htest$estimate <- stats::setNames(pnorm(deviate) * scale, sprintf("%s of roc%d at %s %s", tested, 1:2, at$value, at$rate))
  } else if (method == "ml") {
    roc_test_check_conf_level(conf.level)
    if (paired) {
      # The AUCs of the bivariate binormal fit to all the observations:
      # z = (AUC1 - AUC2) / sqrt(var1 + var2 - 2 cov) (MHR p. 120, who print
      # A_z2 - A_z1)
      fit <- binormal_paired_fit(attr(input1, "roc"), attr(input2, "roc"), input1$binormal, input2$binormal, pairing)
      htest$estimate[] <- fit$auc * scale
      tested <- if (is.null(fit$W)) {
        list(d = fit$auc[[1]] - fit$auc[[2]], sd = sqrt(sum(fit$vcov * tcrossprod(c(1, -1)))))
      } else {
        roc_test_contrasts(t(c(1, -1)), fit$auc, fit$W, fit$absW)
      }
      htest$method <- "Wald test for two correlated binormal ROC curves"
    } else {
      # The AUCs of independent samples: z = (AUC1 - AUC2) / sqrt(var1 + var2)
      # (the test of D&A p. 494 for two independent estimates)
      tested <- list(
        d = as.numeric(curve1$auc) - as.numeric(curve2$auc),
        sd = sqrt(sum(vapply(list(curve1, curve2), var_roc_ml, numeric(1))))
      )
      htest$method <- "Wald test for two binormal ROC curves"
    }
    htest <- roc_test_normal(htest, "Z", tested$d, tested$sd, mu, conf.level)
  } else if (is_hanley_mcneil(method)) {
    # The areas of independent samples: z = (A1 - A2) / sqrt(SE1^2 + SE2^2)
    # (Hanley and McNeil, 1983, Eqs. 1 and 3 with r = 0), with the SE of
    # Formula 1 of Hanley and McNeil (1982)
    roc_test_check_conf_level(conf.level)
    htest$method <- roc_test_hanley_mcneil_title(method, "two ROC curves")
    htest <- roc_test_normal(
      htest, "Z", as.numeric(roc1$auc) - as.numeric(roc2$auc),
      sqrt(var_roc_hanley_mcneil(roc1, method) + var_roc_hanley_mcneil(roc2, method)), mu, conf.level
    )
  } else if (method == "metz.kronman") {
    # Metz CE, Kronman HB (1980) J Math Psychol 22:218-243, Eq. 5 (p. 223):
    # with W = S1 + S2, the sum of the variance-covariance matrices of
    # (a, b) of the two curves, [a1 - a2, b1 - b2] W^-1 [a1 - a2, b1 - b2]'
    # is chi-square with 2 degrees of freedom
    # For paired curves, W is the covariance matrix of the differences of
    # the parameters of their bivariate fit
    fits <- if (paired) roc_test_binormal_fits(input1, input2, pairing) else roc_test_binormal_fits(curve1, curve2)
    a <- fits$a
    b <- fits$b
    L <- cbind(diag(2), -diag(2))
    W <- L %*% fits$vcov %*% t(L)
    htest$method <- sprintf("Metz and Kronman's test for two %sbinormal ROC curves", if (paired) "correlated " else "")
    d <- c(a[1] - a[2], b[1] - b[2])
    htest$statistic <- c("X-squared" = roc_test_metz_kronman_stat(d, W))
    htest$parameter <- c("df" = 2)
    htest$p.value <- pchisq(htest$statistic, 2, lower.tail = FALSE)
    htest$null.value <- c("difference in binormal a and b" = 0)
    htest$estimate <- stats::setNames(
      c(a[1], b[1], a[2], b[2]),
      paste(c("a", "b"), "of", rep(c("roc1", "roc2"), each = 2))
    )
  } else if (method == "venkatraman") {
    boot.n <- roc_utils_check_boot_n(boot.n)
    if (paired) {
      stats <- venkatraman.paired.test(roc1, roc2, boot.n, ties.method)
      htest$method <- "Venkatraman's test for two paired ROC curves"
    } else {
      stats <- venkatraman.unpaired.test(roc1, roc2, boot.n, ties.method)
      htest$method <- "Venkatraman's test for two unpaired ROC curves"
    }
    stat <- stats[[1]]
    names(stat) <- "E"
    htest$statistic <- stat
    parameter <- c(boot.n)
    names(parameter) <- "boot.n"
    htest$parameter <- parameter
    pval <- sum(stats[[2]] >= stats[[1]]) / boot.n
    htest$p.value <- pval
    names(htest$null.value) <- "difference in at least one ROC operating point"
    htest$estimate <- NULL # AUC not relevant in venkatraman
  } else { # method == "bootstrap" or "sensitivity" or "specificity"
    roc_test_check_conf_level(conf.level)
    boot.n <- roc_utils_check_boot_n(boot.n)
    if (method == "specificity") {
      if (!is.numeric(specificity) || length(specificity) != 1 || is.na(specificity)) {
        stop("Argument 'specificity' must be numeric of length 1 for a specificity test.")
      }
      boot <- bootstrap.test(roc1, roc2, "sp", specificity / scale[1], pairing, boot.n, boot.stratified, smoothing.args,
        progress = progress, cl = cl
      )
      if (paired) {
        htest$method <- "Specificity test for two correlated ROC curves"
      } else {
        htest$method <- "Specificity test for two ROC curves"
      }
      names(htest$null.value)[] <- sprintf(
        "difference in sensitivity at %s specificity",
        specificity
      )
      htest$estimate <- boot$estimate * scale
      names(htest$estimate) <- sprintf("sensitivity of roc%d at %s specificity", 1:2, specificity)
    } else if (method == "sensitivity") {
      if (!is.numeric(sensitivity) || length(sensitivity) != 1 || is.na(sensitivity)) {
        stop("Argument 'sensitivity' must be numeric of length 1 for a sensitivity test.")
      }
      boot <- bootstrap.test(roc1, roc2, "se", sensitivity / scale[1], pairing, boot.n, boot.stratified, smoothing.args,
        progress = progress, cl = cl
      )
      if (paired) {
        htest$method <- "Sensitivity test for two correlated ROC curves"
      } else {
        htest$method <- "Sensitivity test for two ROC curves"
      }

      names(htest$null.value)[] <- sprintf(
        "difference in specificity at %s sensitivity",
        sensitivity
      )
      htest$estimate <- boot$estimate * scale
      names(htest$estimate) <- sprintf("specificity of roc%d at %s sensitivity", 1:2, sensitivity)
    } else {
      boot <- bootstrap.test(roc1, roc2, "boot", NULL, pairing, boot.n, boot.stratified, smoothing.args,
        progress = progress, cl = cl
      )
      if (paired) {
        htest$method <- "Bootstrap test for two correlated ROC curves"
      } else {
        htest$method <- "Bootstrap test for two ROC curves"
      }
    }
    htest <- roc_test_normal(htest, "D", boot$d, boot$sig, mu, conf.level)
    parameter <- c(boot.n, boot.stratified)
    names(parameter) <- c("boot.n", "boot.stratified")
    htest$parameter <- parameter
  }

  if (!is.null(htest$conf.int)) {
    htest$conf.int <- htest$conf.int * scale[1]
  }
  htest$method <- roc_test_title(htest$method, list(reported1, reported2))
  htest$roc1 <- reported1
  htest$roc2 <- reported2
  htest$p.value <- unname(htest$p.value)
  return(htest)
}

roc.test.clustered.roc <- roc.test.roc

# The title of a test of the curves 'rocs', which tells that one is clustered
roc_test_title <- function(title, rocs) {
  paste0(title, if (any(vapply(rocs, roc_utils_is_clustered, logical(1)))) " with clustered data")
}

# The rate held fixed by the test of one point of two curves: the one
# given of 'sensitivity' and 'specificity' (its name, and its value, a single
# number on the scale of the curves), NULL if neither is
roc_test_at <- function(sensitivity, specificity) {
  if (!is.null(sensitivity) && !is.null(specificity)) {
    stop("Only one of 'sensitivity' and 'specificity' can be given.", call. = FALSE)
  }
  at <- if (!is.null(sensitivity)) {
    list(rate = "sensitivity", value = sensitivity)
  } else if (!is.null(specificity)) {
    list(rate = "specificity", value = specificity)
  }
  if (!is.null(at) && (!is.numeric(at$value) || length(at$value) != 1 || is.na(at$value))) {
    # as the bootstrap test
    stop(sprintf("Argument '%s' must be numeric of length 1 for a %s test.", at$rate, at$rate), call. = FALSE)
  }
  # without the dimensions of a 1 x 1 matrix
  at$value <- as.vector(at$value)
  at
}

# 'sensitivity' and 'specificity' are on the scale of the curves ('scale':
# 1, or 100 with percent = TRUE, of each curve)
roc_test_stop_if_scales_differ <- function(scale, test) {
  if (scale[1] != scale[2]) {
    stop(sprintf("%s requires two ROC curves on the same scale (both with or both without percent = TRUE).", test), call. = FALSE)
  }
}

# The binormal parameters a and b of two curves smoothed with
# method = "binormal" and the covariance matrix of (a1, b1, a2, b2): those of
# the fit of each curve, which are independent, or, with the 'pairing' of
# paired curves, of their bivariate fit to all the observations, as Metz's
# CORROC2 (and ROCKIT for partially paired curves, MHR p. 113)
roc_test_binormal_fits <- function(curve1, curve2, pairing = NULL) {
  if (!is.null(pairing)) {
    fit <- binormal_paired_fit(attr(curve1, "roc"), attr(curve2, "roc"), curve1$binormal, curve2$binormal, pairing)
    return(list(a = fit$a, b = fit$b, vcov = fit$vcov.parameters, W = fit$W.parameters))
  }
  vcov <- matrix(0, 4, 4)
  vcov[1:2, 1:2] <- binormal_vcov(curve1$binormal)
  vcov[3:4, 3:4] <- binormal_vcov(curve2$binormal)
  list(a = c(curve1$binormal$a, curve2$binormal$a), b = c(curve1$binormal$b, curve2$binormal$b), vcov = vcov)
}

# The name of the test of Hanley and McNeil with 'method' for 'what'
roc_test_hanley_mcneil_title <- function(method, what) {
  sprintf("Hanley and McNeil's test%s for %s", if (method == "hanley.mcneil.exp") " with the exponential model" else "", what)
}

# Statistic d / sig of a difference d with standard error sig, standard
# normal under the null hypothesis. No difference with zero variance gives 0
# instead of NaN.
roc_test_normal_stat <- function(d, sig) {
  stat <- d / sig
  # (sig is NaN for a variance below zero)
  if (is.nan(stat) && isTRUE(d == 0 && sig == 0)) {
    stat <- 0
  }
  stat
}

# The null value(s) 'mu' of roc.test, checked: NULL for the default of the
# test, or a single number; with alternative = "equivalence", the lower and
# upper equivalence bounds (a single value gives -|mu| and |mu|, as in
# TOSTER)
roc_test_check_mu <- function(mu, alternative, call = sys.call(-1)) {
  if (alternative != "equivalence") {
    if (!is.null(mu) && !roc_utils_is_single_number(mu)) {
      stop(simpleError("'mu' must be a single number.", call))
    }
    return(mu)
  }
  if (is.null(mu)) {
    stop(simpleError("'mu' must give the equivalence bounds with alternative = \"equivalence\".", call))
  }
  if (!(is.numeric(mu) || is.logical(mu)) || !length(mu) %in% 1:2 || !all(is.finite(mu))) {
    stop(simpleError("'mu' must be one or two finite numbers with alternative = \"equivalence\".", call))
  }
  bounds <- if (length(mu) == 1) c(-abs(mu), abs(mu)) else sort(unname(mu))
  if (bounds[1] == bounds[2]) {
    stop(simpleError("The equivalence bounds in 'mu' must differ.", call))
  }
  bounds
}

# Refuses 'mu' for the tests that have no null value to set
roc_test_stop_if_mu <- function(mu, test) {
  if (!is.null(mu)) {
    stop(sprintf("'mu' is not supported with %s.", test), call. = FALSE)
  }
}

# The null value of roc.test, named 'name': 'mu' if given, 'default'
# otherwise (with "equivalence", 'mu' holds the two bounds)
roc_test_null_value <- function(mu, default, name) {
  null.value <- if (is.null(mu)) default else mu
  stats::setNames(null.value, rep(name, length(null.value)))
}

# Statistic, p-value and CI of the difference d with standard error sig,
# tested against the null value(s) mu (NULL: 0) for the alternative of
# htest, with the statistic named 'name'. The CI is on the scale of d.
# With "equivalence", the two one-sided tests of H0: d <= mu[1] and of
# H0: d >= mu[2] (Liu et al., 2006, p. 1222): equivalence is concluded at
# level alpha if both are rejected, so the p-value is the larger of the two,
# reported with its statistic, as TOSTER does. The CI is the two-sided one
# at conf.level (Chen et al., 2012, p. 1161).
roc_test_normal <- function(htest, name, d, sig, mu, conf.level) {
  alternative <- htest$alternative
  if (is.null(mu)) {
    mu <- 0
  }
  stat <- vapply(mu, function(m) roc_test_normal_stat(d - m, sig), numeric(1))
  if (alternative == "equivalence") {
    p <- c(pnorm(-stat[1]), pnorm(stat[2]))
    i <- if (anyNA(p)) 1 else which.max(p)
    htest$p.value <- max(p)
    alternative <- "two.sided" # for the CI
  } else {
    i <- 1
    htest$p.value <- unname(roc_test_normal_pvalue(stat, alternative))
  }
  htest$statistic <- stats::setNames(stat[i], name)
  htest$conf.int <- roc_test_ci_normal(d, sig, conf.level, alternative)
  htest
}

# p-value of a statistic with a standard normal distribution under the null
# hypothesis, for the alternative of roc.test
roc_test_normal_pvalue <- function(stat, alternative) {
  if (alternative == "two.sided") {
    2 * pnorm(-abs(stat))
  } else if (alternative == "greater") {
    pnorm(-stat)
  } else {
    pnorm(stat)
  }
}

# Checks conf.level for the tests that return a CI
roc_test_check_conf_level <- function(conf.level) {
  # A logical counts as a number, as in t.test()
  if (!is.numeric(conf.level) && !is.logical(conf.level)) {
    stop("conf.level must be numeric between 0 and 1.")
  } else if (!roc_utils_is_single_number(conf.level)) {
    stop("conf.level must be a single number between 0 and 1.")
  } else if (0 > conf.level || 1 < conf.level) {
    stop("conf.level must be between 0 and 1.")
  }
}

# Normal CI of the difference d with standard error sig, the inverse of the
# Z test. One-sided alternatives give a one-sided interval, as in t.test.
roc_test_ci_normal <- function(d, sig, conf.level, alternative) {
  crit_z <- qnorm(if (alternative == "two.sided") 1 - (1 - conf.level) / 2 else conf.level)
  conf.int <- c(
    if (alternative == "less") -Inf else d - crit_z * sig,
    if (alternative == "greater") Inf else d + crit_z * sig
  )
  attr(conf.int, "conf.level") <- conf.level
  conf.int
}

# A curve on fractions for the tests (roc_utils_unpercent), without its CI,
# which they do not use
roc_test_unpercent <- function(roc) {
  roc$ci <- NULL
  roc_utils_unpercent(roc)
}

# The data names of the curves tested, from their expressions
roc_test_data_names <- function(expr1, expr2 = NULL) {
  paste(c(deparse1(expr1), if (!is.null(expr2)) deparse1(expr2)), collapse = " and ")
}

# Test of one curve against the absence of discrimination: the (partial) AUC
# of the diagonal. Z test on the variance of var(): DeLong (DeLong et al.,
# 1988, p. 841, with L = (1)), ML (Dorfman and Alf, 1969, p. 493-494) or
# bootstrap.
# 'mu', if given, replaces that null value.
roc_test_one_curve <- function(roc1, method, alternative, mu, boot.n, boot.stratified,
                               progress, parallel, conf.level, cl, data.names) {
  smooth <- roc_utils_is_smoothed(roc1)
  estimate <- as.numeric(roc1$auc)
  # A corrected partial AUC is 0.5 on the diagonal, as the full AUC
  corrected <- isTRUE(attr(roc1$auc, "partial.auc.correct"))
  null.value <- roc_test_null_value(
    mu,
    roc_utils_min_partial_auc(if (corrected) FALSE else attr(roc1$auc, "partial.auc"), roc1$percent),
    roc_test_auc_name(roc1$auc, NULL, smooth)
  )
  names(estimate) <- names(null.value)[1]
  if (method == "bootstrap") {
    boot.n <- roc_utils_check_boot_n(boot.n)
  }
  sig <- sqrt(var(roc1,
    method = method, boot.n = boot.n, boot.stratified = boot.stratified,
    progress = progress, parallel = parallel, cl = cl
  ))

  htest <- list(
    estimate = estimate,
    null.value = null.value,
    alternative = alternative,
    method = switch(method,
      delong = "DeLong's test for one ROC curve",
      unbiased = "Test for one ROC curve with the unbiased variance",
      bootstrap = "Bootstrap test for one ROC curve",
      ml = "Wald test for one binormal ROC curve",
      roc_test_hanley_mcneil_title(method, "one ROC curve")
    ),
    data.names = data.names,
    data.name = data.names, # the standard htest element
    roc1 = roc1
  )
  htest$method <- roc_test_title(htest$method, list(roc1))
  htest <- roc_test_normal(htest, if (method == "bootstrap") "D" else "Z", estimate[[1]], sig, unname(null.value), conf.level)
  if (method == "bootstrap") {
    htest$parameter <- c(boot.n = boot.n, boot.stratified = boot.stratified)
  }
  class(htest) <- "htest"
  htest
}

# Metz and Kronman's tests compare the parameters a and b of curves smoothed
# with method = "binormal", independent (Metz CE, Kronman HB (1980) J Math
# Psychol 22:218-243, pp. 220 and 242) or two paired ones, which have a
# paired fit (binormal_paired_fit). 'partial': whether a partial AUC was
# requested.
roc_test_stop_if_no_metz_kronman <- function(curves, paired, partial, alternative, mu) {
  for (curve in curves) roc_utils_stop_if_clustered(curve, "Metz and Kronman's test")
  roc_test_stop_if_mu(mu, "Metz and Kronman's test")
  if (any(vapply(lapply(curves, `[[`, "binormal"), is.null, logical(1)))) {
    stop("Metz and Kronman's test is only supported for curves smoothed with method=\"binormal\".", call. = FALSE)
  }
  if (paired && length(curves) > 2) {
    stop("Metz and Kronman's test is not supported for more than two paired ROC curves.", call. = FALSE)
  }
  if (partial) {
    stop("Metz and Kronman's test is not supported for partial AUC.", call. = FALSE)
  }
  if (alternative != "two.sided") {
    stop("Only two-sided tests are available for Metz and Kronman's test.", call. = FALSE)
  }
}

# Test of one binormal curve against the chance line, a = 0 and b = 1 (Metz
# and Kronman, 1980, Eq. 2, p. 222): with S the variance-covariance matrix of
# (a, b), [a, b - 1] S^-1 [a, b - 1]' is chi-square with 2 degrees of freedom
roc_test_metz_kronman_one_curve <- function(roc1, data.names) {
  fit <- roc1$binormal
  null.value <- c(a = 0, b = 1)
  estimate <- c(a = fit$a, b = fit$b)
  d <- estimate - null.value
  stat <- roc_test_metz_kronman_stat(d, binormal_vcov(fit))
  htest <- list(
    statistic = c("X-squared" = stat),
    parameter = c(df = 2),
    p.value = pchisq(stat, 2, lower.tail = FALSE),
    estimate = estimate,
    null.value = null.value,
    alternative = "two.sided",
    method = "Metz and Kronman's test for one binormal ROC curve",
    data.names = data.names,
    data.name = data.names, # the standard htest element
    roc1 = roc1
  )
  class(htest) <- "htest"
  htest
}

# The statistic d' S^-1 d of Metz and Kronman, NA where the variance S of
# the parameters is undefined (binormal_vcov)
roc_test_metz_kronman_stat <- function(d, S) {
  if (anyNA(S)) NA_real_ else sum(d * solve(S, d))
}

# The binormal parameters (theta: a and b of each curve in turn) of a list of
# curves ('x' is the value of roc_utils_list_rocs), and a factor W of their
# covariance matrix S (S = W'W): that of the paired fit of two paired curves,
# or one block per curve for unpaired curves, which are independent. NA where
# the variance of a curve is undefined (binormal_vcov).
roc_test_metz_kronman_calcs <- function(x) {
  fits <- lapply(x$curves, `[[`, "binormal")
  if (x$paired) {
    fit <- binormal_paired_fit(x$rocs[[1]], x$rocs[[2]], fits[[1]], fits[[2]], x$pairing)
    W <- if (anyNA(fit$vcov.parameters)) fit$vcov.parameters else chol(fit$vcov.parameters)
    return(list(theta = as.vector(rbind(fit$a, fit$b)), W = W, absW = abs(W)))
  }
  W <- matrix(0, 2 * length(fits), 2 * length(fits))
  for (i in seq_along(fits)) {
    vcov <- binormal_vcov(fits[[i]])
    W[2 * i - 1:0, 2 * i - 1:0] <- if (anyNA(vcov)) NA else chol(vcov)
  }
  list(theta = unlist(lapply(fits, function(fit) c(fit$a, fit$b))), W = W, absW = abs(W))
}
