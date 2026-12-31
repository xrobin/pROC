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

# The confidence intervals at points of a curve, for confint and the
# superseded ci functions: plain values, without class.

# The CI of the sensitivities at the specificities 'at' (of = "se") or of
# the specificities at the sensitivities 'at' ("sp") of a curve, for ci.se,
# ci.sp and confint. 'method' is NULL for the default, or one of
# ci_rates_method(). 'conf.level' and 'sides' are checked by the callers.
# Errors name 'call', the call of the caller.
ci_rates <- function(curve, of, at, conf.level, method, boot.n, boot.stratified, sides, progress, cl, call = sys.call(-1)) {
  force(call)
  if (ci_rates_method(curve, of, method, call) == "ml") {
    return(ci_rates_ml(curve, of, at, conf.level, sides, call))
  }
  progress <- roc_utils_normalise_progress(progress)
  if (inherits(curve, "smooth.roc")) {
    roc_utils_stop_if_numeric_density(curve, "CI of")
    # The empirical curve, resampled and smoothed again
    roc <- attr(curve, "roc")
    smoothing.args <- curve$smoothing.args
  } else {
    roc <- curve
    smoothing.args <- NULL
  }

  # One NA per requested value for a replicate that cannot be computed
  na <- rep(NA_real_, length(at))
  boot.n <- roc_utils_check_boot_n(boot.n)
  perfs <- if (of == "se") {
    bootstrap.replicates(boot.n, bootstrap.replicate,
      roc = roc_utils_sort_for_resampling(roc, boot.stratified), stratified = boot.stratified,
      statistic = bootstrap.se, sp = at, na = na, smoothing.args = smoothing.args,
      FUN.VALUE = na, simplify = "rows", progress = progress, cl = cl
    )
  } else {
    bootstrap.replicates(boot.n, bootstrap.replicate,
      roc = roc_utils_sort_for_resampling(roc, boot.stratified), stratified = boot.stratified,
      statistic = bootstrap.sp, se = at, na = na, smoothing.args = smoothing.args,
      FUN.VALUE = na, simplify = "rows", progress = progress, cl = cl
    )
  }
  perfs <- roc_utils_drop_na_replicates(perfs, margin = 1L, ignore = is.na(at))

  ci <- t(apply(perfs, 2, roc_utils_ci_quantile, conf.level = conf.level, sides = sides, range = c(0, ifelse(roc$percent, 100, 1))))
  rownames(ci) <- paste(at, ifelse(roc$percent, "%", ""), sep = "")

  attr(ci, "conf.level") <- conf.level
  attr(ci, "sides") <- sides
  attr(ci, "method") <- "bootstrap"
  attr(ci, "boot.n") <- boot.n
  attr(ci, "boot.stratified") <- boot.stratified
  attr(ci, if (of == "se") "specificities" else "sensitivities") <- at
  attr(ci, "roc") <- roc_utils_bare_curve(curve)
  return(ci)
}

# The method of ci_rates(): by maximum likelihood on a binormal smoothed curve
# by default, and the bootstrap otherwise. 'asymptotic' is TRUE where
# ci_rates_asymptotic() is available too, for the error message.
ci_rates_method <- function(curve, of, method, call, asymptotic = FALSE) {
  ml <- !is.null(curve$binormal)
  if (is.null(method)) {
    return(if (ml) "ml" else "bootstrap")
  }
  methods <- c("bootstrap", if (ml) "ml")
  matched <- pmatch(method, methods)
  if (length(matched) != 1 || is.na(matched)) {
    available <- sprintf("\"%s\"", c(methods, if (asymptotic) "asymptotic"))
    stop(simpleError(sprintf(
      "Only method = %s %s available for the confidence intervals of '%s'.",
      paste(available, collapse = " and "), if (length(available) == 1) "is" else "are", of
    ), call))
  }
  methods[matched]
}

# The pointwise CI of ci_rates() on a binormal smoothed curve, from the
# variance-covariance matrix of its a and b (binormal_vcov). The
# curve is the line Z(TPF) = a + b Z(FPF), with Z = qnorm: the CI is a normal
# interval on that scale, back-transformed.
# - "se": Z(TPF) at a fixed FPF, of variance
#   var(a) + 2 Z(FPF) cov(a, b) + Z(FPF)^2 var(b) (McNeil BJ, Hanley JA (1984)
#   Med Decis Making 4:137-150, Eq. 3 p. 140, where Z is the upper-tail
#   deviate, hence a minus sign);
# - "sp": Z(FPF) = (Z(TPF) - a) / b at a fixed TPF, the line of parameters
#   a / b and 1 / b of Ma G, Hall WJ (1993) Med Decis Making 13:191-197,
#   Eq. 8' p. 194. Its variance with their covariance matrix is the one above
#   at that Z(FPF), divided by b^2.
# Errors name 'call', the call of the caller.
ci_rates_ml <- function(curve, of, at, conf.level, sides, call) {
  one <- if (curve$percent) 100 else 1
  points <- if (of == "se") "specificities" else "sensitivities"
  if (!is.numeric(at) || length(at) == 0 || any(at < 0 | at > one, na.rm = TRUE)) {
    stop(simpleError(sprintf("'%s' must be numbers within the interval [0,%s].", points, one), call))
  }
  a <- curve$binormal$a
  b <- curve$binormal$b
  vcov <- binormal_vcov(curve$binormal)
  z <- qnorm(at / one)
  z.fpf <- if (of == "se") -z else (z - a) / b
  sd <- sqrt(vcov["a", "a"] + 2 * z.fpf * vcov["a", "b"] + z.fpf^2 * vcov["b", "b"])
  if (of == "se") {
    z.rate <- a + b * z.fpf
  } else {
    z.rate <- -z.fpf
    sd <- sd / b
  }

  # the probabilities of the bounds and the estimate, as in ci_parameters()
  tail <- roc_utils_ci_tail(conf.level, sides)
  probs <- c(if (sides == "upper") 0 else tail, .5, if (sides == "lower") 1 else 1 - tail)
  ci <- pnorm(z.rate + outer(sd, qnorm(probs)))
  ci[, 2] <- pnorm(z.rate)
  # Every binormal curve goes through (0, 0) and (1, 1): these points have no
  # variance, and a one-sided interval extends to the limit of the range
  ends <- which(is.infinite(z))
  ci[ends, ] <- pnorm(z.rate[ends])
  if (sides == "lower") {
    ci[ends, 3] <- 1
  } else if (sides == "upper") {
    ci[ends, 1] <- 0
  }
  ci <- ci * one
  dimnames(ci) <- list(paste(at, if (curve$percent) "%" else "", sep = ""), names(quantile(0, probs)))

  attr(ci, "conf.level") <- conf.level
  attr(ci, "sides") <- sides
  attr(ci, "method") <- "ml"
  attr(ci, points) <- at
  attr(ci, "roc") <- roc_utils_bare_curve(curve)
  ci
}

# The asymptotic CI of ci_rates() on an empirical curve of a numeric
# predictor without observation weights, for confint: a normal interval of
# the rate, on the scale 'scale' (roc_utils_auc_ci), with the variance of
# Pepe MS (2003) The Statistical Evaluation of Medical Tests for
# Classification and Prediction, Oxford University Press, pp. 100-101:
# - "se": the sensitivity ROC(t) at a fixed false positive rate t, Eq. 5.2,
#   ROC(t) (1 - ROC(t)) / n_cases + LR^2 t (1 - t) / n_controls;
# - "sp": the specificity at a fixed sensitivity, Eq. 5.3, the same with the
#   classes exchanged, hence with 1 / LR.
# LR is the likelihood ratio at the threshold c* of that fixed rate in the
# class it is fixed in, the quantile of that class; the first term is the
# binomial variance at a fixed threshold, and the second that of estimating
# the threshold. LR is estimated with kernel densities of the two classes
# (p. 101) on the scale of the predictor, as Pepe's Stata program emroc.ado
# does (roc_utils_kernel_density): the CI changes with a monotone
# transformation of the predictor, unlike the curve. Where the rate is fixed
# at 0 or 1 the threshold is beyond the data and the second term is null.
# Errors name 'call', the call of the caller.
ci_rates_asymptotic <- function(curve, of, at, conf.level, scale, sides, call = sys.call(-1)) {
  force(call)
  scale <- match.arg(scale, c("auc", "logit"))
  one <- if (curve$percent) 100 else 1
  points <- if (of == "se") "specificities" else "sensitivities"
  if (!is.numeric(at) || length(at) == 0 || any(at < 0 | at > one, na.rm = TRUE)) {
    stop(simpleError(sprintf("'%s' must be numbers within the interval [0,%s].", points, one), call))
  }
  if (of == "se") {
    rate <- coords(curve, x = at, input = "specificity", ret = "sensitivity")[, 1] / one
    fixed <- curve$controls
    varying <- curve$cases
    # the controls are below the threshold of a specificity, unless reversed
    lower <- curve$direction == "<"
  } else {
    rate <- coords(curve, x = at, input = "sensitivity", ret = "specificity")[, 1] / one
    fixed <- curve$cases
    varying <- curve$controls
    lower <- curve$direction == ">"
  }
  at.fraction <- at / one
  threshold <- quantile(fixed, if (lower) at.fraction else 1 - at.fraction, names = FALSE)
  # the slope of the rate against the fixed one: LR for "se", 1 / LR for "sp"
  slope <- roc_utils_kernel_density(varying, threshold) / roc_utils_kernel_density(fixed, threshold)
  threshold.variance <- at.fraction * (1 - at.fraction) / length(fixed)
  variance <- rate * (1 - rate) / length(varying) + ifelse(threshold.variance == 0, 0, slope^2 * threshold.variance)

  ci <- t(mapply(roc_utils_auc_ci, rate, sqrt(variance), MoreArgs = list(conf.level = conf.level, scale = scale, sides = sides))) * one
  rownames(ci) <- paste(at, ifelse(curve$percent, "%", ""), sep = "")

  attr(ci, "conf.level") <- conf.level
  attr(ci, "sides") <- sides
  attr(ci, "method") <- "asymptotic"
  attr(ci, "scale") <- scale
  attr(ci, points) <- at
  attr(ci, "roc") <- roc_utils_bare_curve(curve)
  ci
}

# The Gaussian kernel density estimate of the observations 'x' at 'at', with
# the bandwidth bw.nrd0(x) of density(). NA with fewer than 2 observations,
# which have no bandwidth.
roc_utils_kernel_density <- function(x, at) {
  if (length(x) < 2) {
    return(rep(NA_real_, length(at)))
  }
  bw <- bw.nrd0(x)
  vapply(at, function(value) mean(dnorm(value, x, bw)), numeric(1))
}

# The CI of the specificities and sensitivities at 'thresholds' of an
# empirical curve, for ci.thresholds and confint. 'auc' is the AUC whose
# partial range the special thresholds ("best", ...) are searched in, or NULL
# for the whole curve, and '...' further arguments of coords() to find them.
# 'binomial' is NULL for the bootstrap, or a binomial interval (ci_binomial)
# on a curve without observation weights: not 'method', which ci.thresholds
# passes in '...'. Errors name 'call', the call of the caller. 'conf.level' and 'sides' are checked by the
# callers.
ci_thresholds_curve <- function(roc, auc, thresholds, conf.level, boot.n, boot.stratified, sides, progress, cl, ...,
                                binomial = NULL, call = sys.call(-1)) {
  force(call)
  progress <- roc_utils_normalise_progress(progress)
  # The range of the special thresholds (coords)
  roc$auc <- auc
  if (!is.null(auc)) {
    attr(roc$auc, "roc") <- NULL
  }

  special <- coords_special_x(thresholds, roc = roc, keywords = c("all", "best", "local maximas", "convex hull"))
  if (!is.na(special)) {
    thresholds <- special
    thresholds.num <- coords(roc, x = thresholds, input = "threshold", ret = "threshold", ...)[, 1]
    # With a partial AUC, coords(x = "all") also returns the interpolated
    # limits of the window, with an NA threshold: they are not thresholds
    thresholds.num <- thresholds.num[!is.na(thresholds.num)]
    if (length(thresholds.num) == 0) {
      stop(simpleError("No threshold of the ROC curve in the partial AUC range. Pass the curve instead of its partial AUC to consider all thresholds.", call))
    }
    attr(thresholds.num, "coords") <- thresholds
  } else if (is.logical(thresholds)) {
    thresholds.num <- roc$thresholds[thresholds]
    attr(thresholds.num, "logical") <- thresholds
  } else if (is.numeric(thresholds) || is.ordered(thresholds) || is.character(thresholds)) {
    ordered_roc <- roc_utils_is_ordered_roc(roc)
    if (is.numeric(thresholds) && ordered_roc) {
      stop(simpleError("Numeric 'thresholds' is not supported for ordered ROC curves. Pass level labels as character or ordered.", call))
    }
    if ((is.character(thresholds) || is.ordered(thresholds)) && !ordered_roc) {
      if (is.character(thresholds) && length(thresholds) != 1) {
        stop(simpleError("'thresholds' of class character must be of length 1.", call))
      }
      stop(simpleError("'thresholds' must be a numeric or one of \"all\", \"local maximas\", \"convex hull\", \"best\".", call))
    }
    thresholds.num <- thresholds
    if (ordered_roc) {
      # Resolve to a T-scale ordered vector so the bootstrap loop can rank
      # by as.integer() rather than by label.
      thr_idx <- roc_utils_thr_idx(roc, thresholds.num)
      thresholds.num <- roc$thresholds[thr_idx]
    }
  } else {
    stop(simpleError("'thresholds' is not character, logical, ordered or numeric.", call))
  }

  if (is.null(binomial)) {
    # One 2 x length(thresholds) matrix per replicate, stacked into a
    # 2 x length(thresholds) x boot.n array.
    na <- matrix(NA_real_, 2, length(thresholds.num))
    boot.n <- roc_utils_check_boot_n(boot.n)
    perfs <- bootstrap.replicates(boot.n, bootstrap.replicate,
      roc = roc, stratified = boot.stratified, curve = FALSE,
      statistic = bootstrap.thresholds, thresholds = thresholds.num, direction = roc$direction, na = na,
      FUN.VALUE = na, progress = progress, cl = cl
    )
    # Drop the replicates with NA (a class can vanish from a non-stratified
    # resample): one column per replicate, then back to the array
    perfs.dim <- dim(perfs)
    perfs <- roc_utils_drop_na_replicates(matrix(perfs, ncol = perfs.dim[3]), margin = 2L, ignore = rep(is.na(thresholds.num), each = perfs.dim[1]))
    perfs <- array(perfs, dim = c(perfs.dim[1:2], ncol(perfs)))

    # output is 3 x 2 x length(thresholds.num)
    perf_quantiles <- apply(perfs, 1:2, roc_utils_ci_quantile, conf.level = conf.level, sides = sides, range = c(0, 1))

    sp <- t(perf_quantiles[, 1L, ])
    se <- t(perf_quantiles[, 2L, ])
  } else {
    # The rates of the curve itself, from its counts
    perfs <- bootstrap.thresholds(roc, thresholds.num, roc$direction)
    sizes <- roc_utils_class_sizes(roc)
    sp <- ci_binomial(round(perfs[1L, ] * sizes[["controls"]]), sizes[["controls"]], conf.level, sides, binomial)
    se <- ci_binomial(round(perfs[2L, ] * sizes[["cases"]]), sizes[["cases"]], conf.level, sides, binomial)
  }

  rownames(se) <- rownames(sp) <- as.character(thresholds.num)

  if (roc$percent) {
    se <- se * 100
    sp <- sp * 100
  }

  ci <- list(specificity = sp, sensitivity = se)
  attr(ci, "conf.level") <- conf.level
  attr(ci, "sides") <- sides
  ci <- ci_points_method(ci, binomial, boot.n, boot.stratified)
  attr(ci, "thresholds") <- thresholds.num
  attr(ci, "roc") <- roc_utils_bare_curve(roc)
  return(ci)
}

# The CI of the coordinates of a curve, for ci.coords and confint. 'auc' is
# the AUC whose partial range "best" is searched in, or NULL for the whole
# curve. 'input' is the threshold by default on an empirical curve, and is
# required for a numeric 'x' on a smoothed curve. 'ret' is only read if
# 'ret.given': the default coordinates otherwise. 'binomial' is NULL for the
# bootstrap, or a binomial interval on an empirical curve without
# observation weights (ci_coords_binomial). Errors and warnings name 'call', the
# call of the caller. 'conf.level' and 'sides' are checked by the callers.
ci_coords_curve <- function(curve, auc, x, input, ret, ret.given, best.method, best.weights, best.policy,
                            interpolate, conf.level, boot.n, boot.stratified, sides, progress, cl,
                            binomial = NULL, call = sys.call(-1)) {
  force(call)
  interpolate <- match.arg(interpolate, c("linear", "conservative", "nearest"))
  best.policy <- match.arg(best.policy, c("unique.stop", "stop", "omit", "random"))
  roc_utils_match_best_method(best.method)
  roc_utils_check_best_weights(best.weights)
  progress <- roc_utils_normalise_progress(progress)
  # The range of "best" (coords, bootstrap.coords)
  curve$auc <- auc
  if (!is.null(auc)) {
    attr(curve$auc, "roc") <- NULL
  }
  smooth <- inherits(curve, "smooth.roc")

  if (smooth) {
    # A smoothed curve has no thresholds, hence threshold = FALSE, and no
    # default input: it is only matched (and required) with a non-character
    # x, as in coords.basic.roc().
    input <- if (!is.character(x)) roc_utils_match_coords_input_args(input, threshold = FALSE)
    ret <- roc_utils_match_coords_ret_args(if (ret.given) ret else c("specificity", "sensitivity"), threshold = FALSE, call = call)
  } else {
    input <- roc_utils_match_coords_input_args(if (missing(input)) "threshold" else input)
  }

  special <- coords_special_x(x, roc = curve)
  precision.recall <- identical(special, "precision-recall")
  if (!is.na(special)) {
    x <- special
    if (x %in% c("all", "local maximas", "convex hull")) {
      stop(simpleError("'all', 'local maximas' and 'convex hull' are not available for confidence intervals.", call))
    }
    if (precision.recall && smooth) {
      stop(simpleError("'precision-recall' is not available for smoothed curves.", call))
    }
  }

  if (smooth) {
    roc_utils_stop_if_numeric_density(curve, "CI of")
    # The empirical curve, resampled and smoothed again in the partial AUC
    # range of the smoothed curve
    roc <- attr(curve, "roc")
    window <- NULL
    if (!is.null(auc) && !identical(attr(auc, "partial.auc"), FALSE)) {
      window <- attributes(auc)[c("partial.auc", "partial.auc.focus")]
    }
    smoothing.args <- curve$smoothing.args
  } else {
    roc <- curve
    window <- NULL
    smoothing.args <- NULL
    if (precision.recall) {
      x <- unique(coords(roc, "precision-recall", ret = "recall")$recall)
      input <- "recall"
      # interpolate applies to a numeric x only
      interpolate <- "linear"
      if (!ret.given) {
        ret <- "precision"
        ret.given <- TRUE
      }
    }

    # A point of the curve, with its threshold, is returned for "best", a
    # threshold input, or when interpolate moves a numeric x to a point
    moved <- is.numeric(x) && interpolate != "linear"
    real.threshold <- identical(x, "best") || input == "threshold" || moved
    if (!ret.given && ((input != "threshold" && !moved) || roc_utils_is_ordered_roc(roc))) {
      # Don't show NA thresholds by default (including ordered curves, where
      # a threshold interval cannot be computed).
      ret <- roc_utils_match_coords_ret_args(c("specificity", "sensitivity"), threshold = FALSE, call = call)
    } else if (ret.given && identical(ret, "all") && !real.threshold) {
      # No threshold interval for a non-threshold input (see the check below):
      # "all" means all the other coordinates, as for smoothed curves
      ret <- roc_utils_match_coords_ret_args(ret, threshold = FALSE, call = call)
    } else {
      ret <- roc_utils_match_coords_ret_args(if (ret.given) ret else c("threshold", "specificity", "sensitivity"), call = call)
      if (roc_utils_is_ordered_roc(roc) && "threshold" %in% ret) {
        warning(simpleWarning("A confidence interval for 'threshold' is not available for ordered ROC curves.", call))
      }
    }

    if ("threshold" %in% ret && !real.threshold) {
      stop(simpleError("'threshold' output is only supported for best ROC point ('x = \"best\"'), if \"threshold\" was given as input, or with 'interpolate' \"conservative\" or \"nearest\".", call))
    }
  }

  if (is.null(binomial)) {
    ci_coords_check_count_input(curve, x, input)

    na <- bootstrap.coords.na(x, ret)
    boot.n <- roc_utils_check_boot_n(boot.n)
    perfs <- bootstrap.replicates(boot.n, bootstrap.replicate,
      roc = roc_utils_sort_for_resampling(roc, boot.stratified), stratified = boot.stratified,
      statistic = bootstrap.coords, x = x, input = input, ret = ret,
      best.method = best.method, best.weights = best.weights,
      best.policy = best.policy, interpolate = interpolate, window = window,
      precision.recall = precision.recall, na = na,
      smoothing.args = smoothing.args,
      FUN.VALUE = as.matrix(na), progress = progress, cl = cl
    )
    # An array of length(x) x length(ret) x boot.n suited for summary (each
    # replicate has the length of na: checked by bootstrap.replicates)
    perfs_array <- array(perfs, dim = c(length(x), length(ret), length(perfs) / length(x) / length(ret)), dimnames = list(x, ret, NULL))

    if (any(which.ones <- apply(perfs_array, 3, function(x) all(is.na(x))))) {
      if (all(which.ones)) {
        warning(simpleWarning("All bootstrap iterations produced NA values only.", call))
      } else {
        how.many <- sum(which.ones)
        warning(simpleWarning(sprintf("%s NA value(s) produced during bootstrap were ignored.", how.many), call))
      }
    }

    ci <- ci_coords_quantiles(perfs_array, conf.level, sides, roc_utils_coords_range(ret, roc, best.weights, boot.stratified))
  } else {
    ci <- ci_coords_binomial(curve, x, input, ret, conf.level, sides, binomial, call)
  }

  attr(ci, "input") <- input
  attr(ci, "x") <- x
  attr(ci, "ret") <- ret
  attr(ci, "best.method") <- best.method
  attr(ci, "best.weights") <- best.weights
  attr(ci, "best.policy") <- best.policy
  attr(ci, "interpolate") <- interpolate
  attr(ci, "conf.level") <- conf.level
  attr(ci, "sides") <- sides
  ci <- ci_points_method(ci, binomial, boot.n, boot.stratified)
  attr(ci, "roc") <- roc_utils_bare_curve(curve)
  return(ci)
}

# The binomial CI of the coordinates 'ret' of an empirical curve without
# observation weights at the thresholds 'x' (ci_coords_curve), as
# ci_coords_quantiles: the rates of the cases or of the controls at a fixed
# threshold are binomial proportions (ci_binomial). A threshold is fixed: its
# interval is itself. Errors name 'call'.
ci_coords_binomial <- function(roc, x, input, ret, conf.level, sides, method, call) {
  if (identical(x, "best") || input != "threshold") {
    stop(simpleError(sprintf("method = \"%s\" needs fixed thresholds: 'x' must be thresholds, with input = \"threshold\".", method), call))
  }
  binomial <- ret == "threshold" | coord.upper.limit[ret] == "rate" & coord.class[ret] %in% c("cases", "controls")
  if (!all(binomial)) {
    stop(simpleError(sprintf(
      "No binomial confidence interval of %s: method = \"%s\" is available for the rates of the cases or of the controls (sensitivity, specificity and their complements).",
      paste0("'", unique(ret[!binomial]), "'", collapse = ", "), method
    ), call))
  }
  coords <- ci_coords_numeric_columns(coords(roc, x = x, input = "threshold", ret = ret))
  sizes <- roc_utils_class_sizes(roc)
  scale <- if (roc$percent) 100 else 1
  ci <- lapply(ret, function(what) {
    values <- coords[[what]]
    ci <- if (what == "threshold") {
      cbind(values, values, values, deparse.level = 0)
    } else {
      n <- sizes[[coord.class[[what]]]]
      ci_binomial(round(values * n / scale), n, conf.level, sides, method) * scale
    }
    # (row names as ci_coords_quantiles)
    if (length(x) > 1) {
      rownames(ci) <- as.character(x)
    }
    ci
  })
  names(ci) <- ret
  ci
}

# The record of the method of a CI at points: the bootstrap, or the binomial
# interval 'binomial'
ci_points_method <- function(ci, binomial, boot.n, boot.stratified) {
  if (is.null(binomial)) {
    attr(ci, "boot.n") <- boot.n
    attr(ci, "boot.stratified") <- boot.stratified
  } else {
    attr(ci, "method") <- binomial
  }
  ci
}

# The binomial CIs of the proportions of k successes out of n, as
# (lower, k / n, upper) in columns. Each bound leaves out the tail
# roc_utils_ci_tail() on its side; a one-sided interval extends to 0 or 1.
# - "clopper.pearson": the limits where the binomial tail of k (and more for
#   the lower limit, and fewer for the upper) is exactly the tail (Clopper &
#   Pearson 1934, p. 407): the quantiles of beta(k, n - k + 1) and
#   beta(k + 1, n - k) (Newcombe 1998, p. 858). qbeta() gives 0 at k = 0 and
#   1 at k = n.
# - "wilson": the score interval (Newcombe 1998, p. 859, method 3),
#   (2np + z^2 -+ z sqrt(z^2 + 4npq)) / 2(n + z^2) with p = k / n and
#   4npq = 4k(n - k) / n. Its lower bound is 0 at k = 0 and its upper bound
#   1 at k = n, set exactly: the formula leaves rounding errors. It is [0, 1]
#   for z = Inf (level = 1).
ci_binomial <- function(k, n, conf.level, sides, method) {
  tail <- roc_utils_ci_tail(conf.level, sides)
  if (method == "clopper.pearson") {
    lower <- qbeta(tail, k, n - k + 1)
    upper <- qbeta(1 - tail, k + 1, n - k)
  } else {
    z <- qnorm(1 - tail)
    if (is.finite(z)) {
      half <- z * sqrt(z^2 + 4 * k * (n - k) / n)
      lower <- ifelse(k == 0, 0, (2 * k + z^2 - half) / (2 * (n + z^2)))
      upper <- ifelse(k == n, 1, (2 * k + z^2 + half) / (2 * (n + z^2)))
    } else {
      lower <- ifelse(is.na(k), NA, 0)
      upper <- ifelse(is.na(k), NA, 1)
    }
  }
  if (sides == "upper") {
    lower[!is.na(k)] <- 0
  } else if (sides == "lower") {
    upper[!is.na(k)] <- 1
  }
  cbind(lower, k / n, upper, deparse.level = 0)
}

enforce.best.policy <- function(res, best.policy) {
  if (best.policy == "stop") {
    stop("More than one \"best\" threshold was found, aborting. Change 'best.policy' to alter this behavior.")
  }
  # Rows that are identical in all the values summarized into the CI are the
  # same point (ie. thresholds at empty levels of an ordered predictor).
  res <- res[!duplicated(ci_coords_numeric_columns(res)), , drop = FALSE]
  if (nrow(res) == 1) {
    return(res)
  }
  if (best.policy == "unique.stop") {
    stop("More than one distinct \"best\" threshold was found, aborting. Change 'best.policy' to alter this behavior.")
  } else if (best.policy == "omit") {
    res[1, ] <- NA
    return(res[1, , drop = FALSE])
  } else {
    return(res[sample(seq_len(nrow(res)), size = 1), , drop = FALSE])
  }
}

# A count input is taken in each resample (see bootstrap.coords): check x on
# the curve itself, so that an error gives the curve's range
ci_coords_check_count_input <- function(curve, x, input) {
  if (is.numeric(x) && input %in% c("tn", "fp", "tp", "fn")) {
    coords(curve, x = x, input = input, ret = input)
  }
}

# Replace non-numeric columns (ie. ordered thresholds) with NA, as they
# cannot be summarized into a CI.
ci_coords_numeric_columns <- function(df) {
  if (all(vapply(df, is.numeric, logical(1)))) {
    return(df) # nothing to replace: skip the slow `[<-.data.frame`
  }
  df[] <- lapply(df, function(col) {
    if (is.numeric(col)) {
      col
    } else {
      rep(NA_real_, length(col))
    }
  })
  df
}

# Percentile CIs of the bootstrapped coordinates, an array of x by ret by
# replicate: a list with a matrix of x by (lower, median, upper) for each ret.
# 'range' has the limits of each ret in columns (roc_utils_coords_range).
ci_coords_quantiles <- function(perfs_array, conf.level, sides, range) {
  ret <- dimnames(perfs_array)[[2]]
  ci <- lapply(ret, function(what) {
    perfs <- matrix(perfs_array[, what, ], nrow = nrow(perfs_array))
    quantiles <- apply(perfs, 1, roc_utils_ci_quantile, conf.level = conf.level, sides = sides, range = range[, what])
    if (nrow(perfs) > 1) {
      colnames(quantiles) <- rownames(perfs_array)
    }
    t(quantiles)
  })
  names(ci) <- ret
  ci
}
