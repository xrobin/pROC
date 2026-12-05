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

ci.coords <- function(...) {
  UseMethod("ci.coords")
}

ci.coords.formula <- function(formula, data, ..., subset, na.action) {
  data.missing <- missing(data)
  roc.data <- roc_utils_extract_formula(formula, data, ...,
    data.missing = data.missing,
    call = match.call()
  )
  if (length(roc.data$predictor.names) > 1) {
    stop("Only one predictor supported in 'ci.coords'.")
  }
  response <- roc.data$response
  predictor <- roc.data$predictors[, 1]
  roc <- roc(response, predictor, ci = FALSE, ...)
  if (!roc_utils_is_curve(roc)) {
    return(roc) # NA or NaN from roc(): propagate it
  }
  if (inherits(roc, "smooth.roc")) {
    return(ci.coords(smooth.roc = roc, ...))
  } else {
    return(ci.coords(roc = roc, ...))
  }
}

ci.coords.default <- function(response, predictor, ...) {
  roc_utils_stop_if_pr_area(response, "ci.coords")
  if (inherits(response, c("multiclass.roc", "multiclass.auc", "mv.multiclass.roc", "mv.multiclass.auc"))) {
    stop("'ci.coords' not available for multiclass ROC curves.")
  }
  roc <- roc.default(response, predictor, ci = FALSE, ...)
  if (!roc_utils_is_curve(roc)) {
    return(roc) # NA or NaN from roc(): propagate it
  }
  if (inherits(roc, "smooth.roc")) {
    return(ci.coords(smooth.roc = roc, ...))
  } else {
    return(ci.coords(roc = roc, ...))
  }
}

ci.coords.auc <- function(auc, ...) {
  # The curve, with the (partial) AUC specification of the auc object
  roc <- roc_utils_curve_of_area(auc)
  roc$auc <- auc
  ci.coords(roc, ...)
}

ci.coords.smooth.roc <- function(smooth.roc,
                                 x,
                                 input, ret = c("specificity", "sensitivity"),
                                 best.method = c("youden", "closest.topleft"), best.weights = c(1, 0.5),
                                 best.policy = c("unique.stop", "stop", "omit", "random"),
                                 conf.level = 0.95,
                                 boot.n = 2000,
                                 boot.stratified = TRUE,
                                 progress = getOption("pROCProgress", interactive()),
                                 cl = NULL,
                                 sides = c("two.sided", "lower", "upper"),
                                 interpolate = c("linear", "conservative", "nearest"),
                                 ...) {
  if (!roc_utils_is_single_number(conf.level) || conf.level > 1 || conf.level < 0) {
    stop("'conf.level' must be a single number within the interval [0,1].")
  }
  sides <- match.arg(sides)
  if (roc_utils_is_perfect_curve(smooth.roc)) {
    warning("ci.coords() of a ROC curve with AUC == 1 is always a null interval and can be misleading.")
  }
  ci <- ci_coords_curve(smooth.roc, smooth.roc$auc, x, input, ret, !missing(ret), best.method, best.weights, best.policy, interpolate, conf.level, boot.n, boot.stratified, sides, progress, cl)
  roc_utils_as_ci(ci, "ci.coords")
}

ci.coords.roc <- function(roc,
                          x,
                          input = "threshold", ret = c("threshold", "specificity", "sensitivity"),
                          best.method = c("youden", "closest.topleft"), best.weights = c(1, 0.5),
                          best.policy = c("unique.stop", "stop", "omit", "random"),
                          conf.level = 0.95,
                          boot.n = 2000,
                          boot.stratified = TRUE,
                          progress = getOption("pROCProgress", interactive()),
                          cl = NULL,
                          sides = c("two.sided", "lower", "upper"),
                          interpolate = c("linear", "conservative", "nearest"),
                          ...) {
  if (!roc_utils_is_single_number(conf.level) || conf.level > 1 || conf.level < 0) {
    stop("'conf.level' must be a single number within the interval [0,1].")
  }
  sides <- match.arg(sides)
  if (roc_utils_is_perfect_curve(roc)) {
    warning("ci.coords() of a ROC curve with AUC == 1 is always a null interval and can be misleading.")
  }
  ci <- ci_coords_curve(roc, roc$auc, x, input, ret, !missing(ret), best.method, best.weights, best.policy, interpolate, conf.level, boot.n, boot.stratified, sides, progress, cl)
  roc_utils_as_ci(ci, "ci.coords")
}

# The CI of the coordinates of a curve, for ci.coords and confint. 'auc' is
# the AUC whose partial range "best" is searched in, or NULL for the whole
# curve. 'input' is the threshold by default on an empirical curve, and is
# required for a numeric 'x' on a smoothed curve. 'ret' is only read if
# 'ret.given': the default coordinates otherwise. Errors and warnings name
# 'call', the call of the caller. 'conf.level' and 'sides' are checked by the
# callers.
ci_coords_curve <- function(curve, auc, x, input, ret, ret.given, best.method, best.weights, best.policy,
                            interpolate, conf.level, boot.n, boot.stratified, sides, progress, cl,
                            call = sys.call(-1)) {
  force(call)
  interpolate <- match.arg(interpolate, c("linear", "conservative", "nearest"))
  best.policy <- match.arg(best.policy, c("unique.stop", "stop", "omit", "random"))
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
    if (x == "all" || x == "local maximas") {
      stop(simpleError("'all' and 'local maximas' are not available for confidence intervals.", call))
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
      # At the recalls of coords()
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

  ci_coords_check_count_input(curve, x, input)

  na <- bootstrap.coords.na(x, ret)
  boot.n <- roc_utils_check_boot_n(boot.n)
  perfs <- bootstrap.replicates(boot.n, bootstrap.replicate,
    roc = roc, stratified = boot.stratified,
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

  attr(ci, "input") <- input
  attr(ci, "x") <- x
  attr(ci, "ret") <- ret
  attr(ci, "best.method") <- best.method
  attr(ci, "best.weights") <- best.weights
  attr(ci, "best.policy") <- best.policy
  attr(ci, "interpolate") <- interpolate
  attr(ci, "conf.level") <- conf.level
  attr(ci, "sides") <- sides
  attr(ci, "boot.n") <- boot.n
  attr(ci, "boot.stratified") <- boot.stratified
  attr(ci, "roc") <- roc_utils_bare_curve(curve)
  return(ci)
}

# Function to be called when "best" threshold returned more than 1 column
# Will follow the action defined by best.policy
# For instance:
#   if (x == "best" && nrow(res) != 1) {
# return(enforce.best.policy(res, best.policy))
# }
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
