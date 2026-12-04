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

ci.thresholds <- function(...) {
  UseMethod("ci.thresholds")
}

ci.thresholds.formula <- function(formula, data, ..., subset, na.action) {
  data.missing <- missing(data)
  roc.data <- roc_utils_extract_formula(formula, data, ...,
    data.missing = data.missing,
    call = match.call()
  )
  if (length(roc.data$predictor.names) > 1) {
    stop("Only one predictor supported in 'ci.thresholds'.")
  }
  response <- roc.data$response
  predictor <- roc.data$predictors[, 1]
  roc <- roc(response, predictor, ci = FALSE, ...)
  if (!roc_utils_is_curve(roc)) {
    return(roc) # NA or NaN from roc(): propagate it
  }
  ci.thresholds(roc, ...)
}

ci.thresholds.default <- function(response, predictor, ...) {
  roc_utils_stop_if_pr_area(response, "ci.thresholds")
  if (inherits(response, c("multiclass.roc", "multiclass.auc", "mv.multiclass.roc", "mv.multiclass.auc"))) {
    stop("'ci.thresholds' not available for multiclass ROC curves.")
  }
  roc <- roc.default(response, predictor, ci = FALSE, ...)
  if (!roc_utils_is_curve(roc)) {
    return(roc) # NA or NaN from roc(): propagate it
  }
  ci.thresholds(roc, ...)
}

ci.thresholds.auc <- function(auc, ...) {
  # The curve, with the (partial) AUC specification of the auc object
  roc <- roc_utils_curve_of_area(auc)
  roc$auc <- auc
  ci.thresholds(roc, ...)
}

ci.thresholds.smooth.roc <- function(smooth.roc, ...) {
  stop("'ci.thresholds' is not available for smoothed ROC curves.")
}

ci.thresholds.roc <- function(roc,
                              conf.level = 0.95,
                              boot.n = 2000,
                              boot.stratified = TRUE,
                              thresholds = "local maximas",
                              progress = getOption("pROCProgress", interactive()),
                              parallel = FALSE,
                              cl = NULL,
                              sides = c("two.sided", "lower", "upper"),
                              ...) {
  if (!roc_utils_is_single_number(conf.level) || conf.level > 1 || conf.level < 0) {
    stop("'conf.level' must be a single number within the interval [0,1].")
  }
  sides <- match.arg(sides)

  if (roc_utils_is_perfect_curve(roc)) {
    warning("ci.thresholds() of a ROC curve with AUC == 1 is always a null interval and can be misleading.")
  }
  roc_utils_warn_deprecated_parallel(parallel)
  ci_thresholds_curve(roc, roc$auc, thresholds, conf.level, boot.n, boot.stratified, sides, progress, cl, ...)
}

# The CI of the specificities and sensitivities at 'thresholds' of an
# empirical curve, for ci.thresholds and confint. 'auc' is the AUC whose
# partial range the special thresholds ("best", ...) are searched in, or NULL
# for the whole curve, and '...' further arguments of coords() to find them.
# 'none' is the error when none of them is in that range. Errors name 'call',
# the call of the caller. 'conf.level' and 'sides' are checked by the callers.
ci_thresholds_curve <- function(roc, auc, thresholds, conf.level, boot.n, boot.stratified, sides, progress, cl, ...,
                                none = "No threshold of the ROC curve in the partial AUC range. Use 'ignore.partial.auc = TRUE' to consider all thresholds.",
                                call = sys.call(-1)) {
  force(call)
  progress <- roc_utils_normalise_progress(progress)
  # The range of the special thresholds (coords)
  roc$auc <- auc
  if (!is.null(auc)) {
    attr(roc$auc, "roc") <- NULL
  }

  # Check and prepare thresholds
  special <- coords_special_x(thresholds, roc = roc, keywords = c("all", "best", "local maximas"))
  if (!is.na(special)) {
    thresholds <- special
    thresholds.num <- coords(roc, x = thresholds, input = "threshold", ret = "threshold", ...)[, 1]
    # With a partial AUC, coords(x = "all") also returns the interpolated
    # limits of the window, with an NA threshold: they are not thresholds
    thresholds.num <- thresholds.num[!is.na(thresholds.num)]
    if (length(thresholds.num) == 0) {
      stop(simpleError(none, call))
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
      stop(simpleError("'thresholds' must be a numeric or one of \"all\", \"local maximas\", \"best\".", call))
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

  rownames(se) <- rownames(sp) <- as.character(thresholds.num)

  if (roc$percent) {
    se <- se * 100
    sp <- sp * 100
  }

  ci <- list(specificity = sp, sensitivity = se)
  class(ci) <- c("ci.thresholds", "ci", "list")
  attr(ci, "conf.level") <- conf.level
  attr(ci, "sides") <- sides
  attr(ci, "boot.n") <- boot.n
  attr(ci, "boot.stratified") <- boot.stratified
  attr(ci, "thresholds") <- thresholds.num
  attr(ci, "roc") <- roc_utils_bare_curve(roc)
  return(ci)
}
