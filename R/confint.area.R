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

# The confidence intervals of areas, for confint and the superseded ci
# functions: plain values, without class.

# The CI of 'area', an auc object with its curve, for ci.auc and confint.
# 'method' NULL is chosen from the area and its curve, and 'scale' NULL is
# the AUC scale, not given. Errors and warnings name 'call', the call of
# the caller. 'conf.level' and 'sides' are checked by the callers.
ci_auc_area <- function(area, conf.level, method, scale, boot.n, boot.stratified, sides, progress, cl,
                        call = sys.call(-1)) {
  force(call)
  scale.given <- !is.null(scale)
  scale <- match.arg(scale, c("auc", "logit"))
  progress <- roc_utils_normalise_progress(progress)
  method <- ci_auc_method(area, method, scale.given, call)
  curve <- roc_utils_curve_of_area(area)
  # The computations below read the AUC specification from the curve
  # (bootstrap.auc.args, roc_utils_unpercent)
  curve$auc <- area
  attr(curve$auc, "roc") <- NULL

  # do all the computations in fraction, re-transform in percent later if necessary
  percent <- curve$percent
  if (method == "bootstrap") {
    boot.n <- roc_utils_check_boot_n(boot.n)
  }
  if (roc_utils_is_smoothed(curve)) {
    curve$percent <- FALSE
    if (percent) {
      attr(curve$auc, "percent") <- FALSE
      if (!identical(attr(curve$auc, "partial.auc"), FALSE)) {
        attr(curve$auc, "partial.auc") <- attr(curve$auc, "partial.auc") / 100
      }
    }
    if (method == "ml") {
      ci <- roc_utils_auc_ci(as.numeric(area) / ifelse(percent, 100, 1), sqrt(var_roc_ml(curve)), conf.level, scale, sides)
    } else {
      # The empirical curve, resampled and smoothed again
      roc <- attr(curve, "roc")
      roc$percent <- FALSE
      aucs <- roc_utils_drop_na_replicates(
        bootstrap.replicates(boot.n, bootstrap.replicate,
          roc = roc_utils_sort_for_resampling(roc, boot.stratified), stratified = boot.stratified,
          statistic = bootstrap.auc, auc.args = bootstrap.auc.args(curve$auc), na = NA_real_,
          smoothing.args = curve$smoothing.args,
          FUN.VALUE = NA_real_, progress = progress, cl = cl
        )
      )
      ci <- roc_utils_ci_quantile(aucs, conf.level, sides, roc_utils_auc_range(curve$auc))
    }
  } else {
    if (percent) {
      curve <- roc_utils_unpercent(curve)
    }
    if (method == "delong") {
      ci <- ci_auc_delong(curve, conf.level, scale, sides)
    } else if (method == "unbiased") {
      ci <- ci_auc_unbiased(curve, conf.level, scale, sides)
    } else if (is_hanley_mcneil(method)) {
      # The interval of Hanley and McNeil (1982, p. 34)
      ci <- roc_utils_auc_ci(as.numeric(curve$auc), sqrt(var_roc_hanley_mcneil(curve, method)), conf.level, scale, sides)
    } else {
      ci <- ci_auc_bootstrap(curve, conf.level, sides, boot.n, boot.stratified, progress = progress, cl = cl)
    }
  }

  if (percent) {
    ci <- ci * 100
  }
  attr(ci, "conf.level") <- conf.level
  attr(ci, "sides") <- sides
  attr(ci, "method") <- method
  attr(ci, "boot.n") <- boot.n
  attr(ci, "boot.stratified") <- boot.stratified
  # The bootstrap percentiles have no scale
  if (method != "bootstrap") {
    attr(ci, "scale") <- scale
  }
  attr(ci, "auc") <- area
  return(ci)
}

# The method of the CI of the AUC 'area': 'method' checked against the
# area, or chosen from it if NULL. Warns that 'scale' is ignored with the
# bootstrap if it was given. Errors and warnings are raised with 'call'.
ci_auc_method <- function(area, method, scale.given, call) {
  curve <- roc_utils_curve_of_area(area)
  # The methods below read the AUC specification from the curve
  curve$auc <- area
  method <- if (roc_utils_is_smoothed(curve)) {
    ci_auc_smooth_method(curve, method, call)
  } else {
    ci_auc_roc_method(curve, method, call)
  }
  roc_utils_warn_scale_bootstrap(method, scale.given, call)
  method
}

# The method of the CI of the AUC of a smoothed curve: by maximum likelihood
# when the curve has a fit, the bootstrap otherwise
ci_auc_smooth_method <- function(smooth.roc, method, call) {
  roc_utils_stop_if_numeric_density(smooth.roc, "CI of")
  if (is.null(method)) {
    return(if (roc_utils_has_ml(smooth.roc)) "ml" else "bootstrap")
  }
  method <- match.arg(method, c("delong", "bootstrap", "ml", "unbiased", hanley_mcneil_methods))
  if (is_hanley_mcneil(method)) {
    hanley_mcneil_stop_if_unsupported(smooth.roc, call)
  } else if (method == "delong") {
    warning(simpleWarning("DeLong's method is not supported for smoothed ROCs. Using bootstrap instead.", call))
    method <- "bootstrap"
  } else if (method == "unbiased") {
    stop(simpleError(roc_utils_no_delong("smoothed ROCs", method), call))
  } else if (method == "ml") {
    roc_utils_stop_if_no_ml(smooth.roc, call = call)
  }
  method
}

# The method of the CI of the AUC of an empirical curve: DeLong, or the
# bootstrap for a partial AUC and observation weights (by default)
ci_auc_roc_method <- function(roc, method, call) {
  if (is.null(method)) {
    return(if (has.partial.auc(roc$auc) || !is.null(roc$weights)) "bootstrap" else "delong")
  }
  method <- match.arg(method, c("delong", "bootstrap", "ml", "unbiased", hanley_mcneil_methods))
  if (method == "ml") {
    roc_utils_stop_if_no_ml(roc, call = call)
  } else if (is_hanley_mcneil(method)) {
    hanley_mcneil_stop_if_unsupported(roc, call)
  }
  if (method %in% c("delong", "unbiased")) {
    if (has.partial.auc(roc$auc)) {
      stop(simpleError(roc_utils_no_delong("partial AUC", method), call))
    }
    delong_stop_if_weighted(roc, method)
    if (method == "unbiased") {
      roc_utils_stop_if_clustered(roc, "The unbiased method")
    }
  }
  method
}

# Bootstrap percentile CI of 'area', an aupr or auprg object, stored in the
# attribute of its class, for ci.aupr, ci.auprg and confint. 'perfect' is the
# warning for a perfect curve, raised with 'call', the call of the caller.
ci_pr_area <- function(area, conf.level, boot.n, boot.stratified, progress, cl, sides, perfect,
                       call = sys.call(-1)) {
  force(call)
  if (!roc_utils_is_single_number(conf.level) || conf.level > 1 || conf.level < 0) {
    stop(simpleError("conf.level must be a single number within the interval [0,1].", call))
  }
  if (roc_utils_is_perfect_curve(attr(area, "roc"))) {
    warning(simpleWarning(perfect, call))
  }
  boot.n <- roc_utils_check_boot_n(boot.n)
  type <- class(area)
  areas <- bootstrap.pr.area(area, boot.n, boot.stratified, roc_utils_normalise_progress(progress), cl)
  # An area under the PRG curve has no lower limit
  range <- c(if (type == "aupr") 0 else -Inf, ifelse(attr(area, "percent"), 100, 1))
  ci <- roc_utils_ci_quantile(areas, conf.level, sides, range)
  attr(ci, "conf.level") <- conf.level
  attr(ci, "sides") <- sides
  attr(ci, "method") <- "bootstrap"
  attr(ci, "boot.n") <- boot.n
  attr(ci, "boot.stratified") <- boot.stratified
  attr(ci, type) <- area
  ci
}

# The CI of the AUC of a multiclass curve, stored in it, for
# ci.auc.multiclass.roc and confint. 'method' NULL is chosen from the curve,
# and 'scale' NULL is the AUC scale, not given. 'perfect' is the warning for
# a perfect curve, raised with 'call', the call of the caller. 'conf.level'
# and 'sides' are checked by the callers.
ci_auc_multiclass <- function(multiclass.roc, conf.level, method, scale, boot.n, boot.stratified, sides, progress, cl,
                              perfect, call = sys.call(-1)) {
  force(call)
  scale.given <- !is.null(scale)
  scale <- match.arg(scale, c("auc", "logit"))
  method <- multiclass_method(method, list(multiclass.roc))
  roc_utils_warn_scale_bootstrap(method, scale.given, call)
  if (multiclass_is_perfect(multiclass.roc)) {
    warning(simpleWarning(perfect, call))
  }
  percent <- ifelse(multiclass.roc$percent, 100, 1)
  if (method == "delong") {
    variance <- multiclass_delong_cov(multiclass_delong_placements(multiclass.roc))
    ci <- if (is.na(variance)) {
      # a single observation in a class: no variance (as ci_auc_delong)
      rep(NA_real_, 3)
    } else {
      roc_utils_auc_ci(as.numeric(multiclass.roc$auc) / percent, sqrt(variance), conf.level, scale, sides) * percent
    }
  } else {
    boot.n <- roc_utils_check_boot_n(boot.n)
    aucs <- bootstrap.multiclass(list(multiclass.roc), boot.n, boot.stratified, progress = progress, cl = cl)
    # the limits of a one-sided CI, from the partial AUC range in fraction
    auc.fraction <- multiclass.roc$auc
    if (has.partial.auc(auc.fraction)) {
      attr(auc.fraction, "partial.auc") <- attr(auc.fraction, "partial.auc") / percent
    }
    ci <- roc_utils_ci_quantile(aucs[1, ], conf.level, sides, roc_utils_auc_range(auc.fraction) * percent)
  }
  attr(ci, "conf.level") <- conf.level
  attr(ci, "sides") <- sides
  attr(ci, "method") <- method
  attr(ci, "boot.n") <- boot.n
  attr(ci, "boot.stratified") <- boot.stratified
  # The bootstrap percentiles have no scale
  if (method != "bootstrap") {
    attr(ci, "scale") <- scale
  }
  attr(ci, "auc") <- multiclass.roc$auc
  ci
}
