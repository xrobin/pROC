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

ci.auc <- function(...) {
  UseMethod("ci.auc")
}

ci.auc.formula <- function(formula, data, ..., subset, na.action) {
  data.missing <- missing(data)
  roc.data <- roc_utils_extract_formula(formula, data, ...,
    data.missing = data.missing,
    call = match.call()
  )
  if (length(roc.data$predictor.names) > 1) {
    stop("Only one predictor supported in 'ci.auc'.")
  }
  response <- roc.data$response
  predictor <- roc.data$predictors[, 1]
  roc <- roc_utils_roc_ci(response, predictor, ci = FALSE, ...)
  if (!roc_utils_is_curve(roc)) {
    return(roc) # NA or NaN from roc(): propagate it
  }
  if (inherits(roc, "smooth.roc")) {
    return(ci.auc(smooth.roc = roc, ...))
  } else {
    return(ci.auc(roc = roc, ...))
  }
}

ci.auc.default <- function(response, predictor, ...) {
  if (!missing(response)) {
    roc_utils_stop_if_pr_area(response, "ci.auc")
  }
  roc <- roc_utils_roc_ci(response, predictor, ci = FALSE, ...)
  if (!roc_utils_is_curve(roc)) {
    return(roc) # NA or NaN from roc(): propagate it
  }
  if (inherits(roc, "smooth.roc")) {
    return(ci.auc(smooth.roc = roc, ...))
  } else {
    return(ci.auc(roc = roc, ...))
  }
}

ci.auc.auc <- function(auc, ...) {
  roc <- roc_utils_curve_of_area(auc)
  roc$auc <- auc
  ci.auc(roc, reuse.auc = TRUE, ...)
}

# The superseded syntax: the AUC is the one stored in the curve (reuse.auc),
# or computed from the partial AUC arguments in '...'. confint() passes an
# AUC to ci_auc_area() instead.
ci.auc.smooth.roc <- function(smooth.roc,
                              conf.level = 0.95,
                              boot.n = 2000,
                              boot.stratified = TRUE,
                              reuse.auc = TRUE,
                              progress = getOption("pROCProgress", interactive()),
                              parallel = FALSE,
                              cl = NULL,
                              sides = c("two.sided", "lower", "upper"),
                              ...,
                              method = NULL,
                              scale = c("auc", "logit")) {
  scale <- if (!missing(scale)) match.arg(scale)
  if (!roc_utils_is_single_number(conf.level) || conf.level > 1 || conf.level < 0) {
    stop("conf.level must be a single number within the interval [0,1].")
  }
  sides <- match.arg(sides)

  if (roc_utils_is_perfect_curve(smooth.roc)) {
    warning("ci.auc() of a ROC curve with AUC == 1 is always 1-1 and can be misleading.")
  }
  roc_utils_warn_deprecated_parallel(parallel)

  # We need an auc
  if (is.null(smooth.roc$auc) | !reuse.auc) {
    # Named: smooth = TRUE in ... (from ci.auc.default/formula) would
    # partially match the smooth.roc argument of auc.smooth.roc
    smooth.roc$auc <- auc(smooth.roc = smooth.roc, ...)
  }
  ci <- ci_auc_area(roc_utils_auc_with_curve(smooth.roc), conf.level, method, scale, boot.n, boot.stratified, sides, progress, cl)
  roc_utils_as_ci(ci, "ci.auc")
}

ci.auc.roc <- function(roc,
                       conf.level = 0.95,
                       method = c("delong", "bootstrap"),
                       boot.n = 2000,
                       boot.stratified = TRUE,
                       reuse.auc = TRUE,
                       progress = getOption("pROCProgress", interactive()),
                       parallel = FALSE,
                       cl = NULL,
                       sides = c("two.sided", "lower", "upper"),
                       ...,
                       scale = c("auc", "logit")) {
  scale <- if (!missing(scale)) match.arg(scale)
  if (!roc_utils_is_single_number(conf.level) || conf.level > 1 || conf.level < 0) {
    stop("conf.level must be a single number within the interval [0,1].")
  }
  sides <- match.arg(sides)

  if (roc_utils_is_perfect_curve(roc)) {
    warning("ci.auc() of a ROC curve with AUC == 1 is always 1-1 and can be misleading.")
  }
  roc_utils_warn_deprecated_parallel(parallel)

  # We need an auc
  if (is.null(roc$auc) | !reuse.auc) {
    roc$auc <- auc(roc, ...)
  }
  ci <- ci_auc_area(roc_utils_auc_with_curve(roc), conf.level, if (!missing(method)) method, scale, boot.n, boot.stratified, sides, progress, cl)
  roc_utils_as_ci(ci, "ci.auc")
}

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
  # (has.partial.auc, bootstrap.auc.args, roc_utils_unpercent)
  curve$auc <- area
  attr(curve$auc, "roc") <- NULL

  # do all the computations in fraction, re-transform in percent later if necessary
  percent <- curve$percent
  if (method == "bootstrap") {
    boot.n <- roc_utils_check_boot_n(boot.n)
  }
  if (inherits(curve, "smooth.roc")) {
    # The smoothed curve in fraction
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
          roc = roc, stratified = boot.stratified,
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
  # has.partial.auc reads the AUC from the curve
  curve$auc <- area
  method <- if (inherits(curve, "smooth.roc")) {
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
  method <- match.arg(method, c("delong", "bootstrap", "ml"))
  if (method == "delong") {
    warning(simpleWarning("DeLong's method is not supported for smoothed ROCs. Using bootstrap instead.", call))
    method <- "bootstrap"
  } else if (method == "ml") {
    roc_utils_stop_if_no_ml(smooth.roc, call = call)
  }
  method
}

# The method of the CI of the AUC of an empirical curve: DeLong, or the
# bootstrap for a partial AUC and observation weights
ci_auc_roc_method <- function(roc, method, call) {
  if (is.null(method)) {
    return(if (has.partial.auc(roc) || !is.null(roc$weights)) "bootstrap" else "delong")
  }
  method <- match.arg(method, c("delong", "bootstrap", "ml"))
  if (method == "ml") {
    roc_utils_stop_if_no_ml(roc, call = call)
  }
  if (has.partial.auc(roc) && method == "delong") {
    stop(simpleError(roc_utils_no_delong("partial AUC"), call))
  }
  if (method == "delong") {
    delong_stop_if_weighted(roc)
  }
  method
}
