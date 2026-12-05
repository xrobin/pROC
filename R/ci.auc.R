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

ci.auc.multiclass.roc <- function(multiclass.roc,
                                  conf.level = 0.95,
                                  method = c("delong", "bootstrap"),
                                  boot.n = 2000,
                                  boot.stratified = TRUE,
                                  progress = getOption("pROCProgress", interactive()),
                                  cl = NULL,
                                  sides = c("two.sided", "lower", "upper"),
                                  ...,
                                  scale = c("auc", "logit")) {
  multiclass_stop_if_dots(...)
  multiclass.roc <- multiclass_from_auc(multiclass.roc)
  if (!roc_utils_is_single_number(conf.level) || conf.level > 1 || conf.level < 0) {
    stop("conf.level must be a single number within the interval [0,1].")
  }
  sides <- match.arg(sides)
  scale <- if (!missing(scale)) match.arg(scale)
  ci <- ci_auc_multiclass(
    multiclass.roc, conf.level, if (!missing(method)) method, scale, boot.n, boot.stratified, sides, progress, cl,
    "ci.auc() of a ROC curve with AUC == 1 is always 1-1 and can be misleading."
  )
  roc_utils_as_ci(ci, "ci.auc")
}

ci.auc.mv.multiclass.roc <- ci.auc.multiclass.auc <- ci.auc.mv.multiclass.auc <- ci.auc.multiclass.roc
