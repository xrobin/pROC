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
