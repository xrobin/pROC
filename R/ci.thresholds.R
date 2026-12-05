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
  ci <- ci_thresholds_curve(roc, roc$auc, thresholds, conf.level, boot.n, boot.stratified, sides, progress, cl, ...)
  roc_utils_as_ci(ci, "ci.thresholds")
}
