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

ci.sp <- function(...) {
  UseMethod("ci.sp")
}

ci.sp.formula <- function(formula, data, ..., subset, na.action) {
  data.missing <- missing(data)
  roc.data <- roc_utils_extract_formula(formula, data, ...,
    data.missing = data.missing,
    call = match.call()
  )
  if (length(roc.data$predictor.names) > 1) {
    stop("Only one predictor supported in 'ci.sp'.")
  }
  response <- roc.data$response
  predictor <- roc.data$predictors[, 1]
  roc <- roc_utils_roc_ci(response, predictor, ci = FALSE, ...)
  if (!roc_utils_is_curve(roc)) {
    return(roc) # NA or NaN from roc(): propagate it
  }
  if (inherits(roc, "smooth.roc")) {
    return(ci.sp(smooth.roc = roc, ...))
  } else {
    return(ci.sp(roc = roc, ...))
  }
}

ci.sp.default <- function(response, predictor, ...) {
  roc_utils_stop_if_pr_area(response, "ci.sp")
  if (inherits(response, c("multiclass.roc", "multiclass.auc", "mv.multiclass.roc", "mv.multiclass.auc"))) {
    stop("'ci.sp' not available for multiclass ROC curves.")
  }
  roc <- roc_utils_roc_ci(response, predictor, ci = FALSE, ...)
  if (!roc_utils_is_curve(roc)) {
    return(roc) # NA or NaN from roc(): propagate it
  }
  if (inherits(roc, "smooth.roc")) {
    return(ci.sp(smooth.roc = roc, ...))
  } else {
    return(ci.sp(roc = roc, ...))
  }
}

ci.sp.smooth.roc <- function(smooth.roc,
                             sensitivities = seq(0, 100, 10) / ifelse(smooth.roc$percent, 1, 100),
                             conf.level = 0.95,
                             boot.n = 2000,
                             boot.stratified = TRUE,
                             progress = getOption("pROCProgress", interactive()),
                             parallel = FALSE,
                             cl = NULL,
                             sides = c("two.sided", "lower", "upper"),
                             method = NULL,
                             ...) {
  if (!roc_utils_is_single_number(conf.level) || conf.level > 1 || conf.level < 0) {
    stop("'conf.level' must be a single number within the interval [0,1].")
  }
  sides <- match.arg(sides)

  if (roc_utils_is_perfect_curve(smooth.roc)) {
    warning("ci.sp() of a ROC curve with AUC == 1 is always a null interval and can be misleading.")
  }
  roc_utils_warn_deprecated_parallel(parallel)
  ci <- ci_rates(smooth.roc, "sp", sensitivities, conf.level, method, boot.n, boot.stratified, sides, progress, cl)
  roc_utils_as_ci(ci, "ci.sp")
}

ci.sp.roc <- function(roc,
                      sensitivities = seq(0, 100, 10) / ifelse(roc$percent, 1, 100),
                      conf.level = 0.95,
                      boot.n = 2000,
                      boot.stratified = TRUE,
                      progress = getOption("pROCProgress", interactive()),
                      parallel = FALSE,
                      cl = NULL,
                      sides = c("two.sided", "lower", "upper"),
                      method = NULL,
                      ...) {
  if (!roc_utils_is_single_number(conf.level) || conf.level > 1 || conf.level < 0) {
    stop("'conf.level' must be a single number within the interval [0,1].")
  }
  sides <- match.arg(sides)

  if (roc_utils_is_perfect_curve(roc)) {
    warning("ci.sp() of a ROC curve with AUC == 1 is always a null interval and can be misleading.")
  }
  roc_utils_warn_deprecated_parallel(parallel)
  ci <- ci_rates(roc, "sp", sensitivities, conf.level, method, boot.n, boot.stratified, sides, progress, cl)
  roc_utils_as_ci(ci, "ci.sp")
}
