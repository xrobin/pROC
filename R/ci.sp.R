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
  roc <- roc(response, predictor, ci = FALSE, ...)
  if (!roc_utils_is_curve(roc)) {
    return(roc) # NA or NaN from roc(): propagate it
  }
  if (methods::is(roc, "smooth.roc")) {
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
  roc <- roc.default(response, predictor, ci = FALSE, ...)
  if (!roc_utils_is_curve(roc)) {
    return(roc) # NA or NaN from roc(): propagate it
  }
  if (methods::is(roc, "smooth.roc")) {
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
                             ...) {
  if (!roc_utils_is_single_number(conf.level) || conf.level > 1 || conf.level < 0) {
    stop("'conf.level' must be a single number within the interval [0,1].")
  }
  sides <- match.arg(sides)

  if (roc_utils_is_perfect_curve(smooth.roc)) {
    warning("ci.sp() of a ROC curve with AUC == 1 is always a null interval and can be misleading.")
  }
  progress <- roc_utils_normalise_progress(progress)
  roc_utils_warn_deprecated_parallel(parallel)

  roc_utils_stop_if_numeric_density(smooth.roc, "CI of")

  # Get the non smoothed roc.
  roc <- attr(smooth.roc, "roc")

  # One NA per requested value for a replicate that cannot be computed
  na <- rep(NA_real_, length(sensitivities))
  boot.n <- roc_utils_check_boot_n(boot.n)
  perfs <- bootstrap.replicates(boot.n, bootstrap.replicate,
    roc = roc, stratified = boot.stratified,
    statistic = bootstrap.sp, se = sensitivities, na = na, smoothing.args = smooth.roc$smoothing.args,
    FUN.VALUE = na, simplify = "rows", progress = progress, cl = cl
  )

  perfs <- roc_utils_drop_na_replicates(perfs, margin = 1L, ignore = is.na(sensitivities))

  ci <- t(apply(perfs, 2, roc_utils_ci_quantile, conf.level = conf.level, sides = sides, range = c(0, ifelse(roc$percent, 100, 1))))
  rownames(ci) <- paste(sensitivities, ifelse(roc$percent, "%", ""), sep = "")

  class(ci) <- c("ci.sp", "ci", class(ci))
  attr(ci, "conf.level") <- conf.level
  attr(ci, "sides") <- sides
  attr(ci, "boot.n") <- boot.n
  attr(ci, "boot.stratified") <- boot.stratified
  attr(ci, "sensitivities") <- sensitivities
  attr(ci, "roc") <- roc_utils_bare_curve(smooth.roc)
  return(ci)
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
                      ...) {
  if (!roc_utils_is_single_number(conf.level) || conf.level > 1 || conf.level < 0) {
    stop("'conf.level' must be a single number within the interval [0,1].")
  }
  sides <- match.arg(sides)

  if (roc_utils_is_perfect_curve(roc)) {
    warning("ci.sp() of a ROC curve with AUC == 1 is always a null interval and can be misleading.")
  }
  progress <- roc_utils_normalise_progress(progress)
  roc_utils_warn_deprecated_parallel(parallel)

  # One NA per requested value for a replicate that cannot be computed
  na <- rep(NA_real_, length(sensitivities))
  boot.n <- roc_utils_check_boot_n(boot.n)
  perfs <- bootstrap.replicates(boot.n, bootstrap.replicate,
    roc = roc, stratified = boot.stratified,
    statistic = bootstrap.sp, se = sensitivities, na = na,
    FUN.VALUE = na, simplify = "rows", progress = progress, cl = cl
  )

  perfs <- roc_utils_drop_na_replicates(perfs, margin = 1L, ignore = is.na(sensitivities))

  ci <- t(apply(perfs, 2, roc_utils_ci_quantile, conf.level = conf.level, sides = sides, range = c(0, ifelse(roc$percent, 100, 1))))
  rownames(ci) <- paste(sensitivities, ifelse(roc$percent, "%", ""), sep = "")

  class(ci) <- c("ci.sp", "ci", class(ci))
  attr(ci, "conf.level") <- conf.level
  attr(ci, "sides") <- sides
  attr(ci, "boot.n") <- boot.n
  attr(ci, "boot.stratified") <- boot.stratified
  attr(ci, "sensitivities") <- sensitivities
  attr(ci, "roc") <- roc_utils_bare_curve(roc)
  return(ci)
}
