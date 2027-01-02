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

var <- function(...) {
  UseMethod("var")
}

var.default <- function(...) {
  stats::var(...)
}

var.auc <- function(auc, ...) {
  roc <- roc_utils_with_auc(auc)
  var.roc(roc, ...)
}

var.aupr <- function(aupr, method = "bootstrap", boot.n = 2000, boot.stratified = TRUE,
                     progress = getOption("pROCProgress", interactive()), cl = NULL, ...) {
  chkDots(...)
  var_pr_area(aupr, method, boot.n, boot.stratified, progress, cl)
}

var.auprg <- function(auprg, method = "bootstrap", boot.n = 2000, boot.stratified = TRUE,
                      progress = getOption("pROCProgress", interactive()), cl = NULL, ...) {
  chkDots(...)
  var_pr_area(auprg, method, boot.n, boot.stratified, progress, cl)
}

roc_utils_var_perfect <- "var() of a ROC curve with AUC == 1 is always 0 and can be misleading."

# Bootstrap variance of 'area', an aupr or auprg object
var_pr_area <- function(area, method, boot.n, boot.stratified, progress, cl) {
  roc_utils_pr_method(method)
  if (roc_utils_is_perfect_curve(attr(area, "roc"))) {
    warning(roc_utils_var_perfect)
  }
  var(bootstrap.pr.area(area, boot.n, boot.stratified, roc_utils_normalise_progress(progress), cl))
}

var.smooth.roc <- function(smooth.roc, ...) {
  var.roc(smooth.roc, ...)
}

var.roc <- function(roc,
                    method = c("delong", "bootstrap", "obuchowski", "ml", "unbiased", "hanley.mcneil", "hanley.mcneil.exp"),
                    boot.n = 2000,
                    boot.stratified = TRUE,
                    reuse.auc = TRUE,
                    progress = getOption("pROCProgress", interactive()),
                    parallel = FALSE,
                    cl = NULL,
                    ...) {
  roc <- roc_utils_with_auc(roc, reuse.auc, ...)

  if (roc_utils_is_perfect_curve(roc)) {
    warning("var() of a ROC curve with AUC == 1 is always 0 and can be misleading.")
  }
  progress <- roc_utils_normalise_progress(progress)
  roc_utils_warn_deprecated_parallel(parallel)

  # do all the computations in fraction, re-transform in percent later
  percent <- roc$percent
  if (percent) {
    roc <- roc_utils_unpercent(roc)
  }

  if (missing(method) | is.null(method)) {
    if (has.partial.auc(roc$auc)) {
      method <- "bootstrap"
    } else if (roc_utils_has_ml(roc)) {
      method <- "ml"
    } else if (roc_utils_is_smoothed(roc)) {
      method <- "bootstrap"
    } else if (!is.null(roc$weights)) {
      method <- "bootstrap"
    } else {
      method <- "delong"
    }
  } else {
    method <- match.arg(method)
    if (method %in% c("delong", "unbiased")) {
      if (has.partial.auc(roc$auc)) {
        stop(roc_utils_no_delong("partial AUC", method))
      } else if (roc_utils_is_smoothed(roc)) {
        stop(roc_utils_no_delong("smoothed ROCs", method))
      }
    } else if (method == "obuchowski") {
      if (roc_utils_is_smoothed(roc)) {
        stop(roc_utils_no_obuchowski_smooth)
      }
      if (has.partial.auc(roc$auc) && attr(roc$auc, "partial.auc.focus") == "sensitivity") {
        stop("Obuchowski method is not supported for partial AUC on sensitivity region. Use method=\"bootstrap\" instead.")
      }
    } else if (method == "ml") {
      roc_utils_stop_if_no_ml(roc)
    } else if (is_hanley_mcneil(method)) {
      hanley_mcneil_stop_if_unsupported(roc)
    }
  }

  if (method == "delong") {
    var <- delong.cov(list(roc), factor = FALSE)$S[[1, 1]]
  } else if (method == "unbiased") {
    var <- delong_unbiased_cov(list(roc))$S[[1, 1]]
  } else if (method == "obuchowski") {
    roc_utils_stop_if_weighted(roc, "Obuchowski method")
    roc_utils_stop_if_clustered(roc, "Obuchowski method")
    var <- var_roc_obuchowski(roc) / length(roc$cases)
  } else if (method == "ml") {
    var <- var_roc_ml(roc)
  } else if (is_hanley_mcneil(method)) {
    var <- var_roc_hanley_mcneil(roc, method)
  } else {
    var <- var_roc_bootstrap(roc, boot.n, boot.stratified, progress = progress, cl = cl, ...)
  }

  if (percent) {
    var <- var * (100^2)
  }
  return(var)
}

var.clustered.roc <- var.roc
var.clustered.smooth.roc <- var.smooth.roc
var.clustered.auc <- var.auc

var_roc_bootstrap <- function(roc, boot.n, boot.stratified, progress = FALSE, cl = NULL, ...) {
  if (roc_utils_is_smoothed(roc)) {
    roc_utils_stop_if_numeric_density(roc, "the variance of")
    non.smoothed.roc <- attr(roc, "roc")
    non.smoothed.roc$percent <- FALSE # as we did earlier for the smoothed.roc
    aucs <- bootstrap.replicates(boot.n, bootstrap.replicate,
      roc = roc_utils_sort_for_resampling(non.smoothed.roc, boot.stratified), stratified = boot.stratified,
      statistic = bootstrap.auc, auc.args = bootstrap.auc.args(roc$auc), na = NA_real_,
      smoothing.args = roc$smoothing.args,
      FUN.VALUE = NA_real_, progress = progress, cl = cl
    )
  } else {
    aucs <- bootstrap.replicates(boot.n, bootstrap.replicate,
      roc = roc_utils_sort_for_resampling(roc, boot.stratified), stratified = boot.stratified,
      statistic = bootstrap.auc, auc.args = bootstrap.auc.args(roc$auc), na = NA_real_,
      observations = FALSE,
      FUN.VALUE = NA_real_, progress = progress, cl = cl
    )
  }

  var(roc_utils_drop_na_replicates(aucs))
}
