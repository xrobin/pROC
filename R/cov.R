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

cov <- function(...) {
  UseMethod("cov")
}

cov.default <- function(...) {
  stats::cov(...)
}

cov.auc <- function(roc1, roc2, ...) {
  roc1 <- roc_utils_with_auc(roc1)
  cov.roc(roc1, roc2, ...)
}

cov.aupr <- cov.auprg <- function(roc1, roc2, method = "bootstrap",
                                  boot.n = 2000, boot.stratified = TRUE, boot.return = FALSE,
                                  progress = getOption("pROCProgress", interactive()),
                                  paired = NULL, cl = NULL, paired.na.action = NULL, ...) {
  chkDots(...)
  roc_utils_pr_method(method)
  paired.na.action <- roc_utils_check_paired_na_action(paired.na.action)
  x <- roc_utils_pr_pair(roc1, roc2, paired, "cov", paired.na.action)
  roc_utils_pr_warn_percent(list(x$roc1, x$roc2))
  if (roc_utils_is_perfect_curve(x$roc1) && roc_utils_is_perfect_curve(x$roc2)) {
    warning("cov() of two ROC curves with AUC == 1 is always 0 and can be misleading.")
  }
  if (!x$paired) {
    return(0)
  }
  bootstrap.cov(x$roc1, x$roc2, x$pairing, boot.n, boot.stratified, boot.return, list(),
    progress = roc_utils_normalise_progress(progress), cl = cl, test = x$type
  )
}

cov.smooth.roc <- function(roc1, roc2, ...) {
  cov.roc(roc1, roc2, ...)
}

# Covariance matrix of the AUCs of a list of ROC curves. Other lists go
# to stats::cov.
cov.list <- function(x, ...) {
  if (!any(vapply(x, inherits, logical(1), c("basic.roc", "basic.auc", "aupr", "auprg")))) {
    return(stats::cov(x, ...))
  }
  cov_roc_list(x, ...)
}

cov_roc_list <- function(rocs, method = c("delong", "bootstrap", "ml", "unbiased"),
                         boot.n = 2000, boot.stratified = TRUE, boot.return = FALSE,
                         progress = getOption("pROCProgress", interactive()),
                         paired = NULL, cl = NULL, paired.na.action = NULL, ...) {
  chkDots(...)
  if (!missing(method) && !is.null(method)) {
    method <- match.arg(method)
  }
  paired.na.action <- roc_utils_check_paired_na_action(paired.na.action, identical(method, "unbiased"))
  x <- roc_utils_list_rocs(rocs, paired, "the covariance of", paired.na.action)
  method <- roc_utils_list_method(x, if (missing(method)) NULL else method, c("delong", "bootstrap", "ml", "unbiased"))
  if (all(vapply(x$rocs, roc_utils_is_perfect_curve, logical(1)))) {
    warning("cov() of ROC curves with AUC == 1 is always 0 and can be misleading.")
  }
  calcs <- roc_utils_list_calcs(x, method, boot.n, boot.stratified, progress, cl)
  S <- calcs$S
  if (!x$paired) {
    S[row(S) != col(S)] <- 0
  }
  if (boot.return && method == "bootstrap") {
    attr(S, "resampled.values") <- calcs$resampled.values
  }
  S
}

cov.roc <- function(roc1, roc2,
                    method = c("delong", "bootstrap", "obuchowski", "ml", "unbiased", "hanley.mcneil", "hanley.mcneil.exp"),
                    reuse.auc = TRUE,
                    boot.n = 2000, boot.stratified = TRUE, boot.return = FALSE,
                    progress = getOption("pROCProgress", interactive()),
                    parallel = FALSE,
                    paired = NULL,
                    cl = NULL,
                    paired.na.action = NULL,
                    ...) {
  roc_utils_stop_if_not_curve(roc1, "roc1")
  # NULL: chosen below
  method.given <- !missing(method) && !is.null(method)
  if (method.given) {
    method <- match.arg(method)
  }
  paired <- roc_utils_check_paired(paired)
  paired.na.action <- roc_utils_check_paired_na_action(paired.na.action, identical(method, "unbiased"))
  if (is_multiclass(roc2)) {
    # never paired with a multiclass curve
    return(0)
  }
  roc_utils_stop_if_pr_area(roc2, "cov")
  if (inherits(roc2, "auc")) {
    roc2 <- roc_utils_with_auc(roc2)
  }
  roc_utils_stop_if_not_curve(roc2, "roc2")

  if (roc_utils_is_perfect_curve(roc1) && roc_utils_is_perfect_curve(roc2)) {
    warning("cov() of two ROC curves with AUC == 1 is always 0 and can be misleading.")
  }
  progress <- roc_utils_normalise_progress(progress)
  roc_utils_warn_deprecated_parallel(parallel)

  input1 <- roc1
  input2 <- roc2
  smoothing.args <- list()
  smooth1 <- inherits(roc1, "smooth.roc")
  if (smooth1) {
    roc_utils_stop_if_numeric_density(roc1, "the covariance of")
    smoothing.args$roc1 <- roc1$smoothing.args
  }
  smooth2 <- inherits(roc2, "smooth.roc")
  if (smooth2) {
    roc_utils_stop_if_numeric_density(roc2, "the covariance of")
    smoothing.args$roc2 <- roc2$smoothing.args
  }

  rocs.are.paired <- roc_utils_paired(roc1, roc2, paired, paired.na.action)
  if (!rocs.are.paired) {
    return(0)
  }
  # the curves as paired: also those of the ML fit
  input1 <- roc1 <- attr(rocs.are.paired, "roc1")
  input2 <- roc2 <- attr(rocs.are.paired, "roc2")
  # The AUCs of the curves, before they are unsmoothed: after the pairing,
  # which re-pairs smoothed curves with their smoothed AUC
  prepare <- function(roc, smooth, ...) {
    roc <- roc_utils_with_auc(roc, reuse.auc, ...)
    if (smooth) roc_utils_unsmooth(roc) else roc
  }
  roc1 <- prepare(roc1, smooth1, ...)
  roc2 <- prepare(roc2, smooth2, ...)

  if (!identical(attributes(roc1$auc)[names(attributes(roc1$auc)) != "roc"], attributes(roc2$auc)[names(attributes(roc2$auc)) != "roc"])) {
    warning("Different AUC specifications in the ROC curves. Enforcing the inconsistency, but unexpected results may be produced.")
  }
  if (!identical(smoothing.args$roc1, smoothing.args$roc2)) {
    warning("Different smoothing parameters in the ROC curves. Enforcing the inconsistency, but unexpected results may be produced.")
  }

  if (!method.given) {
    roc_utils_stop_if_paired_proper(list(input1, input2))
    if (has.partial.auc(roc1$auc) || has.partial.auc(roc2$auc)) {
      method <- "bootstrap"
    } else if (roc_utils_has_ml(input1, roc1$auc) && roc_utils_has_ml(input2, roc2$auc) && roc_utils_has_binormal_fits(input1, input2)) {
      method <- "ml"
    } else if (smooth1 || smooth2) {
      method <- "bootstrap"
    } else if (roc1$direction != roc2$direction) {
      # delong doesn't work well with opposite directions (will report high significance if roc1$auc and roc2$auc are similar and high)
      method <- "bootstrap"
    } else if (!is.null(roc1$weights) || !is.null(roc2$weights)) {
      method <- "bootstrap"
    } else {
      method <- "delong"
    }
  } else {
    if (method %in% c("delong", "unbiased")) {
      if (has.partial.auc(roc1$auc) || has.partial.auc(roc2$auc)) {
        stop(roc_utils_no_delong("partial AUC", method))
      }
      if (smooth1 || smooth2) {
        stop(roc_utils_no_delong("smoothed ROCs", method))
      }
      if (method == "unbiased") {
        delong_stop_if_partially_paired(attr(rocs.are.paired, "pairing"))
      }
      if (roc1$direction != roc2$direction) {
        warning(sprintf("%s should not be applied to ROC curves with a different direction.", roc_utils_delong_name(method)))
      }
    } else if (method == "obuchowski") {
      roc_utils_stop_if_weighted(roc1, "Obuchowski method")
      roc_utils_stop_if_weighted(roc2, "Obuchowski method")
      if (smooth1 || smooth2) {
        stop(roc_utils_no_obuchowski_smooth)
      }
      if ((has.partial.auc(roc1$auc) && attr(roc1$auc, "partial.auc.focus") == "sensitivity") ||
        (has.partial.auc(roc2$auc) && attr(roc2$auc, "partial.auc.focus") == "sensitivity")) {
        stop("Obuchowski method is not supported for partial AUC on sensitivity region. Use method=\"bootstrap\" instead.")
      }
      if (roc1$direction != roc2$direction) {
        warning("Obuchowski method should not be applied to ROC curves with a different direction.")
      }
    } else if (is_hanley_mcneil(method)) {
      # Hanley and McNeil (1982) give no covariance
      stop(roc_utils_no_hanley_mcneil("paired ROC curves"))
    } else if (method == "ml") {
      roc_utils_stop_if_no_ml(input1, roc1$auc)
      roc_utils_stop_if_no_ml(input2, roc2$auc)
      roc_utils_stop_if_no_paired_ml(input1, input2)
    }
  }

  # The Obuchowski method compares the patients of both curves only
  if (method == "obuchowski") {
    rocs <- roc_utils_complete_pair(attr(rocs.are.paired, "roc1"), attr(rocs.are.paired, "roc2"))
    roc1 <- prepare(rocs[[1]], smooth1, ...)
    roc2 <- prepare(rocs[[2]], smooth2, ...)
  }

  # computed in fractions, on the scale of each curve
  scale <- ifelse(roc1$percent, 100, 1) * ifelse(roc2$percent, 100, 1)
  if (method == "delong") {
    cov <- delong.cov(list(roc1, roc2), factor = FALSE, pairing = attr(rocs.are.paired, "pairing"))$S[1, 2] * scale
  } else if (method == "unbiased") {
    cov <- delong_unbiased_cov(list(roc1, roc2))$S[1, 2] * scale
  } else if (method == "obuchowski") {
    cov <- cov_roc_obuchowski(roc_utils_unpercent(roc1), roc_utils_unpercent(roc2)) / length(roc1$cases) * scale
  } else if (method == "ml") {
    # the fit to all the observations of the curves, paired or not
    cov <- binormal_paired_fit(attr(input1, "roc"), attr(input2, "roc"), input1$binormal, input2$binormal,
      attr(rocs.are.paired, "pairing")
    )$vcov[1, 2] * scale
  } else { # method == "bootstrap"
    cov <- bootstrap.cov(roc1, roc2, attr(rocs.are.paired, "pairing"), boot.n, boot.stratified, boot.return, smoothing.args,
      progress = progress, cl = cl
    )
  }

  return(cov)
}
