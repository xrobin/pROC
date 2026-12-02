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
  # Change roc1 from an auc to a roc object but keep the auc specifications
  auc1 <- roc1
  attr(auc1, "roc") <- NULL
  roc1 <- roc_utils_curve_of_area(roc1)
  roc1$auc <- auc1
  # Pass to cov.roc
  return(cov.roc(roc1, roc2, ...))
}

cov.aupr <- cov.auprg <- function(roc1, roc2, method = "bootstrap",
                                  boot.n = 2000, boot.stratified = TRUE, boot.return = FALSE,
                                  progress = getOption("pROCProgress", interactive()),
                                  paired = NULL, cl = NULL, ...) {
  chkDots(...)
  roc_utils_pr_method(method)
  x <- roc_utils_pr_pair(roc1, roc2, paired, "cov")
  if (roc_utils_is_perfect_curve(x$roc1) && roc_utils_is_perfect_curve(x$roc2)) {
    warning("cov() of two ROC curves with AUC == 1 is always 0 and can be misleading.")
  }
  if (!x$paired) {
    return(0)
  }
  bootstrap.cov(x$roc1, x$roc2, boot.n, boot.stratified, boot.return, list(),
    progress = roc_utils_normalise_progress(progress), cl = cl, test = x$type
  )
}

cov.smooth.roc <- function(roc1, roc2, ...) {
  cov.roc(roc1, roc2, ...)
}

# Covariance matrix of the AUCs of a list of ROC curves. Other lists go
# to stats::cov.
cov.list <- function(x, ...) {
  if (length(x) == 0 || !all(vapply(x, inherits, logical(1), c("roc", "smooth.roc", "auc", "aupr", "auprg")))) {
    return(stats::cov(x, ...))
  }
  cov_roc_list(x, ...)
}

cov_roc_list <- function(rocs, method = c("delong", "bootstrap", "ml"),
                         boot.n = 2000, boot.stratified = TRUE, boot.return = FALSE,
                         progress = getOption("pROCProgress", interactive()),
                         paired = NULL, cl = NULL, ...) {
  chkDots(...)
  x <- roc_utils_list_rocs(rocs, paired, "the covariance of")
  method <- roc_utils_list_method(x, if (missing(method)) NULL else method, c("delong", "bootstrap", "ml"))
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
                    method = c("delong", "bootstrap", "obuchowski", "ml"),
                    reuse.auc = TRUE,
                    boot.n = 2000, boot.stratified = TRUE, boot.return = FALSE,
                    progress = getOption("pROCProgress", interactive()),
                    parallel = FALSE,
                    paired = NULL,
                    cl = NULL,
                    ...) {
  if (is_multiclass(roc2)) {
    # never paired with a multiclass curve
    return(0)
  }
  roc_utils_stop_if_pr_area(roc2, "cov")
  # If roc2 is an auc, take the roc but keep the auc specifications
  if (methods::is(roc2, "auc")) {
    auc2 <- roc2
    attr(auc2, "roc") <- NULL
    roc2 <- roc_utils_curve_of_area(roc2)
    roc2$auc <- auc2
  }

  if (roc_utils_is_perfect_curve(roc1) && roc_utils_is_perfect_curve(roc2)) {
    warning("cov() of two ROC curves with AUC == 1 is always 0 and can be misleading.")
  }
  progress <- roc_utils_normalise_progress(progress)
  roc_utils_warn_deprecated_parallel(parallel)

  # store which objects are smoothed, and how
  input1 <- roc1
  input2 <- roc2
  smoothing.args <- list()
  smooth1 <- methods::is(roc1, "smooth.roc")
  if (smooth1) {
    roc_utils_stop_if_numeric_density(roc1, "the covariance of")
    smoothing.args$roc1 <- roc1$smoothing.args
  }
  smooth2 <- methods::is(roc2, "smooth.roc")
  if (smooth2) {
    roc_utils_stop_if_numeric_density(roc2, "the covariance of")
    smoothing.args$roc2 <- roc2$smoothing.args
  }

  # then determine whether the rocs are paired or not
  rocs.are.paired <- roc_utils_paired(roc1, roc2, paired)
  if (!rocs.are.paired) {
    return(0)
  }
  # use the curves without the observations missing in either of them
  roc1 <- attr(rocs.are.paired, "roc1")
  roc2 <- attr(rocs.are.paired, "roc2")
  # Unsmooth after the pairing, which re-pairs smoothed curves with their
  # smoothed AUC
  if (smooth1) {
    roc1 <- roc_utils_unsmooth(roc1)
  }
  if (smooth2) {
    roc2 <- roc_utils_unsmooth(roc2)
  }

  # check that the AUC was computed, or do it now
  if (is.null(roc1$auc) | !reuse.auc) {
    if (smooth1) {
      roc1$auc <- auc(smooth.roc = roc_utils_resmooth(roc1, smoothing.args$roc1), ...)
    } else {
      roc1$auc <- auc(roc1, ...)
    }
  }
  if (is.null(roc2$auc) | !reuse.auc) {
    if (smooth2) {
      roc2$auc <- auc(smooth.roc = roc_utils_resmooth(roc2, smoothing.args$roc2), ...)
    } else {
      roc2$auc <- auc(roc2, ...)
    }
  }

  # check that the same region was requested in auc. Otherwise, issue a warning
  if (!identical(attributes(roc1$auc)[names(attributes(roc1$auc)) != "roc"], attributes(roc2$auc)[names(attributes(roc2$auc)) != "roc"])) {
    warning("Different AUC specifications in the ROC curves. Enforcing the inconsistency, but unexpected results may be produced.")
  }
  # check that the same smoothing params were requested in auc. Otherwise, issue a warning
  if (!identical(smoothing.args$roc1, smoothing.args$roc2)) {
    warning("Different smoothing parameters in the ROC curves. Enforcing the inconsistency, but unexpected results may be produced.")
  }

  # Check the method
  if (missing(method) | is.null(method)) {
    # determine method if missing
    roc_utils_stop_if_paired_proper(list(input1, input2))
    if (has.partial.auc(roc1) || has.partial.auc(roc2)) {
      # partial auc: go for bootstrap
      method <- "bootstrap"
    } else if (roc_utils_has_ml(input1, roc1$auc) && roc_utils_has_ml(input2, roc2$auc) && roc_utils_has_binormal_fits(input1, input2)) {
      method <- "ml"
    } else if (smooth1 || smooth2) {
      # other smoothings in one or both: bootstrap
      method <- "bootstrap"
    } else if (roc1$direction != roc2$direction) {
      # delong doesn't work well with opposite directions (will report high significance if roc1$auc and roc2$auc are similar and high)
      method <- "bootstrap"
    } else if (!is.null(roc1$weights) || !is.null(roc2$weights)) {
      # observation weights: bootstrap
      method <- "bootstrap"
    } else {
      method <- "delong"
    }
  } else {
    method <- match.arg(method)
    if (method == "delong") {
      # delong NA to pAUC: warn + change
      if (has.partial.auc(roc1) || has.partial.auc(roc2)) {
        stop(roc_utils_no_delong("partial AUC"))
      }
      if (smooth1 || smooth2) {
        stop(roc_utils_no_delong("smoothed ROCs"))
      }
      if (roc1$direction != roc2$direction) {
        warning("DeLong's method should not be applied to ROC curves with a different direction.")
      }
    } else if (method == "obuchowski") {
      roc_utils_stop_if_weighted(roc1, "Obuchowski method")
      roc_utils_stop_if_weighted(roc2, "Obuchowski method")
      if (smooth1 || smooth2) {
        stop("Obuchowski method is not supported for smoothed ROCs. Use method=\"bootstrap\" instead.")
      }
      if ((has.partial.auc(roc1) && attr(roc1$auc, "partial.auc.focus") == "sensitivity") ||
        (has.partial.auc(roc2) && attr(roc2$auc, "partial.auc.focus") == "sensitivity")) {
        stop("Obuchowski method is not supported for partial AUC on sensitivity region. Use method=\"bootstrap\" instead.")
      }
      if (roc1$direction != roc2$direction) {
        warning("Obuchowski method should not be applied to ROC curves with a different direction.")
      }
    } else if (method == "ml") {
      roc_utils_stop_if_no_ml(input1, roc1$auc)
      roc_utils_stop_if_no_ml(input2, roc2$auc)
      roc_utils_stop_if_no_paired_ml(input1, input2)
    }
  }

  if (method == "delong") {
    cov <- delong.cov(list(roc1, roc2))$S[1, 2]

    if (roc1$percent) {
      cov <- cov * (100^2)
    }
  } else if (method == "obuchowski") {
    # the computations are done in fraction, re-transformed in percent below
    cov <- cov_roc_obuchowski(roc_utils_unpercent(roc1), roc_utils_unpercent(roc2)) / length(roc1$cases)

    if (roc1$percent) {
      cov <- cov * (100^2)
    }
  } else if (method == "ml") {
    # the curves fitted again, to the paired observations
    fit1 <- roc_utils_resmooth(roc1, smoothing.args$roc1)$binormal
    fit2 <- roc_utils_resmooth(roc2, smoothing.args$roc2)$binormal
    cov <- binormal_paired_fit(roc1, roc2, fit1, fit2)$vcov[1, 2] * ifelse(roc1$percent, 100, 1) * ifelse(roc2$percent, 100, 1)
  } else { # method == "bootstrap"
    cov <- bootstrap.cov(roc1, roc2, boot.n, boot.stratified, boot.return, smoothing.args,
      progress = progress, cl = cl
    )
  }

  return(cov)
}
