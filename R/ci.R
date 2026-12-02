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

ci <- function(...) {
  UseMethod("ci")
}

ci.formula <- function(formula, data, ..., subset, na.action) {
  data.missing <- missing(data)
  roc.data <- roc_utils_extract_formula(formula, data, ...,
    data.missing = data.missing,
    call = match.call()
  )
  if (length(roc.data$predictor.names) > 1) {
    stop("Only one predictor supported in 'ci'.")
  }
  response <- roc.data$response
  predictor <- roc.data$predictors[, 1]
  roc <- roc_utils_roc_ci(response, predictor, ...)
  if (!roc_utils_is_curve(roc)) {
    return(roc) # NA or NaN from roc(): propagate it
  }
  if (methods::is(roc, "smooth.roc")) {
    return(ci(smooth.roc = roc, ...))
  } else {
    return(ci(roc = roc, ...))
  }
}

ci.default <- function(response, predictor, ...) {
  roc <- roc_utils_roc_ci(response, predictor, ci = FALSE, ...)
  if (!roc_utils_is_curve(roc)) {
    return(roc) # NA or NaN from roc(): propagate it
  }
  if (methods::is(roc, "smooth.roc")) {
    return(ci.smooth.roc(smooth.roc = roc, ...))
  } else {
    return(ci.roc(roc = roc, ...))
  }
}

ci.smooth.roc <- function(smooth.roc, of = c("auc", "sp", "se", "coords", "parameters"), ...) {
  of <- match.arg(of)

  if (of == "auc") {
    ci <- ci.auc.smooth.roc(smooth.roc = smooth.roc, ...)
  } else if (of == "sp") {
    ci <- ci.sp.smooth.roc(smooth.roc = smooth.roc, ...)
  } else if (of == "se") {
    ci <- ci.se.smooth.roc(smooth.roc = smooth.roc, ...)
  } else if (of == "coords") {
    ci <- ci.coords.smooth.roc(smooth.roc = smooth.roc, ...)
  } else if (of == "parameters") {
    ci <- ci.parameters(smooth.roc = smooth.roc, ...)
  } else {
    stop(sprintf("Unknown 'of' for CI: %s", of))
  }

  return(ci)
}

ci.roc <- function(roc, of = c("auc", "thresholds", "sp", "se", "coords"), ...) {
  of <- match.arg(of)

  if (of == "auc") {
    ci <- ci.auc.roc(roc, ...)
  } else if (of == "thresholds") {
    ci <- ci.thresholds.roc(roc, ...)
  } else if (of == "sp") {
    ci <- ci.sp.roc(roc, ...)
  } else if (of == "se") {
    ci <- ci.se.roc(roc, ...)
  } else if (of == "coords") {
    ci <- ci.coords.roc(roc, ...)
  } else {
    stop(sprintf("Unknown 'of' for CI: %s", of))
  }

  return(ci)
}

# confint: the CIs of ci() as the matrix of stats::confint, with one row per
# parameter. 'parm' is either an 'of' of ci() with one row per point, or any
# of "auc" and the parameters of the fit of a smoothed curve (coef), the rows
# of of = "parameters". It is matched partially among these names, an exact
# match first, as by match.arg.
# Curves saved by pROC 1.19 and earlier have parameters without a CI
# (ml_parameters): they are not in the default 'parm'. The condition on the
# fit in 'pnames' exists only for them: drop it (pnames is then
# c("auc", parameters)), with the test "confint of binormal curves smoothed
# by pROC 1.19 has the AUC only" in test-confint.R, once they no longer need
# to be read (smooth_roc_binormal_params).
confint.roc <- confint.smooth.roc <- function(object, parm, level = 0.95, ...) {
  parameters <- names(coef(object))
  pnames <- c("auc", if (!is.null(object$binormal) || !is.null(object$proper)) parameters)
  if (missing(parm)) {
    parm <- pnames
  } else if (is.numeric(parm)) {
    parm <- pnames[parm]
  }
  # ci() has no thresholds of smoothed curves
  points <- c("se", "sp", "coords", if (!inherits(object, "smooth.roc")) "thresholds")
  valid <- c("auc", parameters, points)
  parm <- valid[pmatch(parm, valid, duplicates.ok = TRUE)]
  if (length(parm) == 1 && parm %in% points) {
    return(roc_utils_ci_bounds(ci(object, of = parm, conf.level = level, ...)))
  }
  if (!all(parm %in% c("auc", parameters))) {
    stop(sprintf(
      "'parm' must be any of %s, or one of %s.",
      paste(dQuote(pnames, FALSE), collapse = ", "), paste(dQuote(points, FALSE), collapse = ", ")
    ))
  }
  # The parameters first: they are immediate, and refuse the methods that
  # the AUC would bootstrap
  of <- intersect(c("parameters", "auc"), ifelse(parm == "auc", "auc", "parameters"))
  ci <- do.call(rbind, lapply(of, function(of) {
    roc_utils_ci_bounds(ci(object, of = of, conf.level = level, ...))
  }))
  ci[parm, , drop = FALSE]
}

# The lower and upper bounds of a CI as a matrix, with one row per value
# and the columns named after their probabilities, formatted together as by
# stats::confint. The open end of a one-sided interval is 0 or 100.
# ci.coords and ci.thresholds hold one matrix per coordinate, with the same
# rows: the rows are named coordinate.row. The single row of a ci.coords has
# no name: it is that of its 'x', as print.ci.coords.
roc_utils_ci_bounds <- function(ci) {
  sides <- attr(ci, "sides")
  tail <- roc_utils_ci_tail(attr(ci, "conf.level"), sides)
  pct <- format(100 * c(tail, 1 - tail), trim = TRUE, scientific = FALSE, digits = 3)
  pct <- c(if (sides == "upper") "0" else pct[1], if (sides == "lower") "100" else pct[2])
  if (is.list(ci)) {
    rows <- rownames(ci[[1]])
    if (is.null(rows)) {
      rows <- attr(ci, "x")
    }
    bounds <- do.call(rbind, ci)
    rownames(bounds) <- paste(rep(names(ci), each = length(rows)), rows, sep = ".")
  } else if (is.matrix(ci)) {
    bounds <- ci
  } else {
    bounds <- matrix(ci, nrow = 1, dimnames = list("auc", NULL))
  }
  bounds <- bounds[, -2, drop = FALSE]
  colnames(bounds) <- paste(pct, "%")
  bounds
}
