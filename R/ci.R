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
  if (inherits(roc, "smooth.roc")) {
    return(ci(smooth.roc = roc, ...))
  } else {
    return(ci(roc = roc, ...))
  }
}

ci.default <- function(response, predictor, ...) {
  if (!missing(response)) {
    roc_utils_stop_if_area(response, "ci")
  }
  roc <- roc_utils_roc_ci(response, predictor, ci = FALSE, ...)
  if (!roc_utils_is_curve(roc)) {
    return(roc) # NA or NaN from roc(): propagate it
  }
  if (inherits(roc, "smooth.roc")) {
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

# Named after the class of its result for are.paired and smooth, which call
# the function named after the class of a CI to compute it again
ci.parameters <- function(smooth.roc, conf.level = 0.95, sides = c("two.sided", "lower", "upper"), method = "ml", ...) {
  ci <- ci_parameters(smooth.roc, conf.level, sides, method)
  roc_utils_as_ci(ci, "ci.parameters")
}

# The ci object of 'ci', a CI computed by one of the functions that ci and
# confint share: 'ci' with the class 'name'
roc_utils_as_ci <- function(ci, name) {
  class(ci) <- c(name, "ci", class(ci))
  ci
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

ci.multiclass.roc <- function(multiclass.roc, of = c("auc", "thresholds", "sp", "se", "coords"), ...) {
  # only the AUC has a CI: the others give their own error
  match.fun(paste0("ci.", match.arg(of)))(multiclass.roc, ...)
}

ci.mv.multiclass.roc <- ci.multiclass.auc <- ci.mv.multiclass.auc <- ci.multiclass.roc
