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

# confint: the bounds of the CIs of ci() as a data frame. 'parm' is an 'of'
# of the ci method of the curve, or a parameter of the fit of a smoothed
# curve (coef), a row of of = "parameters". It is matched partially among
# these names, an exact match first, as by match.arg. "auc" and the
# parameters have one row each and can be combined; the other 'of' have one
# row per point.
confint.roc <- confint.smooth.roc <- function(object, parm, level = 0.95, ...) {
  parameters <- names(coef(object))
  if (missing(parm)) {
    parm <- c("auc", parameters)
  }
  ofs <- eval(formals(if (inherits(object, "smooth.roc")) ci.smooth.roc else ci.roc)$of)
  rows <- c(intersect(ofs, c("auc", "parameters")), parameters)
  points <- setdiff(ofs, rows)
  parm <- c(rows, points)[pmatch(parm, c(rows, points), duplicates.ok = TRUE)]
  if (length(parm) == 1 && parm %in% points) {
    return(roc_utils_ci_points(ci(object, of = parm, conf.level = level, ...)))
  }
  if (!all(parm %in% rows)) {
    stop(sprintf(
      "'parm' must be any of %s, or one of %s.",
      paste(dQuote(rows, FALSE), collapse = ", "), paste(dQuote(points, FALSE), collapse = ", ")
    ))
  }
  # The parameters first: they are immediate, and refuse the methods that
  # the AUC would bootstrap
  of <- intersect(c("parameters", "auc"), ifelse(parm == "auc", "auc", "parameters"))
  cis <- lapply(of, function(of) ci(object, of = of, conf.level = level, ...))
  # "parameters" is all of them
  parm <- as.character(unlist(lapply(parm, function(p) if (p == "parameters") parameters else p)))
  roc_utils_ci_rows(cis, parm)
}

# ci() of an 'auc' object is the CI of that AUC only
confint.auc <- function(object, parm = "auc", level = 0.95, ...) {
  parm <- "auc"[pmatch(parm, "auc", duplicates.ok = TRUE)]
  if (anyNA(parm)) {
    stop("'parm' must be \"auc\".")
  }
  roc_utils_ci_rows(lapply(unique(parm), function(of) ci(object, conf.level = level, ...)), parm)
}

# The bounds of the CIs 'cis' with one row each (a ci.auc, or the rows of a
# ci.parameters) as a data frame with the rows 'parm'
roc_utils_ci_rows <- function(cis, parm) {
  bounds <- do.call(rbind, c(list(matrix(numeric(0), 0, 2)), lapply(cis, function(ci) {
    if (is.matrix(ci)) ci[, -2, drop = FALSE] else rbind(auc = as.numeric(ci)[-2])
  })))
  bounds <- bounds[match(parm, rownames(bounds)), , drop = FALSE]
  data.frame(parm = parm, lower = bounds[, 1], upper = bounds[, 2], row.names = NULL)
}

# The bounds of a CI with one row per point as a data frame: what the
# points are given as ('input') and where ('x'), and what the CI is of
# ('parm'). ci.coords and ci.thresholds hold one matrix per coordinate.
roc_utils_ci_points <- function(ci) {
  if (inherits(ci, "ci.se")) {
    input <- "specificity"
    x <- attr(ci, "specificities")
    ci <- list(sensitivity = ci)
  } else if (inherits(ci, "ci.sp")) {
    input <- "sensitivity"
    x <- attr(ci, "sensitivities")
    ci <- list(specificity = ci)
  } else if (inherits(ci, "ci.thresholds")) {
    input <- "threshold"
    x <- as.vector(attr(ci, "thresholds"))
  } else {
    input <- attr(ci, "input")
    x <- attr(ci, "x")
  }
  data.frame(
    input = input, x = rep(x, length(ci)), parm = rep(names(ci), each = length(x)),
    lower = unlist(lapply(ci, function(m) m[, 1]), use.names = FALSE),
    upper = unlist(lapply(ci, function(m) m[, 3]), use.names = FALSE)
  )
}
