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

# confint: the bounds of the CIs as a data frame of class "confint.roc"
# (roc_utils_confint_frame). 'parm' is what to compute the CI of: the area,
# a CI at points of the curve, "parameters", or a parameter of the fit of a
# smoothed curve (coef). It is matched partially, an exact match first, as by
# match.arg (roc_utils_confint_parm).
#
# The CIs of a curve are those of its full AUC, auc(object), and of an auc
# object those of that AUC: the AUC stored in a curve is never read. Each CI
# is computed by the function that ci() also calls, with only the arguments
# of confint, all named: anything else in '...' is reported by chkDots().
confint.roc <- confint.smooth.roc <- confint.auc <- function(object, parm, level = 0.95, ...,
                                                             method = NULL,
                                                             boot.n = 2000,
                                                             boot.stratified = TRUE,
                                                             sides = c("two.sided", "lower", "upper"),
                                                             scale = c("auc", "logit"),
                                                             progress = getOption("pROCProgress", interactive()),
                                                             cl = NULL,
                                                             specificities = NULL,
                                                             sensitivities = NULL,
                                                             thresholds = "local maximas",
                                                             x, input, ret,
                                                             best.method = c("youden", "closest.topleft"),
                                                             best.weights = c(1, 0.5),
                                                             best.policy = c("unique.stop", "stop", "omit", "random"),
                                                             interpolate = c("linear", "conservative", "nearest")) {
  roc_utils_confint_check(level, ...)
  chkDots(...)
  sides <- match.arg(sides)
  scale <- if (!missing(scale)) match.arg(scale)
  if (!is.null(method)) {
    method <- match.arg(method, c("delong", "bootstrap", "ml"))
  }
  area <- if (inherits(object, "auc")) object else auc(object)
  curve <- roc_utils_curve_of_area(area)
  parameters <- names(coef(curve))
  if (missing(parm)) {
    parm <- c("auc", if (!inherits(object, "auc")) parameters)
  }
  ofs <- if (inherits(curve, "smooth.roc")) c("auc", "sp", "se", "coords", "parameters") else c("auc", "thresholds", "sp", "se", "coords")
  parm <- roc_utils_confint_parm(parm, ofs, "auc", parameters)
  if ("parameters" %in% parm$of && is.null(parameters)) {
    stop(roc_utils_no_parameters)
  }
  # The methods of the intervals requested, checked before computing any
  if (parm$points && !is.null(method) && method != "bootstrap") {
    stop(sprintf("Only method = \"bootstrap\" is available for the confidence intervals of '%s'.", parm$of))
  }
  if ("parameters" %in% parm$of) {
    ci_parameters_method(method, sys.call())
  }
  if ("auc" %in% parm$of) {
    method.auc <- ci_auc_method(area, method, !is.null(scale), sys.call())
    scale.auc <- if (method.auc != "bootstrap") scale
  }
  if (!identical(parm$of, "parameters") && length(parm$of) && roc_utils_is_perfect_curve(curve)) {
    warning(roc_utils_confint_perfect)
  }
  cis <- list()
  for (of in parm$of) {
    cis[[of]] <- switch(of,
      auc = ci_auc_area(area, level, method.auc, scale.auc, boot.n, boot.stratified, sides, progress, cl),
      parameters = ci_parameters(curve, level, sides, method),
      se = ci_rates(curve, "se", roc_utils_confint_rates_at(area, "se", specificities), level, boot.n, boot.stratified, sides, progress, cl),
      sp = ci_rates(curve, "sp", roc_utils_confint_rates_at(area, "sp", sensitivities), level, boot.n, boot.stratified, sides, progress, cl),
      thresholds = ci_thresholds_curve(curve, area, thresholds, level, boot.n, boot.stratified, sides, progress, cl,
        best.method = best.method, best.weights = best.weights,
        none = "No threshold of the ROC curve in the partial AUC range. Pass the curve instead of its partial AUC to consider all thresholds."
      ),
      coords = ci_coords_curve(
        curve, area, x, input, if (!missing(ret)) ret, !missing(ret), best.method, best.weights, best.policy,
        interpolate, level, boot.n, boot.stratified, sides, progress, cl
      )
    )
  }
  result <- roc_utils_confint_result(parm, level, cis)
  # The best point of a curve is searched within its partial AUC (coords),
  # which the curve kept with the CIs at points does not hold: the partial
  # AUC is kept with them too, for the helpers that draw that point
  # (roc_utils_confint_centre)
  if (parm$points && isTRUE(has.partial.auc.basic.auc(area))) {
    attr(result, "auc") <- area
  }
  result
}

# Multiclass curves and AUCs only have the CI of the AUC: that of the full
# AUC of a curve, auc(object), or of the AUC given
confint.multiclass.roc <- function(object, parm = "auc", level = 0.95, ...,
                                   method = NULL,
                                   boot.n = 2000,
                                   boot.stratified = TRUE,
                                   sides = c("two.sided", "lower", "upper"),
                                   scale = c("auc", "logit"),
                                   progress = getOption("pROCProgress", interactive()),
                                   cl = NULL) {
  roc_utils_confint_check(level, ...)
  chkDots(...)
  sides <- match.arg(sides)
  scale <- if (!missing(scale)) match.arg(scale)
  if (!is.null(method)) {
    method <- match.arg(method, c("delong", "bootstrap"))
  }
  area <- if (inherits(object, c("multiclass.auc", "mv.multiclass.auc"))) object else auc(object)
  parm <- roc_utils_confint_parm(parm, NULL, "auc")
  cis <- list()
  if (length(parm$of)) {
    cis$auc <- ci_auc_multiclass(
      multiclass_from_auc(area), level, method, scale, boot.n, boot.stratified, sides, progress, cl,
      roc_utils_confint_perfect
    )
  }
  roc_utils_confint_result(parm, level, cis)
}

confint.mv.multiclass.roc <- confint.multiclass.auc <- confint.mv.multiclass.auc <- confint.multiclass.roc

# The points of the CI of the sensitivities (of = "se") or specificities
# ("sp") of the curve of the area 'area': 'at' as given, or by default 11
# points from 0 to 1, across the range of a partial AUC instead when it is
# given in the coordinate of these points, i.e. the specificities of "se"
# within a range of specificities and the sensitivities of "sp" within one
# of sensitivities.
roc_utils_confint_rates_at <- function(area, of, at) {
  if (!is.null(at)) {
    return(at)
  }
  focus <- c(se = "specificity", sp = "sensitivity")[[of]]
  if (isTRUE(has.partial.auc.basic.auc(area)) && identical(attr(area, "partial.auc.focus"), focus)) {
    range <- range(attr(area, "partial.auc"))
    return(seq(range[1], range[2], length.out = 11))
  }
  seq(0, 100, 10) / ifelse(attr(area, "percent"), 1, 100)
}

# The areas under the PR and PRG curves only have the CI of that area, by
# the bootstrap
confint.aupr <- function(object, parm = "aupr", level = 0.95, ...,
                         method = "bootstrap",
                         boot.n = 2000,
                         boot.stratified = TRUE,
                         sides = c("two.sided", "lower", "upper"),
                         progress = getOption("pROCProgress", interactive()),
                         cl = NULL) {
  roc_utils_confint_check(level, ...)
  chkDots(...)
  sides <- match.arg(sides)
  roc_utils_pr_method(method)
  name <- class(object)
  parm <- roc_utils_confint_parm(parm, NULL, name)
  cis <- list()
  if (length(parm$of)) {
    cis[[name]] <- ci_pr_area(object, level, boot.n, boot.stratified, progress, cl, sides, roc_utils_confint_perfect)
  }
  roc_utils_confint_result(parm, level, cis)
}

confint.auprg <- confint.aupr
formals(confint.auprg)$parm <- "auprg"

# The warning of confint for a perfect curve
roc_utils_confint_perfect <- "confint() of a ROC curve with AUC == 1 always gives null intervals, which can be misleading."

# The arguments that every confint method checks first: 'of', which is
# 'parm' in confint, and the level
roc_utils_confint_check <- function(level, ...) {
  if ("of" %in% names(substitute(list(...)))) {
    stop("confint() has no 'of' argument: give what to compute the confidence intervals of as 'parm'.", call. = FALSE)
  }
  if (!roc_utils_is_single_number(level) || level > 1 || level < 0) {
    stop("'level' must be a single number within the interval [0,1].", call. = FALSE)
  }
}

# Matches 'parm' among the CIs of an object. 'ofs' are the CIs of the
# object: 'name' (the area) and "parameters" have one row per value, with
# 'parameters' the names of the rows of the latter, and the others one row
# per point. NULL 'ofs' has 'name' only. Returns:
# - of: the CIs to compute, the parameters first: they are immediate, and
#   refuse the methods that the area would bootstrap;
# - parm: the rows, in the order of 'parm' ("parameters" is all of them);
# - points: whether the CI is at points of the curve, alone.
roc_utils_confint_parm <- function(parm, ofs, name, parameters = NULL) {
  rows <- c(intersect(c(ofs, name), c(name, "parameters")), parameters)
  points <- setdiff(ofs, rows)
  parm <- c(rows, points)[pmatch(parm, c(rows, points), duplicates.ok = TRUE)]
  if (length(parm) == 1 && parm %in% points) {
    return(list(of = parm, parm = parm, points = TRUE))
  }
  if (!all(parm %in% rows)) {
    rows <- paste(dQuote(rows, FALSE), collapse = ", ")
    if (length(points)) {
      stop(sprintf("'parm' must be any of %s, or one of %s.", rows, paste(dQuote(points, FALSE), collapse = ", ")))
    }
    stop(sprintf("'parm' must be %s.", rows))
  }
  of <- intersect(c("parameters", name), ifelse(parm == name, name, "parameters"))
  parm <- as.character(unlist(lapply(parm, function(p) if (p == "parameters") parameters else p)))
  list(of = of, parm = parm, points = FALSE)
}

# The data frame of the CIs 'cis' of 'parm' (from roc_utils_confint_parm),
# computed in the order of parm$of
roc_utils_confint_result <- function(parm, level, cis) {
  if (parm$points) {
    return(roc_utils_confint_frame(roc_utils_ci_points(cis[[1]], parm$of), level, cis))
  }
  bounds <- do.call(rbind, c(list(matrix(numeric(0), 0, 2)), Map(function(ci, of) {
    if (is.matrix(ci)) ci[, -2, drop = FALSE] else matrix(as.numeric(ci)[-2], nrow = 1, dimnames = list(of, NULL))
  }, cis, parm$of)))
  bounds <- bounds[match(parm$parm, rownames(bounds)), , drop = FALSE]
  frame <- data.frame(parm = parm$parm, lower = bounds[, 1], upper = bounds[, 2], row.names = NULL)
  roc_utils_confint_frame(frame, level, cis)
}

# A "confint.roc": the data frame of the bounds of the CIs 'cis', with the
# record these hold as attributes (the level, sides and method, the curve or
# area, ...), under the names of the ci objects. What the frame has in
# columns is left out. The CI of the area is last in 'cis': when the AUC of a
# fitted curve is partial, its method (the bootstrap) is the one recorded,
# not that of the parameters (ML).
roc_utils_confint_frame <- function(frame, level, cis) {
  attr(frame, "conf.level") <- level
  columns <- c("class", "names", "dim", "dimnames", "specificities", "sensitivities", "thresholds", "x", "input", "ret")
  for (ci in cis) {
    record <- attributes(ci)
    for (name in setdiff(names(record), columns)) {
      attr(frame, name) <- record[[name]]
    }
  }
  class(frame) <- c("confint.roc", "data.frame")
  frame
}

# The data frame of a confint.roc without its class and record
roc_utils_confint_bare <- function(x) {
  attributes(x) <- c(attributes(x)[c("names", "row.names")], list(class = "data.frame"))
  x
}

# Rows or columns of a confint.roc, and stacked results, are no longer the
# result of confint(): they are bare data frames, as of the bare table
`[.confint.roc` <- function(x, ...) {
  x <- roc_utils_confint_bare(x)
  NextMethod()
}

rbind.confint.roc <- function(..., deparse.level = 1) {
  bare <- lapply(list(...), function(x) if (inherits(x, "confint.roc")) roc_utils_confint_bare(x) else x)
  do.call(rbind, c(bare, list(deparse.level = deparse.level)))
}

# The bounds of the CI 'ci' of 'of' at points of a curve ("se", "sp",
# "thresholds" or "coords") as a data frame: what the points are given as
# ('input') and where ('x'), and what the CI is of ('parm'). The CIs of
# thresholds and coordinates hold one matrix per coordinate.
roc_utils_ci_points <- function(ci, of) {
  if (of == "se") {
    input <- "specificity"
    x <- attr(ci, "specificities")
    ci <- list(sensitivity = ci)
  } else if (of == "sp") {
    input <- "sensitivity"
    x <- attr(ci, "sensitivities")
    ci <- list(specificity = ci)
  } else if (of == "thresholds") {
    input <- "threshold"
    # (ordered, on the curve of an ordered predictor)
    x <- attr(ci, "thresholds")
    attr(x, "coords") <- NULL
  } else {
    input <- attr(ci, "input")
    x <- attr(ci, "x")
  }
  # No input with x = "best" on a smoothed curve
  data.frame(
    input = if (is.null(input)) NA_character_ else input,
    x = rep(x, length(ci)), parm = rep(names(ci), each = length(x)),
    lower = unlist(lapply(ci, function(m) m[, 1]), use.names = FALSE),
    upper = unlist(lapply(ci, function(m) m[, 3]), use.names = FALSE)
  )
}
