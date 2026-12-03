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

# confint: the bounds of the CIs of ci() as a data frame of class
# "confint.roc" (roc_utils_confint_frame). 'parm' is an 'of'
# of the ci method of the object, or a parameter of the fit of a smoothed
# curve (coef), a row of of = "parameters". It is matched partially among
# these names, an exact match first, as by match.arg. "auc" and the
# parameters have one row each and can be combined; the other 'of' have one
# row per point.
# The parameters of a curve that have a CI: those of a stored ML fit (not of
# the binormal curves smoothed by pROC 1.19)
roc_utils_confint_parameters <- function(curve) {
  if (!is.null(curve$binormal) || !is.null(curve$proper)) names(coef(curve))
}

confint.roc <- confint.smooth.roc <- function(object, parm, level = 0.95, ...) {
  parameters <- roc_utils_confint_parameters(object)
  if (missing(parm)) {
    parm <- c("auc", parameters)
  }
  ofs <- eval(formals(if (inherits(object, "smooth.roc")) ci.smooth.roc else ci.roc)$of)
  roc_utils_confint_partial(roc_utils_confint(object, parm, level, ..., ofs = ofs, parameters = parameters), object$auc)
}

confint.multiclass.roc <- function(object, parm = "auc", level = 0.95, ...) {
  roc_utils_confint(object, parm, level, ..., ofs = eval(formals(ci.multiclass.roc)$of))
}

confint.mv.multiclass.roc <- confint.multiclass.auc <- confint.mv.multiclass.auc <- confint.multiclass.roc

# confint of an AUC: the CI of that AUC by default, and the CIs of its curve.
# ci.coords and ci.thresholds take the AUC, whose partial range the best
# point is searched in. ci.se and ci.sp are those of its curve, at points
# across the partial range when it is given in their coordinate
# (roc_utils_partial_points); the others do not depend on it.
confint.auc <- function(object, parm = "auc", level = 0.95, ...) {
  curve <- roc_utils_curve_of_area(object)
  ofs <- eval(formals(if (inherits(curve, "smooth.roc")) ci.smooth.roc else ci.roc)$of)
  compute <- function(of, ...) {
    switch(of,
      auc = ci(object, ...),
      coords = ci.coords(object, ...),
      thresholds = ci.thresholds(object, ...),
      se = ,
      sp = do.call(ci, c(list(curve, of = of), roc_utils_partial_points(object, of, ...))),
      ci(curve, of = of, ...)
    )
  }
  roc_utils_confint_partial(
    roc_utils_confint(object, parm, level, ..., ofs = ofs, parameters = roc_utils_confint_parameters(curve), compute = compute),
    object
  )
}

# The arguments '...' of ci.se (of = "se") or ci.sp ("sp") for the curve of
# the area 'auc'. By default they compute at 11 points from 0 to 1: across
# the range of a partial AUC instead when it is given in the coordinate of
# these points, i.e. the specificities of ci.se within a range of
# specificities and the sensitivities of ci.sp within one of sensitivities.
# The points that the user gives are used as they are: by name, or by
# position, where any unnamed argument can be them.
roc_utils_partial_points <- function(auc, of, ...) {
  args <- list(...)
  at <- c(se = "specificities", sp = "sensitivities")[[of]]
  focus <- c(se = "specificity", sp = "sensitivity")[[of]]
  named <- if (is.null(names(args))) logical(length(args)) else nzchar(names(args))
  given <- !all(named) || any(!is.na(pmatch(names(args)[named], at)))
  if (isTRUE(has.partial.auc.auc(auc)) && identical(attr(auc, "partial.auc.focus"), focus) && !given) {
    range <- range(attr(auc, "partial.auc"))
    args[[at]] <- seq(range[1], range[2], length.out = 11)
  }
  args
}

# The best point of a curve is searched within its partial AUC (coords),
# which the curve kept with the CIs at points does not hold: the partial AUC
# is kept with them too, for the helpers that draw that point
# (roc_utils_confint_centre)
roc_utils_confint_partial <- function(x, auc) {
  if ("input" %in% names(x) && isTRUE(has.partial.auc.auc(auc))) {
    attr(x, "auc") <- auc
  }
  x
}

# ci() of these areas has no 'of': it is the CI of that area only

confint.aupr <- function(object, parm = "aupr", level = 0.95, ...) {
  roc_utils_confint(object, parm, level, ..., name = "aupr")
}

confint.auprg <- function(object, parm = "auprg", level = 0.95, ...) {
  roc_utils_confint(object, parm, level, ..., name = "auprg")
}

# The CIs 'parm' of ci(object) as a data frame. 'ofs' are the 'of' of the ci
# method of the object: 'name' (the area) and "parameters" have one row per
# value, with 'parameters' the names of the rows of the latter, and the
# others one row per point. Without 'ofs', ci() has no 'of' and computes the
# CI of 'name' only. 'compute' computes the CI 'of' with the arguments of
# ci(): by default, ci() of the object.
roc_utils_confint <- function(object, parm, level, ..., ofs = NULL, name = "auc", parameters = NULL, compute = NULL) {
  # 'of' is 'parm' here: in '...' it would be the 'of' of ci() in its place
  if ("of" %in% names(list(...))) {
    stop("confint() has no 'of' argument: give what to compute the confidence intervals of as 'parm'.", call. = FALSE)
  }
  if (!roc_utils_is_single_number(level) || level > 1 || level < 0) {
    stop("'level' must be a single number within the interval [0,1].")
  }
  if (is.null(compute)) {
    compute <- if (is.null(ofs)) {
      function(of, ...) ci(object, ...)
    } else {
      function(of, ...) ci(object, of = of, ...)
    }
  }
  rows <- c(intersect(c(ofs, name), c(name, "parameters")), parameters)
  points <- setdiff(ofs, rows)
  parm <- c(rows, points)[pmatch(parm, c(rows, points), duplicates.ok = TRUE)]
  if (length(parm) == 1 && parm %in% points) {
    ci <- compute(parm, conf.level = level, ...)
    return(roc_utils_confint_frame(roc_utils_ci_points(ci), level, list(ci)))
  }
  if (!all(parm %in% rows)) {
    rows <- paste(dQuote(rows, FALSE), collapse = ", ")
    if (length(points)) {
      stop(sprintf("'parm' must be any of %s, or one of %s.", rows, paste(dQuote(points, FALSE), collapse = ", ")))
    }
    stop(sprintf("'parm' must be %s.", rows))
  }
  # The parameters first: they are immediate, and refuse the methods that
  # the area would bootstrap
  of <- intersect(c("parameters", name), ifelse(parm == name, name, "parameters"))
  cis <- lapply(of, compute, conf.level = level, ...)
  bounds <- do.call(rbind, c(list(matrix(numeric(0), 0, 2)), Map(function(ci, of) {
    if (is.matrix(ci)) ci[, -2, drop = FALSE] else matrix(as.numeric(ci)[-2], nrow = 1, dimnames = list(of, NULL))
  }, cis, of)))
  # "parameters" is all of them
  parm <- as.character(unlist(lapply(parm, function(p) if (p == "parameters") parameters else p)))
  bounds <- bounds[match(parm, rownames(bounds)), , drop = FALSE]
  frame <- data.frame(parm = parm, lower = bounds[, 1], upper = bounds[, 2], row.names = NULL)
  roc_utils_confint_frame(frame, level, cis)
}

# A "confint.roc": the data frame of the bounds of the CIs 'cis' of ci(),
# with the record these hold as attributes (the level, sides and method, the
# curve or area, ...), under the names of the ci objects. What the frame has
# in columns is left out. The CI of the area is last in 'cis': in the
# superseded syntax where the AUC of a fitted curve is partial, its method
# (the bootstrap) is the one recorded, not that of the parameters (ML).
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
