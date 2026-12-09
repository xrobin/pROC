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

# confint(): the confidence intervals of ROC curves, AUCs and areas as data
# frames. The intervals are computed by the functions in confint.area.R and
# confint.points.R, which the superseded ci functions share.

# confint: the bounds of the CIs as a data frame of class "confint.roc"
# (roc_utils_confint_frame). 'parm' is what to compute the CI of: the area,
# a CI at points of the curve, "parameters", or a parameter of the fit of a
# smoothed curve (coef). It is matched partially, an exact match first, as by
# match.arg (roc_utils_confint_parm).
#
# The CIs of a curve are those of its full AUC, auc(object), and of an auc
# object those of that AUC: the AUC stored in a curve is never read. Each CI
# is computed by the engines of confint.area.R and confint.points.R, which
# the superseded ci functions share, with only the arguments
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

# A VUS or a HUM only has the CI of that volume: the normal interval of the
# DeLong-type variance (VUS), or the bootstrap percentiles
confint.vus <- function(object, parm = "vus", level = 0.95, ...,
                        method = c("delong", "bootstrap"),
                        boot.n = 2000,
                        boot.stratified = TRUE,
                        sides = c("two.sided", "lower", "upper"),
                        progress = getOption("pROCProgress", interactive()),
                        cl = NULL) {
  roc_utils_confint_check(level, ...)
  chkDots(...)
  sides <- match.arg(sides)
  method <- volume_method(object, method)
  name <- class(object)
  parm <- roc_utils_confint_parm(parm, NULL, name)
  if (method == "bootstrap") {
    boot.n <- roc_utils_check_boot_n(boot.n)
  }
  cis <- list()
  if (length(parm$of)) {
    mc <- volume_curve(object)
    if (volume_is_perfect(object)) {
      volume_warn_perfect(object, "confint", "always gives null intervals")
    }
    percent <- ifelse(mc$percent, 100, 1)
    if (method == "delong") {
      variance <- multiclass_delong_cov(vus_placements(mc))
      ci <- if (is.na(variance)) {
        # a single observation in a class: no variance
        rep(NA_real_, 3)
      } else {
        roc_utils_normal_ci(as.numeric(object) / percent, sqrt(variance), level, sides) * percent
      }
    } else {
      volumes <- volume_bootstrap(list(mc), boot.n, boot.stratified, progress = progress, cl = cl)
      ci <- roc_utils_ci_quantile(volumes[1, ], level, sides, c(0, percent))
    }
    attr(ci, "sides") <- sides
    attr(ci, "method") <- method
    attr(ci, "boot.n") <- boot.n
    attr(ci, "boot.stratified") <- boot.stratified
    attr(ci, name) <- object
    cis[[name]] <- ci
  }
  roc_utils_confint_result(parm, level, cis)
}

confint.hum <- confint.vus

formals(confint.hum)$parm <- "hum"
formals(confint.hum)$method <- "bootstrap"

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

# The binomial confidence intervals of an average curve, as a "confint.roc"
# (see confint.roc): mean +- z sqrt(mean (1 - mean) / k), where k is the number
# of curves (Macskassy & Provost 2004, section 3.2). What was averaged has an
# interval: the sensitivity at 'specificities' (vertical), the specificity at
# 'sensitivities' (horizontal), or both at 'thresholds' of the average curve
# (threshold): '...' holds these points, matched as the argument of a function
# is. 'parm' is matched partially, as in confint.roc.
confint.average.roc <- function(object, parm, level = 0.95, ..., k = object$curves) {
  roc_utils_confint_check(level, ...)
  of <- c(vertical = "se", horizontal = "sp", threshold = "thresholds")[[object$method]]
  if (!missing(parm) && !(is.character(parm) && length(parm) == 1 && identical(pmatch(parm, of), 1L))) {
    stop(sprintf("'parm' must be \"%s\" for a curve averaged with method = \"%s\".", of, object$method))
  }
  if (!is.numeric(k) || length(k) != 1 || is.na(k) || k <= 0) {
    stop("'k' must be a single positive number.")
  }
  one <- if (object$percent) 100 else 1
  # 11 points by default
  where <- switch(of,
    se = function(specificities = seq(0, 100, 10) / (100 / one)) specificities,
    sp = function(sensitivities = seq(0, 100, 10) / (100 / one)) sensitivities,
    thresholds = function(thresholds = object$thresholds[unique(round(seq(1, length(object$thresholds), length.out = 11)))]) thresholds
  )
  at <- where(...)
  if (of == "thresholds") {
    if (is.ordered(object$thresholds)) {
      if (is.numeric(at)) {
        stop("Numeric 'thresholds' is not supported for ordered ROC curves. Pass level labels as character or ordered.")
      }
      if (length(at) == 0 || anyNA(match(at, object$thresholds))) {
        stop("'thresholds' must be levels of the predictor of the average curve.")
      }
    } else if (!is.numeric(at) || length(at) == 0 || anyNA(at)) {
      stop("'thresholds' must be numbers.")
    }
    point <- average_roc_threshold_points(object, at)
    input <- "threshold"
    means <- list(specificity = object$specificities[point], sensitivity = object$sensitivities[point])
  } else {
    if (!is.numeric(at) || length(at) == 0 || anyNA(at) || any(at < 0 | at > one)) {
      stop(sprintf("'%s' must be numbers between 0 and %d.", c(se = "specificities", sp = "sensitivities")[[of]], one))
    }
    input <- c(se = "specificity", sp = "sensitivity")[[of]]
    means <- as.list(coords(object, at, input = input, ret = c(se = "sensitivity", sp = "specificity")[[of]]))
  }
  bounds <- lapply(means, function(mean) average_roc_binomial_ci(mean / one, k, level) * one)
  frame <- data.frame(
    input = input, x = rep(at, length(means)), parm = rep(names(means), each = length(at)),
    lower = unlist(lapply(bounds, `[`, 1, ), use.names = FALSE),
    upper = unlist(lapply(bounds, `[`, 3, ), use.names = FALSE)
  )
  attr(frame, "sides") <- "two.sided"
  attr(frame, "method") <- "binomial"
  attr(frame, "k") <- k
  attr(frame, "roc") <- roc_utils_bare_curve(object)
  roc_utils_confint_frame(frame, level, list())
}
