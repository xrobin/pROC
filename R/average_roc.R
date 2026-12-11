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

# The average of several ROC curves (Fawcett 2006, section 8): of their
# sensitivities at each specificity ("vertical"), of their specificities at
# each sensitivity ("horizontal"), or of both at each threshold ("threshold").
average_roc <- function(rocs, method = c("vertical", "horizontal", "threshold")) {
  method <- match.arg(method)
  if (!is.list(rocs) || inherits(rocs, "basic.roc") || length(rocs) == 0 ||
    !all(vapply(rocs, inherits, logical(1), "basic.roc"))) {
    stop("'rocs' must be a list of ROC curves.")
  }
  percent <- rocs[[1]]$percent
  if (!all(vapply(rocs, function(roc) identical(roc$percent, percent), logical(1)))) {
    stop("All the ROC curves of 'rocs' must have the same 'percent'.")
  }
  averaged <- switch(method,
    vertical = average_roc_along(rocs, "specificities", "sensitivities"),
    horizontal = lapply(average_roc_along(rocs, "sensitivities", "specificities"), rev),
    threshold = average_roc_thresholds(rocs)
  )
  averaged$percent <- percent
  averaged$method <- method
  averaged$curves <- length(rocs)
  averaged$call <- match.call()
  class(averaged) <- c("average.roc", "basic.roc")
  averaged$auc <- auc(averaged)
  averaged
}

# The mean of the coordinate 'averaged' of the curves at each value of their
# coordinate 'fixed'. The curves are straight between two such values, and so
# is their mean: the average is exact, without sampling 'fixed'. Where a
# curve has a step (several points at the same 'fixed'), both of its ends are
# averaged: the mean curve has the mean step.
# Returns 'fixed' (increasing) and 'averaged' (decreasing)
average_roc_along <- function(rocs, fixed, averaged) {
  at <- sort(unique(unlist(lapply(rocs, `[[`, fixed))))
  ends <- vapply(
    rocs, function(roc) average_roc_step_ends(roc[[fixed]], roc[[averaged]], at),
    matrix(0, 2, length(at))
  )
  res <- list(rep(at, each = 2), as.vector(rowMeans(ends, dims = 2)))
  names(res) <- c(fixed, averaged)
  # the two ends are the same point where no curve has a step
  lapply(res, `[`, !duplicated(as.data.frame(res)))
}

# 'y' of the curve (x, y) at 'at': the first and the last one (in two rows)
# along increasing x, where y decreases. They differ on a step of the curve.
average_roc_step_ends <- function(x, y, at) {
  along <- order(x, -y)
  x <- x[along]
  y <- y[along]
  between <- stats::approx(x, y, at, ties = "ordered")$y
  first <- match(at, x)
  last <- length(x) + 1L - match(at, rev(x))
  rbind(
    ifelse(is.na(first), between, y[first]),
    ifelse(is.na(last), between, y[last])
  )
}

# The mean sensitivity and specificity of the curves at each threshold of
# their pooled predictors: every point of every curve is averaged
average_roc_thresholds <- function(rocs) {
  if (!all(vapply(rocs, inherits, logical(1), "roc"))) {
    stop("method = \"threshold\" needs ROC curves with thresholds: 'rocs' must be a list of 'roc' objects.")
  }
  direction <- rocs[[1]]$direction
  if (!all(vapply(rocs, function(roc) identical(roc$direction, direction), logical(1)))) {
    stop("All the ROC curves of 'rocs' must have the same 'direction' with method = \"threshold\".")
  }
  levels <- lapply(rocs, function(roc) levels(roc$thresholds))
  if (!all(vapply(levels, identical, logical(1), levels[[1]]))) {
    stop("All the ROC curves of 'rocs' must have numeric predictors, or ordered predictors with the same levels, with method = \"threshold\".")
  }
  predictor <- do.call(
    roc_utils_combine_predictor,
    unlist(lapply(rocs, function(roc) list(roc$controls, roc$cases)), recursive = FALSE)
  )
  thresholds <- roc_utils_thresholds(predictor, direction)
  points <- lapply(rocs, coords, x = thresholds, input = "threshold", ret = c("specificity", "sensitivity"))
  mean_of <- function(coordinate) {
    rowMeans(vapply(points, `[[`, numeric(length(thresholds)), coordinate))
  }
  sort_roc(list(
    sensitivities = mean_of("sensitivity"), specificities = mean_of("specificity"),
    thresholds = thresholds, direction = direction,
    # (levels are their own thresholds)
    predictor.values = if (!is.ordered(predictor)) sort(unique(predictor))
  ))
}

# The points of a threshold average at 'thresholds' (NA if none). A number is
# the threshold of the point that splits the values of the predictors as it
# does, as on a ROC curve; levels are matched as they are.
average_roc_threshold_points <- function(roc, thresholds) {
  if (is.ordered(roc$thresholds)) {
    return(match(thresholds, roc$thresholds))
  }
  # How many values the threshold leaves below it: a value equal to the
  # threshold is positive, hence above it with direction "<" and below it
  # with ">" (roc_utils_perfs)
  below <- function(threshold) findInterval(threshold, roc$predictor.values, left.open = roc$direction == "<")
  match(below(thresholds), below(roc$thresholds))
}

# The normal interval of each proportion 'mean' out of 'k', as (lower, mean,
# upper) in rows
average_roc_binomial_ci <- function(mean, k, level) {
  vapply(mean, function(mean) {
    roc_utils_normal_ci(mean, sqrt(mean * (1 - mean) / k), level, "two.sided")
  }, numeric(3))
}

print.average.roc <- function(x, digits = max(3, getOption("digits") - 3), call = TRUE, ...) {
  if (call) {
    cat("\nCall:\n", deparse(x$call), "\n\n", sep = "")
  }
  cat("Average of ", x$curves, " ROC curves (", x$method, " averaging)\n", sep = "")
  print(x$auc, digits = digits, ...)
  invisible(x)
}

##########  What is not available for curves without observations  ##########

# An average curve (average_roc) or the curve of two densities (density_roc)
# holds no observations: there is nothing to compute a variance, a
# confidence interval, a test, a pairing or a smoothing from. Their AUCs are
# the only 'basic.auc' without class 'auc', and their value is an expected
# AUC in power.roc.test.numeric. (An average curve has its own confint
# method, of binomial intervals.)
not_available_without_observations <- function(what) {
  force(what)
  function(...) {
    stop(sprintf("'%s' not available for ROC curves without observations.", what), call. = FALSE)
  }
}

var.basic.roc <- var.basic.auc <- not_available_without_observations("var")
cov.basic.roc <- cov.basic.auc <- not_available_without_observations("cov")
roc.test.basic.roc <- roc.test.basic.auc <- not_available_without_observations("roc.test")
are.paired.basic.roc <- are.paired.basic.auc <- not_available_without_observations("are.paired")
smooth.basic.roc <- not_available_without_observations("smooth")
power.roc.test.basic.roc <- not_available_without_observations("power.roc.test")
confint.basic.roc <- confint.basic.auc <- not_available_without_observations("confint")
roc_convex_hull.basic.roc <- roc_convex_hull.basic.auc <- not_available_without_observations("roc_convex_hull")
