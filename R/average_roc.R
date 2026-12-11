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
  if (method != "threshold") {
    averaged$runs <- lapply(rocs, function(roc) unclass(roc)[c("sensitivities", "specificities")])
  }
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
  runs <- lapply(rocs, function(roc) {
    points <- coords(roc, x = thresholds, input = "threshold", ret = c("sensitivity", "specificity"))
    list(sensitivities = points$sensitivity, specificities = points$specificity)
  })
  mean_of <- function(coordinate) {
    rowMeans(vapply(runs, `[[`, numeric(length(thresholds)), coordinate))
  }
  # the points along increasing specificities, in the curve and in the runs
  along <- sort_roc(list(specificities = mean_of("specificities"), thresholds = seq_along(thresholds)))$thresholds
  list(
    sensitivities = mean_of("sensitivities")[along], specificities = mean_of("specificities")[along],
    thresholds = thresholds[along], direction = direction,
    # (levels are their own thresholds)
    predictor.values = if (!is.ordered(predictor)) sort(unique(predictor)),
    runs = lapply(runs, lapply, `[`, along)
  )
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

# The points of an average curve where confint, quantile and boxplot look at
# what was averaged: the sensitivity at 'specificities' (vertical), the
# specificity at 'sensitivities' (horizontal), or both at 'thresholds' of the
# average curve (threshold). 'points' is a list of these points, matched as
# the arguments of a function are, 11 by default; the argument of another
# method is refused. Returns:
# - input: what the points are ("specificity", "sensitivity" or "threshold");
# - at: the points;
# - means: the average curve at the points, by coordinate;
# - runs: the curves that were averaged at the points, by coordinate, in a
#   matrix with one column per curve. Each curve is evaluated by the same rule
#   as the average, so their mean is the average curve, steps included.
# Errors name the call of the caller.
average_roc_points <- function(object, points = list(), call = sys.call(-1)) {
  one <- if (object$percent) 100 else 1
  argument <- average_roc_points_argument(object)
  # (a name that matches the argument of the method is matched by where())
  arguments <- c("specificities", "sensitivities", "thresholds")
  for (name in setdiff(names(points), "")) {
    other <- arguments[pmatch(name, arguments)]
    if (!startsWith(argument, name) && !is.na(other)) {
      stop(simpleError(sprintf(
        "'%s' is not available for a curve averaged with method = \"%s\": use '%s'.",
        other, object$method, argument
      ), call))
    }
  }
  where <- switch(object$method,
    vertical = function(specificities = seq(0, 100, 10) / (100 / one)) specificities,
    horizontal = function(sensitivities = seq(0, 100, 10) / (100 / one)) sensitivities,
    threshold = function(thresholds = object$thresholds[unique(round(seq(1, length(object$thresholds), length.out = 11)))]) thresholds
  )
  at <- do.call("where", points)
  if (object$method == "threshold") {
    if (is.ordered(object$thresholds)) {
      if (is.numeric(at)) {
        stop(simpleError("Numeric 'thresholds' is not supported for ordered ROC curves. Pass level labels as character or ordered.", call))
      }
      if (length(at) == 0 || anyNA(match(at, object$thresholds))) {
        stop(simpleError("'thresholds' must be levels of the predictor of the average curve.", call))
      }
    } else if (!is.numeric(at) || length(at) == 0 || anyNA(at)) {
      stop(simpleError("'thresholds' must be numbers.", call))
    }
    input <- "threshold"
    # the runs hold their points at the thresholds of the average curve
    point <- average_roc_threshold_points(object, at)
    values <- function(curve) list(specificity = curve$specificities[point], sensitivity = curve$sensitivities[point])
  } else {
    if (!is.numeric(at) || length(at) == 0 || anyNA(at) || any(at < 0 | at > one)) {
      stop(simpleError(sprintf("'%s' must be numbers between 0 and %d.", argument, one), call))
    }
    input <- c(vertical = "specificity", horizontal = "sensitivity")[[object$method]]
    ret <- c(vertical = "sensitivity", horizontal = "specificity")[[object$method]]
    values <- function(curve) as.list(coords(curve, at, input = input, ret = ret))
  }
  runs <- lapply(object$runs, function(run) {
    values(structure(c(run, percent = object$percent), class = "basic.roc"))
  })
  means <- values(object)
  list(
    input = input, at = at, means = means,
    runs = sapply(names(means), function(coordinate) do.call(cbind, lapply(runs, `[[`, coordinate)), simplify = FALSE)
  )
}

# The argument of the points of an average curve: what was averaged at
average_roc_points_argument <- function(object) {
  c(vertical = "specificities", horizontal = "sensitivities", threshold = "thresholds")[[object$method]]
}

# The points of the boxplots of an average curve (boxplot.average.roc and
# geom_boxplot_average), given by the argument of its method, or missing for
# the default points
average_roc_boxplot_points <- function(object, specificities, sensitivities, thresholds, call = sys.call(-1)) {
  given <- c(specificities = !missing(specificities), sensitivities = !missing(sensitivities), thresholds = !missing(thresholds))
  average_roc_points(object, mget(names(given)[given]), call)
}

# The boxplots of the curves that were averaged, at the points (see
# average_roc_points), by coordinate: the values of the curves at each point
# ('groups'), the positions of the boxes ('at') and whether they are
# horizontal. Vertical boxes of the sensitivity at the specificity of each
# point, horizontal boxes of the specificity at its sensitivity.
average_roc_boxes <- function(points) {
  sapply(names(points$runs), function(coordinate) {
    runs <- points$runs[[coordinate]]
    other <- setdiff(c("sensitivity", "specificity"), coordinate)
    list(
      groups = stats::setNames(split(runs, row(runs)), as.character(points$at)),
      at = if (points$input == other) points$at else points$means[[other]],
      horizontal = coordinate == "specificity"
    )
  }, simplify = FALSE)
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

# The quantiles of the curves that were averaged, at the points of
# confint.average.roc: one row per point and coordinate, as in
# confint.average.roc, and one column per probability, named by quantile().
# Type 1, the inverse of the empirical distribution function, gives values of
# the curves: c(0.025, 0.975) is the empirical band of Macskassy & Provost
# (2004, section 3.2).
quantile.average.roc <- function(x, probs = seq(0, 1, 0.25), ..., type = 1) {
  # (quantile checks 'probs')
  names <- names(quantile(0, probs, type = type))
  points <- average_roc_points(x, list(...))
  quantiles <- lapply(points$runs, function(runs) {
    matrix(apply(runs, 1, quantile, probs = probs, type = type, names = FALSE), nrow(runs), length(probs), byrow = TRUE)
  })
  frame <- data.frame(
    input = points$input, x = rep(points$at, length(quantiles)),
    parm = rep(names(quantiles), each = length(points$at)),
    do.call(rbind, quantiles)
  )
  names(frame) <- c("input", "x", "parm", names)
  frame
}

# Boxplots of the curves that were averaged, at the points of
# confint.average.roc, on the plot of the average curve: of the sensitivity
# (vertical boxes, at the specificity of the point) and/or of the specificity
# (horizontal boxes, at its sensitivity). The points are given as in confint
# (the argument of the method only), and '...' goes to boxplot(). Returns the
# statistics of boxplot() by coordinate.
boxplot.average.roc <- function(x, specificities, sensitivities, thresholds, ..., add = FALSE) {
  # where and in which direction the boxes are drawn is set by the points
  dots <- names(substitute(list(...)))
  if ("at" %in% dots) {
    stop(sprintf("'at' is set by '%s'.", average_roc_points_argument(x)))
  }
  if ("horizontal" %in% dots) {
    stop(sprintf("'horizontal' is set by the averaging method (\"%s\").", x$method))
  }
  # (the first of dots is list)
  if ("pars" %in% dots) {
    pars <- ...elt(match("pars", dots) - 1L)
    if (!is.null(pars) && !is.list(pars)) {
      stop("'pars' must be a list.")
    }
  }
  points <- average_roc_boxplot_points(x, specificities, sensitivities, thresholds)
  if (!add) {
    plot(x)
  }
  # The 'pars' of boxplot, with narrower boxes, under those of the user.
  # Without formals before '...', whose names are matched exactly by
  # boxplot.
  draw <- function(..., pars = NULL) {
    pars <- c(pars, list(boxwex = if (x$percent) 4 else 0.04, staplewex = 0.5, outwex = 0.5))
    boxplot(..., add = TRUE, axes = FALSE, pars = pars[!duplicated(names(pars))])
  }
  invisible(lapply(average_roc_boxes(points), function(box) {
    draw(box$groups, at = box$at, horizontal = box$horizontal, ...)
  }))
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
