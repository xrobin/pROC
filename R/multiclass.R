# pROC: Tools Receiver operating characteristic (ROC curves) with
# (partial) area under the curve, confidence intervals and comparison.
# Copyright (C) 2010-2019 Xavier Robin, Matthias Doering,
# Alexandre Hainard, Natacha Turck, Natalia Tiberti,
# Frédérique Lisacek, Jean-Charles Sanchez and Markus Müller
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

multiclass.roc <- function(...) {
  UseMethod("multiclass.roc")
}

multiclass.roc.formula <- function(formula, data, ..., subset, na.action) {
  data.missing <- missing(data)
  call <- match.call()
  roc.data <- roc_utils_extract_formula(formula, data, ...,
    data.missing = data.missing,
    call = call
  )
  response <- roc.data$response
  predictors <- roc.data$predictors
  if (ncol(predictors) == 1) {
    predictors <- predictors[, 1]
  }
  multiclass.roc <- multiclass.roc.default(response, predictors, ...)
  multiclass.roc$call <- call
  # the call may hold the formula in a variable: keep the names for print
  multiclass.roc$predictor.name <- roc.data$predictor.names
  multiclass.roc$response.name <- roc.data$response.name
  if (!data.missing) {
    multiclass.roc$data <- data
  }
  return(multiclass.roc)
}

multiclass_roc_univariate <- function(response, predictor,
                                      levels = base::levels(as.factor(response)),
                                      percent = FALSE, # Must sensitivities, specificities and AUC be reported in percent? Note that if TRUE, and you want a partial area, you must pass it in percent also (partial.area=c(100, 80))
                                      direction,
                                      versus = "one",
                                      ...) {
  # A duplicated level would compare a class with itself
  if (anyDuplicated(as.character(levels))) {
    stop("'levels' must not contain duplicated values.")
  }
  multiclass.roc <- list(
    response = response,
    predictor = predictor,
    percent = percent
  )
  class(multiclass.roc) <- "multiclass.roc"
  missing.levels.requested <- levels[!(levels %in% response)]
  if (length(missing.levels.requested) > 0) {
    warning(paste("No observation for response level(s):", paste(missing.levels.requested, collapse = ", ")))
    levels <- levels[!(levels %in% missing.levels.requested)]
  }
  if (length(levels) < 2) {
    stop("'levels' must contain at least two levels with observations in 'response'")
  }
  multiclass.roc$levels <- levels
  multiclass.roc$versus <- versus

  if (versus == "rest") {
    rocs <- multiclass_rocs_rest(response, predictor, levels, percent, direction, ...)
  } else {
    # auc and ci in ... (see multiclass.roc.default) are not passed again
    rocs <- utils::combn(levels, 2, function(X, response, predictor, percent, ..., auc, ci) {
      roc(response, predictor, levels = X, percent = percent, auc = FALSE, ci = FALSE, ...)
    }, simplify = FALSE, response = response, predictor = predictor, percent = percent, direction = direction, ...)
    names(rocs) <- multiclass_pair_names(levels)
  }

  multiclass.roc$rocs <- rocs

  # The AUC is always computed
  multiclass.roc$auc <- auc.multiclass.roc(multiclass.roc, ...)

  return(multiclass.roc)
}

# The names of the pairs of levels, in the order of combn()
multiclass_pair_names <- function(levels) {
  utils::combn(levels, 2, paste, collapse = "/")
}

# The one-vs-rest curves: one curve per level, with the observations of the
# level as cases and those of the other levels as controls, on the predictor
# or on the column of the level. The observations of other classes are dropped.
# auc and ci in ... (see multiclass.roc.default) are not passed again to roc()
multiclass_rocs_rest <- function(response, predictor, levels, percent, direction, ..., auc, ci) {
  keep <- response %in% levels
  multivariate <- is.matrix(predictor) || is.data.frame(predictor)
  rocs <- lapply(levels, function(level) {
    response <- response[keep] %in% level
    predictor <- if (multivariate) predictor[keep, level, drop = TRUE] else predictor[keep]
    roc(response, predictor, levels = c(FALSE, TRUE), percent = percent, direction = direction, auc = FALSE, ci = FALSE, ...)
  })
  names(rocs) <- levels
  rocs
}

# One-vs-one ("one") or one-vs-rest ("rest"): curves built by pROC < 1.20
# have no 'versus' and are one-vs-one
multiclass_versus <- function(mc) {
  if (is.null(mc$versus)) "one" else mc$versus
}

# The micro-average curve of one-vs-rest curves with one column per class:
# one curve on all the (observation, class) pairs, which are cases for the
# class of the observation
multiclass_micro_roc <- function(mc) {
  if (multiclass_versus(mc) != "rest") {
    stop("The micro-average is only available for one-vs-rest curves ('versus = \"rest\"').", call. = FALSE)
  }
  if (!inherits(mc, "mv.multiclass.roc")) {
    stop("The micro-average needs a 'predictor' with one column per class.", call. = FALSE)
  }
  levels <- as.character(mc$levels)
  keep <- mc$response %in% levels
  scores <- as.matrix(mc$predictor[keep, levels, drop = FALSE])
  is.class <- outer(as.character(mc$response[keep]), levels, "==")
  roc(as.vector(is.class), as.vector(scores),
    levels = c(FALSE, TRUE), percent = mc$percent,
    direction = mc$rocs[[1]]$direction, auc = FALSE
  )
}

# The binary curves of a multiclass curve, as a flat list:
# - rocs: the curves: the pairs of a univariate one-vs-one curve, the two
#   curves of each pair of a multivariate one (named by the class of the column
#   first: "a/b" is built on the column of a), the classes of a one-vs-rest
#   curve, or the micro-average curve alone;
# - weights: the weight of each curve in the multiclass AUC, with sum 1. With
#   average = "weighted", a pair weighs as its share of the observations and a
#   class as its prevalence (as scikit-learn's roc_auc_score);
# - unit: the index of the pair or class of each curve;
# - unit.names: the names of the pairs or classes.
multiclass_curves <- function(mc, average = "macro") {
  if (average == "micro") {
    return(list(rocs = list(micro = multiclass_micro_roc(mc)), weights = 1, unit = 1L, unit.names = "micro"))
  }
  rocs <- mc$rocs
  rest <- multiclass_versus(mc) == "rest"
  if (!rest && inherits(mc, "mv.multiclass.roc")) {
    unit.names <- names(rocs)
    unit <- rep(seq_along(rocs), each = 2)
    rocs <- unlist(unname(rocs), recursive = FALSE)
    names(rocs) <- unlist(utils::combn(mc$levels, 2, function(pair) {
      c(paste(pair, collapse = "/"), paste(rev(pair), collapse = "/"))
    }, simplify = FALSE))
  } else {
    if (is.null(names(rocs))) { # univariate curve of pROC < 1.20
      names(rocs) <- multiclass_pair_names(mc$levels)
    }
    unit.names <- names(rocs)
    unit <- seq_along(rocs)
  }
  if (average == "weighted") {
    weights <- vapply(rocs, function(roc) {
      sizes <- roc_utils_class_sizes(roc)
      if (rest) sizes[["cases"]] else sum(sizes)
    }, numeric(1))
    weights <- weights / sum(weights)
  } else {
    weights <- rep(1 / length(rocs), length(rocs))
  }
  list(rocs = rocs, weights = unname(weights), unit = unit, unit.names = unit.names)
}

# auc and ci in ... (see multiclass.roc.default) are not passed again to roc()
compute.pair.AUC <- function(pred.matrix, i, j, ref.outcome, levels, percent, direction, ..., auc, ci) {
  # computes A(i|j), the probability that a randomly
  # chosen member of class j has a lower estimated probability (or score)
  # of belonging to class i than a randomly chosen member of class i
  pred.i <- pred.matrix[which(ref.outcome %in% i), i, drop = TRUE] # p(G = i) assigned to class i observations
  pred.j <- pred.matrix[which(ref.outcome %in% j), i, drop = TRUE] # p(G = i) assigned to class j observations
  classes <- factor(c(rep(i, length(pred.i)), rep(j, length(pred.j))))
  # override levels argument by new levels
  levels <- unique(classes)
  predictor <- c(pred.i, pred.j)
  auc <- roc(classes, predictor, levels = levels, percent = percent, auc = FALSE, ci = FALSE, direction = direction, ...)
  return(auc)
}

multiclass_roc_multivariate <- function(response, predictor, levels, percent, direction, versus = "one", ...) {
  # Reference: "A Simple Generalisation of the Area Under the ROC
  # Curve for Multiple Class Classification Problems" (Hand and Till, 2001)
  if (!methods::is(predictor, "matrix") && !methods::is(predictor, "data.frame")) {
    stop("Please provide a matrix or data frame via 'predictor'.")
  }
  if (nrow(predictor) != length(response)) {
    stop("Number of rows in 'predictor' does not agree with 'response'")
  }
  if (direction == "auto") {
    stop("'direction=\"auto\"' not available for multivariate multiclass.roc")
  }
  missing.levels.requested <- levels[!(levels %in% response)]
  if (length(missing.levels.requested) > 0) {
    warning(paste("No observation for response level(s):", paste(missing.levels.requested, collapse = ", ")))
    levels <- levels[!(levels %in% missing.levels.requested)]
  }

  # check whether the columns of the prediction matrix agree with the factors in 'response'
  m <- match(colnames(predictor), levels)
  missing.classes <- levels[setdiff(seq_along(levels), m)]
  levels <- colnames(predictor)[!is.na(m)]
  if (length(levels) == 1 && ncol(predictor) > 1) {
    stop(sprintf("Only one column of 'predictor' (%s) could be matched to the levels of 'response'.", sQuote(levels, FALSE)))
  } else if (length(levels) == 1) {
    stop("For a single decision value, please provide 'predictor' as a vector.")
  } else if (length(levels) == 0) {
    stop("The column names of 'predictor' could not be matched to the levels of 'response'.")
  }
  if (length(missing.classes) != 0) {
    # some decision values not found (none found is an error above)
    out.classes <- paste0(missing.classes, collapse = ",")
    warning("You did not provide decision values for the following classes: ", out.classes, ".")
  }
  # columns excluded by a user-supplied subset of levels are silently ignored
  additional.classes <- colnames(predictor)[is.na(m) & !(colnames(predictor) %in% response)]
  if (length(additional.classes) != 0) {
    out.classes <- paste0(additional.classes, collapse = ",")
    warning("The following classes were not found in 'response': ", out.classes, ".")
  }
  multiclass.roc <- list(
    response = response,
    predictor = predictor,
    percent = percent
  )
  class(multiclass.roc) <- "mv.multiclass.roc"
  multiclass.roc$levels <- levels
  multiclass.roc$versus <- versus
  if (versus == "rest") {
    # 'direction' is given with the class of the column as control, as in the
    # pairwise curves: here that class is the case
    rocs <- multiclass_rocs_rest(response, predictor, levels, percent, ifelse(direction == ">", "<", ">"), ...)
  } else {
    rocs <- utils::combn(levels, 2, function(x, predictor, response, levels, percent, direction, ...) {
      A1 <- compute.pair.AUC(predictor, x[1], x[2], response, levels, percent, direction, ...)
      A2 <- compute.pair.AUC(predictor, x[2], x[1], response, levels, percent, direction, ...)
      # merging A1 and A2 is infeasible as auc() would not be well-defined
      A <- list(A1, A2)
      return(A)
    },
    simplify = FALSE, predictor = predictor, response = response,
    levels = levels, percent = percent, direction, ...
    )
    names(rocs) <- multiclass_pair_names(levels)
  }
  multiclass.roc$rocs <- rocs

  multiclass.roc$auc <- auc.mv.multiclass.roc(multiclass.roc, ...)

  return(multiclass.roc)
}

multiclass.roc.default <- function(response, predictor,
                                   levels = base::levels(as.factor(response)),
                                   percent = FALSE, # Must sensitivities, specificities and AUC be reported in percent? Note that if TRUE, and you want a partial area, you must pass it in percent also (partial.area=c(100, 80)),
                                   direction = c("auto", "<", ">"),
                                   versus = c("one", "rest"),
                                   ...) {
  versus <- match.arg(versus)
  # A data.frame (e.g. one selected column) would fail in as.factor() for the levels
  if (is.list(response)) {
    stop("'response' must be a vector or factor, not a data.frame or list.")
  }
  # smooth = TRUE would smooth the pairwise curves, whose AUCs then fail.
  # Look only at 'smooth': other arguments in ... (e.g. subset) must not be evaluated here
  smooth.requested <- function(..., smooth = FALSE) isTRUE(smooth)
  if (smooth.requested(...)) {
    stop("Smoothing of a multiclass ROC curve not implemented")
  }
  # Same for ci = TRUE. The AUC is always computed: auc = TRUE/FALSE is ignored
  ci.requested <- function(..., ci = FALSE) isTRUE(ci)
  if (ci.requested(...)) {
    stop("CI of a multiclass ROC curve not implemented")
  }

  # The AUC is the macro-average: other averages are computed by auc()
  average.given <- function(..., average = NULL) !is.null(average)
  if (average.given(...)) {
    stop("'average' is an argument of 'auc': call auc() on the multiclass ROC curve.")
  }

  weights.given <- function(..., weights = NULL) !is.null(weights)
  if (weights.given(...)) {
    stop("Observation weights of a multiclass ROC curve not implemented")
  }

  # We need at least two levels in response
  if (length(unique(response[!is.na(response)])) < 2) {
    stop("'response' must have at least two levels")
  }

  # implements the approach from Hand & Till (2001)
  if (methods::is(predictor, "matrix") || methods::is(predictor, "data.frame")) {
    # for decision values for multiple classes (e.g. probabilities of individual classes)
    if (missing("direction")) {
      # need to have uni-directional decision values for consistency
      direction <- ">"
    } else {
      direction <- match.arg(direction)
    }
    mc.roc <- multiclass_roc_multivariate(response, predictor, levels, percent, direction, versus, ...)
  } else {
    # for a single decision value for separating the classes
    direction <- match.arg(direction)
    mc.roc <- multiclass_roc_univariate(response, predictor, levels, percent, direction, versus, ...)
  }
  mc.roc$call <- match.call()
  return(mc.roc)
}

##########  Plots  ##########

# The curves of a multiclass curve to plot, as multiclass_curves() gives
# them, with the micro-average curve last if 'micro'
multiclass_plot_curves <- function(mc, micro = FALSE) {
  curves <- multiclass_curves(mc)
  if (micro) {
    curves$rocs <- c(curves$rocs, multiclass_curves(mc, "micro")$rocs)
    curves$unit <- c(curves$unit, length(curves$unit.names) + 1L)
    curves$unit.names <- c(curves$unit.names, "micro")
  }
  # Classes can be named as a pair, or "micro"
  names(curves$rocs) <- make.unique(names(curves$rocs))
  # The second curve of a pair, built on the column of its second class
  curves$second <- duplicated(curves$unit)
  curves
}

plot.multiclass.roc <- function(x, ..., col = NULL, lty = 1:2, lwd = 2, micro = FALSE, legend = TRUE, add = FALSE) {
  curves <- multiclass_plot_curves(x, micro)
  # One colour per pair or class; the second curve of a pair has the second line type
  units <- length(curves$unit.names)
  col <- rep_len(if (is.null(col)) hcl.colors(units, "Dark 3") else col, units)
  lty <- rep_len(lty, 2)
  for (i in seq_along(curves$rocs)) {
    plot.roc.roc(curves$rocs[[i]],
      add = add || i > 1,
      col = col[curves$unit[i]], lty = lty[1 + curves$second[i]], lwd = lwd, ...
    )
  }
  if (legend && any(curves$second)) {
    legend("bottomright",
      legend = c(curves$unit.names, "column of the first class", "column of the second class"),
      col = c(col, par("fg"), par("fg")), lty = c(rep(lty[1], units), lty), lwd = lwd
    )
  } else if (legend) {
    legend("bottomright", legend = names(curves$rocs), col = col, lty = lty[1], lwd = lwd)
  }
  invisible(x)
}

lines.multiclass.roc <- function(x, ..., legend = FALSE) {
  plot.multiclass.roc(x, ..., legend = legend, add = TRUE)
}

plot.mv.multiclass.roc <- plot.roc.multiclass.roc <- plot.roc.mv.multiclass.roc <- plot.multiclass.roc
lines.mv.multiclass.roc <- lines.roc.multiclass.roc <- lines.roc.mv.multiclass.roc <- lines.multiclass.roc

ggroc.multiclass.roc <- function(data, aes = "colour", legacy.axes = FALSE, ..., micro = FALSE) {
  curves <- multiclass_plot_curves(data, micro)
  if (any(curves$second) && !identical(aes, "colour")) {
    stop("'aes' is not available for one-vs-one curves with one column per class: the colour is the pair of classes and the line type the column.", call. = FALSE)
  }
  plot <- ggroc.list(curves$rocs, aes = aes, legacy.axes = legacy.axes, ...)
  if (any(curves$second)) {
    # The two curves of each pair: one colour per pair, one line type per column
    curve <- match(plot$data$name, names(curves$rocs))
    plot$data$pair <- factor(curves$unit.names[curves$unit[curve]], unique(curves$unit.names))
    plot$data$column <- factor(ifelse(curves$second[curve], "second class", "first class"))
    .data <- rlang::.data
    plot <- plot + ggplot2::aes(colour = .data$pair, linetype = .data$column)
  }
  plot
}

ggroc.mv.multiclass.roc <- ggroc.multiclass.roc

##########  What is not available for multiclass curves  ##########

multiclass_not_available <- function(what) {
  force(what)
  function(...) {
    stop(sprintf("'%s' not available for multiclass ROC curves.", what), call. = FALSE)
  }
}

var.multiclass.roc <- var.mv.multiclass.roc <- var.multiclass.auc <- var.mv.multiclass.auc <- multiclass_not_available("var")
cov.multiclass.roc <- cov.mv.multiclass.roc <- cov.multiclass.auc <- cov.mv.multiclass.auc <- multiclass_not_available("cov")
roc.test.multiclass.roc <- roc.test.mv.multiclass.roc <- roc.test.multiclass.auc <- roc.test.mv.multiclass.auc <- multiclass_not_available("roc.test")
are.paired.multiclass.roc <- are.paired.mv.multiclass.roc <- are.paired.multiclass.auc <- are.paired.mv.multiclass.auc <- multiclass_not_available("are.paired")
coords.multiclass.roc <- coords.mv.multiclass.roc <- coords.multiclass.auc <- coords.mv.multiclass.auc <- multiclass_not_available("coords")
power.roc.test.multiclass.roc <- power.roc.test.mv.multiclass.roc <- power.roc.test.multiclass.auc <- power.roc.test.mv.multiclass.auc <- multiclass_not_available("power.roc.test")
smooth.multiclass.roc <- smooth.mv.multiclass.roc <- multiclass_not_available("smooth")
text.multiclass.roc <- text.mv.multiclass.roc <- multiclass_not_available("text")
points.multiclass.roc <- points.mv.multiclass.roc <- multiclass_not_available("points")
points.multiclass.auc <- points.mv.multiclass.auc <- multiclass_not_available("points")
