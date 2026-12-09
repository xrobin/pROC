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

multiclass.roc.formula <- function(formula, data, ..., subset, na.action, weights) {
  data.missing <- missing(data)
  call <- match.call()
  roc.data <- roc_utils_extract_formula(formula, data, ...,
    data.missing = data.missing,
    call = call, allow.weights = TRUE
  )
  response <- roc.data$response
  predictors <- roc.data$predictors
  if (ncol(predictors) == 1) {
    predictors <- predictors[, 1]
  }
  multiclass.roc <- multiclass.roc.default(response, predictors, weights = roc.data$weights, ...)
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
                                      percent = FALSE, # Must sensitivities, specificities and AUC be reported in percent? Note that if TRUE, the bounds of a partial AUC must be in percent too (auc(roc1, partial.auc = c(100, 80)))
                                      direction,
                                      versus = "one",
                                      weights = NULL,
                                      ..., ordered = FALSE) {
  multiclass.roc <- list(
    response = response,
    predictor = predictor,
    percent = percent,
    weights = weights
  )
  class(multiclass.roc) <- "multiclass.roc"
  missing.levels.requested <- levels[!(levels %in% multiclass_observed(response, weights))]
  if (length(missing.levels.requested) > 0) {
    warning(paste("No observation for response level(s):", paste(missing.levels.requested, collapse = ", ")))
    levels <- levels[!(levels %in% missing.levels.requested)]
  }
  if (length(levels) < 2) {
    stop("'levels' must contain at least two levels with observations in 'response'")
  }
  multiclass.roc$levels <- levels
  multiclass.roc$versus <- versus
  if (ordered) {
    # one direction for all the pairs: that of the first and the last class
    of.level <- function(level) predictor[response %in% level & !is.na(predictor)]
    first <- of.level(levels[1])
    last <- of.level(levels[length(levels)])
    # without observations, roc() says which level has none
    if (direction == "auto" && length(first) > 0 && length(last) > 0) {
      direction <- roc_utils_auto_direction(first, last)
      quiet.given <- function(..., quiet = FALSE) isTRUE(quiet)
      if (!quiet.given(...)) {
        message(sprintf("Setting direction: %s %s %s", levels[1], direction, levels[length(levels)]))
      }
    }
    class(multiclass.roc) <- c("ordered.multiclass.roc", "multiclass.roc")
  }

  if (versus == "rest") {
    rocs <- multiclass_rocs_rest(response, predictor, levels, percent, direction, weights, ...)
  } else {
    # auc and ci in ... (see multiclass.roc.default) are not passed again
    rocs <- utils::combn(levels, 2, function(X, response, predictor, percent, ..., auc, ci) {
      roc(response, predictor, levels = X, percent = percent, ...)
    }, simplify = FALSE, response = response, predictor = predictor, percent = percent, direction = direction, weights = weights, ...)
    names(rocs) <- multiclass_pair_names(levels)
  }

  multiclass.roc$rocs <- rocs

  # The AUC is always computed
  multiclass.roc$auc <- auc.multiclass.roc(multiclass.roc, ...)

  return(multiclass.roc)
}

# The responses of the observations with a weight: the others are in no curve
multiclass_observed <- function(response, weights) {
  if (is.null(weights)) response else response[!is.na(weights) & weights > 0]
}

# The names of the pairs of levels, in the order of combn()
multiclass_pair_names <- function(levels) {
  utils::combn(levels, 2, paste, collapse = "/")
}

# The one-vs-rest curves: one curve per level, with the observations of the
# level as cases and those of the other levels as controls, on the predictor
# or on the column of the level. The observations of other classes are dropped.
# auc and ci in ... (see multiclass.roc.default) are not passed again to roc()
multiclass_rocs_rest <- function(response, predictor, levels, percent, direction, weights, ..., auc, ci) {
  keep <- response %in% levels
  multivariate <- is.matrix(predictor) || is.data.frame(predictor)
  rocs <- lapply(levels, function(level) {
    response <- response[keep] %in% level
    predictor <- if (multivariate) predictor[keep, level, drop = TRUE] else predictor[keep]
    roc(response, predictor, levels = c(FALSE, TRUE), percent = percent, direction = direction, weights = weights[keep], ...)
  })
  names(rocs) <- levels
  rocs
}

# The micro-average curve of one-vs-rest curves with one column per class:
# one curve on all the (observation, class) pairs, which are cases for the
# class of the observation
multiclass_micro_roc <- function(mc) {
  if (mc$versus != "rest") {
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
    direction = mc$rocs[[1]]$direction,
    # an observation has its weight with every class
    weights = rep(mc$weights[keep], length(levels))
  )
}

# The binary curves of a multiclass curve, as a flat list:
# - rocs: the curves: the pairs of a one-vs-one curve with one curve per pair
#   (univariate, or score = "difference"), the two curves of each pair of a
#   multivariate one with score = "class" (named by the class of the column
#   first: "a/b" is built on the column of a), the classes of a one-vs-rest
#   curve, or the micro-average curve alone;
# - weights: the weight of each curve in the multiclass AUC, with sum 1:
#   - "weighted": a pair weighs as its share of the observations and a class
#     as its prevalence (as scikit-learn's roc_auc_score);
#   - "direction": a curve weighs as the prevalence of the class whose
#     column it is built on (AU1P of Ferri et al. 2009, p. 30, divided by
#     c - 1 instead of c (c - 1) so that the weights sum to 1), only with
#     two curves per pair;
#   - "pairs": a one-vs-one curve weighs as its number of pairs of a case and
#     a control (AUCSmu of Kleiman and Page 2019, eq. 5);
#   auc() sums the "weighted" and "pairs" weights of the two curves of a pair;
# - unit: the index of the pair or class of each curve;
# - unit.names: the names of the pairs or classes.
multiclass_curves <- function(mc, average = "macro") {
  if (average == "micro") {
    return(list(rocs = list(micro = multiclass_micro_roc(mc)), weights = 1, unit = 1L, unit.names = "micro"))
  }
  rocs <- mc$rocs
  rest <- mc$versus == "rest"
  if (average == "pairs" && rest) {
    stop("'average = \"pairs\"' is only available for one-vs-one curves ('versus = \"one\"').", call. = FALSE)
  }
  if (average == "direction" && !multiclass_two_per_pair(mc)) {
    stop("'average = \"direction\"' is only available for one-vs-one curves with one column per class and 'score = \"class\"': use 'average = \"weighted\"'.", call. = FALSE)
  }
  if (multiclass_two_per_pair(mc)) {
    unit.names <- names(rocs)
    unit <- rep(seq_along(rocs), each = 2)
    rocs <- unlist(unname(rocs), recursive = FALSE)
    names(rocs) <- unlist(utils::combn(mc$levels, 2, function(pair) {
      c(paste(pair, collapse = "/"), paste(rev(pair), collapse = "/"))
    }, simplify = FALSE))
  } else {
    unit.names <- names(rocs)
    unit <- seq_along(rocs)
  }
  if (average != "macro") {
    # the class of the column of a curve is its controls
    own.class <- average == "direction"
    weights <- vapply(rocs, function(roc) {
      sizes <- roc_utils_class_sizes(roc)
      if (rest) sizes[["cases"]] else if (average == "pairs") prod(sizes) else if (own.class) sizes[["controls"]] else sum(sizes)
    }, numeric(1))
    weights <- weights / sum(weights)
  } else {
    weights <- rep(1 / length(rocs), length(rocs))
  }
  list(rocs = rocs, weights = unname(weights), unit = unit, unit.names = unit.names)
}

# Whether a multiclass curve has two curves per pair of classes: one-vs-one,
# on the column of each class of the pair (Hand and Till's M)
multiclass_two_per_pair <- function(mc) {
  inherits(mc, "mv.multiclass.roc") && mc$versus == "one" && !identical(mc$score, "difference")
}

# The scores of the curve of the classes i and j built on the column of i:
# p(G = i), or with score = "difference" p(G = i) - p(G = j), on which
# S(i, j) of Kleiman and Page (2019) ranks the observations (eq. 3, with the
# argmax partition matrix of section 4.2)
multiclass_pair_scores <- function(predictor, i, j, score) {
  scores <- predictor[, i, drop = TRUE]
  if (score == "difference") scores - predictor[, j, drop = TRUE] else scores
}

# auc and ci in ... (see multiclass.roc.default) are not passed again to roc()
compute.pair.AUC <- function(pred.matrix, i, j, ref.outcome, levels, percent, direction, weights, ..., auc, ci, score = "class") {
  # computes A(i|j), the probability that a randomly
  # chosen member of class j has a lower estimated probability (or score)
  # of belonging to class i than a randomly chosen member of class i
  rows.i <- which(ref.outcome %in% i)
  rows.j <- which(ref.outcome %in% j)
  scores <- multiclass_pair_scores(pred.matrix, i, j, score)
  pred.i <- scores[rows.i] # p(G = i) assigned to class i observations
  pred.j <- scores[rows.j] # p(G = i) assigned to class j observations
  classes <- factor(c(rep(i, length(pred.i)), rep(j, length(pred.j))))
  # override levels argument by new levels
  levels <- unique(classes)
  predictor <- c(pred.i, pred.j)
  auc <- roc(classes, predictor,
    levels = levels, percent = percent, direction = direction,
    weights = c(weights[rows.i], weights[rows.j]), ...
  )
  return(auc)
}

multiclass_roc_multivariate <- function(response, predictor, levels, percent, direction, versus = "one", weights = NULL, ..., score = "class") {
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
  missing.levels.requested <- levels[!(levels %in% multiclass_observed(response, weights))]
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
    percent = percent,
    weights = weights
  )
  class(multiclass.roc) <- "mv.multiclass.roc"
  multiclass.roc$levels <- levels
  multiclass.roc$versus <- versus
  multiclass.roc$score <- score
  if (versus == "rest") {
    # 'direction' is given with the class of the column as control, as in the
    # pairwise curves: here that class is the case
    rocs <- multiclass_rocs_rest(response, predictor, levels, percent, ifelse(direction == ">", "<", ">"), weights, ...)
  } else {
    rocs <- utils::combn(levels, 2, function(x, predictor, response, levels, percent, direction, ...) {
      A1 <- compute.pair.AUC(predictor, x[1], x[2], response, levels, percent, direction, weights, ..., score = score)
      if (score == "difference") {
        # one curve per pair
        return(A1)
      }
      A2 <- compute.pair.AUC(predictor, x[2], x[1], response, levels, percent, direction, weights, ...)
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
                                   percent = FALSE, # Must sensitivities, specificities and AUC be reported in percent? Note that if TRUE, the bounds of a partial AUC must be in percent too (auc(roc1, partial.auc = c(100, 80))),
                                   direction = c("auto", "<", ">"),
                                   versus = c("one", "rest"),
                                   ...,
                                   weights = NULL,
                                   score = c("class", "difference"),
                                   ordered = FALSE) {
  versus <- match.arg(versus)
  score <- match.arg(score)
  if (!isTRUE(ordered) && !isFALSE(ordered)) {
    stop("'ordered' must be TRUE or FALSE.")
  }
  if (ordered) {
    # the classes are ordered by a single predictor (see vus)
    if (methods::is(predictor, "matrix") || methods::is(predictor, "data.frame")) {
      stop("'ordered = TRUE' needs a single 'predictor', whose values order the classes.")
    }
    if (versus == "rest") {
      stop("'ordered = TRUE' is only available for one-vs-one curves ('versus = \"one\"').")
    }
    if (!is.null(weights)) {
      stop("'ordered = TRUE' is not available with observation 'weights'.")
    }
  }
  if (score == "difference" && versus == "rest") {
    stop("'score = \"difference\"' is only available for one-vs-one curves ('versus = \"one\"').")
  }
  # A data.frame (e.g. one selected column) would fail in as.factor() for the levels
  if (is.list(response)) {
    stop("'response' must be a vector or factor, not a data.frame or list.")
  }
  # A duplicated level would compare a class with itself
  if (anyDuplicated(as.character(levels))) {
    stop("'levels' must not contain duplicated values.")
  }
  # smooth = TRUE would smooth the pairwise curves, whose AUCs then fail.
  # Look only at 'smooth': other arguments in ... (e.g. subset) must not be evaluated here
  smooth.requested <- function(..., smooth = FALSE) isTRUE(smooth)
  if (smooth.requested(...)) {
    stop("Smoothing of a multiclass ROC curve not implemented")
  }
  # ci = TRUE would be passed to the curves. The AUC is always computed: auc = TRUE/FALSE is ignored
  ci.requested <- function(..., ci = FALSE) isTRUE(ci)
  if (ci.requested(...)) {
    stop("'ci = TRUE' is not available in 'multiclass.roc': call confint() on the multiclass ROC curve.")
  }

  # The AUC is the macro-average: other averages are computed by auc()
  average.given <- function(..., average = NULL) !is.null(average)
  if (average.given(...)) {
    stop("'average' is an argument of 'auc': call auc() on the multiclass ROC curve.")
  }

  if (!is.null(weights)) {
    weights <- roc_utils_check_weights(weights, response)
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
    mc.roc <- multiclass_roc_multivariate(response, predictor, levels, percent, direction, versus, weights, ..., score = score)
  } else {
    # for a single decision value for separating the classes
    if (score == "difference") {
      stop("'score = \"difference\"' needs a 'predictor' with one column per class.")
    }
    direction <- match.arg(direction)
    mc.roc <- multiclass_roc_univariate(response, predictor, levels, percent, direction, versus, weights, ..., ordered = ordered)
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
    plot.roc.basic.roc(curves$rocs[[i]],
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

##########  Bootstrap  ##########

# The methods of this section take no further argument: the AUC, with its
# average or partial AUC, is that of the multiclass curve or AUC they are given
multiclass_stop_if_dots <- function(...) {
  if (...length() > 0) {
    stop("Unused arguments in '...'. To compute another AUC, pass the result of auc().", call. = FALSE)
  }
}

# The multiclass curve of a multiclass AUC, carrying that AUC
multiclass_from_auc <- function(x) {
  if (!inherits(x, c("multiclass.auc", "mv.multiclass.auc"))) {
    return(x)
  }
  mc <- roc_utils_curve_of_area(x)
  mc$auc <- x
  mc
}

# The rows of the data that are in the curves: the observations of the
# levels, with a predictor
multiclass_rows <- function(mc) {
  in.curves <- mc$response %in% mc$levels
  if (inherits(mc, "mv.multiclass.roc")) {
    scores <- !is.na(as.matrix(mc$predictor[, as.character(mc$levels), drop = FALSE]))
    if (identical(mc$score, "difference")) {
      # a difference needs the column of the class and another one
      own <- scores[cbind(seq_along(mc$response), match(mc$response, mc$levels))]
      in.curves <- in.curves & own %in% TRUE & rowSums(scores) > 1
    } else {
      in.curves <- in.curves & rowSums(scores) > 0
    }
  } else {
    in.curves <- in.curves & !is.na(mc$predictor)
  }
  if (!is.null(mc$weights)) {
    # an observation with a weight of 0 is not in the curves
    in.curves <- in.curves & !is.na(mc$weights) & mc$weights > 0
  }
  which(in.curves)
}

# The rows of one bootstrap resample of the observations of a multiclass
# curve: drawn within each class (stratified) or among all the observations
multiclass_resample_idx <- function(mc, stratified) {
  rows <- multiclass_rows(mc)
  if (!stratified) {
    return(rows[sample.int(length(rows), replace = TRUE)])
  }
  unlist(lapply(split(rows, match(mc$response[rows], mc$levels)), function(class.rows) {
    class.rows[sample.int(length(class.rows), replace = TRUE)]
  }), use.names = FALSE)
}

# The multiclass curve on the rows 'idx' of its data: every binary curve is
# built again on the same observations, with the direction it has in 'mc'.
# NULL if a curve lost its controls or its cases.
multiclass_resample <- function(mc, idx) {
  multivariate <- inherits(mc, "mv.multiclass.roc")
  response <- mc$response[idx]
  predictor <- if (multivariate) mc$predictor[idx, , drop = FALSE] else mc$predictor[idx]
  # An observation is resampled with its weight
  weights <- mc$weights[idx]
  # The curve with the direction of 'roc', on the observations of the levels
  # 'controls' and 'cases' in the column 'column', less the column 'minus'
  # with score = "difference"
  rebuild <- function(roc, controls, cases, column, minus = NULL) {
    x <- if (multivariate) multiclass_pair_scores(predictor, column, minus, if (is.null(minus)) "class" else "difference") else predictor
    is.control <- response %in% controls & !is.na(x)
    is.case <- response %in% cases & !is.na(x)
    if (!any(is.control) || !any(is.case)) {
      return(NULL)
    }
    roc <- roc_cc_nochecks(x[is.control], x[is.case],
      percent = mc$percent, direction = roc$direction, smooth = FALSE, auc = FALSE,
      weights.controls = weights[is.control], weights.cases = weights[is.case]
    )
    if (!is.null(weights)) {
      # for the size of the classes (roc_utils_class_sizes())
      roc$weights <- c(weights[is.control], weights[is.case])
      roc$response <- rep(c(FALSE, TRUE), c(sum(is.control), sum(is.case)))
      roc$levels <- c(FALSE, TRUE)
    }
    roc
  }
  levels <- mc$levels
  if (mc$versus == "rest") {
    # the class is the cases: the controls are the other levels
    rocs <- lapply(seq_along(levels), function(i) rebuild(mc$rocs[[i]], levels[-i], levels[i], levels[i]))
  } else {
    pairs <- utils::combn(levels, 2, simplify = FALSE)
    rocs <- lapply(seq_along(pairs), function(i) {
      pair <- pairs[[i]]
      if (multiclass_two_per_pair(mc)) {
        # on the column of each class, with that class as controls
        list(
          rebuild(mc$rocs[[i]][[1]], pair[1], pair[2], pair[1]),
          rebuild(mc$rocs[[i]][[2]], pair[2], pair[1], pair[2])
        )
      } else {
        rebuild(mc$rocs[[i]], pair[1], pair[2], pair[1], if (multivariate) pair[2])
      }
    })
  }
  if (any(vapply(if (multiclass_two_per_pair(mc)) unlist(rocs, recursive = FALSE) else rocs, is.null, logical(1)))) {
    return(NULL)
  }
  names(rocs) <- names(mc$rocs)
  mc$rocs <- rocs
  mc$response <- response
  mc$predictor <- predictor
  mc$weights <- weights
  mc
}

# The AUC of a multiclass curve on the rows 'idx' of its data, with the
# specifications of its AUC. NA if the curve cannot be built.
multiclass_resampled_auc <- function(mc, idx) {
  resampled <- multiclass_resample(mc, idx)
  if (is.null(resampled)) {
    return(NA_real_)
  }
  as.numeric(do.call(auc, c(
    list(resampled),
    bootstrap.auc.args(mc$auc),
    list(average = attr(mc$auc, "average"), allow.invalid.partial.auc.correct = TRUE)
  )))
}

# One bootstrap replicate of the AUC of each of the multiclass curves 'mcs',
# or of another 'statistic' of a curve on rows of its data. The whole data is
# resampled once per curve, or once for all the curves if they are paired.
bootstrap.multiclass.replicate <- function(n, mcs, stratified, paired, statistic = multiclass_resampled_auc) {
  # Draw every index before building anything, so that the random stream
  # does not depend on which replicates fail
  idx <- if (paired) {
    rep(list(multiclass_resample_idx(mcs[[1]], stratified)), length(mcs))
  } else {
    lapply(mcs, multiclass_resample_idx, stratified)
  }
  vapply(seq_along(mcs), function(i) statistic(mcs[[i]], idx[[i]]), numeric(1))
}

# The bootstrap replicates of the AUC of each of the multiclass curves 'mcs',
# one row per curve and one column per replicate, without the NA replicates
bootstrap.multiclass <- function(mcs, boot.n, boot.stratified, paired = FALSE, progress = FALSE, cl = NULL,
                                 statistic = multiclass_resampled_auc) {
  aucs <- bootstrap.replicates(boot.n, bootstrap.multiclass.replicate,
    mcs = mcs, stratified = boot.stratified, paired = paired, statistic = statistic,
    FUN.VALUE = rep(NA_real_, length(mcs)), progress = roc_utils_normalise_progress(progress), cl = cl
  )
  roc_utils_drop_na_replicates(matrix(aucs, nrow = length(mcs)), margin = 2L)
}

##########  DeLong-type variance of M (Xu 2024)  ##########

# Whether the variance of Xu (2024) applies to the AUC of a multiclass curve:
# Hand and Till's M (the macro-average of full AUCs of one-vs-one curves with
# one column per class), without observation weights, with every observation
# in all the curves of its class (no missing value). It also applies to
# AUCmu (score = "difference"), whose pairwise AUCs are two-sample
# U-statistics of the same form.
multiclass_has_delong <- function(mc) {
  inherits(mc, "mv.multiclass.roc") && mc$versus == "one" &&
    attr(mc$auc, "average") == "macro" && !has.partial.auc(mc) && is.null(mc$weights) &&
    !anyNA(mc$predictor[multiclass_rows(mc), as.character(mc$levels)])
}

# The method of confint, var, cov and roc.test for the multiclass curves 'mcs':
# DeLong where it applies to all of them, the bootstrap otherwise
multiclass_method <- function(method, mcs) {
  has.delong <- all(vapply(mcs, multiclass_has_delong, logical(1)))
  if (is.null(method)) {
    return(if (has.delong) "delong" else "bootstrap")
  }
  method <- match.arg(method, c("delong", "bootstrap"))
  if (method == "delong" && !has.delong) {
    stop(roc_utils_no_delong("multiclass AUCs other than the macro-average full AUC of one-vs-one curves with one column per class, without observation weights or missing values"), call. = FALSE)
  }
  method
}

# The centred placements of the observations of each level in M, in
# fraction: Xu (2024), Algorithm 1. An observation gets the sum of its
# placements in the curves of its class, as control (the curves on the column
# of its class) and as case, divided by the number of curves. With one curve
# per pair (score = "difference") the first class of the pair is the control.
multiclass_delong_placements <- function(mc) {
  curves <- multiclass_curves(mc)$rocs
  placements <- lapply(curves, function(roc) {
    roc$auc <- auc(roc)
    delongPlacements(roc)
  })
  # the levels of the controls and of the cases of each curve
  pairs <- utils::combn(seq_along(mc$levels), 2)
  controls <- if (multiclass_two_per_pair(mc)) as.vector(pairs) else pairs[1, ]
  cases <- if (multiclass_two_per_pair(mc)) as.vector(pairs[2:1, , drop = FALSE]) else pairs[2, ]
  centred <- lapply(seq_along(mc$levels), function(level) {
    Reduce(`+`, c(
      lapply(placements[controls == level], function(V) V$Y - V$theta),
      lapply(placements[cases == level], function(V) V$X - V$theta)
    )) / length(curves)
  })
  names(centred) <- mc$levels
  centred
}

# Variance of M from its placements, or covariance of the M of two paired
# curves, in fraction: Xu (2024), equations 29 and 30
multiclass_delong_cov <- function(V1, V2 = V1) {
  sum(mapply(function(v1, v2) stats::cov(v1, v2) / length(v1), V1, V2[names(V1)]))
}

##########  Variance  ##########

var.multiclass.roc <- function(multiclass.roc,
                               method = c("delong", "bootstrap"),
                               boot.n = 2000,
                               boot.stratified = TRUE,
                               progress = getOption("pROCProgress", interactive()),
                               cl = NULL,
                               ...) {
  multiclass_stop_if_dots(...)
  multiclass.roc <- multiclass_from_auc(multiclass.roc)
  method <- multiclass_method(if (!missing(method)) method, list(multiclass.roc))
  if (multiclass_is_perfect(multiclass.roc)) {
    warning("var() of a ROC curve with AUC == 1 is always 0 and can be misleading.")
  }
  if (method == "delong") {
    return(multiclass_delong_cov(multiclass_delong_placements(multiclass.roc)) * ifelse(multiclass.roc$percent, 100^2, 1))
  }
  aucs <- bootstrap.multiclass(list(multiclass.roc), boot.n, boot.stratified, progress = progress, cl = cl)
  var(aucs[1, ])
}

var.mv.multiclass.roc <- var.multiclass.auc <- var.mv.multiclass.auc <- var.multiclass.roc

##########  Two curves  ##########

# Whether 'x' is a multiclass curve or AUC
is_multiclass <- function(x) {
  inherits(x, c("multiclass.roc", "mv.multiclass.roc", "multiclass.auc", "mv.multiclass.auc"))
}

# Whether every curve in the AUC of a multiclass curve is perfect: no variance
multiclass_is_perfect <- function(mc) {
  curves <- multiclass_curves(mc, attr(mc$auc, "average"))$rocs
  all(vapply(curves, roc_utils_is_perfect_curve, logical(1)))
}

# Two multiclass curves on the observations they share, as binary curves are
# paired (roc_utils_can_pair()), or NULL if they cannot be paired: they need
# the same response, the same levels and the same observation weights, and
# observations of every class in both. The curves are built again if one has
# observations the other lacks, with their AUC if they carry one.
multiclass_pair <- function(mc1, mc2) {
  if (!identical(unname(mc1$response), unname(mc2$response)) || !setequal(mc1$levels, mc2$levels) ||
    !identical(mc1$weights, mc2$weights)) {
    return(NULL)
  }
  rows1 <- multiclass_rows(mc1)
  rows2 <- multiclass_rows(mc2)
  if (identical(rows1, rows2)) {
    return(list(mc1, mc2))
  }
  rows <- intersect(rows1, rows2)
  paired <- lapply(list(mc1, mc2), function(mc) {
    shared <- multiclass_resample(mc, rows)
    if (!is.null(shared) && is.null(mc$volume)) {
      shared$auc <- do.call(auc, c(list(shared), bootstrap.auc.args(mc$auc), list(average = attr(mc$auc, "average"))))
    }
    shared
  })
  if (is.null(paired[[1]]) || is.null(paired[[2]])) NULL else paired
}

are.paired.multiclass.roc <- function(roc1, roc2, ...) {
  multiclass_stop_if_dots(...)
  is_multiclass(roc2) && !is.null(multiclass_pair(multiclass_from_auc(roc1), multiclass_from_auc(roc2)))
}

# The two multiclass curves of roc.test and cov, from curves or AUCs, as
# they are compared: on the observations they share if they are paired. The
# pairing is decided as in roc_utils_paired(): detected and told if 'paired'
# is NULL. Returns the curves, with paired = TRUE or FALSE.
multiclass_two_curves <- function(roc1, roc2, paired) {
  paired <- roc_utils_check_paired(paired)
  mcs <- list(multiclass_from_auc(roc1), multiclass_from_auc(roc2))
  can.pair <- if (isFALSE(paired)) NULL else multiclass_pair(mcs[[1]], mcs[[2]])
  # curves that only their observation weights prevent from pairing
  different.weights <- !isFALSE(paired) && is.null(can.pair) &&
    !is.null(multiclass_pair(mcs[[1]], replace(mcs[[2]], "weights", list(mcs[[1]]$weights))))
  if (is.null(paired) && different.weights) {
    warning(roc_utils_different_weights, call. = FALSE)
  } else if (is.null(paired)) {
    message(sprintf("Setting paired: %s", !is.null(can.pair)))
  } else if (paired && is.null(can.pair)) {
    stop(if (different.weights) roc_utils_paired_different_weights else "'paired = TRUE' cannot be applied to unpaired ROC curves.", call. = FALSE)
  }
  c(if (is.null(can.pair)) mcs else can.pair, list(paired = !is.null(can.pair)))
}

# Warns as roc.test.roc and cov.roc if the AUCs of two multiclass curves are
# not the same measure
multiclass_warn_different_auc <- function(mc1, mc2) {
  specification <- function(mc) {
    c(
      attributes(mc$auc)[c("partial.auc", "partial.auc.focus", "partial.auc.correct", "percent")],
      list(attr(mc$auc, "average"), mc$versus, identical(mc$score, "difference"))
    )
  }
  if (!identical(specification(mc1), specification(mc2))) {
    warning("Different AUC specifications in the ROC curves. Enforcing the inconsistency, but unexpected results may be produced.", call. = FALSE)
  }
}

cov.multiclass.roc <- function(roc1, roc2,
                               method = c("delong", "bootstrap"),
                               boot.n = 2000, boot.stratified = TRUE, boot.return = FALSE,
                               progress = getOption("pROCProgress", interactive()),
                               paired = NULL,
                               cl = NULL,
                               ...) {
  multiclass_stop_if_dots(...)
  roc_utils_stop_if_pr_area(roc2, "cov")
  paired <- roc_utils_check_paired(paired)
  if (!missing(method) && !is.null(method)) {
    method <- match.arg(method)
  }
  if (!is_multiclass(roc2)) {
    # never paired with a ROC curve, as in cov.roc
    return(0)
  }
  mcs <- multiclass_two_curves(roc1, roc2, paired)
  method <- multiclass_method(if (!missing(method)) method, mcs[1:2])
  if (!mcs$paired) {
    return(0)
  }
  if (multiclass_is_perfect(mcs[[1]]) && multiclass_is_perfect(mcs[[2]])) {
    warning("cov() of two ROC curves with AUC == 1 is always 0 and can be misleading.")
  }
  multiclass_warn_different_auc(mcs[[1]], mcs[[2]])
  if (method == "delong") {
    covariance <- multiclass_delong_cov(multiclass_delong_placements(mcs[[1]]), multiclass_delong_placements(mcs[[2]]))
    return(covariance * ifelse(mcs[[1]]$percent, 100, 1) * ifelse(mcs[[2]]$percent, 100, 1))
  }
  aucs <- bootstrap.multiclass(mcs[1:2], boot.n, boot.stratified, paired = TRUE, progress = progress, cl = cl)
  cov <- stats::cov(aucs[1, ], aucs[2, ])
  if (boot.return) {
    attr(cov, "resampled.values") <- aucs
  }
  cov
}

roc.test.multiclass.roc <- function(roc1, roc2,
                                    method = c("delong", "bootstrap"),
                                    alternative = c("two.sided", "less", "greater"),
                                    paired = NULL,
                                    boot.n = 2000, boot.stratified = TRUE,
                                    progress = getOption("pROCProgress", interactive()),
                                    conf.level = 0.95,
                                    cl = NULL,
                                    ...) {
  multiclass_stop_if_dots(...)
  data.names <- roc_test_data_names(substitute(roc1), substitute(roc2))
  roc_utils_stop_if_pr_area(roc2, "roc.test")
  multiclass_stop_if_not_multiclass(roc2)
  alternative <- match.arg(alternative)
  roc_test_check_conf_level(conf.level)
  mcs <- multiclass_two_curves(roc1, roc2, paired)
  method <- multiclass_method(if (!missing(method)) method, mcs[1:2])
  if (multiclass_is_perfect(mcs[[1]]) && multiclass_is_perfect(mcs[[2]])) {
    warning("roc.test() of two ROC curves with AUC == 1 has always p.value = 1 and can be misleading.")
  }
  multiclass_warn_different_auc(mcs[[1]], mcs[[2]])

  estimate <- c(as.numeric(mcs[[1]]$auc), as.numeric(mcs[[2]]$auc))
  names(estimate) <- c(roc_test_auc_name(mcs[[1]]$auc, "roc1"), roc_test_auc_name(mcs[[2]]$auc, "roc2"))
  d <- unname(estimate[1] - estimate[2])
  if (method == "delong") {
    # in fraction, as the placements
    scales <- ifelse(c(mcs[[1]]$percent, mcs[[2]]$percent), 100, 1)
    V1 <- multiclass_delong_placements(mcs[[1]])
    V2 <- multiclass_delong_placements(mcs[[2]])
    variance <- multiclass_delong_cov(V1) * scales[1]^2 + multiclass_delong_cov(V2) * scales[2]^2 -
      if (mcs$paired) 2 * multiclass_delong_cov(V1, V2) * prod(scales) else 0
    sig <- sqrt(variance)
  } else {
    boot.n <- roc_utils_check_boot_n(boot.n)
    aucs <- bootstrap.multiclass(mcs[1:2], boot.n, boot.stratified, paired = mcs$paired, progress = progress, cl = cl)
    sig <- sd(aucs[1, ] - aucs[2, ])
  }
  stat <- roc_test_normal_stat(d, sig)

  htest <- list(
    # named as in the tests of two ROC curves
    statistic = stats::setNames(stat, if (method == "delong" && mcs$paired) "Z" else "D"),
    parameter = if (method == "bootstrap") c(boot.n = boot.n, boot.stratified = boot.stratified),
    p.value = roc_test_normal_pvalue(stat, alternative),
    conf.int = roc_test_ci_normal(d, sig, conf.level, alternative),
    estimate = estimate,
    null.value = c("difference in AUC" = 0),
    alternative = alternative,
    method = paste(
      if (method == "delong") "DeLong's" else "Bootstrap", "test for two",
      if (mcs$paired) "correlated multiclass" else "multiclass", "ROC curves"
    ),
    data.names = data.names,
    data.name = data.names,
    roc1 = mcs[[1]],
    roc2 = mcs[[2]]
  )
  class(htest) <- "htest"
  htest
}

# roc.test compares two binary curves or two multiclass curves
multiclass_stop_if_not_multiclass <- function(roc2) {
  if (!is_multiclass(roc2)) {
    stop("'roc.test' cannot compare a ROC curve with a multiclass ROC curve.", call. = FALSE)
  }
}

are.paired.mv.multiclass.roc <- are.paired.multiclass.auc <- are.paired.mv.multiclass.auc <- are.paired.multiclass.roc
cov.mv.multiclass.roc <- cov.multiclass.auc <- cov.mv.multiclass.auc <- cov.multiclass.roc
roc.test.mv.multiclass.roc <- roc.test.multiclass.auc <- roc.test.mv.multiclass.auc <- roc.test.multiclass.roc

##########  What is not available for multiclass curves  ##########

multiclass_not_available <- function(what) {
  force(what)
  function(...) {
    stop(sprintf("'%s' not available for multiclass ROC curves.", what), call. = FALSE)
  }
}

coords.multiclass.roc <- coords.mv.multiclass.roc <- coords.multiclass.auc <- coords.mv.multiclass.auc <- multiclass_not_available("coords")
power.roc.test.multiclass.roc <- power.roc.test.mv.multiclass.roc <- power.roc.test.multiclass.auc <- power.roc.test.mv.multiclass.auc <- multiclass_not_available("power.roc.test")
smooth.multiclass.roc <- smooth.mv.multiclass.roc <- multiclass_not_available("smooth")
text.multiclass.roc <- text.mv.multiclass.roc <- multiclass_not_available("text")
points.multiclass.roc <- points.mv.multiclass.roc <- multiclass_not_available("points")
points.multiclass.auc <- points.mv.multiclass.auc <- multiclass_not_available("points")
