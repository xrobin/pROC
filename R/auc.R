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

auc <- function(...) {
  UseMethod("auc")
}

auc.formula <- function(formula, data, ..., subset, na.action) {
  data.missing <- missing(data)
  roc.data <- roc_utils_extract_formula(formula, data, ...,
    data.missing = data.missing,
    call = match.call()
  )
  if (length(roc.data$predictor.names) > 1) {
    stop("Only one predictor supported in 'auc'.")
  }
  response <- roc.data$response
  predictor <- roc.data$predictors[, 1]

  roc <- roc(response, predictor, auc = TRUE, ...)
  if (!roc_utils_is_curve(roc)) {
    return(roc) # NA or NaN from roc(): propagate it
  }
  roc$auc
}

auc.default <- function(response, predictor, ...) {
  if (!missing(response)) {
    roc_utils_stop_if_pr_area(response, "auc")
  }
  roc <- roc.default(response, predictor, auc = TRUE, ...)
  if (!roc_utils_is_curve(roc)) {
    return(roc) # NA or NaN from roc(): propagate it
  }
  roc$auc
}

# The area of a curve with observations is an 'auc', which has a variance,
# confidence intervals and tests. That of any other curve is a 'basic.auc'.
auc.roc <- function(roc, ...) {
  auc <- auc.basic.roc(roc, ...)
  class(auc) <- c("auc", class(auc))
  auc
}

# callers pass the curve as auc(smooth.roc = )
auc.smooth.roc <- function(smooth.roc, ...) {
  auc.roc(smooth.roc, ...)
}

auc.multiclass.roc <- function(multiclass.roc, ..., average = c("macro", "weighted", "prevalence", "pairs", "micro")) {
  average <- match.arg(average)
  curves <- multiclass_curves(multiclass.roc, average)
  aucs <- lapply(curves$rocs, auc, ...)
  # AUC of each unit: a class, a pair of classes (the mean of its two curves
  # with a multivariate predictor), or the micro-average curve
  units <- seq_along(curves$unit.names)
  unit.aucs <- vapply(units, function(unit) mean(unlist(aucs[curves$unit == unit])), numeric(1))
  names(unit.aucs) <- curves$unit.names
  if (average == "weighted") {
    # the AUC of each unit by the weights of its curves
    auc <- sum(vapply(units, function(unit) sum(curves$weights[curves$unit == unit]), numeric(1)) * unit.aucs)
  } else if (average %in% c("prevalence", "pairs")) {
    auc <- sum(curves$weights * unlist(aucs))
  } else if (inherits(multiclass.roc, "mv.multiclass.roc") && multiclass.roc$versus == "one") {
    # Hand & Till formula, as written in pROC <= 1.19 (same floating point result)
    count <- length(multiclass.roc$levels)
    auc <- 2 / (count * (count - 1)) * sum(unit.aucs)
  } else {
    auc <- sum(unit.aucs) / length(unit.aucs)
  }

  # Prepare auc object
  auc <- as.vector(auc) # remove potential pre-existing attributes
  attr(auc, "percent") <- multiclass.roc$percent
  attr(auc, "roc") <- roc_utils_bare_curve(multiclass.roc)
  attr(auc, "average") <- average
  attr(auc, "versus") <- multiclass.roc$versus
  attr(auc, "score") <- multiclass.roc$score
  if (average != "micro") {
    attr(auc, "aucs") <- unit.aucs
  }
  # The partial AUC settings are those of every binary AUC
  attr(auc, "partial.auc") <- attr(aucs[[1]], "partial.auc")
  attr(auc, "partial.auc.focus") <- attr(aucs[[1]], "partial.auc.focus")
  attr(auc, "partial.auc.correct") <- attr(aucs[[1]], "partial.auc.correct")
  class(auc) <- c(
    if (inherits(multiclass.roc, "mv.multiclass.roc")) "mv.multiclass.auc" else "multiclass.auc",
    "numeric"
  )
  return(auc)
}

auc.mv.multiclass.roc <- auc.multiclass.roc

auc.basic.roc <- function(roc,
                          # Partial auc definition
                          partial.auc = FALSE, # false (consider total area) or numeric length 2: boundaries of the AUC to consider, between 0 and 1, or 0 and 100 if percent is TRUE
                          partial.auc.focus = c("specificity", "sensitivity"), # if partial.auc is not FALSE: do the boundaries
                          partial.auc.correct = FALSE,
                          allow.invalid.partial.auc.correct = FALSE,
                          ... # unused required to allow roc passing arguments to plot or ci.
) {
  if (!identical(partial.auc, FALSE)) {
    partial.auc.focus <- match.arg(partial.auc.focus)
  }

  percent <- roc$percent

  # Validate partial.auc
  if (!identical(partial.auc, FALSE) & !(is.numeric(partial.auc) && length(partial.auc) == 2)) {
    stop("partial.auc must be either FALSE or a numeric vector of length 2")
  }
  if (!identical(partial.auc, FALSE)) {
    if (any(partial.auc < 0 | partial.auc > ifelse(percent, 100, 1), na.rm = TRUE)) {
      stop(sprintf("partial.auc must be within [0, %s]", ifelse(percent, 100, 1)))
    }
    # Store the specification in a canonical form, so that the same
    # specification compares identical (partial.auc.correct = 1, integer bounds)
    partial.auc.correct <- as.logical(partial.auc.correct)
    partial.auc <- as.numeric(partial.auc)
  }

  # Ensure partial.auc is sorted with partial.auc[1] >= partial.auc[2]
  # (keeping NA bounds, which give a NA AUC)
  partial.auc <- sort(partial.auc, decreasing = TRUE, na.last = TRUE)
  # Get and sort the sensitivities and specificities
  roc <- sort_roc(roc)
  se <- roc$sensitivities
  sp <- roc$specificities

  # Full area if partial.auc is FALSE
  if (identical(partial.auc, FALSE)) {
    if (inherits(roc, "smooth.roc") && !is.null(roc$smoothing.args) && roc$smoothing.args$method == "binormal") {
      auc <- pnorm(roc$binormal$a / sqrt(1 + roc$binormal$b^2)) * ifelse(percent, 100^2, 1)
    } else if (inherits(roc, "smooth.roc") && !is.null(roc$smoothing.args) && roc$smoothing.args$method == "proper") {
      auc <- proper_binormal_auc(roc$proper$da, roc$proper$c) * ifelse(percent, 100^2, 1)
    } else if (inherits(roc, "smooth.roc") && !is.null(roc$smoothing.args) &&
      roc$smoothing.args$method %in% c("logcondens", "logcondens.smooth") && !is.null(roc$logcondens)) {
      # logConROC integrates its curve for direction "<" (Rufibach 2012, section 10);
      # the ">" curve is its point reflection, with area 1 - auc
      auc <- if (roc$smoothing.args$method == "logcondens") roc$logcondens$auc else roc$logcondens$aucSmooth
      if (roc$direction == ">") {
        auc <- 1 - auc
      }
      auc <- auc * ifelse(percent, 100^2, 1)
    } else {
      diffs.x <- sp[-1] - sp[-length(sp)]
      means.vert <- (se[-1] + se[-length(se)]) / 2
      auc <- sum(means.vert * diffs.x)
    }
  }
  # NA bounds: the partial area is not available
  else if (anyNA(partial.auc)) {
    auc <- NA_real_
  }
  # Partial area of a fitted binormal or proper binormal curve
  else if (inherits(roc, "smooth.roc") && !is.null(roc$smoothing.args) && roc$smoothing.args$method == "binormal") {
    auc <- binormal_partial_auc(roc$binormal$a, roc$binormal$b, partial.auc / ifelse(percent, 100, 1), partial.auc.focus) * ifelse(percent, 100^2, 1)
  } else if (inherits(roc, "smooth.roc") && !is.null(roc$smoothing.args) && roc$smoothing.args$method == "proper") {
    auc <- proper_binormal_partial_auc(roc$proper$da, roc$proper$c, partial.auc / ifelse(percent, 100, 1), partial.auc.focus) * ifelse(percent, 100^2, 1)
  }
  # Partial area
  else {
    if (partial.auc.focus == "sensitivity") {
      # if we focus on SE, just swap and invert x and y and the computations for SP will work
      x <- rev(se)
      y <- rev(sp)
    } else {
      x <- sp
      y <- se
    }

    # find the SEs and SPs in the interval
    in.window <- roc_utils_partial_auc_window(x, partial.auc)
    x.inc <- x[in.window]
    y.inc <- y[in.window]
    # if a limit is not exactly present in SPs, interpolate it
    # (both limits when the whole partial AUC is between 2 se/sp points)
    lower <- roc_utils_interpolate_partial_auc_boundary(x, y, partial.auc[2])
    upper <- roc_utils_interpolate_partial_auc_boundary(x, y, partial.auc[1])
    x.part <- c(lower$x, x.inc, upper$x)
    y.part <- c(lower$y, y.inc, upper$y)
    # compute the AUC with the trapezoidal rule
    diffs.x <- x.part[-1] - x.part[-length(x.part)]
    means.vert <- (y.part[-1] + y.part[-length(y.part)]) / 2
    auc <- sum(means.vert * diffs.x)
  }

  # In percent, we have 100*100 = 10,000 as maximum area, so we need to divide by a factor 100
  if (percent) {
    auc <- auc / 100
  }

  # Correction according to McClish DC, 1989
  if (all(!identical(partial.auc, FALSE), partial.auc.correct)) { # only for pAUC
    min <- roc_utils_min_partial_auc(partial.auc, percent)
    max <- roc_utils_max_partial_auc(partial.auc, percent)
    # The correction is defined only when auc >= min
    if (!allow.invalid.partial.auc.correct && isTRUE(auc < min)) {
      warning("Partial AUC correction not defined for ROC curves below the diagonal.")
      auc <- NA_real_
    } else if (percent) {
      auc <- (100 + ((auc - min) * 100 / (max - min))) / 2 # McClish formula adapted for %
    } else {
      auc <- (1 + ((auc - min) / (max - min))) / 2 # original formula by McClish
    }
  }
  # Prepare the AUC to return with attributes
  auc <- as.vector(auc) # remove potential pre-existing attributes
  attr(auc, "partial.auc") <- partial.auc
  attr(auc, "percent") <- percent
  attr(auc, "roc") <- roc_utils_bare_curve(roc)
  if (!identical(partial.auc, FALSE)) {
    attr(auc, "partial.auc.focus") <- partial.auc.focus
    attr(auc, "partial.auc.correct") <- partial.auc.correct
  }
  class(auc) <- c("basic.auc", class(auc))
  return(auc)
}
