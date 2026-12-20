# pROC: Tools Receiver operating characteristic (ROC curves) with
# (partial) area under the curve, confidence intervals and comparison.
# Copyright (C) 2026 Xavier Robin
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

placements <- function(x, ...) {
  UseMethod("placements")
}

placements.roc <- function(x, ...) {
  chkDots(...)
  table <- placements_table(list(x), "'x'")
  curve <- if (inherits(x, "auc")) attr(x, "roc") else x
  structure(
    data.frame(table[1:2], predictor = curve$original.predictor[table$observation], placement = table[[3]]),
    auc = unname(attr(table, "auc"))
  )
}

placements.auc <- placements.roc

placements.list <- function(x, ...) {
  chkDots(...)
  if (length(x) == 0) {
    stop("'x' must hold at least one ROC curve.")
  }
  placements_table(x, sprintf("element %d of 'x'", seq_along(x)))
}

# The empirical curve of a curve or full AUC 'x' (the 'what' element of the
# list), with its full AUC, as delongPlacements needs it
placements_curve <- function(x, what) {
  if (inherits(x, "auc")) {
    if (!identical(attr(x, "partial.auc"), FALSE)) {
      stop(sprintf("Placements are not defined for partial AUCs (%s).", what), call. = FALSE)
    }
    x <- attr(x, "roc")
  }
  if (inherits(x, "smooth.roc")) {
    stop(sprintf("Placements are not defined for smoothed ROC curves (%s).", what), call. = FALSE)
  }
  if (!inherits(x, "roc")) {
    stop(sprintf("%s must be an object of class 'roc' or 'auc'.", what), call. = FALSE)
  }
  if (!is.null(x$weights)) {
    stop(sprintf("Placements are not defined for ROC curves with observation weights (%s).", what), call. = FALSE)
  }
  x$auc <- auc.roc(x)
  x
}

# The placements of the curves or full AUCs 'x', paired as in
# cov(paired = TRUE) (roc_utils_pair without removing any patient): a row
# per patient, with its observation (row of the original response of the
# first curve that holds it), its status, and its placement in each curve
# (NA where the curve lacks it). The AUCs in attribute "auc". 'what': how
# the errors name each curve.
placements_table <- function(x, what) {
  curves <- mapply(placements_curve, x, what, SIMPLIFY = FALSE)
  for (j in seq_along(curves)[-1]) {
    for (i in seq_len(j - 1)) {
      if (!roc_utils_can_pair(curves[[i]], curves[[j]], given.only = FALSE)) {
        stop(sprintf("ROC curves %d and %d of 'x' are not paired.", i, j), call. = FALSE)
      }
    }
  }
  # As roc_utils_paired: nothing tells which patients these observations are
  if (length(curves) > 1 && any(vapply(curves, function(curve) isFALSE(curve$response.given), logical(1)))) {
    warning("ROC curves built from 'controls' and 'cases' are paired on the order of their observations: they must hold the same patients in the same order.", call. = FALSE)
  }
  observations <- roc_utils_match_observations(curves)
  case <- observations$.case
  positions <- as.matrix(observations[-1])
  observation <- rep(NA_integer_, length(case))
  placement <- matrix(NA_real_, length(case), length(curves))
  for (k in seq_along(curves)) {
    V <- delongPlacements(curves[[k]])
    rows <- roc_utils_observation_rows(curves[[k]])
    position <- positions[, k]
    on.cases <- case & !is.na(position)
    on.controls <- !case & !is.na(position)
    # Placement of a case: the share of controls below it; of a control: the
    # share of cases above it (as delongPlacements gives them)
    placement[on.cases, k] <- V$X[position[on.cases]]
    placement[on.controls, k] <- V$Y[position[on.controls]]
    first <- is.na(observation) & !is.na(position)
    observation[first & case] <- rows$cases[position[first & case]]
    observation[first & !case] <- rows$controls[position[first & !case]]
  }
  columns <- names(x)
  if (is.null(columns)) {
    columns <- character(length(x))
  }
  unnamed <- is.na(columns) | columns == ""
  columns[unnamed] <- sprintf("placement.%d", seq_along(x))[unnamed]
  colnames(placement) <- columns
  ord <- order(observation)
  table <- data.frame(
    observation = observation[ord],
    status = factor(ifelse(case[ord], "case", "control"), levels = c("control", "case")),
    placement[ord, , drop = FALSE],
    check.names = FALSE
  )
  rownames(table) <- NULL
  attr(table, "auc") <- stats::setNames(vapply(curves, function(curve) as.numeric(curve$auc) / ifelse(curve$percent, 100, 1), numeric(1)), columns)
  table
}
