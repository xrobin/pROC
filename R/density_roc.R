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

# The ROC curve of the densities of the controls and of the cases at the same
# points: a curve without observations (see average_roc.R for what is not
# available on it).
density_roc <- function(density.controls, density.cases, percent = FALSE, direction = c("auto", "<", ">")) {
  direction <- match.arg(direction)
  if (length(percent) != 1 || is.na(as.logical(percent))) {
    stop("'percent' must be TRUE or FALSE.")
  }
  curve <- density_roc_curve(density.controls, density.cases, percent, if (direction == "auto") "<" else direction)
  # "auto": the direction of the curve above the diagonal
  if (direction == "auto") {
    full.auc <- auc(curve)
    if (isTRUE(full.auc < roc_utils_min_partial_auc_auc(full.auc))) {
      curve <- density_roc_curve(density.controls, density.cases, percent, ">")
    }
  }
  curve$call <- match.call()
  class(curve) <- c("density.roc", class(curve))
  curve$auc <- auc(curve)
  curve
}

# The curve of numeric densities as a 'basic.roc', to which density_roc() and
# roc(density.controls = , density.cases = ) add their class, call and AUC
density_roc_curve <- function(density.controls, density.cases, percent, direction, call = sys.call(-1)) {
  if (!is.numeric(density.cases) || !is.numeric(density.controls)) {
    stop(simpleError("'density.cases' and 'density.controls' must be numeric values of density (over the y axis).", call))
  }
  if (length(density.controls) != length(density.cases)) {
    stop(simpleError("Length of 'density.controls' and 'density.cases' differ.", call))
  }
  curve <- smooth_roc_density(list(percent = percent, direction = direction), density.controls = density.controls, density.cases = density.cases)
  curve <- sort_smooth_roc(curve) # sort se and sp
  # anchor SE/SP at 0/100
  curve$specificities <- c(0, as.vector(curve$specificities), ifelse(percent, 100, 1))
  curve$sensitivities <- c(ifelse(percent, 100, 1), as.vector(curve$sensitivities), 0)
  curve$percent <- percent
  curve$direction <- direction
  class(curve) <- "basic.roc"
  curve
}

print.density.roc <- function(x, digits = max(3, getOption("digits") - 3), call = TRUE, ...) {
  if (call) {
    cat("\nCall:\n", deparse(x$call), "\n\n", sep = "")
  }
  # (the curve has one point per density value, and its two ends)
  cat("Data: densities of controls ", x$direction, " cases at ", length(x$sensitivities) - 2, " points.\n", sep = "")
  print(x$auc, digits = digits, ...)
  invisible(x)
}
