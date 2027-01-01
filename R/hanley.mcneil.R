# pROC: Tools Receiver operating characteristic (ROC curves) with
# (partial) area under the curve, confidence intervals and comparison.
# Copyright (C) 2026 Xavier Robin, Alexandre Hainard, Natacha Turck,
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

# The methods of Hanley and McNeil (1982): Q1 and Q2 counted from the data
# ("hanley.mcneil") or computed from the AUC with the negative exponential
# model ("hanley.mcneil.exp")
hanley_mcneil_methods <- c("hanley.mcneil", "hanley.mcneil.exp")

is_hanley_mcneil <- function(method) {
  isTRUE(method %in% hanley_mcneil_methods)
}

# Variance of the AUC of an empirical curve by Formula 1 of Hanley and McNeil
# (1982, p. 32). With method = "hanley.mcneil", W for theta and Q1 and Q2
# counted from the data as in their Table II (p. 31): a tie with an
# observation of the other class counts 1/2 in W, and a tie of three
# observations 1/3 in Q1 and Q2. With method = "hanley.mcneil.exp", Q1 and Q2
# of Equation 2 (p. 33) for the AUC of the curve (footnote 4 applies it to
# observed data, with the area of a fitted smooth curve).
var_roc_hanley_mcneil <- function(roc, method) {
  cases <- as.numeric(roc$cases)
  controls <- as.numeric(roc$controls)
  # in doubles: the products of counts overflow integers
  nA <- as.numeric(length(cases))
  nN <- as.numeric(length(controls))
  if (method == "hanley.mcneil.exp") {
    theta <- as.numeric(roc$auc) / ifelse(roc$percent, 100, 1)
    Q <- hanley_mcneil_q_exp(theta)
  } else {
    if (roc$direction == ">") {
      cases <- -cases
      controls <- -controls
    }
    # The controls below each case and tied with it (rows 4 and 1 of Table
    # II), and the cases above each control and tied with it (rows 2 and 3)
    A <- hanley_mcneil_counts(cases, controls)
    N <- hanley_mcneil_counts(-controls, -cases)
    # Rows 5 to 7 of Table II
    theta <- sum(A$below + A$tied / 2) / (nA * nN)
    Q <- list(
      Q1 = sum(N$below^2 + N$below * N$tied + N$tied^2 / 3) / (nN * nA^2),
      Q2 = sum(A$below^2 + A$below * A$tied + A$tied^2 / 3) / (nA * nN^2)
    )
  }
  (theta * (1 - theta) + (nA - 1) * (Q[["Q1"]] - theta^2) + (nN - 1) * (Q[["Q2"]] - theta^2)) / (nA * nN)
}

# Q1 and Q2 of Equation 2 of Hanley and McNeil (1982, p. 33)
hanley_mcneil_q_exp <- function(theta) {
  list(Q1 = theta / (2 - theta), Q2 = 2 * theta^2 / (1 + theta))
}

# The number of cases times the variance of the AUC theta, for large samples
# with kappa controls per case, with Q1 and Q2 of Equation 2: the terms of
# Formula 1 that grow with the sample, as V in Equation 3 (p. 35), which is
# the case kappa = 1
var_theta_hanley_mcneil <- function(theta, kappa) {
  Q <- hanley_mcneil_q_exp(theta)
  (Q[["Q2"]] - theta^2) + (Q[["Q1"]] - theta^2) / kappa
}

# For each x, the number of y below it and tied with it
hanley_mcneil_counts <- function(x, y) {
  y <- sort(y)
  below <- as.numeric(findInterval(x, y, left.open = TRUE))
  list(below = below, tied = findInterval(x, y) - below)
}

# Formula 1 is that of the full AUC of an empirical curve, counted on
# observations without weights. Errors are raised with 'call'.
hanley_mcneil_stop_if_unsupported <- function(roc, call = sys.call(-1)) {
  what <- if (inherits(roc, "smooth.roc")) {
    "smoothed ROCs"
  } else if (has.partial.auc(roc$auc)) {
    "partial AUC"
  } else if (!is.null(roc$weights)) {
    "ROC curves with observation weights"
  }
  if (!is.null(what)) {
    stop(simpleError(roc_utils_no_hanley_mcneil(what), call))
  }
}
