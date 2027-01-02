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

# The numerical tolerances of pROC, in one place.

### Binormal and proper binormal fits (binormal.R)

# Tolerance of the "best" point between those of a fitted curve, as a fraction
# (roc_utils_best_smoothed)
tolerance_best <- 1e-10

# Relative gain of the criterion under which that point is not better than
# those of the curve: the error of its coordinates, of the order of
# tolerance_root_cutpoints (roc_utils_best_smoothed)
tolerance_best_gain <- 1e-12

# Relative tolerance of the integral of binormal_area
tolerance_integrate <- 1e-12

# Tolerance of the roots that give cut-points (proper_binormal_invert)
tolerance_root_cutpoints <- 1e-12

# Tolerance of the roots on an isopleth of the AUC (proper_binormal_isopleth,
# proper_binormal_isopleth_starts)
tolerance_root_isopleth <- 1e-10

# Rounding slack of a log-likelihood ll, times max(1, abs(ll)): differences
# within it are not gains or losses (binormal_scoring,
# binormal_paired_scoring, proper_binormal_fit)
tolerance_loglik <- 1e-10

# Gain of a scoring step, times max(1, abs(ll)), under which binormal_scoring
# switches to Newton steps
tolerance_scoring_gain <- 1e-6

# Difference between the log-likelihoods of two fits, times max(1, abs(ll)),
# above which they reached different maxima (proper_binormal_fit)
tolerance_distinct_maxima <- 1e-6

# Relative tolerance (reltol) of optim's BFGS
tolerance_bfgs_paired <- 1e-14 # binormal_paired_scoring
tolerance_bfgs_proper <- 1e-12 # proper_binormal_fit_from

# Smallest gap between the starting cut-points of a proper fit, and to the
# bounds of their range, times the width of the range
# (proper_binormal_start_v)
tolerance_cutpoint_gap <- 1e-8

# Step of the finite differences (proper_binormal_fit_from,
# proper_binormal_var_auc)
tolerance_difference_step <- 1e-6

# The information of a proper fit is singular if its smallest eigenvalue is
# less than this times the next one (P&M p. 821; proper_binormal_eigen),
# and that of a and b of a binormal fit if it is not more than this times
# the other one (binormal_singular)
tolerance_singular <- 1e-6

# Above tolerance_singular and below this, the nearly flat direction is
# kept and can dominate the inverse of the information: the ML variance is
# returned with a warning (proper_binormal_eigen, binormal_vcov). Not from
# a source: in simulations, the standard error of the AUC of fits with a
# ratio below it was often several times the standard deviation of the
# AUC over resampled tables.
tolerance_nearly_singular <- 1e-4

### roc.test (roc.test.R)

# Rounding error of a contrast, times the sum of the dimensions of the
# contrast matrix (roc_test_contrasts)
tolerance_contrasts <- 8 * .Machine$double.eps

### power.roc.test (power.roc.test.R)

# Rounding slack of the bounds of the probability of disagreement of two
# paired tests, which come from differences and sums of their expected
# sensitivities or specificities (power_roc_test_rates)
tolerance_disagreement <- 1e-8

### Since before pROC 1.20

# Distance of the best sensitivity + specificity from 2 under which a curve
# is perfect (roc_utils_is_perfect_curve)
tolerance_perfect_curve <- sqrt(.Machine$double.eps)

# Tolerance of all.equal (its default) between DeLong's theta and the AUC
# (delongPlacements)
tolerance_delong_theta <- sqrt(.Machine$double.eps)

# Distance from 1 of the largest AUC searched by power.roc.test
tolerance_power_auc <- .Machine$double.neg.eps
